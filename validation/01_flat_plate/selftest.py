#!/usr/bin/env python3
"""flatplate_check.py의 자기 시험: 가상의 3D-GAPS 결과로 판정기가 옳게 동작하는지 확인.

약어: SE 표준오차, INJ 주입면, R_N D 반사 계수, Y 스퍼터링 수율.

방법
  1. cases.csv(input_flatplate.m이 만든 파일)의 모든 케이스에 대해, 해석적 기대값과 같은
     값을 내는 가상의 stat.dat(및 surf.csv, cxn_tab.dat)을 만든다. 잡음은 0.3 %.
     가상 코드의 수율은 수율 표와 같은 함수이고, E_TAB 케이스의 유효 수율은
     몬테카를로 추출(200만 개)로 따로 구해 판정기의 구간 합과 독립이다.
  2. 올바른 결과는 모두 PASS여야 한다.
  3. 결함을 하나씩 넣은 결과는 해당 항목에서 FAIL이어야 한다.
     units(플럭스 단위 오류), yield2x(수율 2배), redep(재증착 20 %), thresh(100 eV에서 W 스퍼터링),
     reflect(반사가 포획 비율에 반영되지 않음), nonlin(플럭스 2배인데 침식 1.5배), angle(각도 규약 반대)

가상 수율은 합성 자료이며 실제 D->W, Cu, Fe 수율이 아닙니다.

사용법: python3 -I selftest.py --cases cases.csv [--work 임시폴더]
"""
import argparse
import csv
import functools
import math
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import flatplate_check as fc  # noqa: E402

COEF = {"w": (0.0183, 0.1572, 1.4521, 228.84), "cu": (0.12, 0.25, 1.2, 40.0), "fe": (0.10, 0.25, 1.2, 45.0)}


def Y_syn(m, E):
    return fc.eckstein_preuss(E, m, *COEF[m])


def RN_syn(m, E):
    return max(0.0, min(0.9, 0.75 - 0.1 * math.log10(max(E, 10) / 10.0)))


def write_tables(work):
    with open(os.path.join(work, "yields.csv"), "w") as f:
        f.write("material,E_eV,Y,RN\n")
        for m in COEF:
            for E in list(range(10, 1000, 10)) + list(range(1000, 12100, 50)):
                f.write("%s,%d,%.6e,%.5f\n" % (m, E, Y_syn(m, E), RN_syn(m, E)))
    with open(os.path.join(work, "cxn_tab.dat"), "w") as f:
        for i in range(798):
            lo = 31 + 15 * i
            f.write("%d %d %.6e\n" % (lo, lo + 15, 1e17 * math.exp(-(lo + 7.5) / 400.0)))


@functools.lru_cache(maxsize=None)
def mc_effective_yield(m, work, n=300_000, seed=5):
    rows = [[float(x) for x in l.split()] for l in open(os.path.join(work, "cxn_tab.dat"))]
    w = [r[2] * (r[1] - r[0]) for r in rows]
    rnd = random.Random(seed)
    idx = rnd.choices(range(len(rows)), weights=w, k=n)
    return sum(Y_syn(m, rows[i][0] + rnd.random() * (rows[i][1] - rows[i][0])) for i in idx) / n


def build_run(case, work, fault, convention=0):
    rnd = random.Random(hash(case["name"]) % 1000 + 7)
    name = case["name"]
    d = os.path.join(work, "runs_" + fault, name)
    out = os.path.join(d, "260101_000000_ITER_flat_%s" % name)
    os.makedirs(out, exist_ok=True)
    nst = len(case["strips"])
    frac = 1.0 / nst
    inj = case["Dflux"] * case["area"] * case["dt"]
    normal = (case["ang"] == convention) if case["angmodel"] == "AM_CTE" else True
    if fault == "angle":
        normal = not normal
    graz = 1.0 if normal else 0.05

    def Y(m):
        if case["emodel"] == "EM_TAB":
            return mc_effective_yield(m, work, 300_000) * graz
        y = Y_syn(m, case["E"]) * graz
        if fault == "yield2x":
            y *= 2
        if fault == "thresh" and name == "A100" and m == "w":
            y = 1e-3
        if fault == "nonlin" and name == "A1000_x2":
            y *= 0.75
        return y

    if case["rmodel"] == "RM_FIT":
        R = case["Rexp"]
    else:
        R = sum(RN_syn(m, case["E"]) for m in case["strips"]) / nst
    if not normal:
        R = min(0.95, R + 0.4)
    if fault == "reflect":
        R = 0.0
    injw = inj * (1e-4 if fault == "units" else 1.0)
    redep = 0.2 if fault == "redep" else 0.0

    cum = {m: 0.0 for m in case["strips"]}
    with open(os.path.join(out, "ITER_flat_%s_stat.dat" % name), "w") as f:
        f.write("StepNo\telem\tsubtype\tndone\tadone\t%traplaststep\t%trap\t%refl\n\n")
        for s in range(case["nsteps"] + 1):
            f.write("%d\t_d\tblk\t%10d\t%12.4e\t\n" % (s, 0, 0.0))
            f.write("%d\t_d\t_bg\t%10d\t%12.4e\t%.2f%%\t%.2f%%\t\n" % (
                s, 100000 * (s + 1), injw * (s + 1), 100 * (1 - R), 100 * (1 - R)))
            for m in case["strips"]:
                inc = 0.0 if s == 0 else Y(m) * injw * frac * (1 + rnd.gauss(0, 0.003))
                cum[m] += inc
                el = fc.MAT[m]["stat"]
                if s == 0 or cum[m] == 0:
                    f.write("%d\t%s\tephys\t%10d\t%12.4e\t\n" % (s, el, 0, cum[m]))
                else:
                    f.write("%d\t%s\tephys\t%10d\t%12.4e\t%.2f%%\t%.2f%%\t\n" % (
                        s, el, 8000 * s, cum[m], 100 * redep, 100 * redep))
    with open(os.path.join(d, "surf.csv"), "w") as f:
        f.write("surface,elem,rate,stderr\n")
        for m in case["strips"]:
            nm = "Plate" + m[0].upper() + m[1:] + "(%s)" % fc.MAT[m]["csv"]
            f.write("%s,%s,%.5e,%.2e\n" % (nm, fc.MAT[m]["csv"], -Y(m) * injw * frac * (1 - redep), 1e10))
            f.write("%s,D,%.5e,%.2e\n" % (nm, injw * frac * (1 - R), 1e10))
    return d


def run_checker(work, fault, extra=()):
    cmd = [sys.executable, "-I", os.path.join(HERE, "flatplate_check.py"), "batch",
           "--cases", os.path.join(work, "cases.csv"), "--runs", os.path.join(work, "runs_" + fault),
           "--yields", os.path.join(work, "yields.csv"), "--cxn-tab", os.path.join(work, "cxn_tab.dat"),
           "--out", os.path.join(work, "result_%s.csv" % fault), *extra]
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", default="cases.csv")
    ap.add_argument("--work")
    ap.add_argument("--show", action="store_true", help="올바른 결과의 판정표를 출력")
    a = ap.parse_args()
    work = a.work or tempfile.mkdtemp(prefix="flatplate_selftest_")
    os.makedirs(work, exist_ok=True)
    cases = fc.read_cases(a.cases)
    with open(a.cases) as src, open(os.path.join(work, "cases.csv"), "w") as dst:
        dst.write(src.read())
    write_tables(work)

    bad = 0

    def expect(label, cond, detail=""):
        nonlocal bad
        print("  %-62s %s %s" % (label, "OK" if cond else "NOT OK", detail))
        bad += 0 if cond else 1

    print("== 올바른 가상 결과")
    for c in cases:
        build_run(c, work, "good")
    rc, txt = run_checker(work, "good")
    if a.show:
        print(txt)
    last = [l for l in txt.splitlines() if l.startswith("PASS ")][-1]
    expect("exit code 0 and no FAIL", rc == 0 and " FAIL 0 " in last, last)
    expect("angle probe recommends value 0", "normal incidence = Ainj_value 0" in txt)

    faults = {  # 결함: (바뀌는 케이스 접두어, 기대하는 FAIL 항목 문자열)
        "units": ("A1000", "C1 D injected per step"),
        "yield2x": ("A1000", "C3 W sputtered per step"),
        "redep": ("A1000", "C4 W redeposited fraction"),
        "thresh": ("A100", "W sputtered per step, 100 eV < threshold"),
        "reflect": ("A1000_R25", "C2 D trapped fraction"),
        "nonlin": ("A1000_x2", "linearity"),
    }
    print("== 결함을 넣은 가상 결과 (모두 FAIL이어야 함)")
    for fault, (case_name, key) in faults.items():
        for c in cases:
            build_run(c, work, fault)
        rc, txt = run_checker(work, fault)
        hit = [l for l in txt.splitlines() if key in l and " FAIL" in l]
        expect("fault %-8s -> FAIL on '%s'" % (fault, key), rc == 1 and bool(hit))

    print("== 각도 규약이 반대인 가상 코드 (AM_CTE 값 90이 수직 입사)")
    for c in cases:
        build_run(c, work, "conv90", convention=90)
    rc, txt = run_checker(work, "conv90")
    expect("probe recommends value 90 and A cases fail", "normal incidence = Ainj_value 90" in txt and rc == 1)

    print("\n자기 시험 %s (작업 폴더 %s)" % ("통과" if bad == 0 else "실패 %d건" % bad, work))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
