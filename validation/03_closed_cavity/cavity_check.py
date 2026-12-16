#!/usr/bin/env python3
"""3D-GAPS 닫힌 공동 질량 보존 검증(T3): 끝난 계산을 보존 법칙과 해석값에 비추어 PASS/FAIL로 판정.

약어
  INJ    입자 주입면. 이 시험에서는 상자의 뚜껑(lid)이며 종류(ST_*)가 케이스마다 다름
  SE     standard error, 표준오차
  F_bl   바닥 전체에서 뚜껑으로 가는 형태 계수(view factor), 코사인 방출 기준. 띠마다 값이 다르며 평균이 F_bl
  E1~E6  METHOD.md의 점검 항목 번호

하위 명령
  expected   cases.csv로 케이스별 기대값(형태 계수, 주입 D)을 출력. 계산 전에도 사용 가능
  batch      RUNS/<케이스>/ 아래 결과를 읽어 모든 케이스를 판정

폴더 규칙 (run_cavity_cases.sh가 만드는 구조)
  RUNS/<케이스>/<yymmdd_HHMMSS>_ITER_cav_<케이스>/ITER_cav_<케이스>_stat.dat
  RUNS/<케이스>/surf.csv      erosion_rate.py --csv 출력 (열: surface, elem, rate, stderr)

점검 항목 (수율 자료가 필요 없음)
  닫힌 뚜껑(ST_Reflection, ST_Normal, ST_Sticking, ST_Transparent의 INJ + 벽 뚜껑 Lid)
    E1  모든 면의 순 변화율 합 = 0, 금속(W, Cu, Fe)마다 (원자가 사라지거나 생기지 않음).
        허용 범위 = tol_sum x 총 스퍼터량 + 2 x (단계별 스퍼터량의 표준편차)/(평균 단계 수).
        뒤의 항은 방출과 정착이 한 단계 어긋날 때 구간 경계가 남기는 양이다. 면마다 SE를 제곱합하는
        방식은 쓰지 않는다: 보존이 성립하면 면별 오차가 서로 상쇄되므로 제곱합은 너무 느슨하다
    E2  D의 순 변화율 합 = 주입률, stat.dat의 D 포획 비율 = 100 %
    E3  stat.dat의 ephys 포획 비율(%traplaststep) = 100 % (스퍼터된 원자가 모두 벽에 정착)
    E4  D가 수직 입사하고 반사가 없을 때: 옆면과 뚜껑에는 D가 닿지 않고, 바닥 띠는 폭에 비례해 받음,
        D가 닿지 않는 면은 스퍼터링되지 않음(금속의 순 변화율 >= 0)
  열린 뚜껑(ST_LossRegion, 음성 대조)
    E1' 순 변화율 합이 0이 아님(시험의 검출력)
    E5  표면 합계로 구한 탈출 비율 = 1 - stat.dat의 ephys 포획 비율 (서로 독립인 두 장부)
    E6  원소별 탈출 비율 = 그 원소 띠의 형태 계수 (띠 위치마다 다르며, 세 띠의 평균이 F_bl(a, b, h))
  케이스 사이
    닫는 뚜껑 종류 판별, F_bl이 높이에 따라 감소하는지

판정 기준은 flatplate_check.py와 같음: |계산 - 기대| <= max(3 SE, 허용 오차 x |기대|).
종료 코드: FAIL이 하나라도 있으면 1.
"""
import argparse
import csv
import glob
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_flat_plate"))
import flatplate_check as fc  # noqa: E402  (Row, read_stat, mean_se, increments, pct_last, MAT)

CLOSED_LIDS = ("ST_Reflection", "ST_Normal", "ST_Sticking", "ST_Transparent")
ELEM_CSV = {m: fc.MAT[m]["csv"] for m in fc.MAT}


# ------------------------------------------------------------------ 형태 계수
def F_parallel(a, b, h):
    """간격 h인 서로 정렬된 평행한 직사각형(a x b) 사이의 형태 계수.
    공식은 Howell, A Catalog of Radiation Configuration Factors (1982)의 정렬된 평행 직사각형 항목에 해당.
    [Inference] 기억에 의존한 식이지만 X=Y=1에서 0.19982로 문헌 표값 0.1998과 일치하고,
    selftest_cavity.py가 몬테카를로로 다시 확인함."""
    X, Y = a / h, b / h
    s1, s2 = math.sqrt(1 + X * X), math.sqrt(1 + Y * Y)
    v = (math.log(math.sqrt((1 + X * X) * (1 + Y * Y) / (1 + X * X + Y * Y)))
         + X * s2 * math.atan(X / s2) + Y * s1 * math.atan(Y / s1)
         - X * math.atan(X) - Y * math.atan(Y))
    return 2 / (math.pi * X * Y) * v




def _G(X, Y, h):
    """코너 함수: 미소 면적 바로 위의 모서리를 가진 [0,X]x[0,Y] 직사각형으로의 형태 계수(X, Y의 부호는 홀함수)."""
    X, Y = np.asarray(X, float), np.asarray(Y, float)
    ax, ay = np.abs(X), np.abs(Y)
    sx, sy = np.sqrt(ax ** 2 + h ** 2), np.sqrt(ay ** 2 + h ** 2)
    v = (ax / sx * np.arctan(ay / sx) + ay / sy * np.arctan(ax / sy)) / (2 * math.pi)
    return np.sign(X) * np.sign(Y) * v


def point_to_rect(px, py, a, b, h):
    """(px, py, 0)의 미소 면적에서 높이 h의 직사각형 [-a/2,a/2]x[-b/2,b/2]로 가는 형태 계수(코사인 방출)."""
    x1, x2, y1, y2 = -a / 2 - px, a / 2 - px, -b / 2 - py, b / 2 - py
    return _G(x2, y2, h) - _G(x1, y2, h) - _G(x2, y1, h) + _G(x1, y1, h)


def strip_escape(a, b, h, k, nstrips, n=400):
    """바닥의 k번째 띠(x 방향 같은 폭, 0부터)에서 방출된 원자가 뚜껑으로 나갈 확률.
    미소 면적의 형태 계수를 띠 위에서 중점 규칙으로 적분. 띠의 위치에 따라 값이 다름(가운데 띠가 가장 큼)."""
    w = a / nstrips
    x = -a / 2 + k * w + (np.arange(n) + 0.5) / n * w
    y = -b / 2 + (np.arange(n) + 0.5) / n * b
    X, Y = np.meshgrid(x, y)
    return float(point_to_rect(X, Y, a, b, h).mean())


# ------------------------------------------------------------------ 입력
def read_cases(path):
    rows = []
    for r in csv.DictReader(open(path)):
        for k in ("ang_deg", "E_eV", "A00", "Dflux", "a_mm", "b_mm", "h_mm", "dt"):
            r[k] = float(r[k])
        r["nsteps"], r["normal"] = int(r["nsteps"]), int(r["normal"])
        r["strips"] = r["strips"].split("+")
        r["area"] = r["a_mm"] * r["b_mm"] / 100.0  # cm^2
        r["Gamma_A"] = r["Dflux"] * r["area"]  # D atoms per second through the lid
        r["F"] = F_parallel(r["a_mm"], r["b_mm"], r["h_mm"])
        r["Fstrip"] = {m: strip_escape(r["a_mm"], r["b_mm"], r["h_mm"], k, len(r["strips"]))
                       for k, m in enumerate(r["strips"])}
        rows.append(r)
    return rows


def read_surf(path):
    out = []
    for r in csv.DictReader(open(path)):
        name = r["surface"].split("(")[0].strip()
        cls = "lid" if name.upper().startswith(("INJ", "LID")) else "bottom" if name.startswith("Bottom") \
            else "side" if name.startswith("Side") else "other"
        out.append(dict(name=name, cls=cls, elem=r["elem"].strip(), rate=float(r["rate"]), se=float(r["stderr"])))
    return out


def total(rows, elem, cls=None):
    sel = [r for r in rows if r["elem"] == elem and (cls is None or r["cls"] in cls)]
    return sum(r["rate"] for r in sel), math.sqrt(sum(r["se"] ** 2 for r in sel)), len(sel)



def fmt_row(r):
    f = lambda v: ("%12s" % "-") if v is None or (isinstance(v, float) and v != v) else ("%12.5e" % v)
    se = ("%10s" % "-") if r.se is None or r.se != r.se else ("%10.2e" % r.se)
    dev = ""
    if r.ref not in (None, 0) and r.sim is not None and r.sim == r.sim:
        dev = "%8.2f" % ((r.sim - r.ref) / r.ref * 100)
    return "  %-62s %s %s %s %8s  %s" % (r.name, f(r.sim), se, f(r.ref), dev, r.verdict)


# ------------------------------------------------------------------ 한 케이스
def check_case(case, runs, a, b, tol, tol_sum):
    name = case["name"]
    d = os.path.join(runs, name)
    hits = sorted(glob.glob(os.path.join(d, "*_ITER_cav_%s" % name, "ITER_cav_%s_stat.dat" % name)))
    if not hits:
        return None
    st = fc.read_stat(hits[-1])
    b_eff = min(b, max(s for s, _, _ in st))
    dt = case["dt"]
    surf = read_surf(os.path.join(d, "surf.csv")) if os.path.exists(os.path.join(d, "surf.csv")) else None
    closed = case["lid"] in CLOSED_LIDS
    rate_D = case["Gamma_A"]
    R = []  # Row 목록
    S, trap = {}, {}
    for m in case["strips"]:
        el = fc.MAT[m]["stat"]
        S[m] = fc.mean_se(fc.increments(st, el, "ephys", a, b_eff))[0] / dt
        trap[m] = fc.mean_se(fc.pct_last(st, el, "ephys", a, b_eff))
    trapD = fc.mean_se(fc.pct_last(st, "_d", "_bg", a, b_eff))
    num = dict(S=S, trap=trap, closed=closed, frac=None)

    if closed:
        if surf is not None:
            for m in case["strips"]:
                s, se, n = total(surf, ELEM_CSV[m])
                inc = [x / dt for x in fc.increments(st, fc.MAT[m]["stat"], "ephys", a, b_eff)]
                sig = fc.mean_se(inc)[1] * math.sqrt(len(inc)) if len(inc) > 1 else 0.0  # 단계별 표준편차
                lag = 2 * sig / max(len(inc), 1)  # 한 단계 지연이 있을 때 구간 경계가 남기는 항
                bound = tol_sum * max(S[m], 1.0) + lag
                R.append(fc.Row("E1 %s sum of net rates over all surfaces" % m.upper(), s, None, 0.0,
                                zero_abs=bound, tol=tol))
                rel = abs(s) / S[m] if S[m] else float("nan")
                R.append(fc.Row("   %s |sum| / gross: %.1e (bound %.1e); CSV rounding limits it to ~1e-5" % (m.upper(), rel, bound / max(S[m], 1.0)),
                                None, None, None, kind="INFO"))
            sD, seD, _ = total(surf, "D")
            R.append(fc.Row("E2 D sum of net rates (= injection rate)", sD, seD, rate_D, tol=1e-3))
        else:
            R.append(fc.Row("E1, E2 need surf.csv (not found)", None, None, None, kind="INFO"))
        R.append(fc.Row("E2 D trapped fraction from stat.dat", trapD[0], trapD[1], 1.0, tol=1e-3))
        for m in case["strips"]:
            R.append(fc.Row("E3 %s ephys trapped fraction (stat.dat)" % m.upper(), trap[m][0], trap[m][1], 1.0,
                            tol=1e-3))
        if case["normal"] and surf is not None:
            nb = len(case["strips"])
            for r in [x for x in surf if x["cls"] == "bottom" and x["elem"] == "D"]:
                R.append(fc.Row("E4 D on %s (strip share of injection)" % r["name"], r["rate"], r["se"],
                                rate_D / nb, tol=tol))
            dsl = [x for x in surf if x["cls"] in ("side", "lid") and x["elem"] == "D"]
            R.append(fc.Row("E4 D on side walls and lid (no D hits them)", sum(x["rate"] for x in dsl),
                            math.sqrt(sum(x["se"] ** 2 for x in dsl)), 0.0, zero_abs=1e-4 * rate_D))
            for m in case["strips"]:
                neg = sum(min(x["rate"], 0.0) for x in surf if x["cls"] in ("side", "lid") and x["elem"] == ELEM_CSV[m])
                R.append(fc.Row("E4 %s lost from surfaces that receive no D" % m.upper(), neg, None, 0.0,
                                zero_abs=1e-4 * max(S[m], 1.0)))
            if case["lid"] != "ST_Reflection" and not [x for x in surf if x["cls"] == "lid"]:
                R.append(fc.Row("note: no lid rows in surf.csv although the lid is a wall; E1 may miss its deposit",
                                None, None, None, kind="INFO"))
    else:
        if surf is None:
            R.append(fc.Row("E5, E6 need surf.csv (not found)", None, None, None, kind="INFO"))
        else:
            fracs = []
            for m in case["strips"]:
                M = ELEM_CSV[m]
                tot, se_tot, _ = total(surf, M)
                bot = [x for x in surf if x["cls"] == "bottom" and x["elem"] == M and x["name"].lower().endswith(m)]
                gross = -sum(x["rate"] for x in bot)
                se_g = math.sqrt(sum(x["se"] ** 2 for x in bot))
                esc = -tot
                f = esc / gross if gross > 0 else float("nan")
                sig = abs(f) * math.sqrt((se_tot / esc) ** 2 + (se_g / gross) ** 2) if esc and gross else float("nan")
                fracs.append(f)
                R.append(fc.Row("E6 %s escape fraction vs strip view factor" % m.upper(), f, sig, case["Fstrip"][m], tol=tol, fmt="%.5f"))
                fstat = 1.0 - trap[m][0]
                R.append(fc.Row("E5 %s escape fraction: surfaces vs stat.dat" % m.upper(), f, sig, fstat, tol=tol))
                pw = fc.Row("E1' %s sum of net rates is not zero (test power)" % m.upper(), tot, se_tot, None, kind="INFO")
                pw.verdict = "PASS" if tot < -3 * se_tot and esc > 0.05 * gross else "FAIL"
                R.append(pw)
            num["frac"] = sum(fracs) / len(fracs)
    return R, num


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    for n in ("expected", "batch"):
        s = sub.add_parser(n)
        s.add_argument("--cases", default="cases.csv")
        s.add_argument("--only", help="쉼표로 구분한 케이스 이름만 처리")
        if n == "batch":
            s.add_argument("--runs", default="runs")
            s.add_argument("--a", type=int, default=5, help="평균 구간 시작 단계(이 단계 다음부터)")
            s.add_argument("--b", type=int, default=20)
            s.add_argument("--tol", type=float, default=0.02, help="E4, E5, E6의 상대 허용 오차")
            s.add_argument("--tol-sum", type=float, default=1e-3, help="E1의 허용 오차(총 스퍼터량 대비)")
            s.add_argument("--out", help="결과를 CSV로 저장")
    a = p.parse_args()
    cases = read_cases(a.cases)
    if a.only:
        keep = set(a.only.split(","))
        cases = [c for c in cases if c["name"] in keep]

    if a.cmd == "expected":
        for c in cases:
            print("%-12s lid=%-14s box %gx%gx%g mm  D per step %.5e  F_bl=%.5f  strips %s" % (
                c["name"], c["lid"], c["a_mm"], c["b_mm"], c["h_mm"], c["Gamma_A"] * c["dt"], c["F"],
                " ".join("%s %.4f" % (m, v) for m, v in c["Fstrip"].items())))
        return

    totals = {"PASS": 0, "FAIL": 0, "INFO": 0}
    res, out, missing = {}, [], []
    for c in cases:
        r = check_case(c, a.runs, a.a, a.b, a.tol, a.tol_sum)
        if r is None:
            missing.append(c["name"])
            continue
        rows, num = r
        res[c["name"]] = (rows, num, c)
        print("\n== %s  (lid %s; %s; steps %d-%d)" % (c["name"], c["lid"], c["desc"], a.a + 1, min(a.b, c["nsteps"])))
        print("  %-62s %12s %10s %12s %8s  %s" % ("quantity", "3D-GAPS", "SE", "expected", "dev %", "verdict"))
        for row in rows:
            print(fmt_row(row))
            totals[row.verdict] += 1
            out.append((c["name"], row.name.strip(), row.sim, row.se, row.ref, row.verdict))

    def cross(title, ok, info):
        v = "PASS" if ok else "FAIL"
        totals[v] += 1
        print("  %-66s %s   %s" % (title, v, info))
        out.append(("cross", title, None, None, None, v))

    print("\n== cross-case checks")
    probes = [n for n in ("K_refl", "K_norm", "K_stick", "K_transp") if n in res]
    good = []
    for n in probes:
        rows, _, c = res[n]
        ok = all(r.verdict != "FAIL" for r in rows if r.name.startswith(("E1 ", "E2", "E3")))
        print("  closure probe %-8s lid %-14s closes the box: %s" % (n, c["lid"], "yes" if ok else "NO"))
        if ok:
            good.append(c["lid"])
    if probes:
        print("    -> set S.lid_closed = '%s' in input_closedcavity.m for K_cos and K_cos_ero"
              % (good[0] if good else "<none closed>") if good else
              "    -> no lid type closes the box: see METHOD.md, section 'If no lid closes the box'")
    opens = [(res[n][2]["h_mm"], res[n][1]["frac"], sum(res[n][2]["Fstrip"].values()) / len(res[n][2]["Fstrip"])) for n in ("K_open_h50", "K_open", "K_open_h200")
             if n in res and res[n][1]["frac"] is not None]
    if len(opens) == 3:
        v = [x[1] for x in opens]
        cross("escape fraction falls as the box gets taller (H = 50, 100, 200 mm)", v[0] > v[1] > v[2],
              "measured %.4f %.4f %.4f; F_bl %.4f %.4f %.4f" % (*v, *[x[2] for x in opens]))
    if missing:
        print("\n결과가 없는 케이스: %s" % ", ".join(missing))
    print("\nPASS %d  FAIL %d  INFO %d" % (totals["PASS"], totals["FAIL"], totals["INFO"]))
    if a.out:
        with open(a.out, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["case", "quantity", "sim", "se", "expected", "verdict"])
            w.writerows(out)
    sys.exit(1 if totals["FAIL"] else 0)


if __name__ == "__main__":
    main()
