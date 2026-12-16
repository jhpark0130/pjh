#!/usr/bin/env python3
"""cavity_check.py의 자기 시험: 독립 기준 몬테카를로(cavity_mc.py)가 만든 가상 결과로 판정기를 시험.

약어: D 중수소, INJ 뚜껑, SE 표준오차.

방법
  1. cases.csv의 모든 케이스에 대해 기준 몬테카를로로 3D-GAPS 출력과 같은 모양의 stat.dat와 surf.csv를 만든다.
     이 코드는 입자를 하나도 잃지 않으므로 올바른 결과는 모든 보존 점검을 통과해야 한다.
  2. 결함을 하나씩 넣은 결과는 해당 점검에서 FAIL이어야 하고, 다른 점검은 영향을 받지 않아야 한다.
       leak      기하 틈으로 원자의 2 %가 사라짐 (표면 합계와 stat.dat 둘 다 어긋남)
       bookkeep  표면 합계에서만 2 %가 사라짐 (stat.dat는 정상) -> E1만 FAIL, E3는 PASS
       dleak     D의 1 %가 사라짐
       sidehit   수직 입사해야 할 D가 3도 기울어 옆벽에 닿음 -> E4 FAIL, 보존은 유지
       statpct   stat.dat의 ephys 포획 비율이 90 %로 잘못 기록됨 -> E3, E5 FAIL
       noclose   뚜껑이 닫히지 않음 (닫는 뚜껑 판별에서 'NO')
       Fwrong    열린 뚜껑 계산의 높이가 입력과 다름 -> E6 FAIL
  3. 뚜껑이 벽인데 surf.csv에 뚜껑 행이 없으면 E1이 FAIL이고 안내 문구가 나온다.
  4. 해석식 확인: 띠 형태 계수의 평균 = 평행 직사각형 형태 계수, 코사인 법칙 직접 표본과 일치.

가상 수율과 반사는 합성 상수이며 실제 D->W, Cu, Fe 값이 아닙니다.
사용법: python3 -I selftest_cavity.py --cases cases.csv [--work 폴더] [--npart 8000]
"""
import argparse
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cavity_check as cc  # noqa: E402
import cavity_mc as mc  # noqa: E402


def section(txt, case):
    out, on = [], False
    for line in txt.splitlines():
        if line.startswith("== "):
            on = line.startswith("== %s " % case)
        elif on:
            out.append(line)
    return out


def run_checker(work, runs, extra=()):
    cmd = [sys.executable, "-I", os.path.join(HERE, "cavity_check.py"), "batch", "--cases",
           os.path.join(work, "cases.csv"), "--runs", runs, *extra]
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def fails(txt, case, key):
    return [l for l in section(txt, case) if key in l and l.rstrip().endswith("FAIL")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", default="cases.csv")
    ap.add_argument("--work")
    ap.add_argument("--npart", type=int, default=8000)
    ap.add_argument("--show", action="store_true")
    a = ap.parse_args()
    work = a.work or tempfile.mkdtemp(prefix="cavity_selftest_")
    os.makedirs(work, exist_ok=True)
    with open(a.cases) as src, open(os.path.join(work, "cases.csv"), "w") as dst:
        dst.write(src.read())
    cases = cc.read_cases(a.cases)
    for c in cases:
        c["area_cm2"] = c["area"]
    bad = 0

    def expect(label, cond, detail=""):
        nonlocal bad
        print("  %-76s %s %s" % (label, "OK" if cond else "NOT OK", detail))
        bad += 0 if cond else 1

    def build(tag, fault=None, **kw):
        runs = os.path.join(work, "runs_" + tag)
        for c in cases:
            mc.generate(c, runs, fault=fault, npart=a.npart, **kw)
        return runs

    print("== 해석식")
    ratio = [cc.F_parallel(100, 100, h) - sum(cc.strip_escape(100, 100, h, k, 3) for k in range(3)) / 3
             for h in (50, 100, 200)]
    expect("세 띠 형태 계수의 평균 = 평행 직사각형 형태 계수 (차이 < 1e-4)", max(abs(r) for r in ratio) < 1e-4,
           "차이 %s" % ["%.1e" % r for r in ratio])
    rng = np.random.default_rng(11)
    N = 2_000_000
    x, y = rng.uniform(-50, 50, N), rng.uniform(-50, 50, N)
    u, ph = rng.random(N), 2 * np.pi * rng.random(N)
    t = 100 / np.sqrt(1 - u)
    f = np.mean((np.abs(x + np.sqrt(u) * np.cos(ph) * t) <= 50) & (np.abs(y + np.sqrt(u) * np.sin(ph) * t) <= 50))
    expect("F_bl(100, 100, 100) = 코사인 법칙 직접 표본 (차이 < 0.003)", abs(f - cc.F_parallel(100, 100, 100)) < 0.003,
           "직접 %.4f, 공식 %.4f" % (f, cc.F_parallel(100, 100, 100)))

    print("== 올바른 가상 결과")
    runs = build("good")
    rc, txt = run_checker(work, runs)
    if a.show:
        print(txt)
    last = [l for l in txt.splitlines() if l.startswith("PASS ")][-1]
    expect("종료 코드 0, FAIL 없음", rc == 0 and " FAIL 0 " in last, last)
    expect("닫는 뚜껑 판별: 네 종류 모두 'yes'", txt.count("closes the box: yes") == 4)
    expect("열린 뚜껑은 E1'(검출력)과 E6, E8을 통과", all(not fails(txt, n, k) for n in ("K_open", "K_open_h50", "K_open_h200")
                                                         for k in ("E1'", "E6", "E5")))
    expect("높이가 커질수록 탈출 비율 감소", "escape fraction falls as the box gets taller" in txt and
           "PASS   measured" in txt)

    print("== 결함을 넣은 가상 결과")
    runs = build("leak", "leak")
    rc, txt = run_checker(work, runs)
    expect("leak: E1과 E3 모두 FAIL", rc == 1 and fails(txt, "K_norm", "E1 W") and fails(txt, "K_norm", "E3 W"))
    runs = build("bookkeep", "bookkeep")
    rc, txt = run_checker(work, runs)
    expect("bookkeep: E1 FAIL, E3 PASS (두 장부가 서로 다름을 보여 줌)",
           rc == 1 and fails(txt, "K_norm", "E1 W") and not fails(txt, "K_norm", "E3 W"))
    runs = build("dleak", "dleak")
    rc, txt = run_checker(work, runs)
    expect("dleak: E2 FAIL", rc == 1 and fails(txt, "K_norm", "E2 D"))
    runs = build("sidehit", "sidehit")
    rc, txt = run_checker(work, runs)
    expect("sidehit: E4 FAIL, E1 PASS (보존은 유지됨)",
           rc == 1 and fails(txt, "K_refl", "E4 D on side walls") and not fails(txt, "K_refl", "E1 W"))
    runs = build("statpct", "statpct")
    rc, txt = run_checker(work, runs)
    expect("statpct: 닫힌 상자의 E3 FAIL, 열린 상자의 E5 FAIL",
           rc == 1 and fails(txt, "K_norm", "E3 W") and fails(txt, "K_open", "E5 W"))
    runs = build("noclose", "noclose")
    rc, txt = run_checker(work, runs)
    expect("noclose: 닫는 뚜껑 판별이 'NO'", rc == 1 and "closes the box: NO" in txt and
           "no lid type closes the box" in txt)
    runs = build("Fwrong", "Fwrong")
    rc, txt = run_checker(work, runs)
    expect("Fwrong: K_open의 E6 FAIL", rc == 1 and fails(txt, "K_open", "E6 W"))

    print("== 뚜껑 행이 없는 surf.csv")
    runs = build("nolid", None, drop_lid_rows=True)
    rc, txt = run_checker(work, runs)
    expect("뚜껑이 벽인데 행이 없으면 K_stick의 E1이 FAIL하고 안내 문구가 나옴",
           fails(txt, "K_stick", "E1 ") and "no lid rows in surf.csv" in txt)
    expect("같은 경우 stat.dat 기반 E3는 PASS (표면 장부 없이도 확인 가능)", not fails(txt, "K_stick", "E3 "))

    print("\n자기 시험 %s (작업 폴더 %s)" % ("통과" if bad == 0 else "실패 %d건" % bad, work))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
