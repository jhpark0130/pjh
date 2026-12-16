#!/usr/bin/env python3
"""3D-GAPS 평판 검증(검증 1): 끝난 계산을 손계산 기준값과 비교해 PASS/FAIL을 판정.

약어
  INJ    입자 주입면(손실면 겸용)
  SE     standard error, 단계별 값의 평균에 대한 표준오차
  Y      스퍼터링 수율(입사 D 1개당 방출 원자 수)
  R_N    D의 입자 반사 계수
  EM_CTE / EM_TAB  고정 에너지 모델 / 표 cxn_tab.dat에서 에너지를 추출하는 모델
  CXN    charge-exchange neutral, 전하교환 중성입자

하위 명령
  expected  cases.csv와 수율 표로 케이스별 기대값만 출력 (계산 전에도 사용 가능)
  batch     RUNS/<케이스>/ 아래 결과를 읽어 모든 케이스를 판정

폴더 규칙 (run_flat_cases.sh가 만드는 구조)
  RUNS/<케이스>/<yymmdd_HHMMSS>_ITER_flat_<케이스>/ITER_flat_<케이스>_stat.dat
  RUNS/<케이스>/surf.csv   (선택. erosion_rate.py --csv 출력)

수율 표 yields.csv (선택): 헤더 material,E_eV,Y,RN. material은 w, cu, fe.
  Y와 RN 열은 비워 둘 수 있습니다. 에너지 사이는 선형 보간하고, 표의 첫 에너지보다 아래는 Y=0으로 봅니다.
  표 대신 Eckstein-Preuss 맞춤식 계수를 줄 수도 있습니다: --fit w=q,lambda,mu,Eth
  [Unverified] 맞춤식은 기억에 의존해 작성했으므로 논문(J. Nucl. Mater. 320 (2003) 209)과 대조한 뒤 사용할 것.

수율 표 없이도 판정되는 항목(표 비의존): 주입 D 수, 반사 상수 A00가 준 포획 비율,
  재증착 0, 100 eV에서 W 스퍼터링 0(문턱 에너지 이하), 플럭스 2배 선형성, 난수 시드 산포.

판정 기준: |계산 - 기대| <= max(3 SE, tol x |기대|). 기대값이 0이면 절대 바닥값(항목별)을 씁니다.
종료 코드: FAIL이 하나라도 있으면 1.
"""
import argparse
import csv
import glob
import math
import os
import sys

MAT = {  # 재료별: stat.dat 원소명, CSV 원소명, 원자 밀도(Å^-3, input_FW17.pf SECTION 05), 질량, Z
    "w": dict(stat="_w", csv="W", n_A3=0.06306, M=183.85, Z=74),
    "cu": dict(stat="cu", csv="Cu", n_A3=0.08486, M=63.546, Z=29),
    "fe": dict(stat="fe", csv="Fe", n_A3=0.08491, M=55.847, Z=26),
}
D_M, D_Z = 2.0, 1
A_BOHR_NM, E2_EVNM = 0.0529177, 1.43996
W_THRESHOLD_MIN_EV = 216.0  # D->W 문턱 에너지, Bohdansky 식 기준 216 eV, Eckstein 계수 기준 228.8 eV [Fact: ESPUTR 설명서]


# ------------------------------------------------------------------ 수율 표와 맞춤식
def eckstein_preuss(E, mat, q, lam, mu, Eth):
    """수직 입사 수율. [Unverified] 기억에 의존한 식이므로 논문의 식 (2)~(4)와 대조할 것."""
    if E <= Eth:
        return 0.0
    t = MAT[mat]
    aL = (9 * math.pi ** 2 / 128) ** (1 / 3) * A_BOHR_NM / math.sqrt(D_Z ** (2 / 3) + t["Z"] ** (2 / 3))
    eps = E * t["M"] / (D_M + t["M"]) * aL / (D_Z * t["Z"] * E2_EVNM)
    w = eps + 0.1728 * math.sqrt(eps) + 0.008 * eps ** 0.1504
    sn = 0.5 * math.log(1 + 1.2288 * eps) / w
    x = (E / Eth - 1) ** mu
    return q * sn * x / (lam / w + x)


class Yields:
    def __init__(self, path=None, fits=None):
        self.tab = {m: {"Y": [], "RN": []} for m in MAT}
        self.fit = fits or {}
        if path:
            for r in csv.DictReader(open(path)):
                m = r["material"].strip().lower()
                for col in ("Y", "RN"):
                    v = (r.get(col) or "").strip()
                    if v:
                        self.tab[m][col].append((float(r["E_eV"]), float(v)))
        for m in MAT:
            for col in ("Y", "RN"):
                self.tab[m][col].sort()

    def _interp(self, pts, E):
        if not pts:
            return None
        if E < pts[0][0]:
            return 0.0
        if E > pts[-1][0]:
            raise ValueError("E=%g eV가 수율 표의 범위(%g~%g eV)를 벗어남" % (E, pts[0][0], pts[-1][0]))
        for (e0, y0), (e1, y1) in zip(pts, pts[1:]):
            if e0 <= E <= e1:
                return y0 if e1 == e0 else y0 + (y1 - y0) * (E - e0) / (e1 - e0)
        return pts[-1][1]

    def Y(self, m, E):
        if m in self.fit:
            return eckstein_preuss(E, m, *self.fit[m])
        return self._interp(self.tab[m]["Y"], E)

    def RN(self, m, E):
        return self._interp(self.tab[m]["RN"], E)


def read_cxn_tab(path):
    """[Unverified] cxn_tab.dat의 열 배치. 3열(E_하한, E_상한, g) 또는 2열(E_중심, g, 균일 구간)을 받음."""
    rows = []
    for line in open(path):
        try:
            rows.append([float(v) for v in line.split()])
        except ValueError:
            continue
    rows = [r for r in rows if len(r) >= 2]
    if len(rows[0]) >= 3:
        return [(r[0], r[1] - r[0], r[2]) for r in rows]
    d = rows[1][0] - rows[0][0]
    return [(r[0] - d / 2, d, r[1]) for r in rows]


def spectrum_average(bins, f, nsub=10):
    """구간 평균 수율의 가중 평균: sum_i (g_i d_i / Gamma) <f>_i."""
    gam = sum(g * d for _, d, g in bins)
    tot = 0.0
    for lo, d, g in bins:
        tot += g * d / gam * sum(f(lo + (k + 0.5) * d / nsub) for k in range(nsub)) / nsub
    return tot


# ------------------------------------------------------------------ 입력 읽기
def read_cases(path):
    rows = []
    for r in csv.DictReader(open(path)):
        r["E"] = float(r["E_eV"])
        r["ang"] = float(r["ang_deg"])
        r["Dflux"] = float(r["Dflux"])
        r["area"] = float(r["area_cm2"])
        r["dt"] = float(r["dt"])
        r["nsteps"] = int(r["nsteps"])
        r["strips"] = r["strips"].split("+")
        r["Rexp"] = float(r["Rexp"])
        rows.append(r)
    return rows


def read_stat(path):
    """열: StepNo elem subtype ndone adone %traplaststep %trap %refl. adone은 누적값."""
    out = {}
    for line in open(path):
        t = line.split()
        if len(t) < 5 or not t[0].isdigit():
            continue
        pct = [float(x.rstrip("%")) / 100 if x.endswith("%") else float("nan") for x in t[5:7]]
        pct += [float("nan")] * (2 - len(pct))
        out[(int(t[0]), t[1], t[2])] = (float(t[3]), float(t[4]), pct[0], pct[1])
    return out


def mean_se(v):
    v = [x for x in v if not math.isnan(x)]
    if not v:
        return float("nan"), float("nan"), 0
    m = sum(v) / len(v)
    se = math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1) / len(v)) if len(v) > 1 else float("nan")
    return m, se, len(v)


def increments(st, elem, sub, a, b):
    return [st[(s, elem, sub)][1] - st[(s - 1, elem, sub)][1] for s in range(a + 1, b + 1)
            if (s, elem, sub) in st and (s - 1, elem, sub) in st]


def pct_last(st, elem, sub, a, b):
    return [st[(s, elem, sub)][2] for s in range(a + 1, b + 1) if (s, elem, sub) in st]


# ------------------------------------------------------------------ 기대값
def expected(case, Yt, bins):
    inj = case["Dflux"] * case["area"] * case["dt"]
    nst = len(case["strips"])
    frac = 1.0 / nst
    ex = dict(inj=inj, frac=frac, Y={}, R=None, note="")
    fit = case["rmodel"] == "RM_FIT"
    if fit:
        ex["R"] = case["Rexp"]
    else:
        rs = []
        for m in case["strips"]:
            try:
                rs.append(Yt.RN(m, case["E"]))
            except ValueError:
                rs.append(None)
        if all(r is not None for r in rs) and case["emodel"] == "EM_CTE":
            ex["R"] = sum(rs) / nst
    for m in case["strips"]:
        try:
            if case["emodel"] == "EM_TAB":
                f = (lambda E, m=m: Yt.Y(m, E))
                if bins is None or Yt.Y(m, 31.0) is None:
                    ex["Y"][m] = None
                else:
                    ex["Y"][m] = spectrum_average(bins, f)
            else:
                ex["Y"][m] = Yt.Y(m, case["E"])
        except ValueError as e:
            ex["Y"][m] = None
            ex["note"] = str(e)
    return ex


def depth_rate_nm_s(Y, Dflux_cm2, mat):
    n_m3 = MAT[mat]["n_A3"] * 1e30
    return Y * Dflux_cm2 * 1e4 / n_m3 * 1e9


# ------------------------------------------------------------------ 판정
class Row:
    def __init__(self, name, sim, se, ref, kind="PASS", zero_abs=None, tol=0.02, fmt="%.5e"):
        se = float("nan") if se is None else se
        self.name, self.sim, self.se, self.ref, self.fmt = name, sim, se, ref, fmt
        if kind == "INFO" or ref is None or sim is None or (isinstance(sim, float) and math.isnan(sim)):
            self.verdict = "INFO"
        elif ref == 0:
            lim = max(3 * (se if se == se else 0), zero_abs or 0.0)
            self.verdict = "PASS" if abs(sim) <= lim else "FAIL"
        else:
            lim = max(3 * (se if se == se else 0), tol * abs(ref))
            self.verdict = "PASS" if abs(sim - ref) <= lim else "FAIL"

    def line(self):
        f = lambda v: ("%12s" % "-") if v is None or (isinstance(v, float) and v != v) else ("%12.5e" % v)
        dev = ""
        if self.ref not in (None, 0) and self.sim is not None and self.sim == self.sim:
            dev = "%8.2f" % ((self.sim - self.ref) / self.ref * 100)
        return "  %-40s %s %s %s %8s  %s" % (self.name, f(self.sim), f(self.se), f(self.ref), dev, self.verdict)


def check_case(case, runs, Yt, bins, a, b, tol):
    name = case["name"]
    d = os.path.join(runs, name)
    hits = sorted(glob.glob(os.path.join(d, "*_ITER_flat_%s" % name, "ITER_flat_%s_stat.dat" % name)))
    if not hits:
        return None, None
    st = read_stat(hits[-1])
    last = max(s for s, _, _ in st)
    b_eff = min(b, last)
    ex = expected(case, Yt, bins)
    if name.startswith("P"):  # 입사각 규약을 알아내는 탐사 케이스: 기대값 없이 값만 기록
        ex["R"] = None
        ex["Y"] = {m: None for m in ex["Y"]}
    rows, num = [], {}

    inc = increments(st, "_d", "_bg", a, b_eff)
    m, se, n = mean_se(inc)
    rows.append(Row("C1 D injected per step", m, se, ex["inj"], tol=tol))
    num["inj"] = m

    tr = mean_se(pct_last(st, "_d", "_bg", a, b_eff))
    if ex["R"] is not None:
        rows.append(Row("C2 D trapped fraction (1 - R_N)", tr[0], tr[1], 1 - ex["R"], tol=tol, fmt="%.5f"))
    else:
        rows.append(Row("C2 D trapped fraction (no reference)", tr[0], tr[1], None))
    num["trap"] = tr[0]

    surf = None
    sp = os.path.join(d, "surf.csv")
    if os.path.exists(sp):
        surf = list(csv.DictReader(open(sp)))
    for mat in case["strips"]:
        el = MAT[mat]["stat"]
        sput = mean_se(increments(st, el, "ephys", a, b_eff))
        num["sput_" + mat] = sput[0]
        Y = ex["Y"].get(mat)
        zero_abs = 1e-5 * ex["inj"] * ex["frac"]
        tag = mat.upper()
        if case["name"] == "A100" and mat == "w":
            rows.append(Row("C3 W sputtered per step, 100 eV < threshold", sput[0], sput[1], 0.0, zero_abs=zero_abs))
        if Y is not None:
            rows.append(Row("C3 %s sputtered per step" % tag, sput[0], sput[1], Y * ex["inj"] * ex["frac"],
                            zero_abs=zero_abs, tol=tol))
        else:
            rows.append(Row("C3 %s sputtered per step (no yield data)" % tag, sput[0], sput[1], None))
        ysim = sput[0] / (ex["inj"] * ex["frac"]) if ex["inj"] else float("nan")
        rows.append(Row("   %s yield from run (sputtered/incident D)" % tag, ysim, None, Y, kind="INFO"))
        rd = mean_se(pct_last(st, el, "ephys", a, b_eff))
        if rd[2]:
            rows.append(Row("C4 %s redeposited fraction of sputtered" % tag, rd[0], rd[1], 0.0, zero_abs=1e-3))
        if Y is not None:
            rows.append(Row("C5 %s depth rate in nm/s (Y*G/n)" % tag,
                            depth_rate_nm_s(ysim, case["Dflux"], mat), None,
                            depth_rate_nm_s(Y, case["Dflux"], mat), tol=tol))
        if surf is not None:
            own = other = 0.0
            for r in surf:
                s = r["surface"].strip()
                if not s.startswith("Plate" + mat[0].upper() + mat[1:]):
                    continue
                v = float(r["rate"])
                if r["elem"].strip() == MAT[mat]["csv"]:
                    own += v
                elif r["elem"].strip() in ("W", "Cu", "Fe"):
                    other += v
            if Y is not None:
                rows.append(Row("C4 %s strip net rate from erosion_rate.py" % tag, own, None,
                                -Y * ex["inj"] * ex["frac"], tol=tol))
            rows.append(Row("C4 %s strip foreign deposition (other metals)" % tag, other, None, 0.0,
                            zero_abs=1e-4 * ex["inj"] * ex["frac"]))
    return rows, num


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    for n in ("expected", "batch"):
        s = sub.add_parser(n)
        s.add_argument("--cases", default="cases.csv")
        s.add_argument("--yields", help="yields.csv")
        s.add_argument("--fit", action="append", default=[], help="w=q,lambda,mu,Eth (반복 가능)")
        s.add_argument("--cxn-tab", help="EM_TAB 케이스용 cxn_tab.dat")
        s.add_argument("--only", help="쉼표로 구분한 케이스 이름만 처리")
        if n == "batch":
            s.add_argument("--runs", default="runs")
            s.add_argument("--a", type=int, default=5, help="평균 구간 시작 단계(이 단계 다음부터)")
            s.add_argument("--b", type=int, default=20, help="평균 구간 끝 단계")
            s.add_argument("--tol", type=float, default=0.02)
            s.add_argument("--out", help="결과를 CSV로 저장")
    a = p.parse_args()

    fits = {}
    for f in a.fit:
        k, v = f.split("=")
        fits[k.strip().lower()] = tuple(float(x) for x in v.split(","))
    Yt = Yields(a.yields, fits)
    bins = read_cxn_tab(a.cxn_tab) if a.cxn_tab else None
    cases = read_cases(a.cases)
    if a.only:
        keep = set(a.only.split(","))
        cases = [c for c in cases if c["name"] in keep]

    if a.cmd == "expected":
        for c in cases:
            ex = expected(c, Yt, bins)
            print("%-10s E=%-6g %-7s R_N-ref=%s  inj/step=%.5e  Y=%s" % (
                c["name"], c["E"], c["rmodel"], "-" if ex["R"] is None else "%.4f" % ex["R"], ex["inj"],
                {m: (None if y is None else float("%.4g" % y)) for m, y in ex["Y"].items()}))
        return

    totals = {"PASS": 0, "FAIL": 0, "INFO": 0}
    allnum, outrows, missing = {}, [], []
    for c in cases:
        rows, num = check_case(c, a.runs, Yt, bins, a.a, a.b, a.tol)
        if rows is None:
            missing.append(c["name"])
            continue
        allnum[c["name"]] = num
        print("\n== %s  (%s; steps %d-%d)" % (c["name"], c["desc"], a.a + 1, min(a.b, c["nsteps"])))
        print("  %-40s %12s %12s %12s %8s  %s" % ("quantity", "3D-GAPS", "SE", "expected", "dev %", "verdict"))
        for r in rows:
            print(r.line())
            totals[r.verdict] += 1
            outrows.append((c["name"], r.name.strip(), r.sim, r.se, r.ref, r.verdict))

    def cmp(title, ok, info):
        v = "PASS" if ok else "FAIL"
        totals[v] += 1
        print("  %-60s %s   %s" % (title, v, info))
        outrows.append(("cross", title, None, None, None, v))

    print("\n== cross-case checks (table-free)")
    n = allnum
    if "A1000" in n and "A1000_x2" in n:
        for m in ("w", "cu", "fe"):
            k = "sput_" + m
            if k in n["A1000"] and n["A1000"][k] > 0:
                r = n["A1000_x2"][k] / n["A1000"][k]
                cmp("linearity: sputtered(2 x flux) / sputtered(1 x) for %s = 2" % m.upper(),
                    abs(r - 2) <= 2 * a.tol, "ratio %.4f" % r)
    seeds = [x for x in ("A1000", "A1000_s1", "A1000_s2") if x in n]
    if len(seeds) == 3:
        for m in ("w", "cu", "fe"):
            v = [n[s]["sput_" + m] for s in seeds]
            mean = sum(v) / 3
            sd = math.sqrt(sum((x - mean) ** 2 for x in v) / 2)
            cmp("seed spread of sputtered %s within tol" % m.upper(), sd / mean <= a.tol,
                "std/mean %.3e" % (sd / mean))
    if "A300" in n and "A1000" in n and "A3000" in n:
        v = [n[x]["sput_w"] for x in ("A300", "A1000", "A3000")]
        cmp("W sputtering increases 300 < 1000 < 3000 eV", v[0] < v[1] < v[2],
            "%.3e %.3e %.3e" % tuple(v))
    if "P0" in n and "P90" in n:
        s0 = sum(v for k, v in n["P0"].items() if k.startswith("sput_"))
        s90 = sum(v for k, v in n["P90"].items() if k.startswith("sput_"))
        tr0, tr90 = n["P0"]["trap"], n["P90"]["trap"]
        info = ("P0: sputtered %.3e, trapped %.3f | P90: sputtered %.3e, trapped %.3f" % (s0, tr0, s90, tr90))
        normal = 0 if (s0 > s90 and tr0 > tr90) else (90 if (s90 > s0 and tr90 > tr0) else None)
        print("  angle convention probe: %s" % info)
        if normal is None:
            print("    -> sputtering and trapping point in different directions; inspect by hand")
        else:
            print("    -> normal incidence = Ainj_value %d  (set S.ang_normal = %d in input_flatplate.m) "
                  "[Inference: Y(E, theta) falls and R_N rises toward grazing incidence]" % (normal, normal))

    if missing:
        print("\n결과가 없는 케이스: %s" % ", ".join(missing))
    print("\nPASS %d  FAIL %d  INFO %d" % (totals["PASS"], totals["FAIL"], totals["INFO"]))
    if a.out:
        with open(a.out, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["case", "quantity", "sim", "se", "expected", "verdict"])
            w.writerows(outrows)
    sys.exit(1 if totals["FAIL"] else 0)


if __name__ == "__main__":
    main()
