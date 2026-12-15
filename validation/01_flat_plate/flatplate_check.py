#!/usr/bin/env python3
"""Flat-plate benchmark for 3D-GAPS: expected values and pass/fail check.

Abbreviations
  CXN   charge-exchange neutral
  INJ   injection surface (also the loss surface) of the 3D-GAPS model
  SE    standard error of the mean over steps
  EM_CTE / EM_TAB  constant-energy / tabulated-energy injection models

Sub-commands
  expected   print the hand-calculated reference values
  check      compare a finished run (stat.dat, optional erosion_rate.py CSV)
             with the reference values

The yield Y can come from three places, in order of preference:
  --Y 0.0022              a single value read from the code's own yield data
  --ytable yield_W.csv    two columns E_eV,Y (the code's data, or SDTrimSP)
  --eckstein q,lam,mu,Eth Eckstein-Preuss 2003 fit [formula from memory,
                          check it against the paper before relying on it]
"""
import argparse
import csv
import math
import sys

AVOGADRO = 6.02214076e23
A_BOHR_NM = 0.0529177
E2_EVNM = 1.43996  # e^2 / (4 pi eps0) in eV nm

# Element data from the .pf SECTION 05 used in the FW17 run (n in 1/Angstrom^3).
ELEM = {
    "D": dict(M=2.0, Z=1, n_A3=0.04231),
    "W": dict(M=183.85, Z=74, n_A3=0.06306),
    "Cu": dict(M=63.546, Z=29, n_A3=0.08486),
    "Fe": dict(M=55.847, Z=26, n_A3=0.08491),
}
STATNAME = {"D": "_d", "W": "_w", "Cu": "cu", "Fe": "fe"}


# ---------------------------------------------------------------- yield models
def eckstein_preuss(E, proj, targ, q, lam, mu, Eth):
    """Normal-incidence yield, Eckstein & Preuss, J. Nucl. Mater. 320 (2003) 209.
    [Unverified] Written from memory; confirm against the paper's Eq. (2)-(4)."""
    if E <= Eth:
        return 0.0
    p, t = ELEM[proj], ELEM[targ]
    aL = (9 * math.pi ** 2 / 128) ** (1 / 3) * A_BOHR_NM / math.sqrt(
        p["Z"] ** (2 / 3) + t["Z"] ** (2 / 3))
    eps = E * t["M"] / (p["M"] + t["M"]) * aL / (p["Z"] * t["Z"] * E2_EVNM)
    w = eps + 0.1728 * math.sqrt(eps) + 0.008 * eps ** 0.1504
    sn = 0.5 * math.log(1 + 1.2288 * eps) / w
    x = (E / Eth - 1) ** mu
    return q * sn * x / (lam / w + x)


def table_yield(path):
    pts = []
    for row in csv.reader(open(path)):
        try:
            pts.append((float(row[0]), float(row[1])))
        except (ValueError, IndexError):
            continue
    pts.sort()

    def f(E):
        if E <= pts[0][0]:
            return pts[0][1] if E == pts[0][0] else 0.0
        if E >= pts[-1][0]:
            return pts[-1][1]
        for (e0, y0), (e1, y1) in zip(pts, pts[1:]):
            if e0 <= E <= e1:
                return y0 + (y1 - y0) * (E - e0) / (e1 - e0)
    return f


def make_yield(a):
    if a.Y is not None:
        return lambda E: a.Y
    if a.ytable:
        return table_yield(a.ytable)
    if a.eckstein:
        q, lam, mu, Eth = (float(v) for v in a.eckstein.split(","))
        return lambda E: eckstein_preuss(E, a.proj, a.target, q, lam, mu, Eth)
    sys.exit("give --Y, --ytable or --eckstein")


# ---------------------------------------------------------------- CXN table
def read_cxn_tab(path):
    """Return list of (E_lo, width, g). Accepts 3 columns (E_lo, E_hi, g) or
    2 columns (E_centre, g) with uniform bins. [Unverified] cxn_tab.dat layout;
    adjust here once the real file is seen."""
    rows = []
    for line in open(path):
        t = line.split()
        try:
            rows.append([float(v) for v in t])
        except ValueError:
            continue
    rows = [r for r in rows if len(r) >= 2]
    if len(rows[0]) >= 3:
        return [(r[0], r[1] - r[0], r[2]) for r in rows]
    d = rows[1][0] - rows[0][0]
    return [(r[0] - d / 2, d, r[1]) for r in rows]


def effective_yield(bins, Y, nsub=20):
    """Y_eff = sum_i p_i <Y>_i, p_i = g_i d_i / Gamma, <Y>_i = bin average."""
    gam = sum(g * d for _, d, g in bins)
    ye = 0.0
    for lo, d, g in bins:
        ybar = sum(Y(lo + (k + 0.5) * d / nsub) for k in range(nsub)) / nsub
        ye += g * d / gam * ybar
    return ye, gam


# ---------------------------------------------------------------- reference
def reference(a):
    Y = make_yield(a)
    if a.cxn_tab:
        Yv, gam_tab = effective_yield(read_cxn_tab(a.cxn_tab), Y)
        note = "EM_TAB, table integral %.5e (table units)" % gam_tab
    else:
        Yv = Y(a.E)
        note = "EM_CTE at %.1f eV" % a.E
    n_m3 = ELEM[a.target]["n_A3"] * 1e30
    inj = a.flux * a.area * a.dt                      # atoms per step
    trap = 1.0 - a.RN
    ref = dict(
        Y=Yv, note=note,
        D_injected_per_step=inj,
        D_trap_fraction=trap,
        D_trapped_rate=trap * a.flux * a.area,
        sputtered_per_step=Yv * inj,
        net_erosion_rate=-Yv * a.flux * a.area,
        redeposition_rate=0.0,
        depth_rate_nm_s=Yv * a.flux * 1e4 / n_m3 * 1e9,  # flux cm^-2 -> m^-2
    )
    return ref


def cmd_expected(a):
    r = reference(a)
    print("Reference values (%s, target %s)" % (r.pop("note"), a.target))
    for k, v in r.items():
        print("  %-24s %.5e" % (k, v))


# ---------------------------------------------------------------- run check
def read_stat(path):
    """stat.dat columns: StepNo elem subtype ndone adone %traplast %trap %refl.
    adone is cumulative (FW17 run: step0 5.6945e17, step1 1.1389e18)."""
    out = {}
    for line in open(path):
        t = line.split()
        if len(t) < 5 or not t[0].isdigit():
            continue
        trap = float(t[6].rstrip("%")) / 100 if len(t) > 6 else float("nan")
        out[(int(t[0]), t[1], t[2])] = (float(t[3]), float(t[4]), trap)
    return out


def increments(stat, elem, sub, a, b):
    v = [stat[(s, elem, sub)][1] - stat[(s - 1, elem, sub)][1]
         for s in range(a + 1, b + 1) if (s, elem, sub) in stat
         and (s - 1, elem, sub) in stat]
    m = sum(v) / len(v)
    se = math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1) / len(v)) \
        if len(v) > 1 else float("nan")
    return m, se, len(v)


def verdict(sim, se, ref, rel_tol):
    if ref == 0:
        return "PASS" if abs(sim) <= 3 * se + 1e-30 else "FAIL"
    dev = abs(sim - ref)
    return "PASS" if dev <= max(3 * se, rel_tol * abs(ref)) else "FAIL"


def cmd_check(a):
    r = reference(a)
    st = read_stat(a.stat)
    rows = []
    m, se, n = increments(st, "_d", "_bg", a.step_a, a.step_b)
    rows.append(("D injected / step", m, se, r["D_injected_per_step"]))
    trap = st.get((a.step_b, "_d", "_bg"), (0, 0, float("nan")))[2]
    rows.append(("D trap fraction", trap, 0.0, r["D_trap_fraction"]))
    m, se, n = increments(st, STATNAME[a.target], "ephys", a.step_a, a.step_b)
    rows.append(("%s sputtered / step" % a.target, m, se, r["sputtered_per_step"]))
    rows.append(("yield (sputtered/injected)", m / rows[0][1],
                 se / rows[0][1], r["Y"]))
    if a.csv:
        ero = dep = err2 = 0.0
        for row in csv.DictReader(open(a.csv)):
            if row["elem"] != a.target or row["surface"].upper().startswith("INJ"):
                continue
            v, e = float(row["rate"]), float(row["stderr"])
            err2 += e * e
            if v < 0:
                ero += v
            else:
                dep += v
        rows.append(("net erosion rate", ero, math.sqrt(err2),
                     r["net_erosion_rate"]))
        rows.append(("redeposition rate", dep, math.sqrt(err2), 0.0))
    print("Steps %d-%d, target %s, %s, tolerance %.1f %%"
          % (a.step_a, a.step_b, a.target, r["note"], 100 * a.tol))
    print("%-28s %12s %10s %12s %8s  %s"
          % ("quantity", "3D-GAPS", "SE", "expected", "dev %", "verdict"))
    for name, sim, se, ref in rows:
        dev = (sim - ref) / ref * 100 if ref else float("nan")
        print("%-28s %12.5e %10.2e %12.5e %8.2f  %s"
              % (name, sim, se, ref, dev, verdict(sim, se, ref, a.tol)))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    for name in ("expected", "check"):
        s = sub.add_parser(name)
        s.add_argument("--target", default="W", choices=["W", "Cu", "Fe"])
        s.add_argument("--proj", default="D")
        s.add_argument("--flux", type=float, required=True, help="cm^-2 s^-1")
        s.add_argument("--area", type=float, required=True, help="INJ area, cm^2")
        s.add_argument("--dt", type=float, default=1.0, help="s per step")
        s.add_argument("--E", type=float, help="eV, for EM_CTE")
        s.add_argument("--cxn-tab", help="cxn_tab.dat, for EM_TAB")
        s.add_argument("--RN", type=float, default=0.0,
                       help="D particle reflection coefficient of the target")
        s.add_argument("--Y", type=float)
        s.add_argument("--ytable")
        s.add_argument("--eckstein", help="q,lambda,mu,Eth")
        if name == "check":
            s.add_argument("--stat", required=True, help="*_stat.dat")
            s.add_argument("--csv", help="erosion_rate.py --csv output")
            s.add_argument("--step-a", type=int, default=10)
            s.add_argument("--step-b", type=int, default=20)
            s.add_argument("--tol", type=float, default=0.02)
    a = p.parse_args()
    if not a.cxn_tab and a.E is None:
        p.error("give --E (EM_CTE) or --cxn-tab (EM_TAB)")
    (cmd_expected if a.cmd == "expected" else cmd_check)(a)


if __name__ == "__main__":
    main()
