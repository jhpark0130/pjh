#!/usr/bin/env python3
"""닫힌 공동 시험용 독립 기준 코드: 상자 안의 D와 스퍼터된 원자를 추적하는 작은 몬테카를로.

약어: D 중수소, Y 스퍼터링 수율, INJ 주입면(뚜껑), SE 표준오차.

용도
  1. selftest_cavity.py가 이 코드로 3D-GAPS 출력과 같은 모양의 stat.dat와 surf.csv를 만들어
     cavity_check.py가 올바르게 판정하는지 시험한다 (정상 결과는 PASS, 결함이 든 결과는 FAIL).
  2. 열린 뚜껑에서 탈출 비율이 형태 계수 F_bl과 일치하는지 확인하여 해석식을 검증한다.
  3. 3D-GAPS와 같은 입력으로 독립 구현의 결과를 비교하는 교차 점검에 쓸 수 있다
     (수율 Y와 반사 R은 아래 합성 상수이며 실제 D->W, Cu, Fe 값이 아님).

물리 모델 (3D-GAPS 입력의 의미를 따름)
  - 상자 x:-a/2..a/2, y:-b/2..b/2, z:0..h. 바닥은 x 방향 같은 폭의 띠 3개(W, Cu, Fe), 옆면 4개와 뚜껑은 Fe.
  - D는 뚜껑에서 균일하게 입사(수직 또는 코사인 분포), 벽에서 확률 1-R로 포획, 아니면 코사인 분포로 반사.
  - D가 벽에 닿을 때마다 합성 수율 Y_재료 x (D 가중치)의 원자가 벽 재료 원소로 코사인 분포로 방출.
  - 금속 원자의 반사 계수는 0: 처음 닿는 벽에 정착.
  - 뚜껑 종류: ST_LossRegion(탈출), ST_Reflection(거울 반사), ST_Sticking(정착), ST_Normal(일반 벽).
"""
import os

import numpy as np

YIELD = {"w": 0.0057, "cu": 0.045, "fe": 0.038}  # 합성 상수
ELEMS = ["w", "cu", "fe"]
FACES = ["BottomW", "BottomCu", "BottomFe", "SideXm", "SideXp", "SideYm", "SideYp", "INJ"]
LID = 7
NORMALS = np.array([[0, 0, 1]] * 3 + [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, -1]], float)
MATERIAL = {0: "w", 1: "cu", 2: "fe", 3: "fe", 4: "fe", 5: "fe", 6: "fe", 7: "fe"}


def cos_dir(normals, rng):
    """normals 둘레의 코사인 분포 방향."""
    n = len(normals)
    u1, u2 = rng.random(n), rng.random(n)
    st, ct, ph = np.sqrt(u1), np.sqrt(1 - u1), 2 * np.pi * u2
    helper = np.where((np.abs(normals[:, 0]) < 0.9)[:, None], np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    t1 = np.cross(normals, helper)
    t1 /= np.linalg.norm(t1, axis=1)[:, None]
    t2 = np.cross(normals, t1)
    return (st * np.cos(ph))[:, None] * t1 + (st * np.sin(ph))[:, None] * t2 + ct[:, None] * normals


def trace(pos, d, a, b, h):
    """각 입자가 처음 만나는 면의 번호와 충돌 위치."""
    n = len(pos)
    inf = np.inf
    planes = [(0, -a / 2, 3), (0, a / 2, 4), (1, -b / 2, 5), (1, b / 2, 6), (2, 0.0, 0), (2, h, LID)]
    best_t = np.full(n, inf)
    best_f = np.zeros(n, int)
    for ax, val, face in planes:
        with np.errstate(divide="ignore", invalid="ignore"):
            t = (val - pos[:, ax]) / d[:, ax]
        t = np.where((d[:, ax] != 0) & (t > 1e-9), t, inf)
        better = t < best_t
        best_t = np.where(better, t, best_t)
        best_f = np.where(better, face, best_f)
    hit = pos + d * best_t[:, None]
    bottom = best_f == 0
    strip = np.clip(np.floor((hit[:, 0] + a / 2) / (a / 3)).astype(int), 0, 2)
    best_f = np.where(bottom, strip, best_f)
    return best_f, hit


def one_step(case, npart, rng, fault=None):
    a, b, h = case["a_mm"], case["b_mm"], case["h_mm"]
    lid = "ST_Normal" if case["lid"] == "ST_Transparent" else case["lid"]
    if fault == "noclose" and lid in ("ST_Reflection", "ST_Normal", "ST_Sticking"):
        lid = "ST_LossRegion"
    if fault == "Fwrong" and lid == "ST_LossRegion":
        h = h * 1.6
    R = case["A00"] if case["rmodel"] == "RM_FIT" else 0.35  # RM_ERO: 합성 상수 반사
    inj = case["Dflux"] * case["area_cm2"] * case["dt"]
    wD = inj / npart

    pos = np.column_stack([rng.uniform(-a / 2, a / 2, npart), rng.uniform(-b / 2, b / 2, npart), np.full(npart, float(h))])
    if case["angmodel"] == "AM_COS":
        d = cos_dir(np.tile([0.0, 0, -1], (npart, 1)), rng)
    else:
        d = np.tile([0.0, 0, -1], (npart, 1))
        if fault == "sidehit":
            th, ph = 0.05, rng.uniform(0, 2 * np.pi, npart)
            d = np.column_stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), -np.cos(th) * np.ones(npart)])
    w = np.full(npart, wD)
    kind = np.zeros(npart, int)  # 0 = D, 1 = 금속 원자
    el = np.full(npart, -1)

    sput = np.zeros((3, 8))
    dep = np.zeros((3, 8))
    esc = np.zeros(3)
    trapD = np.zeros(8)
    escD = 0.0
    for _ in range(600):
        if len(pos) == 0:
            break
        face, hit = trace(pos, d, a, b, h)
        new_pos, new_dir, new_w, new_kind, new_el = [], [], [], [], []
        keep = np.zeros(len(pos), bool)
        newd = d.copy()
        islid = face == LID
        # ---------------- 금속 원자
        at = kind == 1
        m = at & islid & (lid == "ST_LossRegion")
        for e in range(3):
            esc[e] += w[m & (el == e)].sum()
        m = at & islid & (lid == "ST_Reflection")
        keep |= m
        newd[m, 2] *= -1
        m = at & ((~islid) | (lid in ("ST_Sticking", "ST_Normal")))
        for e in range(3):
            for f in range(8):
                sel = m & (el == e) & (face == f)
                if sel.any():
                    dep[e, f] += w[sel].sum()
        # ---------------- D
        dd = kind == 0
        m = dd & islid & (lid == "ST_LossRegion")
        escD += w[m].sum()
        m = dd & islid & (lid == "ST_Reflection")
        keep |= m
        newd[m, 2] *= -1
        m = dd & islid & (lid == "ST_Sticking")
        for f in range(8):
            trapD[f] += w[m & (face == f)].sum()
        wall = dd & ((~islid) | (lid == "ST_Normal"))
        if wall.any():
            u = rng.random(len(pos))
            trapped = wall & (u >= R)
            bounce = wall & (u < R)
            for f in range(8):
                trapD[f] += w[trapped & (face == f)].sum()
            # D가 벽에 닿을 때마다 스퍼터링: 수율 x 가중치의 원자를 벽 재료 원소로 방출
            for f in range(8):
                sel = wall & (face == f)
                if not sel.any():
                    continue
                e = ELEMS.index(MATERIAL[f])
                amt = YIELD[MATERIAL[f]] * w[sel]
                sput[e, f] += amt.sum()
                new_pos.append(hit[sel])
                new_dir.append(cos_dir(np.tile(NORMALS[f], (sel.sum(), 1)), rng))
                new_w.append(amt)
                new_kind.append(np.ones(sel.sum(), int))
                new_el.append(np.full(sel.sum(), e))
            if bounce.any():
                keep |= bounce
                newd[bounce] = cos_dir(NORMALS[face[bounce]], rng)
        pos = np.concatenate([hit[keep]] + new_pos) if (keep.any() or new_pos) else np.zeros((0, 3))
        d = np.concatenate([newd[keep]] + new_dir) if (keep.any() or new_dir) else np.zeros((0, 3))
        w = np.concatenate([w[keep]] + new_w) if (keep.any() or new_w) else np.zeros(0)
        kind = np.concatenate([kind[keep]] + new_kind) if (keep.any() or new_kind) else np.zeros(0, int)
        el = np.concatenate([el[keep]] + new_el) if (keep.any() or new_el) else np.zeros(0, int)
    return dict(sput=sput, dep=dep, esc=esc, trapD=trapD, escD=escD, inj=inj, left=float(w.sum()))


def generate(case, outdir, fault=None, nsteps=20, npart=20000, seed=1, drop_lid_rows=False):
    """3D-GAPS 출력과 같은 구조의 폴더를 만든다: outdir/<케이스>/...stat.dat 와 surf.csv."""
    rng = np.random.default_rng(seed + abs(hash(case["name"])) % 997)
    name = case["name"]
    d = os.path.join(outdir, name)
    sub = os.path.join(d, "260101_000000_ITER_cav_%s" % name)
    os.makedirs(sub, exist_ok=True)
    steps = [one_step(case, npart, rng, fault) for _ in range(nsteps)]
    lid = case["lid"]
    wall_lid = lid in ("ST_Normal", "ST_Sticking", "ST_Transparent")

    def net(s):  # (원소 3 x 면 8) 순 변화율 + D
        n = s["dep"] - s["sput"]
        if fault == "leak":
            n = n - 0.02 * s["dep"]
        if fault == "bookkeep":
            n = n - 0.02 * s["dep"]
        D = s["trapD"] * (0.99 if fault == "dleak" else 1.0)
        return n, D

    # ---- stat.dat
    cum_d, cum = 0.0, np.zeros(3)
    with open(os.path.join(sub, "ITER_cav_%s_stat.dat" % name), "w") as f:
        f.write("StepNo\telem\tsubtype\tndone\tadone\t%traplaststep\t%trap\t%refl\n\n")
        for s in range(nsteps + 1):
            S = steps[min(s, nsteps - 1)]
            cum_d += S["inj"]
            pct = 100 * S["trapD"].sum() / S["inj"] * (0.99 if fault == "dleak" else 1.0)
            f.write("%d\t_d\tblk\t%10d\t%12.4e\t\n" % (s, 0, 0.0))
            f.write("%d\t_d\t_bg\t%10d\t%12.4e\t%.2f%%\t%.2f%%\t\n" % (s, 100000 * (s + 1), cum_d, pct, pct))
            for e, el_name in enumerate(["_w", "cu", "fe"]):
                if s == 0 or S["sput"][e].sum() == 0:
                    f.write("%d\t%s\tephys\t%10d\t%12.4e\t\n" % (s, el_name, 0, cum[e]))
                    continue
                cum[e] += S["sput"][e].sum()
                tr = 100 * S["dep"][e].sum() / S["sput"][e].sum()
                if fault == "leak":
                    tr *= 0.98
                if fault == "statpct":
                    tr = 90.0
                f.write("%d\t%s\tephys\t%10d\t%12.4e\t%.2f%%\t%.2f%%\t\n" % (s, el_name, 8000 * s, cum[e], tr, tr))
    # ---- surf.csv
    nets = [net(s) for s in steps]
    with open(os.path.join(d, "surf.csv"), "w") as f:
        f.write("surface,elem,rate,stderr\n")
        for fi, fname in enumerate(FACES):
            if fi == LID and (not wall_lid or drop_lid_rows):
                continue
            if fi == LID and lid == "ST_Transparent":
                fname = "Lid"
            mat = {"BottomW": "W", "BottomCu": "Cu", "BottomFe": "Fe"}.get(fname, "Fe" if fi != LID else "W")
            for en, col in (("D", None), ("W", 0), ("Cu", 1), ("Fe", 2)):
                v = np.array([(n[1][fi] if col is None else n[0][col][fi]) / case["dt"] for n in nets])
                f.write("%s(%s),%s,%.5e,%.3e\n" % (fname, mat, en, v.mean(), v.std(ddof=1) / np.sqrt(len(v))))
    return d, steps


if __name__ == "__main__":
    # 해석식 확인: 열린 뚜껑에서 원소(띠)별 탈출 비율 = 띠의 형태 계수, 평균 = F_bl
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from cavity_check import F_parallel, strip_escape
    rng = np.random.default_rng(3)
    for hh in (50, 100, 200):
        case = dict(name="x", a_mm=100.0, b_mm=100.0, h_mm=float(hh), lid="ST_LossRegion", angmodel="AM_CTE",
                    A00=0.0, rmodel="RM_FIT", Dflux=1e15, area_cm2=100.0, dt=1.0)
        ss = [one_step(case, 40000, rng) for _ in range(5)]
        line = "h=%3d mm " % hh
        for e, m in enumerate(ELEMS):
            esc = sum(s["esc"][e] for s in ss)
            sp = sum(s["sput"][e].sum() for s in ss)
            line += " %s: MC %.4f vs %.4f |" % (m, esc / sp, strip_escape(100, 100, hh, e, 3))
        fs = sum(strip_escape(100, 100, hh, k, 3) for k in range(3)) / 3
        print(line, "mean of strips %.4f, F_bl %.4f" % (fs, F_parallel(100, 100, hh)))
