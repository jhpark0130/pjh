#!/usr/bin/env python3
"""닫힌 공동 .pf의 기하 점검 (계산을 돌리기 전에 실행).

약어: INJ 입자 주입면(뚜껑), ST 표면 종류.

먼저 ../01_flat_plate/check_pf.py의 일반 점검(면 개수, 단위 벡터, 직교성, e1 = e2 x e0)을 실행하고,
이어서 상자가 실제로 닫혀 있는지 확인한다.
  1. 모든 면이 바깥 상자(직육면체)의 여섯 평면 중 하나 위에 놓이고 법선이 상자 안쪽을 향하는가
  2. 여섯 평면 각각을 면들이 빈틈과 겹침 없이 덮는가 (면적 합 = 평면의 전체 면적)
  3. 면적 벡터의 합 sum(A_i n_i) = 0 인가 (닫힌 곡면의 필요 조건)
  4. 주기 경계(ST_Periodic)가 없는가
  5. 뚜껑 INJ가 z=최대 평면에 있고 법선이 -z인가, 종류(ST_*)는 무엇인가
  6. 정보: 상자 크기, 뚜껑 면적, 단계당 주입 D, 열린 뚜껑일 때 기대 탈출 비율

사용법: python3 check_cavity_pf.py input_cav_K_open.pf [...]
종료 코드: 모든 점검을 통과하면 0.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_flat_plate"))
sys.path.insert(0, HERE)
import check_pf as base  # noqa: E402
from cavity_check import F_parallel, strip_escape  # noqa: E402


def faces(surf, order):
    out = []
    for n in order:
        d = surf[n]
        O, e0, e1, e2 = (base.vec(d[k]) for k in ("O", "e[0]", "e[1]", "e[2]"))
        l1 = (float(d["lim[1].min"]), float(d["lim[1].max"]))
        l2 = (float(d["lim[2].min"]), float(d["lim[2].max"]))
        pts = [[O[i] + t1 * e1[i] + t2 * e2[i] for i in range(3)] for t1 in l1 for t2 in l2]
        lo = [min(p[i] for p in pts) for i in range(3)]
        hi = [max(p[i] for p in pts) for i in range(3)]
        out.append(dict(name=n, type=d["type"], e0=e0, lo=lo, hi=hi, area=(l1[1] - l1[0]) * (l2[1] - l2[0])))
    return out


def check(path):
    bad = base.check(path)
    r = base.Report()
    surf, order, top, vals = base.parse(path)
    allf = faces(surf, order)
    interior_inj = [f for f in allf if f["name"] == "INJ" and f["type"] == "@ST_Transparent"]
    fs = [f for f in allf if f not in interior_inj]
    lo = [min(f["lo"][i] for f in fs) for i in range(3)]
    hi = [max(f["hi"][i] for f in fs) for i in range(3)]
    ctr = [(lo[i] + hi[i]) / 2 for i in range(3)]
    print("-- closed-cavity checks")
    r.ok(all(t["type"] != "@ST_Periodic" for t in fs), "주기 경계(ST_Periodic)가 없음")

    planes = {}
    for f in fs:
        flat = [i for i in range(3) if abs(f["hi"][i] - f["lo"][i]) < 1e-6]
        ok = len(flat) == 1
        if ok:
            ax = flat[0]
            val = f["lo"][ax]
            side = -1 if abs(val - lo[ax]) < 1e-6 else (+1 if abs(val - hi[ax]) < 1e-6 else 0)
            inward = f["e0"][ax] * (ctr[ax] - val) > 0
            ok = side != 0 and inward and abs(abs(f["e0"][ax]) - 1) < 1e-6
            planes.setdefault((ax, side), []).append(f)
        r.ok(ok, "%-10s 상자의 한 평면 위에 있고 법선이 안쪽을 향함" % f["name"])

    for ax in range(3):
        for side in (-1, +1):
            lst = planes.get((ax, side), [])
            t = [i for i in range(3) if i != ax]
            full = (hi[t[0]] - lo[t[0]]) * (hi[t[1]] - lo[t[1]])
            tot = sum(f["area"] for f in lst)
            overlap = 0.0
            for i, f in enumerate(lst):
                for g in lst[i + 1:]:
                    ov = 1.0
                    for k in t:
                        ov *= max(0.0, min(f["hi"][k], g["hi"][k]) - max(f["lo"][k], g["lo"][k]))
                    overlap += ov
            inside = all(all(f["lo"][k] >= lo[k] - 1e-6 and f["hi"][k] <= hi[k] + 1e-6 for k in t) for f in lst)
            r.ok(lst and abs(tot - full) < 1e-6 * full and overlap < 1e-6 * full and inside,
                 "평면 %s=%s: 면 %d개가 면적 %.1f mm^2 를 빈틈과 겹침 없이 덮음 (합 %.1f)"
                 % ("xyz"[ax], "min" if side < 0 else "max", len(lst), full, tot))

    vs = [sum(f["area"] * f["e0"][i] for f in fs) for i in range(3)]
    r.ok(all(abs(v) < 1e-6 * max(1.0, (hi[0] - lo[0]) * (hi[1] - lo[1])) for v in vs),
         "면적 벡터의 합이 0: (%.2g, %.2g, %.2g)" % tuple(vs))

    lid = [f for f in allf if f["name"] == "INJ"]
    if interior_inj:
        L = interior_inj[0]
        wall = [f for f in fs if f["name"] == "Lid"]
        r.ok(wall and wall[0]["type"] == "@ST_Normal" and abs(wall[0]["lo"][2] - hi[2]) < 1e-6 and base.close(wall[0]["e0"], [0, 0, -1]),
             "Lid는 z=최대 평면의 일반 벽(ST_Normal), 법선 -z")
        r.ok(lo[2] < L["lo"][2] < hi[2] and base.close(L["e0"], [0, 0, -1]),
             "INJ는 상자 안쪽의 투과면(ST_Transparent) z=%.3f mm, 법선 -z (뚜껑 아래 %.3f mm)" % (L["lo"][2], hi[2] - L["lo"][2]))
        print("  INFO  투과면 INJ 위에 벽 뚜껑이 있으므로 입자는 상자를 떠날 수 없음 (INJ가 D 원천으로 동작하는지는 실행으로 확인)")
    elif lid:
        L = lid[0]
        r.ok(abs(L["lo"][2] - hi[2]) < 1e-6 and base.close(L["e0"], [0, 0, -1]),
             "INJ는 z=최대 평면, 법선 -z, 종류 %s" % L["type"])
        r.ok(surf["INJ"]["m[1]"] == "1" and surf["INJ"]["m[2]"] == "1", "INJ는 칸 1개(FW17과 같음)")
        a, b, h = hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]
        dflux = float(top["Dflux"].split()[0])
        dt = float(top["simulation_time_step"])
        area = L["area"] / 100.0
        print("  INFO  상자 %.1f x %.1f x %.1f mm, 뚜껑 면적 %.2f cm^2, Dflux %.4e -> 단계당 주입 D %.5e"
              % (a, b, h, area, dflux, dflux * area * dt))
        strips = sorted([f for f in fs if f["name"].startswith("Bottom")], key=lambda f: f["lo"][0])
        if L["type"] == "@ST_LossRegion" and strips:
            print("  INFO  열린 뚜껑: 기대 탈출 비율 F_bl = %.4f, 띠별 %s"
                  % (F_parallel(a, b, h), " ".join("%.4f" % strip_escape(a, b, h, k, len(strips)) for k in range(len(strips)))))
    else:
        r.ok(False, "INJ 면이 없음")
    return bad + r.fail


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    fails = sum(check(p) for p in sys.argv[1:])
    print("\n실패 %d건" % fails)
    sys.exit(1 if fails else 0)
