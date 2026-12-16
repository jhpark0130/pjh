#!/usr/bin/env python3
"""3D-GAPS .pf 파일의 기하와 입력값 점검 (계산을 돌리기 전에 실행).

약어: INJ 입자 주입면, ST 표면 종류, tp 주기 경계의 짝 평면.

점검 항목
  1. number_of_surfaces, surface[i] 목록, 정의된 면 블록의 개수가 서로 같은가
  2. 모든 평면의 e[0], e[1], e[2]가 단위 벡터이고 서로 수직인가
  3. 일반면과 INJ는 e1 = e2 x e0, 주기 경계면은 e2 = e0 x e1 인가
     (원본 input_FW17.pf가 이 규칙을 따르므로 같은 규칙을 요구함)
  4. 주기 경계면의 짝이 서로를 가리키고, 법선이 반대이고, 범위가 같은가
  5. 평판 입력이면: 띠가 틈 없이 INJ 폭을 덮는가, 법선 방향, INJ 높이,
     INJ 면적(cm^2), 단계당 주입 D(= Dflux x 면적 x dt)

사용법
  python3 check_pf.py input_flat_A1000.pf [input_FW17.pf ...]
종료 코드: 모든 점검을 통과하면 0, 하나라도 실패하면 1.
"""
import math
import re
import sys

TOL = 1e-6


def parse(path):
    surf, order, top, vals = {}, {}, {}, {}
    for raw in open(path).read().replace("\r", "").split("\n"):
        line = raw.split("#")[0].strip()
        if not line or line.startswith(("{", "}")):
            continue
        m = re.match(r"^([\w\[\]\.\-\>]+?)\s*=\s*(.*)$", line)
        if not m:
            continue
        key, val = m.group(1), m.group(2).strip()
        mm = re.match(r"^surface\[(\d+)\]$", key)
        if mm:
            order[int(mm.group(1))] = val
            continue
        if key in ("number_of_surfaces", "Dflux", "simulation_time_step", "number_of_steps"):
            top[key] = val
        mm = re.match(r"^(\w+)\.(.+)$", key)
        if mm and mm.group(1) not in ("mDbgn", "mXsp", "mDef", "mBeD2ch", "BG", "gblPHYS"):
            surf.setdefault(mm.group(1), {})[mm.group(2)] = val
        mm = re.match(r"^(mDbgn|mXsp)\.(\w+)$", key)
        if mm:
            vals[key] = val
    return surf, [order[i] for i in sorted(order)], top, vals


def vec(s):
    return [float(x) for x in s.split()]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def close(a, b, tol=TOL):
    return all(abs(x - y) <= tol for x, y in zip(a, b))


class Report:
    def __init__(self):
        self.fail = 0

    def ok(self, cond, msg):
        print(("  OK    " if cond else "  FAIL  ") + msg)
        if not cond:
            self.fail += 1


def check(path):
    print("== %s" % path)
    r = Report()
    surf, order, top, vals = parse(path)
    blocks = [n for n, d in surf.items() if "geometry" in d]
    r.ok(int(top.get("number_of_surfaces", -1)) == len(order) == len(blocks),
         "면 개수: number_of_surfaces=%s, surface[i]=%d, 정의된 블록=%d"
         % (top.get("number_of_surfaces"), len(order), len(blocks)))
    r.ok(set(order) == set(blocks), "surface[i] 이름과 블록 이름이 일치")

    for n in order:
        d = surf[n]
        e = [vec(d["e[%d]" % i]) for i in range(3)]
        unit = all(abs(math.sqrt(dot(v, v)) - 1) < 1e-5 for v in e)
        perp = abs(dot(e[0], e[1])) < 1e-5 and abs(dot(e[0], e[2])) < 1e-5 and abs(dot(e[1], e[2])) < 1e-5
        if d["type"] == "@ST_Periodic":
            hand = close(cross(e[0], e[1]), e[2], 1e-5)
            rule = "e2 = e0 x e1"
        else:
            hand = close(cross(e[2], e[0]), e[1], 1e-5)
            rule = "e1 = e2 x e0"
        r.ok(unit and perp and hand, "%-18s 단위·직교·%s" % (n, rule))

    for n in order:
        d = surf[n]
        if d["type"] != "@ST_Periodic":
            continue
        p = d.get("tp.name")
        pd = surf.get(p, {})
        back = pd.get("tp.name") == n
        opp = close(vec(d["e[0]"]), [-x for x in vec(pd["e[0]"])]) if pd else False
        same = all(d.get(k) == pd.get(k) for k in ("lim[1].min", "lim[1].max", "lim[2].min", "lim[2].max")) \
            if pd else False
        r.ok(back and opp and same, "%-18s 주기 경계 짝 %s (서로 참조, 법선 반대, 범위 같음)" % (n, p))

    strips = [n for n in order if n.startswith("Plate")]
    if strips and "INJ" in surf:
        X0, X1 = [], []
        for n in strips:
            d = surf[n]
            O, e0, e2 = vec(d["O"]), vec(d["e[0]"]), vec(d["e[2]"])
            L = float(d["lim[2].max"]) - float(d["lim[2].min"])
            X0.append(O[0]); X1.append(O[0] + e2[0] * L)
            r.ok(close(e0, [0, 0, 1]) and abs(O[2]) < TOL and close(e2, [1, 0, 0]),
                 "%-18s 법선 +z, z=0, x 방향 띠, 재료 %s, 칸 %s" % (n, d["CR[0].ilayer.element[0].code"], d["m[2]"]))
        order_x = sorted(zip(X0, X1))
        gapfree = all(abs(a[1] - b[0]) < 1e-6 for a, b in zip(order_x, order_x[1:]))
        inj = surf["INJ"]
        iO, ie2 = vec(inj["O"]), vec(inj["e[2]"])
        iL = float(inj["lim[2].max"]) - float(inj["lim[2].min"])
        r.ok(gapfree and abs(order_x[0][0] - iO[0]) < 1e-6 and abs(order_x[-1][1] - (iO[0] + iL)) < 1e-6,
             "띠 %d개가 틈 없이 INJ의 x 범위 %.3f..%.3f mm를 덮음" % (len(strips), iO[0], iO[0] + iL))
        r.ok(close(vec(inj["e[0]"]), [0, 0, -1]) and inj["type"] == "@ST_LossRegion",
             "INJ는 법선 -z, ST_LossRegion, 높이 z=%.3f mm" % iO[2])
        ylen = float(inj["lim[1].max"]) - float(inj["lim[1].min"])
        area = iL * ylen / 100.0
        dflux = float(top["Dflux"].split()[0])
        dt = float(top["simulation_time_step"])
        print("  INFO  INJ 면적 %.4f cm^2, Dflux %.4e cm^-2 s^-1, 단계 시간 %.2f s -> 단계당 주입 D = %.5e"
              % (area, dflux, dt, dflux * area * dt))
        zs = [float(surf[n]["lim[1].max"]) for n in order if surf[n]["type"] == "@ST_Periodic"]
        r.ok(all(abs(z - iO[2]) < 1e-6 for z in zs), "주기 경계면의 높이가 INJ 높이와 같음")
    for k in ("mDbgn.RNmain_model", "mDbgn.Einj_model", "mDbgn.Einj_value", "mDbgn.Ainj_model", "mDbgn.Ainj_value"):
        print("  INFO  %s = %s" % (k, vals.get(k)))
    return r.fail


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    bad = sum(check(p) for p in sys.argv[1:])
    print("\n실패 %d건" % bad)
    sys.exit(1 if bad else 0)
