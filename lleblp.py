#!/usr/bin/env python3
"""lleblp.py -- (floating point, a search; not a bound) skeleton of pattern LLE(b) with a prescribed covering structure.
   K1 contains 000, 001, 010; K2 contains 100, 101, 110; K3 contains 011, 111 (hence the whole x-edge 011-111).
   x-edges at (y,z) = (0,0), (0,1), (1,0): K1 from x = 0, K2 from x = 1, and K3 in the middle of the edge at (0,1) and/or (1,0)
   (flags h01, h10; K3 cannot meet the edge at (0,0) by Lemma 6); the y- and z-edges at 011 and 111: K1 or K2 from the other end,
   K3 from 011 or 111.  For fixed rotations the largest common overlap m of consecutive pieces is a linear program
   (first phase: smallest enlargement sig of the cubes that makes the containments possible); CMA searches the rotations.
   m < 0 means that every placement with these rotations and this structure leaves a gap of at least -m on some edge.
   usage: lleblp.py <s> <runs> <seed> [evaluations per run, default 3000] [flags, default 11,10,01]
          lleblp.py polish <s> <in.npy> <out.npy> <seed> <evaluations> <rounds> <sigmas, comma separated> [stop when m > this]
          lleblp.py build <s> <in.npy> <out.json>      (linear program at side s - 4e-6, written with side s; flags 10)
   configs/lleb_skeleton_cover_s0.9999.json was made by
          lleblp.py 0.9995 40 11 4000 10                                   -> out/lleblp_best_10.npy (m = -0.0115)
          lleblp.py polish 0.9995 out/lleblp_best_10.npy out/p1.npy 5 4000 9 0.03,0.015,0.0075     (m = -0.0114)
          lleblp.py polish 0.9999 out/p1.npy out/p2.npy 9 3000 6 0.02,0.01,0.005                    (m = +0.0086 at s = 0.9999)
          lleblp.py polish 0.999896 out/p2.npy out/p3.npy 4 2000 4 0.005,0.002,0.001,0.0005 0.005   (m = +0.0068 at s - 4e-6)
          lleblp.py build 0.9999 out/p3.npy configs/lleb_skeleton_cover_s0.9999.json"""
import sys, os, json, itertools, numpy as np, cma
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation as Rot
def _side():
    if len(sys.argv) > 2 and sys.argv[1] == "polish": return float(sys.argv[2])
    if len(sys.argv) > 2 and sys.argv[1] == "build": return float(sys.argv[2]) - 4e-6     # build with room 2e-6 at side s
    return float(sys.argv[1]) if len(sys.argv) > 1 else 0.9995
s = _side()
def solve(Rs, h01, h10, ret=False):
    # variables: c1(3) c2(3) c3(3), m, and segment parameters
    names = {}
    def var(n):
        if n not in names: names[n] = len(names)
        return names[n]
    for i in range(3):
        for k in range(3): var(("c", i, k))
    var("m"); var("sig")
    rows, rhs = [], []
    def contain(i, p, tv=None, d=None):
        # point p (+ t*d if tv given) inside cube i: |u_k.(p + t d - c_i)| <= s/2
        R = Rs[i]
        for k in range(3):
            u = R[:, k]
            for sg in (1, -1):
                row = {}
                for j in range(3): row[var(("c", i, j))] = row.get(var(("c", i, j)), 0) - sg*u[j]
                const = sg*(u @ np.asarray(p, float))
                if tv is not None: row[var(tv)] = row.get(var(tv), 0) + sg*(u @ np.asarray(d, float))
                row[var("sig")] = row.get(var("sig"), 0) - 1
                rows.append(row); rhs.append(s/2 - const)
    def le(a, b, margin=True):   # a + m <= b  (a, b are variable names or numbers)
        row = {}; r = 0.0
        for x, sg in ((a, 1), (b, -1)):
            if isinstance(x, (int, float)): r -= sg*x
            else: row[var(x)] = row.get(var(x), 0) + sg
        if margin: row[var("m")] = row.get(var("m"), 0) + 1
        rows.append(row); rhs.append(r)
    V = lambda t: np.array(t, float)
    for p in ((0,0,0),(0,0,1),(0,1,0)): contain(0, p)
    for p in ((1,0,0),(1,0,1),(1,1,0)): contain(1, p)
    for p in ((0,1,1),(1,1,1)): contain(2, p)
    X = V((1,0,0))
    # e00: K1 [0,a], K2 [b,1] with b <= a - m
    contain(0, (0,0,0), "a00", X); contain(1, (0,0,0), "b00", X); le("b00", "a00")
    for e, (y, z), h in (("01", (0, 1), h01), ("10", (1, 0), h10)):
        contain(0, (0, y, z), "a" + e, X); contain(1, (0, y, z), "b" + e, X)
        if h:
            contain(2, (0, y, z), "p" + e, X); contain(2, (0, y, z), "q" + e, X)
            le("p" + e, "a" + e); le("b" + e, "q" + e)
        else: le("b" + e, "a" + e)
    # edges at 011 (x = 0) and 111 (x = 1)
    for x0, cube in ((0, 0), (1, 1)):
        for d, p0 in (((0,1,0), (x0,0,1)), ((0,0,1), (x0,1,0))):    # 001->011 (y-dir), 010->011 (z-dir) at x = x0
            tag = "%d%s" % (x0, "y" if d[1] else "z")
            contain(cube, p0, "u" + tag, d); contain(2, p0, "v" + tag, d); le("v" + tag, "u" + tag)
    n = len(names); A = np.zeros((len(rows), n))
    for r, row in enumerate(rows):
        for j, v in row.items(): A[r, j] += v
    bounds = [(None, None)]*n
    for k, j in names.items():
        if k not in ("m", "sig") and not (isinstance(k, tuple)): bounds[j] = (0, 1)
    bounds[names["m"]] = (-1, 0.05); bounds[names["sig"]] = (0, None)
    c1 = np.zeros(n); c1[names["sig"]] = 1
    r1 = linprog(c1, A_ub=A, b_ub=np.array(rhs), bounds=bounds, method="highs")
    if r1.status != 0 or r1.fun > 1e-12: return (-2 - (r1.fun if r1.status == 0 else 9), None) if ret else -2 - (r1.fun if r1.status == 0 else 9)
    bounds[names["sig"]] = (0, 0)
    cvec = np.zeros(n); cvec[names["m"]] = -1
    res = linprog(cvec, A_ub=A, b_ub=np.array(rhs), bounds=bounds, method="highs")
    if res.status != 0: return (-1, None) if ret else -1
    return (-res.fun, (res.x, names)) if ret else -res.fun
def obj(v, h01, h10):
    Rs = [Rot.from_rotvec(v[3*i:3*i+3]).as_matrix() for i in range(3)]
    m = solve(Rs, h01, h10); return -m
def polish(src, out, seed, evals, rounds, sigmas, stop=None, h01=1, h10=0):
    v = np.load(src); best = (obj(v, h01, h10), v); print("start: margin %.6f at side %s" % (-best[0], s), flush=True)
    rng = np.random.default_rng(seed)
    for r in range(rounds):
        es = cma.CMAEvolutionStrategy(best[1], sigmas[r % len(sigmas)], dict(verbose=-9, maxfevals=evals, popsize=16, seed=int(rng.integers(1 << 30)) + 1))
        es.optimize(lambda x: obj(x, h01, h10))
        if es.result.fbest < best[0]: best = (es.result.fbest, np.array(es.result.xbest))
        print("polish round %d: margin %.6f" % (r, -best[0]), flush=True)
        if stop is not None and -best[0] > stop: break
    np.save(out, best[1])
def build(side, src, out, h01=1, h10=0):
    v = np.load(src); Rs = [Rot.from_rotvec(v[3*i:3*i+3]).as_matrix() for i in range(3)]
    m, sol = solve(Rs, h01, h10, ret=True)
    print("margin at side %.7f: %.6f" % (s, m))
    if sol is None: raise SystemExit("infeasible")
    x, names = sol; cs = [[float(x[names[("c", i, k)]]) for k in range(3)] for i in range(3)]
    d = dict(side=side, note="lleblp.py build (cubes placed by the linear program at side %.7f)" % s,
             cubes=[dict(centre=cs[i], rotvec=[float(t) for t in v[3*i:3*i+3]]) for i in range(3)])
    with open(out, "w") as f: json.dump(d, f, indent=1); f.write("\n")
if __name__ == "__main__" and sys.argv[1] == "polish":
    a = sys.argv; polish(a[3], a[4], int(a[5]), int(a[6]), int(a[7]), [float(t) for t in a[8].split(",")], float(a[9]) if len(a) > 9 else None)
elif __name__ == "__main__" and sys.argv[1] == "build":
    build(float(sys.argv[2]), sys.argv[3], sys.argv[4])
elif __name__ == "__main__":
    runs = int(sys.argv[2]); seed = int(sys.argv[3]); rng = np.random.default_rng(seed)
    for h01, h10 in [tuple(map(int, f)) for f in (sys.argv[5].split(",") if len(sys.argv) > 5 else ["11", "10", "01"])]:
        best = (1e9, None)
        for r in range(runs):
            v0 = np.concatenate([Rot.random(random_state=int(rng.integers(1 << 30))).as_rotvec() if rng.random() < 0.5 else rng.normal(0, 0.3, 3) for i in range(3)])
            es = cma.CMAEvolutionStrategy(v0, 0.2, dict(verbose=-9, maxfevals=int(sys.argv[4]) if len(sys.argv) > 4 else 3000, popsize=16, seed=int(rng.integers(1 << 30)) + 1))
            es.optimize(lambda v: obj(v, h01, h10))
            if es.result.fbest < best[0]: best = (es.result.fbest, es.result.xbest)
            print("h01=%d h10=%d run %d: margin %.5f | best %.5f" % (h01, h10, r, -es.result.fbest, -best[0]), flush=True)
        os.makedirs("out", exist_ok=True); np.save("out/lleblp_best_%d%d.npy" % (h01, h10), best[1])
