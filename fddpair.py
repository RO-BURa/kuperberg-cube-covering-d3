#!/usr/bin/env python3
"""fddpair.py -- numerics only (pattern FDD, note 6.5).  In an FDD configuration the cubes K2, K3 contain 100, 111 resp. 101, 110 and, by
   Theorem 16, together they cover the four edges of the face x = 1.  How much of the four x-edges can their union cover?  (With Theorem 11, a
   bound <= 3 would exclude FDD.)  CMA-ES maximises the union length on the x-edges; uncovered length on the edges of the face x = 1 and
   prescribed vertices outside their cube are penalised.  Other vertices may lie in the cubes.  Each run starts from two cubes seeded to
   contain their two vertices, possibly with one more vertex of the face x = 1 (9 start types).
   usage: fddpair.py side reps seed"""
import sys, os, itertools, time, math, numpy as np, cma
from scipy.spatial.transform import Rotation as Rot
from skel import intervals
from pat_skel import seed_cube
V = np.array([(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)], float)     # vertex index 4x+2y+z
MUST = [[4, 7], [5, 6]]                       # K2: 100, 111 ; K3: 101, 110
XE = [0, 1, 2, 3]; FACE1 = [6, 7, 10, 11]    # the x-edges and the edges of the face x = 1 (numbering of skel.EDGES)
def margins(c, s):
    """for each vertex: sup-norm distance from the centre in the frame of the cube, minus s/2 (<= 0: vertex in the cube)"""
    R = Rot.from_rotvec(c[3:]).as_matrix(); return np.max(np.abs((V - c[:3]) @ R), axis=1) - s/2
def union_len(I):
    out = []
    for e in range(I.shape[1]):
        L = 0.0; cur = -1.0
        for a, b in sorted((I[i, e, 0], I[i, e, 1]) for i in range(I.shape[0]) if I[i, e, 1] > I[i, e, 0]):
            a = max(a, cur)
            if b > a: L += b - a
            cur = max(cur, b)
        out.append(L)
    return np.array(out)
def evaluate(x, s):
    I = intervals(np.asarray(x), 2, s)
    pen = sum(np.maximum(0, margins(np.asarray(x)[6*i:6*i+6], s)[MUST[i]]).sum() for i in range(2))
    return union_len(I[:, XE]), union_len(I[:, FACE1]), pen
def obj(x, s):
    ux, uf, pen = evaluate(x, s); return -ux.sum() + 20*(4 - uf.sum()) + 1e3*pen
if __name__ == "__main__":
    s = float(sys.argv[1]); reps = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3])); best = (1e9, None); t0 = time.time()
    for P2, P3 in itertools.product([[4, 7], [4, 5, 7], [4, 6, 7]], [[5, 6], [4, 5, 6], [5, 6, 7]]):
        for r in range(reps):
            x0 = np.concatenate([seed_cube(set(P2), s, rng)[0], seed_cube(set(P3), s, rng)[0]])
            es = cma.CMAEvolutionStrategy(x0, 0.05, dict(verbose=-9, maxfevals=30000, popsize=24, seed=int(rng.integers(1 << 30)) + 1, tolfun=1e-13, tolx=1e-12))
            es.optimize(lambda y: obj(np.asarray(y), s)); xb = np.array(es.result.xbest); ux, uf, pen = evaluate(xb, s)
            if es.result.fbest < best[0]: best = (es.result.fbest, xb)
            print("start K2%s K3%s run %d: union on x-edges %.5f %s, face edges covered %.5f, pen %.1e | best %.5f [%.0fs]"
                  % (P2, P3, r, ux.sum(), np.round(ux, 3), uf.sum(), pen, -best[0], time.time() - t0), flush=True)
    xb = best[1]; ux, uf, pen = evaluate(xb, s); os.makedirs("out", exist_ok=True); np.save("out/fddpair_%g.npy" % s, xb)
    print("RESULT s=%g: largest union found U = %.5f (per x-edge %s), face edges covered %.6f of 4, pen %.1e ; 3 - U = %.4f = %.2f (1-s)^(1/4)"
          % (s, ux.sum(), np.round(ux, 4), uf.sum(), pen, 3 - ux.sum(), (3 - ux.sum())/(1 - s)**0.25), flush=True)
    print("   K2 vertex margins (000..111) %s\n   K3 vertex margins %s" % (np.round(margins(xb[:6], s), 5), np.round(margins(xb[6:], s), 5)))
