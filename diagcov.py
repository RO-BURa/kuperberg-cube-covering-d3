#!/usr/bin/env python3
"""diagcov.py -- numerics only (pattern FDD): how much of the four x-edges can one cube of side s cover if it contains the vertices
   100 and 111 of the face x = 1 and no other vertex of Q in its interior?  (These are the cubes K2, K3 of an FDD configuration that admits
   no FF, FLV or FEE assignment, up to the closure.)  CMA-ES with penalties; boundary contact with the other vertices is allowed.
   usage: diagcov.py side runs seed"""
import sys, numpy as np, cma
from scipy.spatial.transform import Rotation as Rot
from skel import intervals, EDGES
V = np.array([(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)], float)
MUST = [4, 7]                                   # 100 and 111
OTHER = [i for i in range(8) if i not in MUST]
def margins(x, s):
    R = Rot.from_rotvec(x[3:]).as_matrix(); loc = (V - x[:3]) @ R
    return np.max(np.abs(loc), axis=1) - s/2     # <= 0: vertex in the cube
def xcover(x, s):
    I = intervals(np.asarray(x), 1, s)[0]; return np.maximum(0, I[:4, 1] - I[:4, 0])
def f(x, s):
    m = margins(x, s)
    return -xcover(x, s).sum() + 100*np.sum(np.maximum(0, m[MUST])) + 100*np.sum(np.maximum(0, -m[OTHER]))
if __name__ == "__main__":
    s = float(sys.argv[1]); runs = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3])); best = (1e9, None)
    for r in range(runs):
        x0 = np.concatenate([rng.uniform(0.2, 1.0, 3), Rot.random(random_state=int(rng.integers(1 << 30))).as_rotvec()])
        es = cma.CMAEvolutionStrategy(x0, 0.15, dict(verbose=-9, maxfevals=40000, popsize=24, seed=int(rng.integers(1 << 30)) + 1, tolfun=1e-13, tolx=1e-12))
        es.optimize(lambda y: f(np.asarray(y), s))
        if es.result.fbest < best[0]:
            best = (es.result.fbest, np.array(es.result.xbest)); x = best[1]
            print("run %d: x-edge cover %.5f, per x-edge (yz = 00,01,10,11) %s; vertex margins (000..111, <=0 inside) %s"
                  % (r, xcover(x, s).sum(), np.round(xcover(x, s), 4), np.round(margins(x, s), 5)), flush=True)
    x = best[1]; I = intervals(np.asarray(x), 1, s)[0]; L = np.maximum(0, I[:, 1] - I[:, 0])
    face1 = [i for i, (p, d) in enumerate(EDGES) if p[0] == 1 and d[0] == 0]
    print("s=%g: largest x-edge cover found %.6f ; the same cube covers %.4f of the four edges of the face x = 1" % (s, L[:4].sum(), L[face1].sum()))
    print("cube (full precision; an edge may lie in a face plane of the cube, so rounding can change the cover): centre %r rotvec %r"
          % ([float(v) for v in x[:3]], [float(v) for v in x[3:]]), flush=True)
