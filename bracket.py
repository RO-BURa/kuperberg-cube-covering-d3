#!/usr/bin/env python3
"""bracket.py -- numerics only (note 7, item 1): for pattern FDD, the largest rho_C + r_D over cubes of side s that contain A = (1,0,0),
   C = (1,1,1), the point (1-rho_C,1,1) (so the segment of e_C from C) and a point (1-r_D,0,1) of e_D, WITHOUT requiring that the segment
   on e_D reaches the part of e_D covered by the other cube.  Optionally the cube must also contain (1,1,1-g) (a piece of length g of the
   face edge from C to B).  Linear programme per rotation, CMA-ES over rotations from the 24 frames of Q.  A search, not a proved maximum.
   usage: bracket.py side g [g ...]"""
import sys, itertools, numpy as np, cma
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation as Rot
FRAMES = [Rot.from_matrix(M) for M in (np.array([[sg[i] if p == j else 0 for i, p in enumerate(perm)] for j in range(3)], float)
          for perm in itertools.permutations(range(3)) for sg in itertools.product([1, -1], repeat=3)) if np.linalg.det(M) > 0]
BASE = [np.array([1., 1, 1]), np.array([1., 0, 1])]
def lp_value(R, s, F):
    rows, rhs = [], []
    for k in range(3):
        u = R[:, k]
        for p in F: rows += [np.r_[u, 0, 0], np.r_[-u, 0, 0]]; rhs += [s/2 + u @ p, s/2 - u @ p]
        for j, a in enumerate(BASE):
            e = np.zeros(2); e[j] = u[0]; rows += [np.r_[u, e], np.r_[-u, -e]]; rhs += [s/2 + u @ a, s/2 - u @ a]
    res = linprog([0, 0, 0, -1, -1], A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(None, None)]*3 + [(0, 1)]*2, method="highs")
    return -res.fun if res.status == 0 else -1.0
if __name__ == "__main__":
    s = float(sys.argv[1]); q = (1 - s)**0.25
    for g in [float(v) for v in sys.argv[2:]]:
        F = [np.array([1., 0, 0]), np.array([1., 1, 1]), np.array([1., 1, 1 - g])]; rng = np.random.default_rng(5); best = -1.0
        for st in FRAMES:
            for sig in (0.3, 0.05, 2*q, 0.5*q):
                for _ in range(2):
                    x0 = (st * Rot.from_rotvec(rng.normal(0, sig, 3))).as_rotvec()
                    es = cma.CMAEvolutionStrategy(x0, sig, dict(verbose=-9, maxfevals=1500, popsize=12, seed=int(rng.integers(1 << 30)) + 1, tolfun=1e-13, tolx=1e-13))
                    es.optimize(lambda y: -lp_value(Rot.from_rotvec(np.asarray(y)).as_matrix(), s, F))
                    best = max(best, lp_value(Rot.from_rotvec(es.result.xbest).as_matrix(), s, F))
        print("s = 1 - %.0e, g = %.3f: largest rho_C + r_D found %.4f" % (1 - s, g, best), flush=True)
