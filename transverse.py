#!/usr/bin/env python3
"""transverse.py -- numerics only (note 6.5): the path cube of Lemma 21 contains B = (1,1,0) and R_w = [w,1] x [0,1] x {1}.  How much more w does
   it need if it must also contain the point (1, 0, 1-h), i.e. cover a piece of length h of the edge from the corner (1,0,1) of R_w to the
   fourth vertex (1,0,0) of the face x = 1?  Optionally (h given as "h,h2") it must also contain (1, 1-h2, 0), a piece of length h2 of the edge
   from the extra vertex B towards (1,0,0).  Same method as lrect.py (bisection in w for a fixed rotation, CMA-ES over rotations, random starts).
   usage: transverse.py side h[,h2] [h[,h2] ...]"""
import sys, numpy as np, cma
from scipy.spatial.transform import Rotation as Rot
def smallest_w(rv, s, h, h2=0.0):
    R = Rot.from_rotvec(rv).as_matrix()
    def ok(w):
        P = np.array([(w, 0, 1), (1, 0, 1), (w, 1, 1), (1, 1, 1), (1, 1, 0), (1, 0, 1 - h), (1, 1 - h2, 0)], float) @ R
        return bool(np.all(P.max(0) - P.min(0) <= s))
    if not ok(1.0 - 1e-12): return 2.0
    if ok(0.0): return 0.0
    lo, hi = 0.0, 1.0 - 1e-12
    for _ in range(50):
        mid = (lo + hi)/2
        if ok(mid): hi = mid
        else: lo = mid
    return hi
if __name__ == "__main__":
    s = float(sys.argv[1]); eta = 1 - s; q = eta**0.25; rng = np.random.default_rng(1)
    for arg in sys.argv[2:]:
        h, h2 = (float(v) for v in (arg.split(",") + ["0"])[:2])
        best = 9.0
        for r in range(60):
            x0 = rng.normal(0, 1, 3)*rng.choice([q, 3*q, 0.3, 1.0])
            es = cma.CMAEvolutionStrategy(x0, 0.2*np.linalg.norm(x0) + q, dict(verbose=-9, maxfevals=3000, popsize=16, seed=r + 1, tolfun=1e-14, tolx=1e-14))
            es.optimize(lambda y: smallest_w(np.asarray(y), s, h, h2))
            best = min(best, es.result.fbest)
        print("s = 1 - %.0e, h = %.3f%s: smallest w found %.4f" % (eta, h, ", h2 = %.3f" % h2 if h2 else "", best), flush=True)
