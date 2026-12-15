#!/usr/bin/env python3
"""lrect.py -- numerics only (note 6.5): the path cubes of the FDD family.  A cube of side s that contains the vertex B = (1,1,0) and the
   rectangle R_w = [w,1] x [0,1] x {1} (most of the face z = 1) needs w >= w_min(s).  For each side this script minimises w over the
   rotations of the cube (CMA-ES from starts near the rotation predicted by the asymptotics of the note; a finite set of points lies in some
   translate of the cube iff its spread along each axis is <= s, and for a fixed rotation the smallest feasible w is found by bisection,
   because feasibility is monotone in w).  It prints w_min, w_min/(1-s)^(1/4) and the asymptotic prediction (8(1-s))^(1/4).
   usage: lrect.py side [side ...]"""
import sys, itertools, numpy as np, cma
from scipy.spatial.transform import Rotation as Rot
def smallest_w(rv, s):
    R = Rot.from_rotvec(rv).as_matrix()
    def ok(w):
        P = np.array([(w, 0, 1), (1, 0, 1), (w, 1, 1), (1, 1, 1), (1, 1, 0)], float) @ R
        return bool(np.all(P.max(0) - P.min(0) <= s))
    if not ok(1.0 - 1e-12): return 2.0
    if ok(0.0): return 0.0
    lo, hi = 0.0, 1.0 - 1e-12
    for _ in range(60):
        mid = (lo + hi)/2
        if ok(mid): hi = mid
        else: lo = mid
    return hi
if __name__ == "__main__":
    for s in [float(v) for v in sys.argv[1:]]:
        eta = 1 - s; q = eta**0.25; best = (9.0, None)
        for sa, sb, sc in itertools.product([1, -1], [1, -1], [0, 1, -1]):
            for scale in [0.5, 1, 2]:
                x0 = np.array([sa*np.sqrt(2*eta)*scale, sb*1.7*q*scale, sc*0.3*q*scale])   # about x by ~sqrt(2 eta), about y by ~1.7 eta^(1/4)
                es = cma.CMAEvolutionStrategy(x0, 0.3*q, dict(verbose=-9, maxfevals=6000, popsize=16, seed=7, tolfun=1e-15, tolx=1e-15))
                es.optimize(lambda y: smallest_w(np.asarray(y), s))
                if es.result.fbest < best[0]: best = (es.result.fbest, np.array(es.result.xbest))
        R = Rot.from_rotvec(best[1]).as_matrix(); ang = np.degrees(np.arccos(np.minimum(1, np.abs(R).max(axis=0))))
        print("s = 1 - %.0e: w_min = %.6f = %.3f (1-s)^(1/4) ; (8(1-s))^(1/4) = %.6f ; axis tilts (deg) %s"
              % (eta, best[0], best[0]/q, (8*eta)**0.25, np.round(ang, 3)), flush=True)
