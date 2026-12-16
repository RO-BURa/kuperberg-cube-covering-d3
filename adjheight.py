#!/usr/bin/env python3
"""adjheight.py -- (floating point, a search; not a bound) how far a cube of side s that contains the face x = 0 of Q can reach along
   two ADJACENT x-edges: the largest h such that the cube contains the face and the points (h,0,0), (h,0,1).  Compare Theorem 11, where
   the four heights add up to less than 1: a cube turned by about 45 degrees about (almost) the y-axis contains the face and reaches about
   sqrt(2) - 1 along both x-edges at y = 0, while its heights on the x-edges at y = 1 are almost 0.
   usage: adjheight.py <sides, comma separated> [starts] [seed]      (a few minutes)"""
import sys, numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Rot
FACE = np.array([[0,0,0],[0,1,0],[0,0,1],[0,1,1]], float)
def hmax(R, s):
    def ok(h):
        P = np.vstack([FACE, [[h,0,0],[h,0,1]]]) @ R
        return np.all(P.max(0) - P.min(0) <= s)
    if not ok(0): return -1
    if ok(1): return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(50):
        m = (lo + hi)/2
        if ok(m): lo = m
        else: hi = m
    return lo
def neg(v, s):
    R = Rot.from_rotvec(v).as_matrix(); h = hmax(R, s)
    if h < 0:
        P = FACE @ R; return 10 + (P.max(0) - P.min(0) - s).clip(0).sum()
    return -h
if __name__ == "__main__":
    starts = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    for s in [float(x) for x in sys.argv[1].split(',')]:
        best = (0, None)
        for t in range(starts):
            r = minimize(neg, Rot.random(random_state=rng.integers(1 << 30)).as_rotvec(), args=(s,), method='Nelder-Mead',
                         options=dict(xatol=1e-10, fatol=1e-12, maxiter=4000))
            if -r.fun > best[0]: best = (-r.fun, r.x)
        R = Rot.from_rotvec(best[1]).as_matrix()
        print("s = %.6f: largest h found %.5f (sqrt(2) - 1 = %.5f); axes (columns) %s" % (s, best[0], 2**0.5 - 1, np.round(R, 3).tolist()), flush=True)
