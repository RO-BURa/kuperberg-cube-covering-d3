#!/usr/bin/env python3
"""f1opt.py -- numerics only: local maximisation of the sum of the four heights in Theorem 11 (F1).
   For each side s, Nelder-Mead on the rotation vector from random starting frames in which the square fits;
   the heights are computed exactly as in f1num.py.  Prints the largest sum found and 1 - (largest sum) in units of sqrt(1-s).
   usage: f1opt.py [starts per side] [seed]"""
import sys, math, numpy as np
from scipy.spatial.transform import Rotation as Rot
from scipy.optimize import minimize
from f1num import heights
def neg_sum(x, s):
    R = Rot.from_rotvec(x).as_matrix(); h = heights(R, s)
    if h is None: return 10 + 100*(np.max(np.abs(R[:, 0]) + np.abs(R[:, 1])) - s)
    return -h.sum()
if __name__ == "__main__":
    starts = int(sys.argv[1]) if len(sys.argv) > 1 else 400; rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
    for s in (0.99, 0.999, 0.9999, 0.99999):
        best = (1e9, None)
        for _ in range(starts):
            for _ in range(20000):
                x = Rot.random(random_state=int(rng.integers(1 << 30))).as_rotvec()
                if heights(Rot.from_rotvec(x).as_matrix(), s) is not None: break
            r = minimize(neg_sum, x, args=(s,), method='Nelder-Mead', options=dict(xatol=1e-12, fatol=1e-14, maxiter=4000))
            if r.fun < best[0]: best = (r.fun, r.x)
        m = -best[0]; h = heights(Rot.from_rotvec(best[1]).as_matrix(), s)
        print("s=%.5f: largest sum of the four heights found %.5f  (heights %s);  (1 - sum)/sqrt(1-s) = %.2f"
              % (s, m, np.round(np.sort(h)[::-1], 4), (1 - m)/math.sqrt(1 - s)), flush=True)
