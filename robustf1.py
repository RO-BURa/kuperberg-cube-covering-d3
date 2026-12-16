#!/usr/bin/env python3
"""robustf1.py -- numerics only (note 6.5): is F1 (Theorem 11) robust when the cube misses parts of the face x = 1?
   The cube contains only the diagonal A = (1,0,0), C = (1,1,1) and the four edges of the face x = 1 from A and from C up to length theta,
   i.e. (1,theta,0), (1,0,theta), (1,1,1-theta), (1,1-theta,1)  (theta = 1/2: the four midpoints).
   The script maximises the total length in which the cube meets the four x-edges (segments of any position, possibly empty, on the edges
   whose x = 1 end is not prescribed).  Linear programme per rotation; CMA-ES over rotations near the frame of Q at several scales and from the
   path cubes of transverse.py (with h = h2 = theta).  A search, not a proved maximum.
   usage: robustf1.py side theta [theta ...]"""
import sys, itertools, numpy as np, cma
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation as Rot
A_, B_, C_, D_ = (np.array(v, float) for v in [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)])
def setup(v):
    """fixed points; moving points a - t e1 with weights: segments from A and C, and free segments [1-t, 1-t'] on the x-edges at B and D"""
    return ([A_, C_, np.array([1, v, 0]), np.array([1, 0, v]), np.array([1, 1, 1 - v]), np.array([1, 1 - v, 1])],
            [A_, C_, B_, B_, D_, D_], np.array([1., 1, 1, -1, 1, -1]))
def lp_value(R, s, F, BASE, WTS):
    """largest WTS.t; the segments on edges whose x = 1 end is not prescribed may be empty, so every subset of them is tried"""
    opt = [j for j in range(len(BASE)) if WTS[j] < 0]               # each optional segment is the pair (j-1, j)
    best = -1.0
    for keep in itertools.product([True, False], repeat=len(opt)):
        drop = set()
        for j, k in zip(opt, keep):
            if not k: drop |= {j - 1, j}
        idx = [j for j in range(len(BASE)) if j not in drop]
        best = max(best, lp_once(R, s, F, [BASE[j] for j in idx], WTS[idx]))
    return best
def lp_once(R, s, F, BASE, WTS):
    n = len(BASE); rows, rhs = [], []
    for k in range(3):
        u = R[:, k]
        for p in F: rows += [np.r_[u, np.zeros(n)], np.r_[-u, np.zeros(n)]]; rhs += [s/2 + u @ p, s/2 - u @ p]
        for j, a in enumerate(BASE):
            e = np.zeros(n); e[j] = u[0]; rows += [np.r_[u, e], np.r_[-u, -e]]; rhs += [s/2 + u @ a, s/2 - u @ a]
    res = linprog(-np.r_[np.zeros(3), WTS], A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(None, None)]*3 + [(0, 1)]*n, method="highs")
    return -res.fun if res.status == 0 else -1.0
def path_seeds(s, h):
    """rotations of the cubes of transverse.py with h2 = h (B_L = (1,1,0), R_w, (1,0,1-h), (1,1-h,0)), moved so that B_L -> A, the rectangle
       onto the x-edges at D, C and the two edges towards (1,0,0) onto the edges from C and from A towards B; plus the images under the
       symmetries that keep {A, C}"""
    from transverse import smallest_w
    rng = np.random.default_rng(1); q = (1 - s)**0.25; best = (9.0, None)
    for r in range(60):
        x0 = rng.normal(0, 1, 3)*rng.choice([q, 3*q, 0.3, 1.0])
        es = cma.CMAEvolutionStrategy(x0, 0.2*np.linalg.norm(x0) + q, dict(verbose=-9, maxfevals=3000, popsize=16, seed=r + 1, tolfun=1e-14, tolx=1e-14))
        es.optimize(lambda y: smallest_w(np.asarray(y), s, h, h))
        if es.result.fbest < best[0]: best = (es.result.fbest, np.array(es.result.xbest))
    R = Rot.from_rotvec(best[1]).as_matrix(); out = []
    for M in (np.diag([1., -1, 1]), np.diag([1., -1, 1]) @ np.array([[1., 0, 0], [0, 0, 1], [0, 1, 0]]), np.diag([1., 1, -1]),
              np.diag([1., 1, -1]) @ np.array([[1., 0, 0], [0, 0, 1], [0, 1, 0]])):
        R2 = M @ R
        if np.linalg.det(R2) < 0: R2 = R2 @ np.diag([-1, 1, 1])
        out.append(Rot.from_matrix(R2).as_rotvec())
    return best[0], out
if __name__ == "__main__":
    s = float(sys.argv[1]); q = (1 - s)**0.25
    for v in [float(x) for x in sys.argv[2:]]:
        F, BASE, WTS = setup(v); rng = np.random.default_rng(13); best = -1.0
        f = lambda y: -lp_value(Rot.from_rotvec(np.asarray(y)).as_matrix(), s, F, BASE, WTS)
        for sig in (0.5, 0.3, 0.1, 0.03, 2*q, 0.5*q):       # starts near the frame of Q (the 24 frames give the same cubes)
            for _ in range(4):
                    x0 = rng.normal(0, sig, 3)
                    es = cma.CMAEvolutionStrategy(x0, sig, dict(verbose=-9, maxfevals=1500, popsize=12, seed=int(rng.integers(1 << 30)) + 1, tolfun=1e-13, tolx=1e-13))
                    es.optimize(f); best = max(best, -f(es.result.xbest))
        line = "s = 1 - %.0e, mode diag %.3f: largest total length on the x-edges found %.4f" % (1 - s, v, best)
        w, seeds = path_seeds(s, v); seeded = max(-f(x) for x in seeds)
        for x in seeds:
            es = cma.CMAEvolutionStrategy(x, 0.01, dict(verbose=-9, maxfevals=1500, popsize=12, seed=3, tolfun=1e-13, tolx=1e-13))
            es.optimize(f); seeded = max(seeded, -f(es.result.xbest))
        line += " ; from the path cubes of transverse.py (h = h2 = %.3f, w = %.4f): %.4f" % (v, w, seeded)
        print(line, flush=True)
