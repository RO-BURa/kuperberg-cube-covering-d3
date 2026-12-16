#!/usr/bin/env python3
"""diagreach.py -- numerics only (note 5.9 and 6.5): how far can a cube that contains the diagonal B = (1,1,0), D = (1,0,1) of the face x = 1
   reach along the x-edges at A = (1,0,0) and C = (1,1,1)?  The cube contains B, D, P = (1-r,0,0) and Q = (1-r',1,1).
   (a) For a fixed rotation the largest r + lam*r' is a linear programme in the centre and (r, r'); CMA-ES searches the rotations from the
       24 frames of Q at several scales.  Lemma 24 proves r^2 <= s^2 - sqrt(2) s sqrt(1-s^2); the script prints that bound too.
   (b) The smallest side of a cube containing B, D, P, Q for given (r, r'): CMA-ES + Nelder-Mead over rotations of the largest width.
   Searches can miss solutions: the values in (a) are reached by explicit cubes, they are not proved maxima.
   usage: diagreach.py side [side ...]"""
import sys, itertools, numpy as np, cma
from scipy.optimize import linprog, minimize
from scipy.spatial.transform import Rotation as Rot
B, D = np.array([1., 1, 0]), np.array([1., 0, 1]); BASE = [np.array([1., 0, 0]), np.array([1., 1, 1])]
FRAMES = [Rot.from_matrix(M) for M in (np.array([[sg[i] if p == j else 0 for i, p in enumerate(perm)] for j in range(3)], float)
          for perm in itertools.permutations(range(3)) for sg in itertools.product([1, -1], repeat=3)) if np.linalg.det(M) > 0]
def lp_value(R, s, wts):
    rows, rhs = [], []
    for k in range(3):
        u = R[:, k]
        for p in (B, D):                                          # |u.(p - c)| <= s/2
            rows += [np.r_[u, 0, 0], np.r_[-u, 0, 0]]; rhs += [s/2 + u @ p, s/2 - u @ p]
        for j, a in enumerate(BASE):                              # p = a - t_j e1
            e = np.zeros(2); e[j] = u[0]
            rows += [np.r_[u, e], np.r_[-u, -e]]; rhs += [s/2 + u @ a, s/2 - u @ a]
    res = linprog(-np.r_[0, 0, 0, wts], A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(None, None)]*3 + [(0, 1)]*2, method="highs")
    return (-res.fun, res.x[3:]) if res.status == 0 else (-1.0, None)
def best_value(s, wts, seed=3, reps=2):
    rng = np.random.default_rng(seed); q = (1 - s)**0.25; best = (-1.0, None)
    for st in FRAMES:
        for sig in (0.3, 0.05, 2*q, 0.5*q):
            for _ in range(reps):
                x0 = (st * Rot.from_rotvec(rng.normal(0, sig, 3))).as_rotvec()
                es = cma.CMAEvolutionStrategy(x0, sig, dict(verbose=-9, maxfevals=1500, popsize=12, seed=int(rng.integers(1 << 30)) + 1, tolfun=1e-13, tolx=1e-13))
                es.optimize(lambda y: -lp_value(Rot.from_rotvec(np.asarray(y)).as_matrix(), s, wts)[0])
                v, t = lp_value(Rot.from_rotvec(es.result.xbest).as_matrix(), s, wts)
                if v > best[0]: best = (v, t)
    return best
def smallest_side(r, rp, n=120, seed=0):
    P = np.array([B, D, (1 - r, 0, 0), (1 - rp, 1, 1)], float); rng = np.random.default_rng(seed); best = 9.0
    width = lambda y: (lambda X: np.max(X.max(0) - X.min(0)))(P @ Rot.from_rotvec(np.asarray(y)).as_matrix())
    for i in range(n):
        es = cma.CMAEvolutionStrategy(Rot.random(random_state=int(rng.integers(1 << 30))).as_rotvec(), 0.5,
                                      dict(verbose=-9, maxfevals=3000, popsize=16, seed=i + 1, tolfun=1e-15, tolx=1e-15))
        es.optimize(width)
        best = min(best, minimize(width, es.result.xbest, method="Nelder-Mead", options=dict(xatol=1e-13, fatol=1e-15, maxiter=6000)).fun)
    return best
if __name__ == "__main__":
    for s in [float(v) for v in sys.argv[1:]]:
        eta = 1 - s; bound = np.sqrt(max(0.0, s*s - np.sqrt(2)*s*np.sqrt(1 - s*s)))
        v1, t1 = best_value(s, np.array([1.0, 0.0])); v2, t2 = best_value(s, np.array([1.0, 1.0]))
        print("s = 1 - %.0e: largest r found %.5f = 1 - %.2f sqrt(1-s) (Lemma 24: r <= %.5f); largest r + r' found %.5f at (r, r') = %s"
              % (eta, v1, (1 - v1)/np.sqrt(eta), bound, v2, np.round(t2, 4)), flush=True)
    for r, rp in [(0.6, 0.0), (0.6, 0.05), (0.05, 0.05), (0.1, 0.1), (0.2, 0.2), (0.3, 0.3)]:
        print("(r, r') = (%.2f, %.2f): smallest side of a cube containing B, D, (1-r,0,0), (1-r',1,1) found: %.7f" % (r, rp, smallest_side(r, rp)), flush=True)
