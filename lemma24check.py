#!/usr/bin/env python3
"""lemma24check.py -- checks for Lemma 24 (note 5.9).  The proof is by hand; this script
   (a) checks the two algebraic steps symbolically (sympy): (1 + 3 m t0)/(m + t0) = 2m + t0 when t0^2 = 1 - 2 m^2, and the factorisation
       (1-u)^2 - (1-u^2)^2 + u (1-u^2)(2-u^2) = u^2 (1-u)(3-u^2) used for r <= 1 - sqrt(1-s);
   (b) samples the minimisation lemma: t in [t0, m]^3 with sum t^2 = 1 has sum t >= 2m + t0;
   (c) floating-point sanity check of the statement: for many rotations (random, and near the 24 frames of Q) the largest r for which a cube
       of side s with these axes contains B, D and (1-r,0,0) (a linear programme) stays below the bound.  Sampling only, not part of the proof."""
import itertools, numpy as np, sympy as sp
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation as Rot
m, t0, u = sp.symbols("m t0 u", positive=True)
e1 = sp.simplify(((1 + 3*m*t0)/(m + t0) - (2*m + t0)).subs(t0, sp.sqrt(1 - 2*m**2)))
e2 = sp.expand((1 - u)**2 - (1 - u**2)**2 + u*(1 - u**2)*(2 - u**2) - u**2*(1 - u)*(3 - u**2))
print("(a) identity for the l1 step: %s ; factorisation: %s" % ("ok" if e1 == 0 else e1, "ok" if e2 == 0 else e2))
rng = np.random.default_rng(0); worst = 9.0
for s in (0.82, 0.9, 0.99, 0.9999):
    mm = s/np.sqrt(2); tt = np.sqrt(1 - s*s)
    for _ in range(20000):
        v = np.abs(rng.normal(size=3)); v /= np.linalg.norm(v)
        if v.max() <= mm: worst = min(worst, v.sum() - (2*mm + tt))
    for a in np.linspace(tt, mm, 200):                       # boundary families
        rest = 1 - mm*mm - a*a
        if rest >= 0 and np.sqrt(rest) <= mm: worst = min(worst, mm + a + np.sqrt(rest) - (2*mm + tt))
print("(b) min over samples of sum t - (2m + t0): %.2e (>= 0 expected)" % worst)
B, D = np.array([1., 1, 0]), np.array([1., 0, 1])
def rmax(R, s):
    rows, rhs = [], []
    for k in range(3):
        uu = R[:, k]
        for p in (B, D): rows += [np.r_[uu, 0], np.r_[-uu, 0]]; rhs += [s/2 + uu @ p, s/2 - uu @ p]
        a = np.array([1., 0, 0]); rows += [np.r_[uu, uu[0]], np.r_[-uu, -uu[0]]]; rhs += [s/2 + uu @ a, s/2 - uu @ a]
    res = linprog([0, 0, 0, -1], A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(None, None)]*3 + [(0, 2)], method="highs")
    return res.x[3] if res.status == 0 else -1.0
frames = [Rot.from_matrix(M) for M in (np.array([[sg[i] if p == j else 0 for i, p in enumerate(perm)] for j in range(3)], float)
          for perm in itertools.permutations(range(3)) for sg in itertools.product([1, -1], repeat=3)) if np.linalg.det(M) > 0]
for s in (0.9, 0.99, 0.999):
    bound = np.sqrt(s*s - np.sqrt(2)*s*np.sqrt(1 - s*s)); best = -1.0
    for i in range(3000):
        R = (Rot.random(random_state=int(rng.integers(1 << 30))) if i % 3 == 0 else frames[i % 24]*Rot.from_rotvec(rng.normal(0, 0.15*(1-s)**0.25, 3))).as_matrix()
        best = max(best, rmax(R, s))
    print("(c) s = %.3f: largest r over 3000 sampled rotations %.4f <= bound %.4f : %s" % (s, best, bound, best <= bound + 1e-12))
