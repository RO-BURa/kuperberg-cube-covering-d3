#!/usr/bin/env python3
"""twopath.py -- numerics only (note 6.5): two path cubes for pattern FDD.  Both are copies of the optimal cube of lrect.py (it contains
   B = (1,1,0) and R_w, w = w_min), moved by symmetries of Q:
     variant 1: K2 has extra vertex A = 100 and its rectangle on the x-edges at D, C; K3 has extra vertex D = 101 and its rectangle at B, C;
     variant 2: K2 has extra vertex C = 111 and its rectangle at A, B;  K3 as in variant 1;
     variant 3: K2 as in variant 1; K3 has extra vertex D and its rectangle at A, B (face z = 0): the remaining case of Corollary 26
                (K3 continues e_A, K2 continues e_D) without the edges of the face x = 1.
   Prints the lengths l_v (longest segment of e_v ending at the face x = 1 inside K2 u K3) and the uncovered part of the edges of that face.
   usage: twopath.py side"""
import sys, itertools, numpy as np, cma
from scipy.spatial.transform import Rotation as Rot
from skel import intervals
from lrect import smallest_w
from fddpair import margins, union_len, XE, FACE1
def lrect_opt(s):
    eta = 1 - s; q = eta**0.25; best = (9.0, None)
    for sa, sb, sc in itertools.product([1, -1], [1, -1], [0, 1, -1]):
        es = cma.CMAEvolutionStrategy(np.array([sa*np.sqrt(2*eta), sb*1.7*q, sc*0.3*q]), 0.3*q, dict(verbose=-9, maxfevals=4000, popsize=16, seed=7, tolfun=1e-15, tolx=1e-15))
        es.optimize(lambda y: smallest_w(np.asarray(y), s))
        if es.result.fbest < best[0]: best = (es.result.fbest, np.array(es.result.xbest))
    return best
def moved(rv, w, s, M, t):
    R = Rot.from_rotvec(rv).as_matrix(); P = np.array([(w, 0, 1), (1, 0, 1), (w, 1, 1), (1, 1, 1), (1, 1, 0)], float) @ R
    c = R @ ((P.max(0) + P.min(0))/2); R2 = M @ R
    if np.linalg.det(R2) < 0: R2 = R2 @ np.diag([-1, 1, 1])
    return np.concatenate([M @ c + t, Rot.from_matrix(R2).as_rotvec()])
def ells(I):
    out = []
    for e in XE:
        lo = 1.0
        for a, b in sorted(((I[i, e, 0], I[i, e, 1]) for i in range(2) if I[i, e, 1] >= I[i, e, 0]), key=lambda z: -z[1]):
            if b >= lo - 1e-12: lo = min(lo, a)
        out.append(1 - lo)
    return np.array(out)
if __name__ == "__main__":
    s = float(sys.argv[1]); w, rv = lrect_opt(s); print("s = 1 - %.0e: w_min = %.5f" % (1 - s, w))
    SWAP = np.array([[1., 0, 0], [0, 0, 1], [0, 1, 0]])
    K3 = moved(rv, w, s, SWAP, np.zeros(3)); K3b = moved(rv, w, s, np.diag([1., -1, -1]), np.array([0, 1., 1.]))
    for name, M, t, k3 in (("variant 1", np.diag([1., -1, 1]), np.array([0, 1., 0]), K3), ("variant 2", np.diag([1., 1, -1]), np.array([0, 0, 1.]), K3),
                           ("variant 3", np.diag([1., -1, 1]), np.array([0, 1., 0]), K3b)):
        x = np.concatenate([moved(rv, w, s, M, t), k3]); I = intervals(x, 2, s); l = ells(I); uf = union_len(I[:, FACE1])
        print("%s: l_A, l_D, l_B, l_C = %s, sum %.4f; uncovered on AB, DC, AD, BC: %s; prescribed vertices inside (margin <= 1e-12): %s"
              % (name, np.round(l, 4), l.sum(), np.round(1 - uf, 4), bool(max(margins(x[:6], s)[[4, 7]].max(), margins(x[6:], s)[[5, 6]].max()) <= 1e-12)))
