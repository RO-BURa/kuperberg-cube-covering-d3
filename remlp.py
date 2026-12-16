#!/usr/bin/env python3
"""remlp.py -- numerics only (note 5.9, 6.5): the remaining case of pattern FDD after Corollary 26.
   K2 contains A = (1,0,0), C = (1,1,1); K3 contains B = (1,1,0), D = (1,0,1).  K2 covers [1-rho_C, 1] on e_C and [1-rho_A, 1] on e_A,
   K3 covers [1-rho_B, 1] on e_B and [1-rho_D, 1] on e_D; K3 continues e_A (it covers [1-l_A, 1-rho_A]), K2 continues e_D (it covers
   [1-l_D, 1-rho_D]); the four edges of the face x = 1 are covered (a common point of K2 and K3 on each).  For fixed rotations the largest
   rho_C + l_D + l_A + rho_B is a linear programme in the two centres and the ten numbers rho_A, rho_B, rho_C, rho_D, l_A, l_D and the
   four meeting points on the face edges.  CMA-ES searches the two rotations: where the programme is infeasible it minimises the
   smallest violation sigma (every slab widened by sigma on both sides), otherwise it maximises the sum.
   Optional extra conditions (all necessary when the sum is at least 3 + (2/5) sqrt(1-s), since each of the four numbers is <= 1):
     none: no extra condition; BC: rho_B + rho_C >= 1; diag: also l_A + l_D >= 1; own: rho_C + l_D >= 1 and l_A + rho_B >= 1;
     all: every two of the four numbers add up to at least 1.
   Mode minpair: no extra condition; maximise instead the smallest of the six sums of two of the four numbers.
   Searches can miss solutions: the values are reached by explicit cubes, they are not proved maxima, and "infeasible" only means
   that no feasible pair of rotations was found.
   usage: remlp.py side runs seed none|BC|diag|own|all|minpair"""
import sys, numpy as np, cma
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation as Rot
A, B, C, D = (np.array(v, float) for v in ((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)))
e1, e2, e3 = np.eye(3)
V = dict(rA=0, rB=1, rC=2, rD=3, lA=4, lD=5, al=6, be=7, ga=8, de=9); NV = 10
SUM = ("rC", "lD", "lA", "rB")
PAIRS = [(a, b) for i, a in enumerate(SUM) for b in SUM[i+1:]]
EXTRA = dict(none=[], BC=[("rB", "rC")], diag=[("rB", "rC"), ("lA", "lD")], own=[("rC", "lD"), ("lA", "rB")], all=PAIRS, minpair=[])
FACE = [(A, {"al": e2}), (B, {"be": e3}), (D, {"ga": e2}), (A, {"de": e3})]       # (1,al,0), (1,1,be), (1,ga,1), (1,0,de)
PTS = {2: [(A, {}), (C, {}), (C, {"rC": -e1}), (A, {"rA": -e1}), (D, {"lD": -e1}), (D, {"rD": -e1})] + FACE,
       3: [(B, {}), (D, {}), (B, {"rB": -e1}), (A, {"lA": -e1}), (A, {"rA": -e1}), (D, {"rD": -e1})] + FACE}
PNAME = {2: ["A", "C", "C - rho_C e1", "A - rho_A e1", "D - l_D e1", "D - rho_D e1", "(1,al,0)", "(1,1,be)", "(1,ga,1)", "(1,0,de)"],
         3: ["B", "D", "B - rho_B e1", "A - l_A e1", "A - rho_A e1", "D - rho_D e1", "(1,al,0)", "(1,1,be)", "(1,ga,1)", "(1,0,de)"]}
def lp(R2, R3, s, extra, slack=False, tight=False):
    """slack=False: (largest sum, solution) or (None, None) if infeasible; slack=True: (smallest violation sigma, solution);
       tight=True: also the list of constraints with a non-zero dual value at the optimum"""
    n = 6 + NV + 1; rows, rhs, names = [], [], []
    for ci, R in ((0, R2), (1, R3)):
        for k in range(3):
            u = R[:, k]
            for j, (p0, var) in enumerate(PTS[2 + ci]):     # |u.(p - c)| <= s/2 + sigma
                row = np.zeros(n); row[3*ci:3*ci+3] = -u
                for name, cv in var.items(): row[6 + V[name]] = u @ cv
                r2 = -row.copy(); row[-1] = r2[-1] = -1
                rows += [row, r2]; rhs += [s/2 - u @ p0, s/2 + u @ p0]
                names += ["K%d, axis %d, %s: upper side" % (2 + ci, k + 1, PNAME[2 + ci][j]), "K%d, axis %d, %s: lower side" % (2 + ci, k + 1, PNAME[2 + ci][j])]
    for a, b in (("rA", "lA"), ("rD", "lD")):               # rho_A <= l_A, rho_D <= l_D
        row = np.zeros(n); row[6 + V[a]] = 1; row[6 + V[b]] = -1; rows.append(row); rhs.append(0); names.append("%s <= %s" % (a, b))
    for a, b in EXTRA[extra]:
        row = np.zeros(n); row[6 + V[a]] = row[6 + V[b]] = -1; rows.append(row); rhs.append(-1); names.append("%s + %s >= 1" % (a, b))
    mp = extra == "minpair" and not slack
    if mp:                                                  # one more variable t <= every pair sum
        rows = [np.r_[r, 0] for r in rows]; n += 1
        for a, b in PAIRS:
            row = np.zeros(n); row[6 + V[a]] = row[6 + V[b]] = -1; row[-1] = 1; rows.append(row); rhs.append(0); names.append("t <= %s + %s" % (a, b))
    obj = np.zeros(n)
    if slack: obj[-1] = 1; bnd = [(0, None)]
    elif mp: obj[-1] = -1; bnd = [(0, 0), (None, None)]
    else: obj[[6 + V[x] for x in SUM]] = -1; bnd = [(0, 0)]
    res = linprog(obj, A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(None, None)]*6 + [(0, 1)]*NV + bnd, method="highs")
    if res.status != 0: return (None, None, []) if tight else (None, None)
    val = res.fun if slack else -res.fun
    if tight: return val, res.x, [names[i] for i in np.argsort(res.ineqlin.marginals) if res.ineqlin.marginals[i] < -1e-7]
    return val, res.x
def objective(y, s, extra):
    R2, R3 = Rot.from_rotvec(y[:3]).as_matrix(), Rot.from_rotvec(y[3:]).as_matrix()
    v, _ = lp(R2, R3, s, extra)
    if v is not None: return -v
    sig, _ = lp(R2, R3, s, extra, slack=True)
    return 10 + 1000*sig
def search(s, extra, n, seed):
    rng = np.random.default_rng(seed); q = (1 - s)**0.25; best = (np.inf, None)
    for i in range(n):
        sig = [0.5, 0.2, 0.05, 2*q, q, 0.5*q, None][i % 7]
        if sig is None:
            x0 = np.r_[Rot.random(random_state=int(rng.integers(1 << 30))).as_rotvec(), Rot.random(random_state=int(rng.integers(1 << 30))).as_rotvec()]
            sg = 0.5
        else: x0 = rng.normal(0, sig, 6); sg = sig
        es = cma.CMAEvolutionStrategy(x0, sg, dict(verbose=-9, maxfevals=3000, popsize=14, seed=int(rng.integers(1 << 30)) + 1, tolfun=1e-12, tolx=1e-12))
        es.optimize(lambda y: objective(y, s, extra)); f = es.result.fbest
        if f < best[0]: best = (f, np.array(es.result.xbest))
        print("  run %2d: %s" % (i, ("%s %.4f" % ("smallest pair sum" if extra == "minpair" else "sum", -f)) if f < 10 else ("infeasible, smallest violation %.3g = %.3f (1-s)" % ((f - 10)/1000, (f - 10)/1000/(1 - s)))), flush=True)
    return best
if __name__ == "__main__":
    s, n, seed, extra = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    f, y = search(s, extra, n, seed)
    R2, R3 = Rot.from_rotvec(y[:3]).as_matrix(), Rot.from_rotvec(y[3:]).as_matrix()
    if f < 10:
        v, x, tg = lp(R2, R3, s, extra, tight=True)
        if extra == "minpair":
            print("s = 1 - %.0e: largest smallest pair sum found %.4f = 1 - %.2f (1-s)^(1/4); rotation vectors %s;" % (1 - s, v, (1 - v)/(1 - s)**0.25, np.round(y, 4).tolist()))
        else:
            print("s = 1 - %.0e, extra conditions '%s': largest sum found %.4f = 3 - %.2f (1-s)^(1/4); rotation vectors %s;" % (1 - s, extra, v, (3 - v)/(1 - s)**0.25, np.round(y, 4).tolist()))
        print("  " + ", ".join("%s = %.4f" % (k, x[6 + i]) for k, i in V.items()))
        np.set_printoptions(suppress=True)
        print("  axes of K2 (columns):", np.round(R2, 4).tolist())
        print("  axes of K3 (columns):", np.round(R3, 4).tolist())
        print("  constraints with a non-zero dual value: " + "; ".join(tg))
    else:
        print("s = 1 - %.0e, extra conditions '%s': no feasible pair of rotations found; smallest violation %.3g = %.3f (1-s)"
              % (1 - s, extra, (f - 10)/1000, (f - 10)/1000/(1 - s)))
