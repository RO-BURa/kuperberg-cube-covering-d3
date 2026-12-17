#!/usr/bin/env python3
"""thickweights.py -- how the weights of configs/thick_weights_bXX.json (Proposition 65) were found; not part of the proof.
   P = the points of the boundary of Q with coordinates in {0, 1/16, 3/16, ..., 15/16, 1}. Linear programming by column
   generation: minimise sum x_K over cubes K (closed unit cubes all of whose axes make angles >= beta with every
   coordinate axis) subject to sum_{K contains p} x_K >= 1 for p in P. Columns are found by CMA-ES on a smoothed count
   of the dual weights (pricing); the dual solution is symmetrised over the 48 symmetries of Q and rounded down to
   units of 2^-20. The LP value is the fractional covering number of P by such cubes only as far as the pricing finds
   cubes, so it is an estimate, not a bound: about 3.48 for beta = 40 degrees and 3.30 for 35 (plain search).
   With --augment, each column found by CMA-ES is enlarged: the heaviest points just outside the cube are added one at a
   time as long as some admissible cube (found by Nelder-Mead) still contains all of them. The plain search misses
   cubes at the boundary |R_ij| = cos(beta): for 30 degrees its weights were wrong (thickcover.py found a cube of weight
   1.043 > T). With --augment the LP value is about 3.15 for 32 degrees and 3.08 for 30.
   usage: thickweights.py BETA [ITERATIONS] [--augment]   (writes configs/thick_weights_bBETA.json)"""
import itertools, json, sys, time, warnings
import numpy as np, cma
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation as Rot
from multiprocessing import Pool
warnings.filterwarnings('ignore')
BETA = int(sys.argv[1]) if len(sys.argv) > 1 else 40
AUGMENT = '--augment' in sys.argv
if AUGMENT: sys.argv.remove('--augment')
ITERS = int(sys.argv[2]) if len(sys.argv) > 2 else 150
CB = np.cos(np.radians(BETA))
g = [0] + [2*i + 1 for i in range(8)] + [16]
P16 = sorted({tuple(v) for ax in range(3) for a in (0, 16) for u in g for t in g
              for v in [[a if k == ax else (u if k == (ax + 1) % 3 else t) for k in range(3)]]})
P = np.array(P16) / 16; n = len(P)
def dist(y): return np.abs((P - y[:3]) @ Rot.from_rotvec(y[3:]).as_matrix()).max(1)
def pen(y): return max(0, np.abs(Rot.from_rotvec(y[3:]).as_matrix()).max() - CB)
W = None
def init(w):
    global W; W = w
def smooth(y, t): return -(W / (1 + np.exp(np.clip((dist(y) - 0.5) / t, -50, 50)))).sum() + 1000*pen(y)
def hard(y): return -(W * (dist(y) <= 0.5)).sum() + 1000*pen(y)
def price(seed):
    rng = np.random.default_rng(seed); y = np.r_[rng.uniform(.2, .8, 3), Rot.random(random_state=seed).as_rotvec()]
    for t, s0 in ((0.02, 0.1), (0.005, 0.02), (0.001, 0.02)):
        es = cma.CMAEvolutionStrategy(y, s0, {'seed': seed + 1, 'verbose': -9, 'maxfevals': 2500})
        es.optimize(lambda z: smooth(z, t)); y = es.result.xbest
    es = cma.CMAEvolutionStrategy(y, 0.003, {'seed': seed + 2, 'verbose': -9, 'maxfevals': 1500}); es.optimize(hard)
    y = es.result.xbest
    if pen(y) > 0: return -1, y
    return augment(y) if AUGMENT else (-hard(y), y)
def viol(z, S):
    R = Rot.from_rotvec(z[3:]).as_matrix()
    return max(np.abs((P[S] - z[:3]) @ R).max() - 0.5, np.abs(R).max() - CB)
def augment(y):
    # add points just outside the cube, heaviest first, while a cube still contains all of them
    from scipy.optimize import minimize
    d = dist(y); S = list(np.flatnonzero(d <= 0.5)); z = y.copy()
    cand = [i for i in np.argsort(-W) if 0.5 < d[i] <= 0.58 and W[i] > 0]
    for i in cand[:25]:
        r = minimize(viol, z, args=(S + [i],), method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-12, maxfev=3000))
        if r.fun < -1e-9: S.append(i); z = r.x
    z2 = z.copy(); return float(W[dist(z2) <= 0.5].sum()) if pen(z2) == 0 else -hard(y), z2
def main():
    t0 = time.time(); w = np.ones(n) * 3 / n; cols = []
    for it in range(ITERS):
        with Pool(4, initializer=init, initargs=(w,)) as pool: res = pool.map(price, range(1000*it, 1000*it + 16))
        res.sort(key=lambda r: -r[0])
        cols += [dist(y) <= 0.5 for v, y in res[:12] if v > 0]
        A = np.array(cols).T.astype(float)
        lp = linprog(np.ones(A.shape[1]), A_ub=-A, b_ub=-np.ones(n), bounds=(0, None), method='highs')
        if lp.status != 0: w = np.where(A.sum(1) == 0, 1.0, 0.01); continue
        w = -lp.ineqlin.marginals
        if it % 10 == 9: print(it + 1, 'columns', len(cols), 'LP value %.4f' % lp.fun, 'best column in dual units %.4f' % res[0][0], '%.0fs' % (time.time() - t0), flush=True)
    key = {p: i for i, p in enumerate(P16)}; ws = np.zeros(n)
    for perm in itertools.permutations(range(3)):
        for sg in itertools.product((1, -1), repeat=3):
            for i, p in enumerate(P16):
                q = tuple(8 + sg[k] * (p[perm[k]] - 8) for k in range(3)); ws[key[q]] += w[i] / 48
    m = np.floor(ws * 2**20).astype(int); Wu = int(m.sum())
    out = {'beta_degrees': BETA, 'note': 'thickweights.py: weights in units 2^-20 on points of the boundary of Q (coordinates in sixteenths); T in units 2^-20',
           'T': (Wu - 1) // 3, 'points': [[list(p), int(mm)] for p, mm in zip(P16, m) if mm > 0]}
    json.dump(out, open('configs/thick_weights_b%d.json' % BETA, 'w'))
    print('symmetrised and rounded: %d points with positive weight, W = %.6f' % (len(out['points']), Wu / 2**20))
if __name__ == '__main__':
    main()
