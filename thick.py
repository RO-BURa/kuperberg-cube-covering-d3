#!/usr/bin/env python3
"""thick.py -- numerical search (section 6.8): three unit cubes (s = 1) all of whose axes make an angle of at least
beta with every coordinate axis ("thick in every direction"), minimising the uncovered boundary area of Q.
For such cubes Lemma 9 and Corollary 42 say nothing (remark after Example 64), so this measures how far the covering
at s = 1 alone is from possible.  A search, not a bound.
   usage: thick.py <cos beta> <runs>     e.g. thick.py 0.9848 8   (beta = 10 degrees; runs use 4 processes)
Constraint |R_jk| <= cos beta for every cube, entry by entry, by a penalty of weight 10.  Even seeds start the first
cube at the centre of Q, turned by 1.5 beta about a random axis; odd seeds start all three cubes at random."""
import sys, numpy as np, cma
from scipy.spatial.transform import Rotation as Rot
from multiprocessing import Pool
from exact import uncovered_area
CB = float(sys.argv[1]) if __name__ == '__main__' else 1.0
def f(x, detail=False):
    X = np.asarray(x).reshape(3, 6); R = Rot.from_rotvec(X[:, 3:]).as_matrix()
    pen = sum(np.maximum(0, np.abs(R[i]) - CB).sum() for i in range(3))
    u = uncovered_area(x, 3, 1.0)
    if detail: return u, pen, [np.abs(R[i]).max() for i in range(3)]
    return u + 10 * pen
def run(seed):
    rng = np.random.default_rng(seed)
    if seed % 2 == 0:
        ax = rng.normal(size=3); ax /= np.linalg.norm(ax)
        x0 = np.concatenate([np.r_[.5, .5, .5, ax * np.arccos(CB) * 1.5]] +
                            [np.r_[rng.uniform(0.2, 0.8, 3), Rot.random(random_state=seed * 3 + i).as_rotvec()] for i in (1, 2)])
    else:
        x0 = np.concatenate([np.r_[rng.uniform(0.2, 0.8, 3), Rot.random(random_state=seed * 3 + i).as_rotvec()] for i in range(3)])
    es = cma.CMAEvolutionStrategy(x0, 0.1, {'seed': seed + 1, 'verbose': -9, 'maxfevals': 40000, 'tolfun': 1e-13})
    es.optimize(f); xb = es.result.xbest
    return seed, es.result.fbest, f(xb, True), list(xb)
if __name__ == '__main__':
    with Pool(4) as p: res = list(p.imap_unordered(run, range(int(sys.argv[2]))))
    res.sort(key=lambda r: r[1])
    for r in res[:4]:
        u, pen, w = r[2]; print(CB, r[0], 'f %.6f unc %.6f pen %.1e' % (r[1], u, pen), ['%.4f' % a for a in w], flush=True)
    print('X', CB, res[0][0], ' '.join('%.7f' % v for v in res[0][3]))
