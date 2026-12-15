#!/usr/bin/env python3
"""fddfam.py -- numerics only (pattern FDD, note 6.5): FDD configurations whose uncovered skeleton length tends to 0 as s -> 1.
   build: takes the pair (K2, K3) found by fddpair.py, adds a cube K1 containing the face x = 0 that reaches as far as possible into the
          parts of the x-edges left by K2 u K3, polishes the three cubes on the whole skeleton (prescribed vertices kept inside their cubes
          by a heavy penalty, all other vertices outside, so that the configuration admits no other vertex pattern) and saves
          configs/fdd_family_s<side>.json.
   check: for stored configurations prints the uncovered skeleton length, its ratio to (1-s)^(1/4), and for every cube the largest margin of
          its prescribed vertices (<= 0 means all of them lie in the cube) and the list of all vertices it contains.
   usage: fddfam.py build side [pair.npy]      fddfam.py check config.json [config.json ...]"""
import sys, numpy as np, cma
from scipy.spatial.transform import Rotation as Rot
from skel import intervals, uncovered
import conf
V = np.array([(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)], float)     # vertex index 4x+2y+z
PARTS = [[0, 1, 2, 3], [4, 7], [5, 6]]        # FDD: face x = 0 ; {100, 111} ; {101, 110}
def margins(c, s):
    R = Rot.from_rotvec(c[3:]).as_matrix(); return np.max(np.abs((V - c[:3]) @ R), axis=1) - s/2
EXACT = False
def pen(x, s, tol=1e-12, parts=PARTS):
    """prescribed vertices must be inside (margin <= -tol); with EXACT also all other vertices outside (margin >= tol), so that the
       configuration admits no other vertex pattern"""
    p = 0.0
    for i, P in enumerate(parts):
        m = margins(np.asarray(x)[6*i:6*i+6], s); Q = [j for j in range(8) if j not in P]
        p += np.maximum(0, m[P] + tol).sum() + (np.maximum(0, tol - m[Q]).sum() if EXACT else 0.0)
    return p
def stubs(pair, s):
    """for each x-edge: the point from which K2 u K3 covers the edge up to its end x = 1"""
    I = intervals(np.asarray(pair), 2, s); out = []
    for e in range(4):
        lo = 1.0
        for a, b in sorted(((I[i, e, 0], I[i, e, 1]) for i in range(2) if I[i, e, 1] > I[i, e, 0]), reverse=True):
            if b >= lo - 1e-12: lo = min(lo, a)
        out.append(lo)
    return np.array(out)
def heights(c, s):
    I = intervals(np.asarray(c), 1, s)[0, :4]; return np.where(I[:, 0] <= 1e-12, np.maximum(0, I[:, 1]), 0.0)
def polish(f, x, sigmas, fev=20000):
    cur = (f(x), x)
    for k, sg in enumerate(sigmas):
        es = cma.CMAEvolutionStrategy(cur[1], sg, dict(verbose=-9, maxfevals=fev, popsize=32, seed=k + 3, tolfun=1e-16, tolx=1e-16))
        es.optimize(f)
        if es.result.fbest < cur[0]: cur = (es.result.fbest, np.array(es.result.xbest))
    return cur[1]
def build(s, pair):
    from fddpair import evaluate
    pf = lambda y: -evaluate(np.asarray(y), s)[0].sum() + 20*(4 - evaluate(np.asarray(y), s)[1].sum()) + 1e6*pen(y, s, parts=PARTS[1:])
    ux, uf, _ = evaluate(pair, s); print("s=%g: pair from fddpair.py: union %.5f, face edges %.6f, strict penalty %.1e" % (s, ux.sum(), uf.sum(), pen(pair, s, parts=PARTS[1:])))
    pair = polish(pf, np.asarray(pair), [1e-7, 1e-6, 1e-5]); ux, uf, _ = evaluate(pair, s)
    print("   pair after enforcing the vertex conditions%s: union %.5f, face edges %.6f, strict penalty %.1e" % (" (vertex sets exactly {100,111}, {101,110})" if EXACT else "", ux.sum(), uf.sum(), pen(pair, s, parts=PARTS[1:])))
    need = stubs(pair, s); rng = np.random.default_rng(1); best = (1e9, None)
    print("s=%g: K2 u K3 cover the x-edges from %s on (sum %.4f); K1 has to reach these points" % (s, np.round(need, 4), need.sum()))
    for r in range(10):
        x0 = np.concatenate([rng.uniform(0.0, 0.6, 3), Rot.random(random_state=int(rng.integers(1 << 30))).as_rotvec()])
        f = lambda y: np.sum(np.maximum(0, need - heights(np.asarray(y), s))) + 1e4*pen(y, s, parts=PARTS[:1])
        es = cma.CMAEvolutionStrategy(x0, 0.2, dict(verbose=-9, maxfevals=30000, popsize=24, seed=int(rng.integers(1 << 30)) + 1, tolfun=1e-15, tolx=1e-14))
        es.optimize(f)
        if es.result.fbest < best[0]: best = (es.result.fbest, np.array(es.result.xbest))
    x = np.concatenate([best[1], pair]); obj = lambda y: uncovered(np.asarray(y), 3, s) + 1e6*pen(y, s)
    print("   assembled: uncovered skeleton %.5f, penalty %.1e" % (uncovered(x, 3, s), pen(x, s)))
    x = polish(obj, x, [1e-7, 1e-6, 1e-5, 1e-4]); tot, det = uncovered(x, 3, s, detail=True)
    print("   polished: uncovered skeleton %.5f = %.2f (1-s)^(1/4), per edge %s, strict penalty %.1e" % (tot, tot/(1 - s)**0.25, np.round(det, 4), pen(x, s)))
    path = "configs/fdd_family_s%g.json" % s
    conf.save(path, x, s, "fddfam.py: FDD configuration (cube 1 contains the face x = 0, cube 2 the vertices 100 and 111, cube 3 the vertices 101 and 110); uncovered skeleton length about 3.6 (1-s)^(1/4)")
    print("   saved", path)
def check(paths):
    names = ["".join(str(int(v)) for v in p) for p in V]
    for path in paths:
        x, s = conf.load(path); tot = uncovered(x, 3, s)
        print("%s: side %g, uncovered skeleton length %.5f = %.2f (1-s)^(1/4)" % (path, s, tot, tot/(1 - s)**0.25))
        for i, P in enumerate(PARTS):
            m = margins(x[6*i:6*i+6], s)
            print("   cube %d: prescribed %s, largest margin %.1e (<= 0: inside); vertices inside %s"
                  % (i + 1, [names[j] for j in P], m[P].max(), [names[j] for j in range(8) if m[j] <= 0]))
if __name__ == "__main__":
    if sys.argv[1] == "build":
        s = float(sys.argv[2]); args = sys.argv[3:]
        if args and args[0] == "exact": EXACT = True; args = args[1:]
        build(s, np.load(args[0] if args else "out/fddpair_%g.npy" % s))
    else: check(sys.argv[2:])
