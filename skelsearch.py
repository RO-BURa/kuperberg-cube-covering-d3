#!/usr/bin/env python3
"""skelsearch.py -- targeted search for skeleton covers of a vertex pattern (floating point; results are only claimed after
   mkcert.py + rat_skel.py).
   search: CMA on (uncovered skeleton length) + 1000 * (amount by which prescribed vertices stick out), like pat_strict.py, but the cubes
           are started near Q (tilt of order sqrt(1-s)), near a "diamond" position (turned by about 45 degrees about a coordinate axis),
           near a prism (turned by 5..85 degrees about a coordinate axis) or at random.  Stops at the first run that reaches 0.
   polish: CMA from a stored configuration for the slightly smaller side s - shrink (default 4e-6), so that the result has room at side s.
   strict: in addition every vertex outside the prescribed part of a cube must lie at least 1e-3 outside that cube (in the sup norm
           of its frame), so that the configuration admits no assignment of another type.
   usage: skelsearch.py search <pattern 0..6> <s> <runs> <seed> <out.json> [strict]
          skelsearch.py polish <pattern 0..6> <in.json> <out.json> [shrink] [strict|plain] [seed] [sigmas] [rounds]
   configs/lld_skeleton_cover_s0.9995.json:  search 5 0.9995 10 1 out/a.json  then  polish 5 out/a.json out/b.json
   configs/flv_strict_skeleton_cover_s0.9999.json:  search 1 0.9999 100 3 out/c.json strict  then
          polish 1 out/c.json out/d.json 0 strict 1 0.01,0.003,0.001 9   (a cover at side 0.9999 with an edge in a face of a cube;
          as cubes of side 99991/100000 it has room, which is how it is certified)"""
import sys, math, time, numpy as np, cma
from pat_skel import pen, fit_centre, VA
from patterns import pats, kind
from skel import uncovered
import conf
from scipy.spatial.transform import Rotation as Rot
def seed_cube(P, s, rng):
    eps = math.sqrt(1 - s); pts = VA[sorted(P)] if P else None
    for _ in range(4000):
        t = rng.choice(["Q", "D", "P", "G"], p=[0.35, 0.3, 0.2, 0.15])
        if t == "Q": R = Rot.from_rotvec(rng.normal(0, 1, 3)*rng.choice([1, 2, 4])*eps)
        elif t == "D":
            j = int(rng.integers(3)); ax = np.zeros(3); ax[j] = 1
            R = Rot.from_rotvec(rng.normal(0, 2*eps, 3))*Rot.from_rotvec(ax*math.radians(45 + rng.normal(0, 3)))
        elif t == "P":
            j = int(rng.integers(3)); ax = np.zeros(3); ax[j] = 1
            R = Rot.from_rotvec(rng.normal(0, 2*eps, 3))*Rot.from_rotvec(ax*math.radians(rng.uniform(5, 85)))
        else: R = Rot.random(random_state=int(rng.integers(1 << 30)))
        if pts is None: return np.concatenate([rng.uniform(0.2, 0.8, 3), R.as_rotvec()])
        c = fit_centre(R.as_matrix(), pts, s, rng)
        if c is not None: return np.concatenate([c, R.as_rotvec()])
    return np.concatenate([pts.mean(axis=0), Rot.random(random_state=int(rng.integers(1 << 30))).as_rotvec()])
def forb_pen(y, parts, side, margin=1e-3):
    """total amount by which vertices OUTSIDE the prescribed parts fail to be at least 'margin' outside their cube (strict patterns)"""
    X = np.asarray(y).reshape(3, 6); p = 0.0
    for i, P in enumerate(parts):
        F = sorted(set(range(8)) - set(P)); R = Rot.from_rotvec(X[i, 3:]).as_matrix()
        sl = side/2 - np.abs((VA[F] - X[i, :3]) @ R).max(axis=1)
        p += np.maximum(sl + margin, 0).sum()
    return p
def search(n, s, runs, seed, out, strict=False):
    parts = pats[n]; rng = np.random.default_rng(seed); W = 1e3
    if strict: obj = lambda y: uncovered(np.asarray(y), 3, s) + 1e3*(pen(y, parts, s) + forb_pen(y, parts, s))
    else: obj = lambda y: uncovered(np.asarray(y), 3, s) + W*pen(y, parts, s)
    best = (1e9, None); t0 = time.time()
    for r in range(runs):
        x0 = np.concatenate([seed_cube(P, s, rng) for P in parts])
        es = cma.CMAEvolutionStrategy(x0, 0.04, dict(verbose=-9, maxfevals=25000, popsize=32, seed=int(rng.integers(1 << 30)) + 1, tolfun=1e-14, tolx=1e-13))
        es.optimize(obj); xb = np.array(es.result.xbest)
        if es.result.fbest < best[0]:
            best = (es.result.fbest, xb); conf.save(out, xb, s, "skelsearch.py search, pattern %d %s" % (n, "".join(kind(p) for p in parts)))
        print("pattern %d %s run %d: U + 1000 pen = %.6f | best %.6f [%.0fs]" % (n, "".join(kind(p) for p in parts), r, es.result.fbest, best[0], time.time() - t0), flush=True)
        if best[0] < 1e-10: break
def polish(n, src, out, shrink=4e-6, strict=False, seed=3, sigmas=(0.003, 0.001, 0.0003), rounds=8):
    x0, s = conf.load(src); sb = s - shrink; parts = pats[n]
    if strict: obj = lambda y: uncovered(np.asarray(y), 3, sb) + 1e3*(pen(y, parts, sb) + forb_pen(y, parts, s))
    else: obj = lambda y: uncovered(np.asarray(y), 3, sb) + 1e3*pen(y, parts, sb)
    best = (obj(x0), x0); rng = np.random.default_rng(seed)
    for r in range(rounds):
        es = cma.CMAEvolutionStrategy(best[1], sigmas[r % len(sigmas)], dict(verbose=-9, maxfevals=30000, popsize=32, seed=int(rng.integers(1 << 30)) + 1, tolfun=1e-16, tolx=1e-15))
        es.optimize(obj)
        if es.result.fbest < best[0]: best = (es.result.fbest, np.array(es.result.xbest))
        print("polish round %d: %.3g" % (r, best[0]), flush=True)
        if best[0] == 0: break
    conf.save(out, best[1], s, "skelsearch.py polish (built at side %.7f)" % sb)
    print("uncovered at side s:", uncovered(best[1], 3, s), "; prescribed vertices outside:", pen(best[1], parts, s),
          "; other vertices not 1e-3 outside:", forb_pen(best[1], parts, s))
if __name__ == "__main__":
    a = sys.argv
    if a[1] == "search": search(int(a[2]), float(a[3]), int(a[4]), int(a[5]), a[6], strict=len(a) > 7 and a[7] == "strict")
    else: polish(int(a[2]), a[3], a[4], float(a[5]) if len(a) > 5 else 4e-6, strict=len(a) > 6 and a[6] == "strict",
                 seed=int(a[7]) if len(a) > 7 else 3, sigmas=[float(t) for t in a[8].split(",")] if len(a) > 8 else (0.003, 0.001, 0.0003),
                 rounds=int(a[9]) if len(a) > 9 else 8)
