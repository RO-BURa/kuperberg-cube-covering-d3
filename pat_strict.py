#!/usr/bin/env python3
"""pat_strict.py -- like pat_skel.py, but with a much heavier penalty for prescribed vertices outside their cube (weight 1e4 instead of 20),
   so that the best point really satisfies the vertex pattern (pen = 0 in all runs reported in logs/pat_strict_s0.9995.log).
   The value found is an upper bound for the smallest uncovered skeleton length of the pattern (searches can miss better points).
   usage: pat_strict.py <pattern 0..6> <s> <runs> <seed> [weight]"""
import sys, math, time, numpy as np, cma
from pat_skel import pen, seed_cube
from patterns import pats, kind
from skel import uncovered
import conf
if __name__ == "__main__":
    n = int(sys.argv[1]); s = float(sys.argv[2]); runs = int(sys.argv[3]); seed = int(sys.argv[4]); W = float(sys.argv[5]) if len(sys.argv) > 5 else 1e4
    parts = pats[n]; rng = np.random.default_rng(seed); eps = math.sqrt(1-s); best = (1e9, None); t0 = time.time()
    obj = lambda y: uncovered(np.asarray(y), 3, s) + W*pen(y, parts, s)
    for r in range(runs):
        sc = [seed_cube(P, s, rng) for P in parts]; x0 = np.concatenate([a for a, _ in sc])
        es = cma.CMAEvolutionStrategy(x0, 0.05, dict(verbose=-9, maxfevals=20000, popsize=32, seed=int(rng.integers(1 << 30))+1, tolfun=1e-14, tolx=1e-13))
        es.optimize(obj); xb = np.array(es.result.xbest)
        if es.result.fbest < best[0]: best = (es.result.fbest, xb)
        print("pat %d %s s=%g run %d: U=%.5f pen=%.1e | best %.5f [%.0fs]" % (n, "".join(kind(p) for p in parts), s, r, uncovered(xb, 3, s), pen(xb, parts, s), best[0], time.time()-t0), flush=True)
    xb = best[1]
    print("RESULT pat %d %s s=%g strict (weight %g): U=%.5f = %.2f sqrt(1-s), pen=%.1e" % (n, "".join(kind(p) for p in parts), s, W, uncovered(xb, 3, s), uncovered(xb, 3, s)/eps, pen(xb, parts, s)), flush=True)
