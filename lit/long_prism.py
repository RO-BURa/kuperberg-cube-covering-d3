"""Numerical checks of the prism inequality (Theorem 5) in W. Long, arXiv:2612.26604 (numerical, not a proof).
1. The 13 templates of Appendix H.2: F(p; u, r, v, w) should not fit in a cube of side < 1.
2. Theorem 5 directly: frames of B and D, p in (0, 1/2], heights h on the four base points (D gets 1 - h);
   CMA-ES minimizes max(width_B, width_D), which should stay >= 1."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cma
from long_widths import minw, width, rng
def F(p,u,r,v,w): return np.array([(0,0,0),(p,0,0),(0,0,1),(1-p,0,1),(0,u,0),(p,r,0),(0,v,1),(1-p,w,1)],float)
T = {1:lambda X,Y,Z:(X/32+Y/2-X*Y/32,1-X/16,1-X/16,3*X/64,0), 2:lambda X,Y,Z:(X*Y/32,1-X/16,1-X/16,3*X/64,3*X/64),
 3:lambda X,Y,Z:(Y/8,15/16,15/16,X/16,1-X/8), 4:lambda X,Y,Z:(X*Y/8,X/16,0,1-3*X*Z/64,3*X*Z/32),
 5:lambda X,Y,Z:(X*Y/8,0,X/16,1-3*X*Z/64,3*X*Z/32), 6:lambda X,Y,Z:(X*Y/32,X/16,0,3*X*Z/64,1-3*X*Z/64),
 7:lambda X,Y,Z:(X*Y/32,0,X/16,3*X*Z/64,1-3*X*Z/64), 8:lambda X,Y,Z:(Y/2,1-X*Y/8,1-X*Y/8,0,5*X/16),
 9:lambda X,Y,Z:(Y/2,X*Y/8,0,1-3*X*Y/32,1-5*X/16), 10:lambda X,Y,Z:(Y/2,0,X*Y/8,1-3*X*Y/32,1-5*X/16),
 11:lambda X,Y,Z:(Y/4,1-X*Y/8,1-X*Y/8,0,5*X/8), 12:lambda X,Y,Z:(Y/4,X*Y/8,0,1-3*X*Y/32,1-5*X/8),
 13:lambda X,Y,Z:(Y/4,0,X*Y/8,1-3*X*Y/32,1-5*X/8)}
n = int(sys.argv[1]) if len(sys.argv) > 1 else 40
for k, g in T.items():
    w = min(minw(F(*g(*rng.random(3))), 10) for _ in range(n))
    print('prism template %2d: %d samples, smallest width %.7f' % (k, n, w), flush=True)
def f(z):
    p = 0.5/(1+np.exp(-z[6])); h = 1/(1+np.exp(-z[7:11]))
    base = np.array([(0,0,0),(p,0,0),(0,0,1),(1-p,0,1)],float)
    tb = base.copy(); tb[:,1] = h; td = base.copy(); td[:,1] = 1-h
    return max(width(np.vstack([base,tb]), z[0:3]), width(np.vstack([base,td]), z[3:6]))
best = 9
for run in range(16):
    sc = [1e-3,1e-2,0.1,0.5][run % 4]
    x0 = np.concatenate([rng.normal(0,sc,6), rng.normal(0,2,5)])
    es = cma.CMAEvolutionStrategy(x0, max(sc,0.05), {'verbose':-9,'maxfevals':40000,'tolfun':1e-14,'seed':int(rng.integers(1<<30))})
    es.optimize(f); best = min(best, es.result.fbest)
print('Theorem 5 search: 16 CMA-ES runs, smallest max(width_B, width_D) %.10f' % best)
