"""Numerical stress test of hand-proved lemmas in W. Long, arXiv:2612.26604 (numerical, not a proof).
For random parameters on the boundary of each conclusion (equality case) the minimal width of the point list
should be >= 1: Lemma B.1 (h + k < 1), Lemma 3 parts 2, 3 (lengths on opposite edges sum < 1), 4 (four
parallel edges), Lemma B.2 (H0 + H1 < 1) and its sharper bounds 5s/8, 9s/16.  Prints the smallest width found."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from long_widths import minw, rng
def gB1():
    h = rng.random(); return [(0,0,0),(1,1,0),(1,0,h),(0,1,1-h)]
def gP3():
    l = rng.random(); s = rng.random()*l; return [(0,0,0),(l,0,0),(s,1,1),(s+1-l,1,1)]
def gP4():
    L = rng.dirichlet([1,1,1,1]); st = rng.random(4)*(1-L); pts = []
    for (a,b),l,s in zip([(0,0),(0,1),(1,0),(1,1)],L,st): pts += [(a,b,s),(a,b,s+l)]
    return pts
def gB2():
    H = rng.random(); v0, v1 = rng.random(2); return [(0,0,0),(1,0,0),(0,1,0),(1,1,0),(0,v0,H),(1,v1,1-H)]
def gB2s():
    s = rng.random()*0.25; v0, v1 = rng.random(2); Ho = 5*s/8 if s > 1/8 else 9*s/16
    return [(0,0,0),(1,0,0),(0,1,0),(1,1,0),(0,v0,1-s),(1,v1,Ho)]
def gD():
    u = rng.random(); return [(1,0,1),(0,1,1),(u,1,0)]
n = int(sys.argv[1]) if len(sys.argv) > 1 else 60
for name, g in [('Lemma B.1', gB1), ('Lemma 3.2', gD), ('Lemma 3.3', gP3), ('Lemma 3.4', gP4),
                ('Lemma B.2', gB2), ('Lemma B.2 sharp', gB2s)]:
    w = min(minw(np.array(g(), float)) for _ in range(n))
    print('%-16s %d samples, smallest width %.7f' % (name, n, w), flush=True)
