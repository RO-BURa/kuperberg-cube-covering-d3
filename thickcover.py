#!/usr/bin/env python3
"""thickcover.py -- Proposition 65 (note-en.md section 4): three closed unit cubes, each of whose axes makes an angle of at
   least beta with every coordinate axis, do not cover Q.
   A weight w >= 0 on a finite set P of points of the boundary of Q (configs/thick_weights_bXX.json; the points are on the
   grid of step 1/16, the weights are integers in units of 2^-20, so every sum below is exact in double precision) has
   total weight W > 3T, and every such cube K contains points of total weight at most T. The second statement is checked
   by a branch and bound over all rotations and positions:
   - the frame R of K (axes = columns) is the rotation of a quaternion (1, x1, x2, x3)/|.|; since K does not change when
     R is replaced by R h for a rotation h of the cube, x can be taken in the region |x_i| <= sqrt(2) - 1,
     |x1| + |x2| + |x3| <= 1 (the representative with the largest |q0| in its class), which is covered by boxes;
   - for a box of x the entries of R lie in intervals (outward-rounded double precision, twoedge.rotation); the box is
     discarded if some entry has |R_ij| > cos(beta) on the whole box;
   - otherwise, with o the centre of Q and c' = R^T (c - o) for the centre c of K, a point p lies in K exactly when
     |t_k(p) - c'_k| <= 1/2 for the three coordinates t_k(p) = (p - o).R_k; so p in K forces c' into the box
     B_p = prod_k [t_k^lo(p) - 1/2, t_k^hi(p) + 1/2] built from the intervals of t_k(p) over the box of x;
   - pairs (box of x, cell of c') are split until the points whose B_p meets the cell have total weight <= T; the first
     cell [-2, 2]^3 contains every c' for which K meets Q.
   usage: thickcover.py [--beta 40|35]   (four cores; see the log for the running time)"""
import json, math, sys, time
from fractions import Fraction as F
from multiprocessing import Pool
import numpy as np
from twoedge import Outward, rotation

A = Outward()
S2 = math.sqrt(2) - 1                       # float(sqrt 2) > sqrt 2, so S2 >= sqrt(2) - 1: discarding with S2 is safe
X0 = 7/16                                   # [-7/16, 7/16]^3 contains the region (7/16 > sqrt(2) - 1)
UNIT = 2.0**-20

def outside(lo, hi):
    """True if the box [lo, hi] misses the region |x_i| <= sqrt(2)-1, sum |x_i| <= 1 (exact on dyadic endpoints)"""
    m = [0.0 if lo[i] <= 0 <= hi[i] else min(abs(lo[i]), abs(hi[i])) for i in range(3)]
    return max(m) > S2 or sum(F(v) for v in m) > 1

JOB = None
def init(job):
    global JOB; JOB = job

def enclose(lo, hi, U, cb):
    """None if the box of x is discarded (outside the region, or some |R_ij| > cos(beta) on the whole box); otherwise
       intervals [tlo, thi] for the coordinates t_k(p) = (p - o).R_k of all points, for every R of the box"""
    if outside(lo, hi): return 'region'
    R = rotation(A, 0, [(lo[i], hi[i]) for i in range(3)])
    if any(min(abs(R[i][k][0]), abs(R[i][k][1])) > cb and R[i][k][0] * R[i][k][1] > 0 for i in range(3) for k in range(3)):
        return 'beta'
    Rlo = np.array([[R[i][k][0] for k in range(3)] for i in range(3)])
    Rhi = np.array([[R[i][k][1] for k in range(3)] for i in range(3)])
    P1 = U[:, :, None] * Rlo[None]; P2 = U[:, :, None] * Rhi[None]     # U = p - o is exact (sixteenths)
    tlo = np.minimum(P1, P2).sum(1) - 1e-12; thi = np.maximum(P1, P2).sum(1) + 1e-12   # covers the rounding
    return tlo, thi

def work(box):
    """joint branch and bound over a box of x (rotations) and a cube of c' (cells [clo, clo + D]^3, at first [-2, 2]^3,
       which contains every c' for which K meets Q): a point p can lie in K only if c' lies in
       B_p = prod_k [tlo_k(p) - 1/2, thi_k(p) + 1/2]; a pair is accepted when the points whose B_p meets the cell have
       total weight <= T; otherwise the cell is cut into 8 if it is wider than the boxes B_p exceed 1, else the box of x
       is bisected (the points kept are those whose B_p met the cell, which stays valid for the smaller box)"""
    U, w, cb, T = JOB
    st = dict(rot=0, region=0, beta=0, cells=0, accepted=0, worst=0.0, smallest=1.0)
    lo, hi = box; e = enclose(lo, hi, U, cb); st['rot'] += 1
    if isinstance(e, str): st[e] += 1; return ('OK', st)
    stack = [(lo, hi, e[0], e[1], np.full(3, -2.0), 4.0, np.arange(len(w)))]
    while stack:
        lo, hi, tlo, thi, clo, D, idx = stack.pop(); st['cells'] += 1
        blo = tlo[idx] - 0.5; bhi = thi[idx] + 0.5
        meet = np.all((blo <= clo + D) & (bhi >= clo), axis=1)
        idx = idx[meet]; S = float(w[idx].sum())                 # exact: dyadic weights
        if S <= T:
            st['accepted'] += 1; st['worst'] = max(st['worst'], S); st['smallest'] = min(st['smallest'], float(max(hi - lo))); continue
        width = float(np.max(bhi[meet] - blo[meet])) - 1.0
        if D > 2 * width:
            h = D / 2
            for c in range(8):
                stack.append((lo, hi, tlo, thi, clo + h * np.array([c >> 2 & 1, c >> 1 & 1, c & 1]), h, idx))
            continue
        if max(hi - lo) < 2.0**-16: return ('FAIL', lo.tolist(), hi.tolist(), clo.tolist(), D, S)
        k = int(np.argmax(hi - lo)); m = (lo[k] + hi[k]) / 2
        h1 = hi.copy(); h1[k] = m; l2 = lo.copy(); l2[k] = m
        for a, b in ((lo, h1), (l2, hi)):
            e = enclose(a, b, U, cb); st['rot'] += 1
            if isinstance(e, str): st[e] += 1; continue
            stack.append((a, b, e[0], e[1], clo, D, idx))
    return ('OK', st)

def main():
    beta = 40
    if '--beta' in sys.argv: beta = int(sys.argv[sys.argv.index('--beta') + 1])
    data = json.load(open('configs/thick_weights_b%d.json' % beta))
    P = [tuple(F(c, 16) for c in p) for p, m in data['points']]
    M = [m for p, m in data['points']]
    assert all(m > 0 for m in M) and all(all(0 <= c <= 1 for c in p) and any(c in (0, 1) for c in p) for p in P)
    W = sum(F(m) for m in M) * F(1, 2**20); T = F(data['T'], 2**20)
    print('beta = %d degrees: %d points of the boundary of Q, total weight W = %.6f, T = %.6f, W - 3T = %.6f'
          % (beta, len(P), W, T, W - 3*T))
    assert W > 3*T
    cb = math.nextafter(math.cos(math.radians(beta)), math.inf) * (1 + 1e-12)      # >= cos(beta)
    U = np.array([[float(c - F(1, 2)) for c in p] for p in P]); w = np.array(M, dtype=float) * UNIT
    n0 = 8; e = np.linspace(-X0, X0, n0 + 1)               # dyadic endpoints
    boxes = [(np.array([e[i], e[j], e[k]]), np.array([e[i+1], e[j+1], e[k+1]]))
             for i in range(n0) for j in range(n0) for k in range(n0)]
    boxes = [b for b in boxes if not outside(*b)]
    tot = dict(rot=0, region=0, beta=0, cells=0, accepted=0, worst=0.0, smallest=1.0); t0 = time.time()
    with Pool(4, initializer=init, initargs=((U, w, cb, float(T)),)) as pool:
        for done, res in enumerate(pool.imap_unordered(work, boxes), 1):
            if res[0] == 'FAIL': print('FAILED', res); sys.exit(1)
            if '--progress' in sys.argv and done % 20 == 0: print('  %d/%d initial boxes done, %.0f s' % (done, len(boxes), time.time() - t0), flush=True)
            for k in ('rot', 'region', 'beta', 'cells', 'accepted'): tot[k] += res[1][k]
            tot['worst'] = max(tot['worst'], res[1]['worst']); tot['smallest'] = min(tot['smallest'], res[1]['smallest'])
    print('branch and bound: %d initial boxes of x, %d boxes of x in all (%d outside the region, %d with an entry'
          ' |R_ij| > cos(beta)), %d pairs (box of x, cell of c\'), %d accepted (largest weight %.6f <= T, smallest accepted'
          ' box of x %.2e)' % (len(boxes), tot['rot'], tot['region'], tot['beta'], tot['cells'], tot['accepted'], tot['worst'],
                               tot['smallest']))
    print('so every closed unit cube whose axes make angles >= %d degrees with all coordinate axes contains weight <= T,'
          ' three of them contain at most 3T < W, and they do not cover P, let alone Q (%.0f s)' % (beta, time.time() - t0))

if __name__ == '__main__':
    main()
