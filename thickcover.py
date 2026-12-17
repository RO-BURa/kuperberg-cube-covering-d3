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
     |t_k(p) - c'_k| <= 1/2 for the three coordinates t_k(p) = (p - o).R_k; over the box of x, t(p) lies in the box
     prod_k [t_k^lo(p), t_k^hi(p)] (interval products) and in the ball of radius 2h|p - o| about t0(p), the value at the
     midpoint (h = half the diagonal of the box: x -> (1, x)/|(1, x)| does not increase distances, and a rotation by the
     angle 2a moves a vector v by at most 2a|v|); so p in K forces c' into B_p = prod_k [t_k^lo(p) - 1/2,
     t_k^hi(p) + 1/2] and within the distance 2h|p - o| of t0(p) + [-1/2, 1/2]^3;
   - pairs (box of x, cell of c') are split until the points that pass both tests for the cell have total weight <= T;
     the first cell [-2, 2]^3 contains every c' for which K meets Q.
   usage: thickcover.py [--beta 40|35|32] [--progress]   (four cores; --progress prints the progress and the running time)"""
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
NU = None
def init(job):
    global JOB, NU; JOB = job; NU = np.sqrt((job[0]**2).sum(1)) * (1 + 1e-12)      # |p - o|, rounded up

def rot_float(x0):
    """the rotation matrix of the quaternion (1, x0)/|.| in double precision (the formulas of twoedge.rotation; each
       entry is within 1e-15 of the exact value)"""
    x, y, z = x0; n = 1 + x*x + y*y + z*z
    return np.array([[1 - 2*(y*y + z*z)/n, 2*(x*y - z)/n, 2*(x*z + y)/n],
                     [2*(x*y + z)/n, 1 - 2*(x*x + z*z)/n, 2*(y*z - x)/n],
                     [2*(x*z - y)/n, 2*(y*z + x)/n, 1 - 2*(x*x + y*y)/n]])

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
    # second enclosure: x -> (1, x)/|(1, x)| has derivative of norm <= 1, so for x in the box the quaternion is within
    # the angle h (half the diagonal) of the one at the midpoint x0, the rotation R R0^T turns by at most 2h, and the
    # vector t(p) = R^T (p - o) lies in the ball of radius 2h|p - o| about t0(p) = R0^T (p - o)
    x0 = (lo + hi) / 2; h = 0.5 * math.sqrt(float(((hi - lo)**2).sum())) * (1 + 1e-12)
    Rm = rot_float(x0)
    t0 = U @ Rm; rho = 2 * h * NU + 1e-12                               # |t0 - exact| < 1e-14
    tlo = np.maximum(tlo, t0 - rho[:, None]); thi = np.minimum(thi, t0 + rho[:, None])
    return tlo, thi, t0, rho

def work(box):
    """joint branch and bound over a box of x (rotations) and cubes of c' (cells [clo, clo + D]^3, at first [-2, 2]^3,
       which contains every c' for which K meets Q), all cells of one box of x at once: a point p can lie in K only if
       c' lies in B_p = prod_k [tlo_k(p) - 1/2, thi_k(p) + 1/2] and within the distance rho(p) of
       t0(p) + [-1/2, 1/2]^3; a cell is accepted when the points that pass both tests have total weight <= T; otherwise
       it is cut into 8 if it is wider than twice the widths of the intervals of its points, else the box of x is
       bisected (the points kept for a cell stay valid for the smaller box)"""
    U, w, cb, T = JOB
    st = dict(rot=0, region=0, beta=0, cells=0, accepted=0, worst=0.0, smallest=1.0)
    lo, hi = box; e = enclose(lo, hi, U, cb); st['rot'] += 1
    if isinstance(e, str): st[e] += 1; return ('OK', st)
    todo = [(lo, hi, e, np.full((1, 3), -2.0), np.full(1, 4.0), np.ones((1, len(w)), bool))]
    while todo:
        lo, hi, e, clo, D, mask = todo.pop()
        tlo, thi, t0, rho = e; wid = (thi - tlo).max(1)
        rc, rD, rm = [], [], []
        while len(D):
            st['cells'] += len(D)
            act = np.flatnonzero(mask.any(0)); m = mask[:, act]       # only the points still possible in some cell
            cl = clo[:, None, :]; ch = (clo + D[:, None])[:, None, :]
            ok = np.all((tlo[act][None] - 0.5 <= ch) & (thi[act][None] + 0.5 >= cl), axis=2)
            g = np.maximum(0, np.maximum((cl - 0.5) - t0[act][None], t0[act][None] - (ch + 0.5)))
            m &= ok & ((g**2).sum(2) <= (rho[act]**2)[None] * (1 + 1e-9) + 1e-18)
            mask = np.zeros_like(mask); mask[:, act] = m
            S = m @ w[act]                                       # exact: dyadic weights
            acc = S <= T
            if acc.any():
                st['accepted'] += int(acc.sum()); st['worst'] = max(st['worst'], float(S[acc].max()))
                st['smallest'] = min(st['smallest'], float(max(hi - lo)))
            keep = ~acc; clo, D, mask = clo[keep], D[keep], mask[keep]
            if not len(D): break
            width = np.where(mask, wid[None], 0).max(1)
            sp = D > 2 * width
            nsp = ~sp; rc.append(clo[nsp]); rD.append(D[nsp]); rm.append(mask[nsp])
            clo, D, mask = clo[sp], D[sp], mask[sp]
            if len(D):
                h = D / 2; off = np.array([[c >> 2 & 1, c >> 1 & 1, c & 1] for c in range(8)], float)
                clo = (clo[:, None, :] + h[:, None, None] * off[None]).reshape(-1, 3)
                D = np.repeat(h, 8); mask = np.repeat(mask, 8, axis=0)
        if not rc: continue
        clo = np.concatenate(rc); D = np.concatenate(rD); mask = np.concatenate(rm)
        if not len(D): continue
        if max(hi - lo) < 2.0**-16: return ('FAIL', lo.tolist(), hi.tolist(), clo[0].tolist(), float(D[0]))
        k = int(np.argmax(hi - lo)); m = (lo[k] + hi[k]) / 2
        h1 = hi.copy(); h1[k] = m; l2 = lo.copy(); l2[k] = m
        for a, b in ((lo, h1), (l2, hi)):
            e = enclose(a, b, U, cb); st['rot'] += 1
            if isinstance(e, str): st[e] += 1; continue
            todo.append((a, b, e, clo, D, mask))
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
          ' three of them contain at most 3T < W, and they do not cover P, let alone Q' % beta
          + (' (%.0f s)' % (time.time() - t0) if '--progress' in sys.argv else ''))

if __name__ == '__main__':
    main()
