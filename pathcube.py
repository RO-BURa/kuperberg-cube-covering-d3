#!/usr/bin/env python3
"""pathcube.py -- exact checks for Lemma 21 (note-en.md section 5.8): a cube of side s < 1 that contains B = (1,1,0) and the rectangle
   R_w = [w,1] x [0,1] x {1} has w >= min(1/20, (6/5)(1-s)^(1/4)).
   (a) Branch and bound over all rotations, in exact rational arithmetic: every rotation whose three spreads (W = 19/20, s = 1, see 5.8)
       are all <= 1 is in the regime Reg(1/10) (after a permutation of the axes, all off-diagonal entries have absolute value <= 1/10).
       Rotations are given by quaternions with one component equal to 1 and the other three in [-1,1] (four charts); boxes of these
       three coordinates are bisected until each box is either excluded (a lower bound of some spread exceeds 1) or contained in the
       regime (upper bounds of the off-diagonal entries).  All interval bounds are computed with Python fractions.
   (b) The numerical constants of the local estimate (Steps 1-6 of the proof), recomputed with fractions and rational square-root bounds.
   usage: pathcube.py"""
import itertools, time, math
from fractions import Fraction as F
W0, EPS = F(19, 20), F(1, 10)
PERMS = list(itertools.permutations(range(3)))
def imul(a, b):
    p = (a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]); return (min(p), max(p))
def isq(a):
    if a[0] >= 0: return (a[0]*a[0], a[1]*a[1])
    if a[1] <= 0: return (a[1]*a[1], a[0]*a[0])
    return (F(0), max(a[0]*a[0], a[1]*a[1]))
def iadd(*xs): return (sum(x[0] for x in xs), sum(x[1] for x in xs))
def ineg(a): return (-a[1], -a[0])
def idiv(a, n):                                  # n[0] > 0
    c = (a[0]/n[0], a[0]/n[1], a[1]/n[0], a[1]/n[1]); return (min(c), max(c))
def rotation(chart, box):
    """interval enclosure of the rotation matrix of the quaternion (w,x,y,z) with component 'chart' = 1, others in the box"""
    it = iter(box); q = [(F(1), F(1)) if i == chart else next(it) for i in range(4)]
    w, x, y, z = q; sq = [isq(t) for t in q]; n = iadd(*sq)
    R = [[None]*3 for _ in range(3)]
    for d, (i, j) in enumerate(((2, 3), (1, 3), (1, 2))):      # R_dd = 1 - 2 u/(u+v), u = q_i^2 + q_j^2, v = the other two squares
        u = iadd(sq[i], sq[j]); o = [k for k in range(4) if k not in (i, j)]; v = iadd(sq[o[0]], sq[o[1]])
        R[d][d] = (1 - 2*u[1]/(u[1] + v[0]), 1 - 2*u[0]/(u[0] + v[1]))   # u/(u+v) increases in u, decreases in v
    two = lambda a: (2*a[0], 2*a[1])
    R[0][1] = idiv(two(iadd(imul(x, y), ineg(imul(w, z)))), n); R[1][0] = idiv(two(iadd(imul(x, y), imul(w, z))), n)
    R[0][2] = idiv(two(iadd(imul(x, z), imul(w, y))), n);       R[2][0] = idiv(two(iadd(imul(x, z), ineg(imul(w, y)))), n)
    R[1][2] = idiv(two(iadd(imul(y, z), ineg(imul(w, x)))), n); R[2][1] = idiv(two(iadd(imul(y, z), imul(w, x))), n)
    return R
def spread_lower(R, k):
    """lower bound of the spread of {0, W0 a, b, W0 a + b, c} for axis k (a, b, c = column k of R)"""
    xa = (W0*R[0][k][0], W0*R[0][k][1]); yb = R[1][k]; zc = R[2][k]
    vals = [(F(0), F(0)), xa, yb, iadd(xa, yb), zc]
    return max(v[0] for v in vals) - min(v[1] for v in vals)
def in_regime(R):
    A = [[max(abs(R[i][k][0]), abs(R[i][k][1])) for k in range(3)] for i in range(3)]
    return any(all(A[j][p[i]] <= EPS for i in range(3) for j in range(3) if j != i) for p in PERMS)
def branch_and_bound():
    stack = []; N = 8
    for chart in range(4):
        for idx in itertools.product(range(N), repeat=3):
            stack.append((chart, tuple((F(-N + 2*i, N), F(-N + 2*i + 2, N)) for i in idx)))
    excl = acc = splits = 0; smallest = F(2)
    while stack:
        chart, box = stack.pop(); R = rotation(chart, box)
        if any(spread_lower(R, k) > 1 for k in range(3)): excl += 1; continue
        if in_regime(R): acc += 1; continue
        wid = [b[1] - b[0] for b in box]; d = wid.index(max(wid))
        if wid[d] < F(1, 2**20): raise SystemExit("FAILED: undecided box %s %s" % (chart, box))
        m = (box[d][0] + box[d][1])/2; smallest = min(smallest, wid[d]/2); splits += 1
        for half in ((box[d][0], m), (m, box[d][1])):
            nb = list(box); nb[d] = half; stack.append((chart, tuple(nb)))
    return excl, acc, splits, smallest
def sqrt_lo(q, digits=10):                       # rational lower bound of sqrt(q), q >= 0
    r = F(math.isqrt(int(q*10**(2*digits))), 10**digits)
    while r*r > q: r -= F(1, 10**digits)
    return r
def sqrt_hi(q, digits=10):
    r = sqrt_lo(q, digits) + F(1, 10**digits); assert r*r >= q; return r
def local_constants():
    """recompute the constants of Steps 1-6 (note 5.8) as rational bounds; returns the final constant c with w >= c (1-s)^(1/4)"""
    e, W = EPS, F(9, 10); d = sqrt_lo(1 - 2*e*e)                    # d <= sqrt(1 - 2 eps^2)
    k1 = (1 + e*e/d)/d; k2 = e/(d*d)
    B2 = 2*k1*k1*e; C2 = 1 + 2*k2*k2                                 # b1^2 + b3^2 <= B2 |a2| + C2 b3^2  (using a2^2 <= eps |a2|)
    gap = W - B2; assert gap > 0                                    # (C1): C2 b3^2 >= eta + gap |a2|
    # Step 1, case b3 >= 0: b3 + eta <= (1+eps)(B2|a2| + C2 b3^2) + (eps/d)|a2| with |a2| <= (C2/gap) b3^2, b3 <= eps
    lhs_coef = (1 + e)*(B2*C2/gap + C2) + (e/d)*C2/gap
    assert lhs_coef*e < 1, "Step 1 (b3 >= 0) fails"
    # Step 1, case b3 < 0: b1^2 + b3^2 <= (k1^2 + (e/d)^2) eps |a2| < W |a2|
    assert (k1*k1 + (e/d)**2)*e < W, "Step 1 (b3 < 0) fails"
    a2c = C2/gap                                                     # |a2| <= a2c beta^2
    assert (e/d)*a2c*e < 1, "Step 3 (sign of b3) fails"                # b3 <= (e/d) a2c b3^2 <= (e/d) a2c eps |b3|
    b1c = k1*a2c*e + k2                                              # |b1| <= b1c beta
    c2c = (e*a2c*e + 1)/d                                            # c2 <= c2c beta
    c1c = (1 + d) - c2c*c2c*e                                        # c1^2 >= c1c beta + (1+d) eta + (1+d) W a3^-
    assert c1c > 0
    lowc1 = sqrt_lo(c1c)*sqrt_lo(F(10))                              # c1 >= lowc1 * beta  (beta <= eps = 1/10)
    a3c = d - b1c*e/lowc1                                            # a3^- >= a3c c1 if a1 > 0
    assert a3c > 0 and (1 + d)*W*a3c > e, "Step 5 fails"             # would force c1 >= (1+d) W a3c > eps
    Nc = (1 - e) - b1c*b1c*e/lowc1                                   # N >= Nc c1
    assert Nc > 0
    c = Nc*sqrt_lo(c1c)/sqrt_hi(sqrt_hi(C2))                         # w >= Nc sqrt(c1c) sqrt(beta),  beta >= (eta/C2)^(1/2)
    return d, k1, k2, B2, C2, gap, a2c, b1c, c2c, c1c, Nc, c
if __name__ == "__main__":
    t0 = time.time(); excl, acc, splits, smallest = branch_and_bound()
    print("(a) branch and bound over SO(3), W = 19/20, s = 1: %d boxes excluded, %d boxes in the regime Reg(1/10), %d splits, smallest box side %s"
          % (excl, acc, splits, smallest))
    d, k1, k2, B2, C2, gap, a2c, b1c, c2c, c1c, Nc, c = local_constants()
    print("(b) constants of Steps 1-6: d >= %.5f, k1 = %.5f, k2 = %.5f, |a2| <= %.5f beta^2, |b1| <= %.5f beta, c2 <= %.5f beta, c1^2 >= %.5f beta, N >= %.5f c1"
          % (d, k1, k2, a2c, b1c, c2c, c1c, Nc))
    print("    hence in the regime: w >= %.5f (1-s)^(1/4) >= (6/5)(1-s)^(1/4)" % c); assert c >= F(6, 5)
    print("all checks of Lemma 21 pass")
