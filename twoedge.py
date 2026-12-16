#!/usr/bin/env python3
"""twoedge.py -- checks for Lemma 25 (note-en.md section 5.9): a cube of side s < 1 that contains B = (1,1,0), D = (1,0,1),
   P = (1-r,0,0) and Q = (1-r',1,1), with 0 <= r, r' <= 1, has r + r' < 1.
   The cube contains the four points exactly when, for each of its axes u = (a, b, c), the six differences satisfy
       (BD) |b - c| <= s,  (BP) |r a + b| <= s,  (DP) |r a + c| <= s,  (DQ) |r' a - b| <= s,  (BQ) |r' a - c| <= s,
       (PQ) |(r - r') a + b + c| <= s.
   (a) Branch and bound over all rotations at s = 1 (the conditions only get weaker when s grows).  Rotations are given by
       quaternions with one component equal to 1 and the other three in [-1,1] (four charts), as in pathcube.py.  A box of
       rotations is EXCLUDED when interval bounds show that, for every rotation in it, no (r, r') in [0,1]^2 satisfies all
       conditions or every solution has r + r' < 1; it is ACCEPTED when it lies in the regime Reg(3/16) (after a permutation
       of the axes, every off-diagonal entry has absolute value <= 3/16); otherwise it is bisected.  The interval arithmetic
       uses IEEE double precision with every result rounded outwards (math.nextafter), so all bounds are rigorous; the box
       corners are dyadic and exact.
   (b) The constants of the local step (Steps A and B of the proof, for rotations in Reg(3/16)), in exact rational arithmetic
       with rational square-root bounds.
   usage: twoedge.py                 (about a minute)
          twoedge.py exact 3/16      (the same branch and bound in exact rational arithmetic; about 15 minutes)"""
import itertools, math
from fractions import Fraction as F
from pathcube import sqrt_lo, sqrt_hi

INF = math.inf
PERMS = list(itertools.permutations(range(3)))

class Outward:
    """interval arithmetic in double precision, every result rounded outwards"""
    one, zero = 1.0, 0.0
    dn = staticmethod(lambda x: math.nextafter(x, -INF))
    up = staticmethod(lambda x: math.nextafter(x, INF))
    def num(self, q): return float(q)                   # only used for dyadic numbers, which are exact
class Exact:
    """interval arithmetic with Python fractions (exact)"""
    one, zero = F(1), F(0)
    dn = up = staticmethod(lambda x: x)
    def num(self, q): return F(q)

def ops(A):
    dn, up = A.dn, A.up
    def add(*xs):
        lo, hi = xs[0]
        for x in xs[1:]: lo = dn(lo + x[0]); hi = up(hi + x[1])
        return (lo, hi)
    def neg(a): return (-a[1], -a[0])
    def sub(a, b): return (dn(a[0] - b[1]), up(a[1] - b[0]))
    def mul(a, b):
        p = (a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]); return (dn(min(p)), up(max(p)))
    def sq(a):
        if a[0] >= 0: return (dn(a[0]*a[0]), up(a[1]*a[1]))
        if a[1] <= 0: return (dn(a[1]*a[1]), up(a[0]*a[0]))
        return (A.zero, up(max(a[0]*a[0], a[1]*a[1])))
    def div(n, a):                                       # a > 0 or a < 0 strictly
        assert a[0] > 0 or a[1] < 0
        q = (n[0]/a[0], n[0]/a[1], n[1]/a[0], n[1]/a[1]); return (dn(min(q)), up(max(q)))
    return add, neg, sub, mul, sq, div

def rotation(A, chart, box):
    """interval enclosure of the rotation matrix of the quaternion with component 'chart' = 1 and the others in the box;
       the axes of the cube are the columns"""
    add, neg, sub, mul, sq, div = ops(A); dn, up = A.dn, A.up
    it = iter(box); q = [(A.one, A.one) if i == chart else next(it) for i in range(4)]
    w, x, y, z = q; s2 = [sq(t) for t in q]; n = add(*s2)
    R = [[None]*3 for _ in range(3)]
    for d, (i, j) in enumerate(((2, 3), (1, 3), (1, 2))):      # R_dd = 1 - 2u/(u+v), u = q_i^2 + q_j^2, v = the other two squares
        u = add(s2[i], s2[j]); o = [k for k in range(4) if k not in (i, j)]; v = add(s2[o[0]], s2[o[1]])
        f_hi = up(2*u[1] / dn(u[1] + v[0])) if u[1] > 0 else A.zero        # u/(u+v) increases in u, decreases in v
        f_lo = dn(2*u[0] / up(u[0] + v[1])) if u[0] > 0 else A.zero
        R[d][d] = (dn(1 - f_hi), up(1 - f_lo))
    two = lambda a: (2*a[0], 2*a[1])                             # exact
    R[0][1] = div(two(sub(mul(x, y), mul(w, z))), n); R[1][0] = div(two(add(mul(x, y), mul(w, z))), n)
    R[0][2] = div(two(add(mul(x, z), mul(w, y))), n); R[2][0] = div(two(sub(mul(x, z), mul(w, y))), n)
    R[1][2] = div(two(sub(mul(y, z), mul(w, x))), n); R[2][1] = div(two(add(mul(y, z), mul(w, x))), n)
    return R

def in_regime(R, eps):
    M = [[max(abs(R[i][k][0]), abs(R[i][k][1])) for k in range(3)] for i in range(3)]
    return any(all(M[j][p[i]] <= eps for i in range(3) for j in range(3) if j != i) for p in PERMS)

def excluded(A, R):
    """True if for every rotation in the box no (r, r') in [0,1]^2 satisfies the eighteen inequalities with s = 1,
       or all solutions have r + r' < 1"""
    add, neg, sub, mul, sq, div = ops(A); dn, up = A.dn, A.up
    s = A.one; S = (s, s)
    rlo, rhi, plo, phi, dlo, dhi = A.zero, A.one, A.zero, A.one, -A.one, A.one     # r, r' = p, d = r - r'
    for k in range(3):
        a, b, c = R[0][k], R[1][k], R[2][k]
        bc = sub(b, c)
        if bc[0] > s or bc[1] < -s: return True                           # (BD)
        if a[0] > 0 or a[1] < 0:
            pos = a[0] > 0
            for u in (b, c):
                lo1 = div(sub(neg(S), u), a); hi1 = div(sub(S, u), a)    # (-s - u)/a, (s - u)/a
                if pos: rlo = max(rlo, lo1[0]); rhi = min(rhi, hi1[1])    # (BP), (DP): r a + u in [-s, s]
                else:   rlo = max(rlo, hi1[0]); rhi = min(rhi, lo1[1])
                lo2 = div(sub(u, S), a); hi2 = div(add(u, S), a)          # (u - s)/a, (u + s)/a
                if pos: plo = max(plo, lo2[0]); phi = min(phi, hi2[1])    # (DP'), (BP'): r' a - u in [-s, s]
                else:   plo = max(plo, hi2[0]); phi = min(phi, lo2[1])
            bpc = add(b, c)
            lo3 = div(sub(neg(S), bpc), a); hi3 = div(sub(S, bpc), a)     # (PP'): d a + b + c in [-s, s]
            if pos: dlo = max(dlo, lo3[0]); dhi = min(dhi, hi3[1])
            else:   dlo = max(dlo, hi3[0]); dhi = min(dhi, lo3[1])
        if rlo > rhi or plo > phi: return True
    dlo = max(dlo, dn(rlo - phi)); dhi = min(dhi, up(rhi - plo))
    if dlo > dhi: return True
    for k in range(3):                                                     # (PP') on every axis, also where a straddles 0
        val = add(mul((dlo, dhi), R[0][k]), R[1][k], R[2][k])
        if val[0] > s or val[1] < -s: return True
    # r + r' <= rhi + phi,  r + r' = 2r - (r - r') <= 2 rhi - dlo,  r + r' = 2r' + (r - r') <= 2 phi + dhi
    tmax = min(up(rhi + phi), up(2*rhi - dlo), up(2*phi + dhi))
    return tmax < 1

def branch_and_bound(A, eps, N=8, mindepth=F(1, 2**20)):
    stack = []
    for chart in range(4):
        for idx in itertools.product(range(N), repeat=3):
            stack.append((chart, tuple((A.num(F(-N + 2*i, N)), A.num(F(-N + 2*i + 2, N))) for i in idx)))
    excl = acc = splits = 0; smallest = 2; eps = A.num(eps)
    while stack:
        chart, box = stack.pop(); R = rotation(A, chart, box)
        if excluded(A, R): excl += 1; continue
        if in_regime(R, eps): acc += 1; continue
        wid = [b[1] - b[0] for b in box]; d = wid.index(max(wid))
        if wid[d] < mindepth: raise SystemExit("FAILED: undecided box %s %s" % (chart, box))
        m = (box[d][0] + box[d][1])/2; smallest = min(smallest, wid[d]/2); splits += 1
        for half in ((box[d][0], m), (m, box[d][1])):
            nb = list(box); nb[d] = half; stack.append((chart, tuple(nb)))
    return excl, acc, splits, smallest

def local_constants(e=F(3, 16)):
    """Steps A and B for rotations in Reg(e), with r >= r' and |a2| >= |a3| (see the note); returns the constants as fractions"""
    d = sqrt_lo(1 - 2*e*e)                                     # diagonal entries >= d
    assert d**3 - 3*e*e - 2*e**3 > 0                           # det > 0 after orienting the diagonal entries positively
    stepA = e/(2*d); assert 2*stepA < F(4, 5)                  # Step A: r < a2/(2 b2) <= e/(2d), so r + r' <= 2r < 4/5 < sqrt(2/3) <= s
    g_plus = (e + (e + e*e)/(1 + d))/(d - e/(1 + d)); assert d - e/(1 + d) > 0     # c2 >= 0:  c2 <= g_plus * alpha
    g_minus = e/(1 + d - e)                                                       # c2 < 0:  |c2| <= g_minus * alpha
    g = max(g_plus, g_minus)
    Fc = (1 + g*e)**2 + (1 + e*(e + g))**2                     # b1^2 + c1^2 <= Fc alpha^2
    f0 = Fc*e*e; assert f0 < 1
    kap = (1/sqrt_lo(1 - f0) - 1)/f0                           # (1-f)^(-1/2) <= 1 + kap f on [0, f0] (chord of a convex function)
    m2 = 2 - e*e*(1 + g*g)/(1 + d)                             # 1 + b2 >= m2
    bracket = d - (g + kap*Fc)*e - (1 + g*g)/m2
    assert bracket > 0, "Step B fails"
    return d, stepA, g_plus, g_minus, Fc, kap, m2, bracket

if __name__ == "__main__":
    import sys
    exact = len(sys.argv) > 1 and sys.argv[1] == "exact"
    eps = F(sys.argv[2]) if exact else F(3, 16)
    excl, acc, splits, smallest = branch_and_bound(Exact() if exact else Outward(), eps)
    print("(a) branch and bound over SO(3) at s = 1 (%s): %d boxes excluded, %d boxes in the regime Reg(%s), %d splits, smallest box side 2^%d"
          % ("exact rational arithmetic" if exact else "outward-rounded double precision", excl, acc, eps, splits, round(math.log2(smallest))))
    d, stepA, gp, gm, Fc, kap, m2, br = local_constants(eps)
    print("(b) local step in Reg(%s): d >= %.5f; Step A: r < %.5f; Step B: |c2| <= %.5f alpha (c2 >= 0), <= %.5f alpha (c2 < 0),"
          % (eps, d, stepA, gp, gm))
    print("    b1^2 + c1^2 <= %.5f alpha^2, kappa' = %.5f, 1 + b2 >= %.5f, hence r + r' <= s - %.5f alpha - (1-s)/alpha" % (Fc, kap, m2, br))
    print("all checks of Lemma 25 pass")
