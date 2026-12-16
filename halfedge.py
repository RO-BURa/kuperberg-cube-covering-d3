#!/usr/bin/env python3
"""halfedge.py -- checks for Lemma 27 (note-en.md section 5.10): a cube K of side s < 1 that contains A = (1,0,0), C = (1,1,1), the
   midpoint M = (1,1,1/2) of the edge from C to B = (1,1,0), the segment {(x,1,1) : 1 - rho <= x <= 1} of e_C and a segment
   {(x,0,1) : 1 - l <= x <= 1 - m} of the line of e_D (0 <= rho <= 1, 0 <= m <= l <= 1) has  rho + (l - m) < 1.
   The six points A, C, M, P = (1-rho,1,1), D1 = (1-l,0,1), D2 = (1-m,0,1) lie in K exactly when |u.(X - Y)| <= s for every axis u
   and every pair X, Y.  For a pair, u.(X - Y) = (sign) a F + b dy + c dz, where u = (a, b, c) and F is one of the six forms
   rho, l, m, l - rho, m - rho, l - m.
   (a) Branch and bound over all rotations at s = 1, as in twoedge.py.  For a box of rotations the axes whose first component a has
       a fixed sign give intervals for the six forms; every pair is then checked on every axis with the forms in their intervals.
       A box is EXCLUDED if this is inconsistent or bounds rho + l - m below 1, or if some axis has |a|, |c| <= DELTA on the whole box
       and max(rho, l) <= 1 - CF*DELTA (then the analytic bound (b) applies), ACCEPTED if it lies in Reg(1/8), bisected otherwise.
   (b) The constant CF of the bound "an axis within DELTA of +-e2 gives rho + l - m <= max(rho, l) + CF*DELTA when s < 1", and
   (c) the constants of the local step in Reg(1/8) (Cases I and II of the proof), in exact rational arithmetic.  EPS = 1/8, DELTA = 1/30.
   usage: halfedge.py              (outward-rounded double precision)
          halfedge.py exact        (the same branch and bound with fractions; much slower)"""
import itertools, math, sys
from fractions import Fraction as F
from pathcube import sqrt_lo, sqrt_hi
from twoedge import Outward, Exact, ops, rotation, in_regime

EPS, DELTA = F(1, 8), F(1, 30)
# pairs X - Y: (form, sign, dy, dz) with u.(X - Y) = sign*a*form + b*dy + c*dz; forms 0 rho, 1 l, 2 m, 3 l-rho, 4 m-rho, 5 l-m
PAIRS = [(0, -1, 1, 1), (0, -1, 0, 0), (0, -1, 0, F(1, 2)),        # P-A, P-C, P-M
         (1, -1, 0, 1), (1, -1, -1, 0), (1, -1, -1, F(1, 2)),       # D1-A, D1-C, D1-M
         (2, -1, 0, 1), (2, -1, -1, 0), (2, -1, -1, F(1, 2)),       # D2-A, D2-C, D2-M
         (3, -1, -1, 0), (4, -1, -1, 0), (5, 1, 0, 0)]              # D1-P, D2-P, D2-D1
FIXED = [(1, 1), (1, F(1, 2)), (0, F(1, 2))]                          # C-A, M-A, C-M

def f_constant(delta=DELTA):
    """(b): with an axis u = (a, b, c), |a|, |c| <= delta, b > 0: l <= cF*delta if a > 0, rho - m <= CF*delta if a < 0, a = 0 impossible"""
    dd = sqrt_lo(1 - 2*delta*delta); assert 5*dd - 3 > 0
    cF = 1/(5*dd - 3)
    q = 2*delta/(1 + dd); K = (q + 2)/(1 - q)                  # |c| <= K |a|
    CF = (1 + K*K)/(1 + dd)
    assert CF >= cF
    return CF

def excluded(A, R, CFd):
    add, neg, sub, mul, sq, div = ops(A); dn, up = A.dn, A.up
    s = A.one; S = (s, s); num = A.num
    lo = [A.zero, A.zero, A.zero, -A.one, -A.one, A.zero]; hi = [A.one]*6
    for k in range(3):
        a, b, c = R[0][k], R[1][k], R[2][k]
        for dy, dz in FIXED:
            v = add(mul((num(dy), num(dy)), b), mul((num(dz), num(dz)), c))
            if v[0] > s or v[1] < -s: return True
        if not (a[0] > 0 or a[1] < 0): continue
        for form, sg, dy, dz in PAIRS:
            K = add(mul((num(dy), num(dy)), b), mul((num(dz), num(dz)), c))
            sa = a if sg > 0 else neg(a)                           # sa*F + K in [-s, s]
            l1 = div(sub(neg(S), K), sa); h1 = div(sub(S, K), sa)
            if sa[0] > 0: lo[form] = max(lo[form], l1[0]); hi[form] = min(hi[form], h1[1])
            else:         lo[form] = max(lo[form], h1[0]); hi[form] = min(hi[form], l1[1])
    if any(lo[i] > hi[i] for i in range(6)): return True
    r, l, m, lr, mr, lm = range(6)                                  # rho + l - m written in six ways
    T = min(up(up(hi[r] + hi[l]) - lo[m]), up(hi[r] + hi[lm]), up(hi[l] - lo[mr]), up(up(hi[lr] + up(2*hi[r])) - lo[m]),
            up(up(up(2*hi[l]) - lo[m]) - lo[lr]), up(up(up(2*hi[lm]) - lo[lr]) + hi[m]))
    if T < 1: return True
    for k in range(3):                                              # every pair on the axes where a may vanish, forms in their intervals
        a, b, c = R[0][k], R[1][k], R[2][k]
        if a[0] > 0 or a[1] < 0: continue
        for form, sg, dy, dz in PAIRS:
            K = add(mul((num(dy), num(dy)), b), mul((num(dz), num(dz)), c))
            val = add(mul(a if sg > 0 else neg(a), (lo[form], hi[form])), K)
            if val[0] > s or val[1] < -s: return True
    d = dn(num(DELTA))                                              # 1/30 is not dyadic: round it down
    for k in range(3):                                              # an axis within DELTA of +-e2: bound (b)
        if max(abs(R[0][k][0]), abs(R[0][k][1])) <= d and max(abs(R[2][k][0]), abs(R[2][k][1])) <= d:
            if up(max(hi[r], hi[l]) + CFd) < 1: return True
    return False

def branch_and_bound(A, N=8, mindepth=F(1, 2**20)):
    CFd = f_constant()*DELTA; CFd = A.up(A.num(CFd)) if isinstance(A, Outward) else CFd   # float: round the bound up
    stack = []
    for chart in range(4):
        for idx in itertools.product(range(N), repeat=3):
            stack.append((chart, tuple((A.num(F(-N + 2*i, N)), A.num(F(-N + 2*i + 2, N))) for i in idx)))
    excl = acc = splits = 0; smallest = 2; eps = A.num(EPS)
    while stack:
        chart, box = stack.pop(); R = rotation(A, chart, box)
        if excluded(A, R, CFd): excl += 1; continue
        if in_regime(R, eps): acc += 1; continue
        wid = [x[1] - x[0] for x in box]; d = wid.index(max(wid))
        if wid[d] < mindepth: raise SystemExit("FAILED: undecided box %s %s" % (chart, box))
        mid = (box[d][0] + box[d][1])/2; smallest = min(smallest, wid[d]/2); splits += 1
        for half in ((box[d][0], mid), (mid, box[d][1])):
            nb = list(box); nb[d] = half; stack.append((chart, tuple(nb)))
    return excl, acc, splits, smallest

def local_constants(e=EPS):
    """(c): constants of Cases I and II of the local step in Reg(e); every assert is one inequality of the proof"""
    d = sqrt_lo(1 - 2*e*e); assert d**3 - 3*e*e - 2*e**3 > 0
    kap = (1/sqrt_lo(1 - 2*e*e) - 1)/(2*e*e)                        # 1/a1 <= 1 + kap f, f = b1^2 + c1^2 <= 2 e^2
    k2 = 1/(5*d - 3); assert 5*d - 3 > 0                             # Case I: x2 <= k2 a2^2, l <= k2 a2
    out = {}
    # Case I-A (a2 > 0, a3 >= 0)
    F1 = max(F(1), (1 + 2*k2*e*e)**2 + e*e)
    out["I-A"] = d - e - 2*e*kap*F1 - k2; assert out["I-A"] > 0
    # Case I-B (a2 > 0, a3 = -beta < 0)
    X = (1 + e*e*(1 + 2*k2)**2/(d*d))/(1 + d)
    out["I-B1"] = e*(X + max(F(0), 2*k2/d - 1) + k2); assert out["I-B1"] < F(4, 5)          # beta >= a2: T small
    lam = F(1, 4)
    F4 = (1 + 2*k2*lam*e*e)**2 + (e + lam)**2
    out["I-B2a"] = d - e*e*(lam + 2*k2)/d - lam*(1 + 2*k2*e*e) - kap*F4*e - k2; assert out["I-B2a"] > 0   # beta <= lam a2
    out["I-B2b"] = e*(1/(1 + d) + e*e*(1 + 2*k2)**2/(d*d*lam*(1 + d)) + 2*k2/(d*lam) - 1) + k2*e
    assert out["I-B2b"] < F(4, 5)                                                          # lam a2 < beta < a2
    # Case II (a2 = -alpha < 0)
    g, mu = F(1, 2), F(1)
    assert e/(1 + d - e) <= g                                        # c2 >= 0 implies c2 <= g alpha
    F2 = (1 + g*mu*e)**2 + (e + mu)**2
    out["II-A-i"] = d - g*mu*e - (1 + g*g)/(1 + d) - kap*F2*e; assert out["II-A-i"] > 0
    F3 = (1 + g*e)**2/mu**2 + (1 + e/mu)**2
    out["II-A-ii"] = d - ((1 + g*g)/(1 + d) + e)/mu - kap*F3*e; assert out["II-A-ii"] > 0
    out["II-A-iii"] = e*(1 + (e + g)**2/mu**2)/(1 + d) + e*(1 + g*g)/(1 + d); assert out["II-A-iii"] < F(4, 5)
    q2 = 2*e/(1 + d)
    m0 = (g*(1 - q2) - q2)/2; assert m0 > 0                           # Case II-B: m > m0
    e32 = sqrt_hi(e**3)
    out["II-B-i"] = e/(1 + d) + e32/((1 + d)*sqrt_lo(1 + d - e)); assert out["II-B-i"] < m0
    K1 = (q2 + 2)/(1 - q2); C2 = (1 + K1*K1)/(1 + d)
    qq = (d*g - e)*(1 + d - e); assert qq > 0                         # a3^2 > qq alpha
    F5 = (e + e/qq)**2 + (1 + e*e/qq)**2
    out["II-B-ii"] = d - kap*F5*e - C2*e/qq; assert out["II-B-ii"] > 0
    return d, kap, k2, m0, out

if __name__ == "__main__":
    exact = len(sys.argv) > 1 and sys.argv[1] == "exact"
    excl, acc, splits, smallest = branch_and_bound(Exact() if exact else Outward())
    print("(a) branch and bound over SO(3) at s = 1 (%s): %d boxes excluded, %d boxes in the regime Reg(1/8), %d splits, smallest box side 2^%d"
          % ("exact rational arithmetic" if exact else "outward-rounded double precision", excl, acc, splits, round(math.log2(smallest))))
    CF = f_constant()
    print("(b) an axis within 1/30 of +-e2: rho + l - m <= max(rho, l) + %.4f/30 = max(rho, l) + %.5f for s < 1" % (CF, CF*DELTA))
    d, kap, k2, m0, out = local_constants()
    print("(c) local step in Reg(1/8): d >= %.5f, kappa' = %.5f, k2 = %.5f, m0 = %.5f" % (d, kap, k2, m0))
    print("    brackets (positive) " + ", ".join("%s %.4f" % (k, v) for k, v in out.items() if k in ("I-A", "I-B2a", "II-A-i", "II-A-ii", "II-B-ii")))
    print("    small values (< 4/5) " + ", ".join("%s %.4f" % (k, v) for k, v in out.items() if k in ("I-B1", "I-B2b", "II-A-iii")) +
          "; Case II-B-i: m < %.4f < m0" % out["II-B-i"])
    print("all checks of Lemma 27 pass")
