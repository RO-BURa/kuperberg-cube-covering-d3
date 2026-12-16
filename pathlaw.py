#!/usr/bin/env python3
"""pathlaw.py -- checks for Lemma 54 (note-en.md section 4): a closed unit cube K that contains 000, 010, 001, is not a
   translate of Q and does not contain 100 has  r00 + min(r10, r01) < 1,  where r_ab is its reach along the x-edge
   e_ab = {(x, a, b)} from x = 0.
   For a frame (axes u_k, signs with alpha_k = u_k.e1 >= 0, beta_k = u_k.e2, gamma_k = u_k.e3) the cube can contain the
   three points exactly when |beta_k - gamma_k| <= 1 for all k, and the largest reaches over all positions are
       x = min_k (1 - m_k)/alpha_k,  eta = min_k (1 - m_k - beta_k)/alpha_k,  zeta = min_k (1 - m_k - gamma_k)/alpha_k
   (minimum over the axes with alpha_k > 0, capped at 1), m_k = max(beta_k^-, gamma_k^-): every slab is pushed as far
   in the direction +e1 as the three points allow.  It is enough to show x + min(eta, zeta) < 1 for these reaches.
   (a) Branch and bound over all rotations (quaternion charts as in twoedge.py, outward-rounded double precision): a box
       is EXCLUDED if the three points certainly do not fit, or upper bounds give x + min(eta, zeta) < 1, or x < 1/2
       (then Lemma 34 gives min(eta, zeta) < 1/2); ACCEPTED if it lies in the regime Reg(1/10) near the frame of Q
       (Step Q of the proof) or in one of the boxes of (b) around the frames of the corner cube P000; bisected otherwise.
   (b) The local step at the frames of P000 (Step P): for every rotation q0 of a frame of P000 and every chart in which
       it lies, on the box q0 + [-DELTA, DELTA]^3 the six functions
           (1 + beta_1)/alpha_1, (1 + gamma_1)/alpha_1, (1 + beta_2)/alpha_2, (1 + gamma_3)/alpha_3      (bounds for x),
           (1 + gamma_3 - beta_3)/alpha_3 (for eta),  (1 + beta_2 - gamma_2)/alpha_2 (for zeta)
       (axes numbered by their role at P000) are smooth; their values at q0 are 1, 1, 1, 1, 0, 0 (exact), and interval
       enclosures G_f of their gradients over the box are computed by forward differentiation in interval arithmetic.
       By the mean value theorem x + min(eta, zeta) <= 1 + H(q - q0) with
           H(v) = min over the x-bounds f of max_{g in G_f} g.v  +  min(max_{g in G_eta} g.v, max_{g in G_zeta} g.v),
       a positively homogeneous function; it is checked to be negative on the surface of the cube |v|_inf = 1.
   (c) The constants of Step Q (near the frame of Q) in exact rational arithmetic, and the inequality
       a_+(1 - t)^2 + (2t/(1 + t^2))^2 > 1 for 0 < t <= 1/19 (interval arithmetic in fractions).
   usage: pathlaw.py"""
import itertools, math, sys
from fractions import Fraction as F
from twoedge import Outward, ops, rotation, in_regime
from pathcube import sqrt_lo, sqrt_hi

A = Outward()
add, neg, sub, mul, sq, div = ops(A)
dn, up = A.dn, A.up
INF = math.inf
EPS = F(1, 10)
DELTA = F(1, 1024)

# ---------------------------------------------------------------- (a) branch and bound
def imax(*ivs): return (max(i[0] for i in ivs), max(i[1] for i in ivs))
def negpart(iv): return (max(0.0, -iv[1]), max(0.0, -iv[0]))

def reach_upper(R):
    """upper bounds of x, eta, zeta over the box; None if the three points certainly do not fit"""
    xu = eu = zu = 1.0
    for k in range(3):
        a, b, c = R[0][k], R[1][k], R[2][k]
        bc = sub(b, c)
        if bc[0] > 1 or bc[1] < -1: return None
        if a[1] < 0: a, b, c = neg(a), neg(b), neg(c)
        elif not a[0] > 0: continue
        m = imax(negpart(b), negpart(c))
        for val, which in ((m, 0), (add(m, b), 1), (add(m, c), 2)):
            num = up(1 - val[0])
            ub = up(num / a[0]) if num > 0 else 0.0
            if which == 0: xu = min(xu, ub)
            elif which == 1: eu = min(eu, ub)
            else: zu = min(zu, ub)
    return xu, eu, zu

def excluded(R):
    b = reach_upper(R)
    if b is None: return True
    xu, eu, zu = b
    return xu < 0.5 or up(xu + min(eu, zu)) < 1

def in_local_box(chart, box, locals_):
    for (c, q0) in locals_:
        if c != chart: continue
        if all(q0[i] - DELTA <= F(box[i][0]) and F(box[i][1]) <= q0[i] + DELTA for i in range(3)):
            return True
    return False

def branch_and_bound(locals_, N=8, mindepth=2.0**-24):
    stack = [(c, tuple((float(F(-N + 2*i, N)), float(F(-N + 2*i + 2, N))) for i in idx))
             for c in range(4) for idx in itertools.product(range(N), repeat=3)]
    excl = accq = accp = splits = 0; smallest = 2.0; eps = float(EPS)
    while stack:
        chart, box = stack.pop()
        R = rotation(A, chart, box)
        if excluded(R): excl += 1; continue
        if in_regime(R, eps): accq += 1; continue
        if in_local_box(chart, box, locals_): accp += 1; continue
        wid = [b[1] - b[0] for b in box]; d = wid.index(max(wid))
        if wid[d] < mindepth: raise SystemExit("FAILED: undecided box %s %s" % (chart, box))
        m = (box[d][0] + box[d][1]) / 2; smallest = min(smallest, wid[d] / 2); splits += 1
        for half in ((box[d][0], m), (m, box[d][1])):
            nb = list(box); nb[d] = half; stack.append((chart, tuple(nb)))
    return excl, accq, accp, splits, smallest

# ---------------------------------------------------------------- (b) the frames of P000
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2, a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2)

def cube_group():
    out = set()
    for v in itertools.product((-1, 0, 1), repeat=4):
        nz = sum(1 for t in v if t)
        if nz in (1, 2, 4): out.add(tuple(F(t) for t in v))
    reps = {}
    for q in out:                                        # q and -q give the same rotation
        key = max(q, tuple(-t for t in q)); reps[key] = q
    assert len(reps) == 24
    return list(reps.values())

def rot_exact(q):
    w, x, y, z = q; n = w*w + x*x + y*y + z*z
    return [[1 - 2*(y*y + z*z)/n, 2*(x*y - w*z)/n, 2*(x*z + w*y)/n],
            [2*(x*y + w*z)/n, 1 - 2*(x*x + z*z)/n, 2*(y*z - w*x)/n],
            [2*(x*z - w*y)/n, 2*(y*z + w*x)/n, 1 - 2*(x*x + y*y)/n]]

ROLES = {1: (F(1, 3), F(-2, 3), F(-2, 3)), 2: (F(2, 3), F(-1, 3), F(2, 3)), 3: (F(2, 3), F(2, 3), F(-1, 3))}

def p000_frames():
    """(chart, chart coordinates of q0, roles) for every rotation of a frame of P000 and every chart in which it lies;
       roles[k] = (sign, role) of column k"""
    qP = (F(0), F(1), F(1), F(1))
    out = []
    for g in cube_group():
        q = qmul(qP, g)
        R = rot_exact(q)
        roles = []
        for k in range(3):
            col = (R[0][k], R[1][k], R[2][k]); sg = -1 if col[0] < 0 else 1
            col = tuple(sg*t for t in col)
            role = [r for r, v in ROLES.items() if v == col]
            assert len(role) == 1, col
            roles.append((sg, role[0]))
        assert sorted(r for _, r in roles) == [1, 2, 3]
        mx = max(abs(t) for t in q)
        for c in range(4):
            if abs(q[c]) == mx:
                coords = tuple(q[i]/q[c] for i in range(4) if i != c)
                out.append((c, coords, tuple(roles)))
    return out

class D:
    """value interval and gradient intervals (3 coordinates), outward rounded"""
    def __init__(self, v, g): self.v, self.g = v, g
    def __add__(self, o):
        o = o if isinstance(o, D) else D((float(o), float(o)), [(0.0, 0.0)]*3)
        return D(add(self.v, o.v), [add(a, b) for a, b in zip(self.g, o.g)])
    __radd__ = __add__
    def __neg__(self): return D(neg(self.v), [neg(a) for a in self.g])
    def __sub__(self, o): return self + (-o if isinstance(o, D) else -float(o))
    def __rsub__(self, o): return (-self) + o
    def __mul__(self, o):
        if not isinstance(o, D): o = D((float(o), float(o)), [(0.0, 0.0)]*3)
        return D(mul(self.v, o.v), [add(mul(self.v, b), mul(a, o.v)) for a, b in zip(self.g, o.g)])
    __rmul__ = __mul__
    def __truediv__(self, o):
        assert o.v[0] > 0 or o.v[1] < 0
        q = div(self.v, o.v)
        return D(q, [div(sub(a, mul(q, b)), o.v) for a, b in zip(self.g, o.g)])

def rot_dual(chart, box):
    qs = []; it = iter(range(3))
    for i in range(4):
        if i == chart: qs.append(D((1.0, 1.0), [(0.0, 0.0)]*3))
        else:
            j = next(it); g = [(0.0, 0.0)]*3; g[j] = (1.0, 1.0)
            qs.append(D(box[j], g))
    w, x, y, z = qs; n = w*w + x*x + y*y + z*z
    return [[1 - 2*(y*y + z*z)/n, 2*(x*y - w*z)/n, 2*(x*z + w*y)/n],
            [2*(x*y + w*z)/n, 1 - 2*(x*x + z*z)/n, 2*(y*z - w*x)/n],
            [2*(x*z - w*y)/n, 2*(y*z + w*x)/n, 1 - 2*(x*x + y*y)/n]]

def local_functions(R, roles, exact=False):
    """the six bounding functions; R is a matrix of D (or of fractions if exact)"""
    col = {}
    for k, (sg, role) in enumerate(roles):
        col[role] = tuple(R[i][k] * sg for i in range(3))
    (a1, b1, c1), (a2, b2, c2), (a3, b3, c3) = col[1], col[2], col[3]
    xs = [(1 + b1)/a1, (1 + c1)/a1, (1 + b2)/a2, (1 + c3)/a3]
    eta = (1 + c3 - b3)/a3
    zeta = (1 + b2 - c2)/a2
    return xs, eta, zeta

def M(G, v):                                            # max over g in G of g.v
    return sum(max(g[0]*vi, g[1]*vi) for g, vi in zip(G, v))

def H_upper(Gx, Ge, Gz, corners):
    mx = [max(M(G, v) for v in corners) for G in Gx]
    return min(mx) + min(max(M(Ge, v) for v in corners), max(M(Gz, v) for v in corners))

def check_H_negative(Gx, Ge, Gz, depth=12):
    """H(v) < 0 on the surface |v|_inf = 1; the functions M are convex, so their maxima on a square are at its corners"""
    worst = -INF; squares = 0
    for axis in range(3):
        for s in (-1.0, 1.0):
            stack = [((-1.0, 1.0), (-1.0, 1.0), 0)]
            while stack:
                (u0, u1), (w0, w1), lev = stack.pop()
                o = [i for i in range(3) if i != axis]
                corners = []
                for uu in (u0, u1):
                    for ww in (w0, w1):
                        v = [0.0]*3; v[axis] = s; v[o[0]] = uu; v[o[1]] = ww; corners.append(v)
                h = H_upper(Gx, Ge, Gz, corners)
                if h < 0: squares += 1; worst = max(worst, h); continue
                if lev >= depth: return False, h, squares
                um, wm = (u0 + u1)/2, (w0 + w1)/2
                for a in ((u0, um), (um, u1)):
                    for b in ((w0, wm), (wm, w1)):
                        stack.append((a, b, lev + 1))
    return True, worst, squares

def part_b():
    frames = p000_frames()
    ok = True; worst = -INF; total = 0
    for chart, q0, roles in frames:
        # exact values at q0
        q = [F(1) if i == chart else None for i in range(4)]; it = iter(q0)
        q = [F(1) if i == chart else next(it) for i in range(4)]
        xs, eta, zeta = local_functions(rot_exact(q), roles, exact=True)
        ok &= all(v == 1 for v in xs) and eta == 0 and zeta == 0
        box = tuple((dn(float(c - DELTA)), up(float(c + DELTA))) for c in q0)   # contains q0 + [-DELTA, DELTA]^3
        assert all(F(box[i][0]) <= q0[i] - DELTA and F(box[i][1]) >= q0[i] + DELTA for i in range(3))
        R = rot_dual(chart, box)
        for k, (sg, role) in enumerate(roles):                           # alpha_k keeps its sign on the box
            a = R[0][k].v if sg > 0 else neg(R[0][k].v)
            ok &= a[0] > 0
        xs, eta, zeta = local_functions(R, roles)
        good, h, sqs = check_H_negative([f.g for f in xs], eta.g, zeta.g)
        ok &= good; worst = max(worst, h); total += sqs
    return ok, len(frames), worst, total, [(c, q0) for c, q0, _ in frames]

# ---------------------------------------------------------------- (c) Step Q
def part_c():
    """the constants of Step Q (note-en.md, proof of Lemma 54) for eps = 1/10, in fractions with rational square-root bounds"""
    e = EPS
    d = sqrt_lo(1 - 2*e*e)                    # |beta_2|, |gamma_3|, alpha_1 >= d
    kap = 1/(1 + d - e)                       # a mixed near-axis: |minor entry| <= kap * alpha^2
    c1 = 2/(1 + d - 2*e)                      # Q1: alpha_2 < c1 gamma_2^2
    ok = kap*c1*c1*e**3 < 1 and d*d/(c1*e*e) > e
    c2 = 2*c1*kap*kap/(d*d*(1 - 2*c1*e**3/(d*d)))   # Q1: alpha_2 < c2 alpha_3^4
    ok &= 1 - 2*c1*e**3/(d*d) > 0
    # Q1: |gamma_1| <= gA alpha_3, |beta_1| <= bA alpha_3, so beta_1^2 + gamma_1^2 <= GA alpha_3^2 and 1/alpha_1 <= 1 + hA alpha_3^2
    gA = (1 + c2*e**4)/d
    bA = (c2*e**3 + kap*e*e)/d
    GA = gA*gA + bA*bA; uA = GA*e*e
    hA = GA*(1/sqrt_lo(1 - uA) - 1)/uA        # (1 - u)^(-1/2) <= 1 + (u/u0)((1 - u0)^(-1/2) - 1) for 0 <= u <= u0 (convexity)
    marginA = d - (1 + kap*kap*e*e)/(1 + d) - hA*e - c2*e**4/(d*d)
    # Q3, s_1 not in Q4: x + t <= 1 - alpha * marginB (alpha = alpha_2 or alpha_3)
    gB = kap*e*e*(1 + 1/d)/d
    bB = (1 + kap*e**3/d)/d
    GB = gB*gB + bB*bB; uB = GB*e*e
    hB = GB*(1/sqrt_lo(1 - uB) - 1)/uB
    marginB = d - kap*e**3/d - (1 + kap*kap*e*e)/(1 + d) - hB*e
    # Q3, s_1 in Q4: t <= t1 (from alpha_2 >= 2t/(1+t^2) and alpha_2 <= eps), and alpha_-(x) < d for x >= 1 - t1
    t1 = (1 - sqrt_lo(1 - e*e))/e             # upper bound of the root of 2t/(1+t^2) = eps in (0, 1)
    x0 = 1 - t1
    am_hi = (2 - sqrt_lo(2*x0*x0 - 1))/(1 + 2*x0*x0)     # alpha_-(x) = (2x - sqrt(2x^2-1))/(1+2x^2) <= am_hi for x in [x0, 1]
    ok &= t1 <= F(1, 19) and am_hi < d and marginA > 0 and marginB > 0
    return ok, dict(d=d, kappa=kap, c1=c1, c2=c2, marginA=marginA, marginB=marginB, t1=t1, am=am_hi)

def threshold_check(tmax=F(1, 19), pieces=200):
    """a_+(x)^2 + tau(t)^2 > 1 for 0 < t <= tmax, x = 1 - t, a_+ = (2x + sqrt(2x^2-1))/(1+2x^2), tau = 2t/(1+t^2);
       with u = sqrt(1 - 4t + 2t^2) = sqrt(2x^2 - 1) this is F(t)/t^2 > 0 for
       F(t)/t^2 = 4/(1+t^2)^2 - (6 - 8t + 4t^2)(1 + 2x^2 + 2x + u)/((1 - 2t + 2t^2 + u)(1 + 2x^2)^2),
       checked with interval arithmetic in fractions on [0, tmax] (every factor is monotone or bounded piecewise)"""
    worst = None
    for i in range(pieces):
        t0, t1 = tmax*i/pieces, tmax*(i + 1)/pieces
        x0, x1 = 1 - t1, 1 - t0
        ulo, uhi = sqrt_lo(1 - 4*t1 + 2*t1*t1), sqrt_hi(1 - 4*t0 + 2*t0*t0)   # 1 - 4t + 2t^2 decreases on [0, 1]
        first_lo = 4/(1 + t1*t1)**2
        num_hi = (6 - 8*t0 + 4*t1*t1)*(1 + 2*x1*x1 + 2*x1 + uhi)
        den_lo = (1 - 2*t1 + 2*t0*t0 + ulo)*(1 + 2*x0*x0)**2
        val = first_lo - num_hi/den_lo
        worst = val if worst is None else min(worst, val)
    return worst

if __name__ == "__main__":
    okb, nfr, hworst, sqs, locs = part_b()
    print("(b) %d (chart, rotation) pairs at the frames of P000; values 1,1,1,1,0,0 at q0 and alpha_k > 0 on the boxes of"
          " half-width %s; H < 0 on |v|_inf = 1 (%d squares, largest upper bound %.4f): %s" % (nfr, DELTA, sqs, hworst, okb))
    excl, accq, accp, splits, smallest = branch_and_bound(locs)
    print("(a) branch and bound over SO(3): %d boxes excluded, %d in Reg(%s), %d in the boxes of (b), %d splits, smallest box side 2^%d"
          % (excl, accq, EPS, accp, splits, round(math.log2(smallest))))
    okc, c = part_c()
    tw = threshold_check()
    print("(c) Step Q with eps = %s: d >= %.5f, kappa <= %.5f, c1 <= %.5f, c2 <= %.5f; margins %.5f and %.5f (> 0); t1 <= %.5f,"
          " alpha_- <= %.4f < d; min of F(t)/t^2 on (0, 1/19]: %.4f (> 0)"
          % (EPS, c['d'], c['kappa'], c['c1'], c['c2'], c['marginA'], c['marginB'], c['t1'], c['am'], tw))
    ok = okb and okc and tw > 0
    print("all checks of Lemma 54 pass:", ok)
