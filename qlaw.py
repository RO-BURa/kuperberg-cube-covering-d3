#!/usr/bin/env python3
"""qlaw.py -- checks for Lemma 56 (note-en.md section 4): a closed unit cube K that contains 000, 010 and 001, is not a
   translate of Q and meets the x-edge e11 = {(x, 1, 1)} satisfies the four "q-laws"
       (D2)  r00 + q < 1,   (C10)  r10 + min(r00, q) < 1,   (C01)  r01 + min(r00, q) < 1,   (C11)  q + min(r10, r01) < 1,
   where r_ab is the reach of K along the x-edge e_ab from x = 0 (ab = 00, 10, 01) and q = max{x : (x, 1, 1) in K}.
   Each law fails exactly when a finite point set (with parameters b, h) fits in K, i.e. has width <= 1 along every axis:
       D2:  000, 010, 001, (1-b, 0, 0), (b, 1, 1)                       for some b in [0, 1],
       C11: 000, 010, 001, (b, 1, 0), (b, 0, 1), (1-b, 1, 1)            for some b in [0, 1],
       C10: 000, 010, 001, (b, 0, 0), (1-b, 1, 0), (h, 1, 1)            for some 0 <= b <= h <= 1,
       C01: the same with y and z exchanged (so C01 follows from C10 by the symmetry y <-> z).
   (a) Branch and bound over all rotations (quaternion charts and outward-rounded double precision from twoedge.py) and
       over the parameter b: a box is EXCLUDED if the width conditions (lower bounds, linear in b and h) have no
       solution, ACCEPTED if it lies in the regime Reg(1/10) near the frame of Q (Step Q of the proof), bisected
       otherwise.  The jobs (law, chart) run in parallel.
   (b) The constants and the nine margins of Step Q in exact rational arithmetic (rational square-root bounds).
   (c) Every inequality of Step Q on random frames near the frame of Q (floating point), and the four laws themselves
       on random frames and positions (the slabs of K move independently, so the reaches have a closed form).
   usage: qlaw.py [--all]   (--all also runs the branch and bound for C01)"""
import itertools, math, random, sys
from fractions import Fraction as F
from multiprocessing import Pool
from twoedge import Outward, ops, rotation, in_regime
from pathcube import sqrt_lo

A = Outward()
add, neg, sub, mul, sq, div = ops(A)
dn, up = A.dn, A.up
EPS = F(1, 10)

# ---------------------------------------------------------------- (a) branch and bound
# a point is (x0, xb, xh, y, z) with x = x0 + xb*b + xh*h
LAWS = {
    'D2':  [(0, 0, 0, 0, 0), (0, 0, 0, 1, 0), (0, 0, 0, 0, 1), (1, -1, 0, 0, 0), (0, 1, 0, 1, 1)],
    'C11': [(0, 0, 0, 0, 0), (0, 0, 0, 1, 0), (0, 0, 0, 0, 1), (0, 1, 0, 1, 0), (0, 1, 0, 0, 1), (1, -1, 0, 1, 1)],
    'C10': [(0, 0, 0, 0, 0), (0, 0, 0, 1, 0), (0, 0, 0, 0, 1), (0, 1, 0, 0, 0), (1, -1, 0, 1, 0), (0, 0, 1, 1, 1)],
    'C01': [(0, 0, 0, 0, 0), (0, 0, 0, 1, 0), (0, 0, 0, 0, 1), (0, 1, 0, 0, 0), (1, -1, 0, 0, 1), (0, 0, 1, 1, 1)],
}

def scal(c, iv):                                   # c * interval for c in {-1, 0, 1} (exact)
    if c == 0: return (0.0, 0.0)
    return iv if c > 0 else (-iv[1], -iv[0])

def infeasible(pts, R, bbox):
    """True if for every rotation in the box R and every b in bbox (and h in [b, 1]) some pair of points has projection
       difference > 1 on some axis.  Necessary conditions used: L + Bb*b (+ Bh*h) <= 1 with L, Bb, Bh lower ends of the
       interval enclosures (b, h >= 0)."""
    blo, bhi = bbox
    withh = []
    for k in range(3):
        a, be, ga = R[0][k], R[1][k], R[2][k]
        for P in pts:
            for P2 in pts:
                d = [P[i] - P2[i] for i in range(5)]
                if P is P2 or not any(d): continue
                L = add(scal(d[0], a), scal(d[3], be), scal(d[4], ga))[0]
                Bb = scal(d[1], a)[0] if d[1] else 0.0
                Bh = scal(d[2], a)[0] if d[2] else 0.0
                if d[2]: withh.append((L, Bb, Bh)); continue
                if Bb > 0: bhi = min(bhi, up(up(1 - L) / Bb))
                elif Bb < 0: blo = max(blo, dn(dn(L - 1) / (-Bb)))
                elif L > 1: return True
                if blo > bhi: return True
    hlo, hhi = blo, 1.0                            # h >= b >= blo
    for (L, Bb, Bh) in withh:
        if Bb: L = dn(L + min(dn(Bb * blo), dn(Bb * bhi)))
        if Bh > 0: hhi = min(hhi, up(up(1 - L) / Bh))
        elif Bh < 0: hlo = max(hlo, dn(dn(L - 1) / (-Bh)))
        elif L > 1: return True
        if hlo > hhi: return True
    return False

def bnb_job(job, N=8, mindepth=2.0**-26, eps=float(EPS)):
    name, chart = job
    pts = LAWS[name]
    needb = any(p[1] for p in pts)
    stack = [(tuple((float(F(-N + 2*i, N)), float(F(-N + 2*i + 2, N))) for i in idx), (0.0, 1.0))
             for idx in itertools.product(range(N), repeat=3)]
    excl = acc = splits = 0; smallest = 2.0
    while stack:
        box, bb = stack.pop()
        R = rotation(A, chart, box)
        if infeasible(pts, R, bb): excl += 1; continue
        if in_regime(R, eps): acc += 1; continue
        wid = [x[1] - x[0] for x in box]; d = wid.index(max(wid))
        if needb and (bb[1] - bb[0]) > 2*wid[d]:
            m = (bb[0] + bb[1]) / 2; splits += 1
            stack.append((box, (bb[0], m))); stack.append((box, (m, bb[1]))); continue
        if wid[d] < mindepth: return (name, chart, None)
        m = (box[d][0] + box[d][1]) / 2; smallest = min(smallest, wid[d] / 2); splits += 1
        for half in ((box[d][0], m), (m, box[d][1])):
            nb = list(box); nb[d] = half; stack.append((tuple(nb), bb))
    return (name, chart, (excl, acc, splits, smallest))

# ---------------------------------------------------------------- (b) constants of Step Q
def constants(e=EPS):
    d = sqrt_lo(1 - 2*e*e)                         # o_jj >= sqrt(1 - 2 eps^2) >= d
    Crho = (2 + d) / (d*(1 + d) - e)               # |o23|, |o32| <= Crho theta^2
    lam = Crho*Crho*e*e
    kap = (1 + lam) / (1 + d)                      # delta_2, delta_3 <= kap theta^2 (delta_2 <= (s^2 + lam theta^2)/(1+d))
    Ca = (1 + Crho*e*e) / d                        # |o21|, |o31| <= Ca theta
    Cd1 = 2*Ca*Ca / (1 + d)                        # delta_1 <= Cd1 theta^2
    C1 = e*(max(Cd1, kap) + Ca*Crho) / d           # |o21 + s|, |o31 + t| <= C1 theta^2
    m = {
        'D2':      1 - kap - (C1 + Cd1)*e,
        'C11 t>0': 1 - 2*kap*e,
        'C11 t<0, s<=th/5': 1 - (C1 + Cd1)*e - (kap + (F(1, 5) + (F(1, 25) + lam)/(1 + d))/d),
        'C11 t<0, s>=th/5': 1 - (C1 + Cd1)*e - (1 + 5*lam)/(1 + d),
        'C10 t=th, s<=th/4': 1 - F(1, 4) - kap - (2*C1 + Cd1)*e,
        'C10 t=th, s>=th/4': 1 - ((1 + 4*lam)/(1 + d) + kap)*e,
        'C10 t=-th': 1 - (2*kap + Crho)*e,
        'C10 s=th': 1 - 2*kap*e,
        'C10 s=-th': 1 - kap - (C1 + Cd1)*e,
    }
    ok = d > e and d*(1 + d) - e > 0 and all(v > 0 for v in m.values())
    return ok, dict(d=d, Crho=Crho, lam=lam, kap=kap, Ca=Ca, Cd1=Cd1, C1=C1), m

# ---------------------------------------------------------------- (c) random checks
def rodrigues(w):
    th = math.sqrt(sum(x*x for x in w))
    if th == 0: return [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    k = [x/th for x in w]; c, s = math.cos(th), math.sin(th)
    K = [[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]]
    return [[(1.0 if i == j else 0.0) + s*K[i][j] + (1 - c)*sum(K[i][l]*K[l][j] for l in range(3)) for j in range(3)]
            for i in range(3)]

def x_interval(O, al, a, b):
    """{x in [0,1] : (x, a, b) in the cube with axes the columns of O and slabs [al_k, al_k + 1]} (or None)"""
    lo, hi = 0.0, 1.0
    for k in range(3):
        c = a*O[1][k] + b*O[2][k]; o = O[0][k]
        if abs(o) < 1e-15:
            if not (al[k] - 1e-12 <= c <= al[k] + 1 + 1e-12): return None
            continue
        u, v = (al[k] - c)/o, (al[k] + 1 - c)/o
        lo, hi = max(lo, min(u, v)), min(hi, max(u, v))
    return (lo, hi) if lo <= hi + 1e-12 else None

def positions(O, rng, n):
    """random slab positions with 000, 010, 001 in the cube (corners of the box of admissible positions and interior)"""
    box = []
    for k in range(3):
        v = (0.0, O[1][k], O[2][k]); box.append((max(v) - 1, min(v)))
    for _ in range(n):
        yield [lo + (hi - lo)*rng.choice((0.0, 1.0, rng.random())) for lo, hi in box]

def laws_hold(r00, r10, r01, q, tol=1e-9):
    return (r00 + q < 1 + tol and r10 + min(r00, q) < 1 + tol and r01 + min(r00, q) < 1 + tol
            and q + min(r10, r01) < 1 + tol)

def random_checks(n_local=4000, n_global=4000, seed=1):
    rng = random.Random(seed)
    _, c, _ = constants(); c = {k: float(v) for k, v in c.items()}; e = float(EPS)
    worst = {}; bad = 0; tested = 0
    def rec(name, val):
        worst[name] = max(worst.get(name, -9.0), val)
    sym = lambda O: [[O[i][j] for j in (0, 2, 1)] for i in (0, 2, 1)]       # exchange y and z
    while tested < n_local:
        th = rng.uniform(1e-3, e); ph = rng.uniform(0, 2*math.pi)
        O = rodrigues([th*th*rng.uniform(-1.5, 1.5), th*math.cos(ph), th*math.sin(ph)])
        if max(abs(O[i][j]) for i in range(3) for j in range(3) if i != j) > e: continue
        if any(abs(O[1][k] - O[2][k]) > 1 for k in range(3)): continue        # 000, 010, 001 do not fit
        tested += 1
        for P in (O, sym(O)):
            s, t = P[0][1], P[0][2]; T = max(abs(s), abs(t))
            d1, d2, d3 = 1 - P[0][0], 1 - P[1][1], 1 - P[2][2]
            rec('rho / (Crho th^2)', max(abs(P[1][2]), abs(P[2][1])) / (c['Crho']*T*T))
            rec('delta_2 / ((s^2 + lam th^2)/(1+d))', d2 / ((s*s + c['lam']*T*T)/(1 + c['d'])))
            rec('delta_1 / (Cd1 th^2)', d1 / (c['Cd1']*T*T))
            rec('|o21|, |o31| / (Ca th)', max(abs(P[1][0]), abs(P[2][0])) / (c['Ca']*T))
            rec('|o21 + s| / (C1 th^2)', abs(P[1][0] + s) / (c['C1']*T*T))
            rec('o32 >= -delta_2 (excess)', -d2 - P[2][1])
            rec('o23 <= max(0, -st + delta_2)/d (excess)', P[1][2] - max(0.0, -s*t + d2)/c['d'])
            for al in positions(P, rng, 6):
                r = {ab: x_interval(P, al, *ab) for ab in ((0, 0), (1, 0), (0, 1), (1, 1))}
                r00, r10, r01 = r[(0, 0)][1], r[(1, 0)][1], r[(0, 1)][1]
                Mp = -min(0.0, P[1][0], P[2][0])
                for (a, b), rr in r.items():
                    if rr: rec('V1 (excess)', rr[1] - (1 - Mp - a*P[1][0] - b*P[2][0] + d1))
                q = r[(1, 1)][1] if r[(1, 1)] else None
                if s > 0:
                    rec('V2 r10 (excess)', r10 - d2/s)
                    if q is not None: rec('V2 q (excess)', q - d2/s)
                if s < 0:
                    rec('V2 r00 (excess)', r00 - d2/-s); rec('V2 r01 (excess)', r01 - (d2 + P[2][1])/-s)
                if q is not None:
                    if not laws_hold(r00, r10, r01, q): bad += 1
                    m = max(r00 + q, r10 + min(r00, q), r01 + min(r00, q), q + min(r10, r01))
                    rec('(law - 1)/theta, near Q', (m - 1)/T)
    gl = 0
    for _ in range(n_global):
        u = [rng.gauss(0, 1) for _ in range(4)]; nu = math.sqrt(sum(x*x for x in u)); w, x, y, z = [v/nu for v in u]
        O = [[1 - 2*(y*y + z*z), 2*(x*y - w*z), 2*(x*z + w*y)], [2*(x*y + w*z), 1 - 2*(x*x + z*z), 2*(y*z - w*x)],
             [2*(x*z - w*y), 2*(y*z + w*x), 1 - 2*(x*x + y*y)]]
        if any(abs(O[1][k] - O[2][k]) > 1 for k in range(3)): continue
        for al in positions(O, rng, 20):
            r = [x_interval(O, al, *ab) for ab in ((0, 0), (1, 0), (0, 1), (1, 1))]
            if r[3] is None or None in r[:3]: continue
            gl += 1
            if not laws_hold(r[0][1], r[1][1], r[2][1], r[3][1]): bad += 1
    return worst, tested, gl, bad

if __name__ == "__main__":
    names = ['D2', 'C11', 'C10'] + (['C01'] if '--all' in sys.argv else [])
    with Pool() as pool:
        res = pool.map(bnb_job, [(nm, ch) for nm in names for ch in range(4)])
    oka = True
    for nm in names:
        rs = [r[2] for r in res if r[0] == nm]
        if any(r is None for r in rs): oka = False; print("(a) %s: FAILED (box below the minimal size)" % nm); continue
        ex, ac, sp = (sum(r[i] for r in rs) for i in range(3)); sm = min(r[3] for r in rs)
        print("(a) %-3s: %d boxes excluded, %d in Reg(%s), %d splits, smallest box side 2^%d"
              % (nm, ex, ac, EPS, sp, round(math.log2(sm))))
    if '--all' not in sys.argv: print("    (C01 follows from C10 by the symmetry y <-> z; qlaw.py --all also runs it)")
    okb, c, m = constants()
    print("(b) Step Q with eps = %s: d >= %.5f, C_rho <= %.5f, lambda <= %.5f, kappa <= %.5f, C_a <= %.5f, C_delta1 <= %.5f,"
          " C_1 <= %.5f" % (EPS, c['d'], c['Crho'], c['lam'], c['kap'], c['Ca'], c['Cd1'], c['C1']))
    print("    margins (all > 0): " + ", ".join("%s %.4f" % (k, v) for k, v in m.items()))
    worst, nl, ng, bad = random_checks()
    print("(c) %d frames near Q (and their y <-> z images), %d random frames with positions; largest values:" % (nl, ng))
    for k, v in sorted(worst.items()):
        if 'excess' in k: print("    %-45s %s" % (k, "<= 1e-9" if v <= 1e-9 else "%.3g" % v))
        else: print("    %-45s %.3f" % (k, v))
    okc = bad == 0 and all(v <= 1 + 1e-9 for k, v in worst.items() if '/' in k and 'law' not in k) \
        and all(v <= 1e-9 for k, v in worst.items() if 'excess' in k) and worst['(law - 1)/theta, near Q'] < 0
    print("    laws violated: %d" % bad)
    print("all checks of Lemma 56 pass:", oka and okb and okc)
