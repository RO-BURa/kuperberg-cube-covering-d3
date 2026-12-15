#!/usr/bin/env python3
"""f1proof.py -- computer checks used in the proof of F1 (Theorem 11, note-en.md section 5).
   (a) exact symbolic checks (sympy; everything is a rational function of tau = tan(theta/2), T = tan(phi/2), L = tan(lambda/2)):
       the frame (5.4) is orthogonal with determinant -1, the cofactor relations (5.3), the formulas (5.4) for p1,q1,p2,q2,
       the identity (5.5) for G_A, and the two small identities used in 5.4;
   (b) the finitely many inequalities of the one-variable lemma (5.5 of the note) in exact rational arithmetic;
   (c) a floating-point spot check of every inequality of 5.1-5.4 on random admissible frames.  (c) is only a sanity check
       of the algebra and is not part of the proof.
   usage: f1proof.py [samples for (c)]"""
import sys, math
from fractions import Fraction as F
import sympy as sp
import numpy as np

def symbolic_checks():
    tau, T, L = sp.symbols('tau T L', positive=True)
    s2 = lambda u: 2*u/(1+u**2); c2 = lambda u: (1-u**2)/(1+u**2)          # sin, cos of twice the angle
    st, ct, sf, cf, sl, cl = s2(tau), c2(tau), s2(T), c2(T), s2(L), c2(L)
    # a = sin(l) f + cos(l) g ,  b = cos(l) f - sin(l) g ,  f = (sin phi, -cos phi, 0),  g = (cos th cos phi, cos th sin phi, -sin th)
    p1 = sl*sf + cl*ct*cf;  q1 = cl*sf - sl*ct*cf
    p2 = -sl*cf + cl*ct*sf; q2 = cl*cf + sl*ct*sf
    p3 = st*cl;             q3 = st*sl
    c1 = st*cf; c2_ = st*sf; c3 = ct
    M = sp.Matrix([[p1, q1, c1], [p2, -q2, c2_], [-p3, q3, c3]])
    z = lambda e: sp.cancel(sp.together(e)) == 0
    res = {}
    res['M M^T = I'] = all(z(e) for e in (M*M.T - sp.eye(3)))
    res['det M = -1'] = z(M.det() + 1)
    cof = [p1-(q2*c3+q3*c2_), q1-(p2*c3+p3*c2_), c1-(p3*q2-p2*q3), p2-(q1*c3-q3*c1), q2-(p1*c3+p3*c1),
           c2_-(p1*q3+p3*q1), p3-(q1*c2_+q2*c1), q3-(p1*c2_-p2*c1), c3-(p1*q2+p2*q1)]
    res['cofactor relations (5.3)'] = all(z(e) for e in cof)
    sd = sf*cl - cf*sl; cd = cf*cl + sf*sl; kap = 1 - ct                      # delta = phi - lambda
    res['formulas (5.4)'] = all(z(e) for e in (p1-(cd-kap*cf*cl), q1-(sd+kap*cf*sl), p2-(sd-kap*sf*cl), q2-(cd-kap*sf*sl)))
    W1, W2, W3 = p1+q1, p2+q2, p3+q3
    GA = (1-W1)/c1 + (1-W2)/c2_ + (1-q2)/c2_ + (1-W3)/c3
    sig = cl + sl; A = sd + cd - 1
    res['identity (5.5) for G_A'] = z(GA - (1 - tau*(sig*(1+tau**2) - 2*tau)/(1-tau**2) - A/c1 - p2/c2_ + 2*(1-cd)/c2_))
    t = (T - L)/(1 + T*L)                                                     # tan(delta/2)
    res['bracket identity in 5.4'] = z(2*(1-cd)/c2_ - A/c1 - sd*(t*(2*cf+sf) - sf)/(st*sf*cf))
    res['value of the bracket at t = T'] = z(T*(2*cf+sf) - sf - sf*T*(1-T)) and z((sf/cf)*T*(1-T) - 2*T**2/(1+T))
    res['kappa/sin(theta) = tau'] = z(kap/st - tau)
    return res

def one_variable_lemma():
    Pi  = lambda t, T: 4*T*(1-t*t) - (1+t*t)*(1-T*T)       # (i)  is Pi  <= 0
    Pii = lambda t, T: 4*t*T - (1-t*t)*(1+T*T)              # (ii) is Pii <= 0
    h   = lambda t, T: (1-t)*(1+T) - 2*T*T*(1+t)            # goal h >= 0
    out = []
    t, T0 = F(1, 2), F(37, 100)
    out.append(("tau <= 1/2: Pi(1/2,37/100) > 0, h(1/2,0) > 0, h(1/2,37/100) >= 0", Pi(t, T0) > 0 and h(t, 0) > 0 and h(t, T0) >= 0))
    pts = [F(50, 100), F(55, 100), F(60, 100), F(65, 100), F(70, 100), F(75, 100), F(79, 100)]
    T0s = [F(453, 1000), F(359, 1000), F(29, 100), F(59, 250), F(19, 100), F(151, 1000)]
    for (a, b), T0 in zip(zip(pts, pts[1:]), T0s):
        out.append(("tau in [%s,%s]: Pii(%s,%s) > 0 and h(%s,%s) >= 0" % (a, b, a, T0, b, T0), Pii(a, T0) > 0 and h(b, T0) >= 0 and h(b, 0) > 0))
    t = F(79, 100)
    out.append(("tau >= 79/100: 2 tau^2 - (1-tau)(1+tau)^3 > 0 at 79/100", 2*t*t - (1-t)*(1+t)**3 > 0))
    return out

def spot_check(N, seed=1):
    rng = np.random.default_rng(seed)
    th = rng.uniform(0, np.pi/2, N); ph = rng.uniform(0, np.pi/2, N); ps = rng.uniform(0, np.pi/2, N)
    k = N//3                                                   # extra samples near the two corners where G_A -> 1
    th[:k] = rng.uniform(0, 0.05, k); ps[:k] = np.pi/2 - ph[:k] + rng.uniform(0, 0.01, k)
    th[k:2*k] = np.pi/2 - rng.uniform(0, 0.05, k); ph[k:2*k] = rng.uniform(0, 0.05, k); ps[k:2*k] = np.pi/2 - rng.uniform(0, 0.002, k)
    st, ct, sf, cf, sp_, cp = np.sin(th), np.cos(th), np.sin(ph), np.cos(ph), np.sin(ps), np.cos(ps)
    p = np.stack([sf*cp+cf*ct*sp_, -cf*cp+sf*ct*sp_, st*sp_], 1); q = np.stack([sf*sp_-cf*ct*cp, cf*sp_+sf*ct*cp, st*cp], 1)
    c = np.stack([st*cf, st*sf, ct], 1)
    ok = np.all(p >= 0, 1) & np.all(q >= 0, 1) & np.all(p+q <= 1, 1) & np.all(c > 0, 1)
    p, q, c, th, ph, ps = p[ok], q[ok], c[ok], th[ok], ph[ok], ps[ok]
    W = p + q; GA = ((1-W)/c).sum(1) + (1-q[:, 1])/c[:, 1]; GB = ((1-W)/c).sum(1) + (1-p[:, 2])/c[:, 2]
    tau = np.tan(th/2); T = np.tan(ph/2)
    half = c[:, 2] >= c[:, 1]
    # actual heights for a side s slightly below 1 (rows of the frame are the axes)
    s = 1 - 1e-9; H = np.zeros(len(p))
    rows = [np.stack([p[:, 0], q[:, 0], c[:, 0]], 1), np.stack([p[:, 1], -q[:, 1], c[:, 1]], 1), np.stack([-p[:, 2], q[:, 2], c[:, 2]], 1)]
    for X in (0, 1):
        for Y in (0, 1):
            best = np.full(len(p), np.inf)
            for r in rows:
                vals = np.stack([r[:, 0]*x + r[:, 1]*y for x in (0, 1) for y in (0, 1)], 1)
                best = np.minimum(best, (s - (r[:, 0]*X + r[:, 1]*Y - vals.min(1)))/r[:, 2])
            H += best
    return dict(frames=int(ok.sum()),
                min_c1_minus_2c2c3=float((c[:, 0]-2*c[:, 1]*c[:, 2]).min()),
                max_GA_minus_bound56=float((GA - (1 - tau*((1-tau)/(1+tau) - 2*T**2/(1+T))))[half].max()),
                max_GA_on_half=float(GA[half].max()), max_GB_on_other_half=float(GB[~half].max()),
                max_heights_minus_minGAGB=float((H - np.minimum(GA, GB)).max()))

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 600000
    allok = True
    print("(a) symbolic identities")
    for k, v in symbolic_checks().items():
        print("    %-34s %s" % (k, v)); allok &= v
    print("(b) one-variable lemma, exact rational arithmetic")
    for k, v in one_variable_lemma():
        print("    %-70s %s" % (k, v)); allok &= v
    print("(c) floating-point spot check (not part of the proof):", spot_check(N))
    print("ALL EXACT CHECKS PASSED:", allok)
