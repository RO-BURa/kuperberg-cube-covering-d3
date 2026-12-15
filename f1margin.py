#!/usr/bin/env python3
"""f1margin.py -- exact checks used in the proof of Theorem 19 (F1 with a margin of order sqrt(1-s), note-en.md section 5.7).
   Lemma 20: if tau, T in [0,1) satisfy (i) and (ii) of 5.5, then  h_k(tau,T) = (1-tau)(1+T)(1 - k(1+tau)) - 2T^2(1+tau) >= 0  for k = 4/25.
   The proof splits tau into [0,1/2], 60 intervals of length 1/400 covering [1/2,13/20], and [13/20,1).  On each of the first two kinds
   of piece it needs one exclusion  (P_i(tau_b,T0) > 0 or P_ii(tau_a,T0) > 0, hence T < T0)  and  h_k(tau_b,T0) >= 0 ; on the last piece it
   needs the polynomial n(tau) = 128 tau^2 (1 - k(1+tau)) - 25 (1-tau)(1+tau)^3 to have no root in [13/20,1] and n(1) > 0 (Sturm count, sympy).
   All checks are in exact rational arithmetic; floating point is only used to choose the candidates T0.
   usage: f1margin.py"""
import math
from fractions import Fraction as F
import sympy as sp
K = F(4, 25)
def Pi(t, T):  return 4*T*(1 - t*t) - (1 + t*t)*(1 - T*T)          # (i)  holds iff Pi <= 0
def Pii(t, T): return 4*t*T - (1 - t*t)*(1 + T*T)                  # (ii) holds iff Pii <= 0
def hk(t, T):  return (1 - t)*(1 + T)*(1 - K*(1 + t)) - 2*T*T*(1 + t)
def first_root(f, t):
    """smallest T in [0,1] with f(t,T) = 0, by bisection in floating point (only used to pick a candidate)"""
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = (lo + hi)/2
        if f(t, mid) > 0: hi = mid
        else: lo = mid
    return hi
if __name__ == "__main__":
    ok = True
    a = Pi(F(1, 2), F(37, 100)) > 0; b = hk(F(1, 2), F(37, 100))
    print("tau in [0,1/2]: P_i(1/2,37/100) > 0: %s ; h_k(1/2,37/100) = %s = %.5f" % (a, b, float(b))); ok &= a and b >= 0
    t, worst, n = F(1, 2), None, 0
    while t < F(13, 20):
        ta, tb = t, t + F(1, 400)
        T0 = F(math.ceil(min(first_root(Pi, float(tb)), first_root(Pii, float(ta)))*10**5) + 1, 10**5)
        excl = Pi(tb, T0) > 0 or Pii(ta, T0) > 0; v = hk(tb, T0)
        if not (excl and v >= 0): ok = False; print("FAILED on [%s,%s] with T0 = %s" % (ta, tb, T0))
        if worst is None or v < worst[0]: worst = (v, ta, tb, T0)
        t = tb; n += 1
    print("tau in [1/2,13/20]: %d intervals; on each T < T0 and h_k(tau_b,T0) >= 0; smallest value %.5f (interval [%s,%s], T0 = %s)"
          % (n, float(worst[0]), worst[1], worst[2], worst[3]))
    x = sp.symbols('x'); npoly = sp.Poly(sp.expand(128*x**2*(1 - sp.Rational(4, 25)*(1 + x)) - 25*(1 - x)*(1 + x)**3), x)
    r = npoly.count_roots(sp.Rational(13, 20), 1); v1 = npoly.eval(1)
    print("tau in [13/20,1): n(tau) = %s has %d roots in [13/20,1], n(1) = %s" % (npoly.as_expr(), r, v1)); ok &= (r == 0 and v1 > 0)
    print("all exact checks of Lemma 20 pass" if ok else "SOME CHECK FAILED"); raise SystemExit(0 if ok else 1)
