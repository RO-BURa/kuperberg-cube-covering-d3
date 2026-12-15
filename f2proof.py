#!/usr/bin/env python3
"""f2proof.py -- computer checks used in the proof of Theorem 16 (note-en.md section 5.6): a cube of side s < 1 that contains a face
   of Q stays within distance s of the plane of that face.
   (a) exact symbolic identities (sympy, rational functions of tau = tan(theta/2), T = tan(phi/2), L = tan(lambda/2), frame of 5.3):
       E := 1 + c2 q2 + c3 p3 - c1 - c2 - c3 = 2 tau N / ((1+L^2)(1+T^2)^2(1+tau^2)^2) with the polynomial N of 5.6,
       N = A L^2 + B L + C with B = 8 T^2 (1 - tau^2), and N(L = T) = tau Q with Q = (tau+1)^2 T^6 + T^2 b + (1-tau)^2;
   (b) the finitely many numerical inequalities of the proof of Lemma 17, in exact rational arithmetic;
   (c) floating-point spot checks (not part of the proof): E >= 0 on random admissible frames, and the highest point of random cubes
       of side s < 1 that contain the face z = 0 of Q.
   usage: f2proof.py [samples for (c)]"""
import sys
from fractions import Fraction as F
import sympy as sp
import numpy as np

def symbolic_checks():
    tau, T, L = sp.symbols('tau T L', positive=True)
    s2 = lambda u: 2*u/(1+u**2); c2 = lambda u: (1-u**2)/(1+u**2)
    st, ct, sf, cf, sl, cl = s2(tau), c2(tau), s2(T), c2(T), s2(L), c2(L)
    p1 = sl*sf + cl*ct*cf; q1 = cl*sf - sl*ct*cf; p2 = -sl*cf + cl*ct*sf; q2 = cl*cf + sl*ct*sf; p3 = st*cl; q3 = st*sl
    c1 = st*cf; c2_ = st*sf; c3 = ct
    E = 1 + c2_*q2 + c3*p3 - c1 - c2_ - c3
    A = T**4*tau**3 + 2*T**4*tau**2 + T**4*tau + 2*T**2*tau**3 + 2*T**2*tau**2 + 2*T**2*tau - 2*T**2 - 4*T*tau**2 - 4*T + tau**3 + tau - 2
    B = 8*T**2*(1 - tau**2)
    C = (tau**3 + tau + 2)*T**4 - 4*(tau**2 + 1)*T**3 + 2*(tau**3 - tau**2 + tau + 1)*T**2 + tau*(1 - tau)**2
    N = A*L**2 + B*L + C
    b = (3*tau**2 + 2*tau + 3)*T**2 - 16*tau*T + (3*tau**2 - 2*tau + 3)
    Q = (tau + 1)**2*T**6 + T**2*b + (1 - tau)**2
    z = lambda e: sp.cancel(sp.together(e)) == 0
    return {'E = 2 tau N / denominator': z(E - 2*tau*N/((1+L**2)*(1+T**2)**2*(1+tau**2)**2)),
            'N(L = T) = tau Q': z(N.subs(L, T) - tau*Q),
            'C = (tau^3+tau+2)T^4 + 2T^2[(tau^3-tau^2+tau+1) - 2(tau^2+1)T] + tau(1-tau)^2':
                z(C - ((tau**3+tau+2)*T**4 + 2*T**2*((tau**3-tau**2+tau+1) - 2*(tau**2+1)*T) + tau*(1-tau)**2)),
            '(tau^3-tau^2+tau+1) - (1+tau^2) = tau(1-tau)^2': z((tau**3-tau**2+tau+1) - (1+tau**2) - tau*(1-tau)**2),
            'b as a quadratic in tau: 3(1+T^2)tau^2 - (2(1-T^2)+16T)tau + 3(1+T^2)':
                z(b - (3*(1+T**2)*tau**2 - (2*(1-T**2) + 16*T)*tau + 3*(1+T**2))),
            'discriminant of b in tau = -4(2T^2-4T+1)(4T^2+16T+8)':
                z(((2*(1-T**2)+16*T)**2 - 36*(1+T**2)**2) + 4*(2*T**2-4*T+1)*(4*T**2+16*T+8))}

def exact_checks():
    Pi  = lambda t, T: 4*T*(1-t*t) - (1+t*t)*(1-T*T)       # (i)  is Pi  <= 0
    Pii = lambda t, T: 4*t*T - (1-t*t)*(1+T*T)              # (ii) is Pii <= 0
    b   = lambda t, T: (3*t*t + 2*t + 3)*T*T - 16*t*T + (3*t*t - 2*t + 3)
    def b_lower(t0, t1, T0, T1):                            # lower bound of b on [t0,t1] x [T0,T1] (0 <= t0, 0 <= T0)
        return 3*(1+T0*T0)*t0*t0 - (2*(1-T0*T0) + 16*T1)*t1 + 3*(1+T0*T0)
    out = []
    h = F(1, 2)
    out.append(("(a) T < 1/2:  Pi(1/2,1/2) > 0 and Pii(1/2,1/2) > 0", Pi(h, h) > 0 and Pii(h, h) > 0))
    T29 = F(29, 100)
    out.append(("(c) 2T^2 - 4T + 1 > 0 at T = 29/100 (hence for all T <= 29/100)", 2*T29*T29 - 4*T29 + 1 > 0))
    # (c) for 29/100 <= T <= 1/2, on T-intervals [Ta,Tb] of length 1/200:
    #     (i)  gives tau > tlo  where Pi(tlo, Ta) > 0                    (Pi decreases in tau, increases in T)
    #     (ii) gives tau < thi  where Pii(thi, Ta) > 0, Pii(thi, Tb) > 0 (Pii increases in tau, is concave in T)
    #     then either tlo >= thi (no admissible point) or b > 0 on [tlo, thi] x [Ta, Tb] (pieces of length 1/200 in tau)
    Ts = [F(58 + k, 200) for k in range(43)]                          # 0.290, 0.295, ..., 0.500
    ok_all = True; worst = None; empty = 0; boxes = 0
    for Ta, Tb in zip(Ts, Ts[1:]):
        tlo = max([F(k, 200) for k in range(0, 200) if Pi(F(k, 200), Ta) > 0] + [F(0)])
        thi = next(F(k, 200) for k in range(1, 201) if Pii(F(k, 200), Ta) > 0 and Pii(F(k, 200), Tb) > 0)
        if tlo >= thi: empty += 1; continue
        k0 = int(tlo*200); k1 = int(thi*200)
        for j in range(k0, k1):
            t0 = max(F(j, 200), tlo); t1 = min(F(j+1, 200), thi)
            lb = b_lower(t0, t1, Ta, Tb); boxes += 1; ok_all &= lb > 0
            worst = lb if worst is None or lb < worst else worst
    out.append(("(c) T in [29/100,1/2]: %d of 42 T-intervals contain no admissible point; b > 0 on the other %d boxes (smallest lower bound %.3f)"
                % (empty, boxes, float(worst)), ok_all))
    return out

def spot_checks(N=600000, seed=3):
    rng = np.random.default_rng(seed)
    th = rng.uniform(0, np.pi/2, N); ph = rng.uniform(0, np.pi/2, N); ps = rng.uniform(0, np.pi/2, N)
    k = N//3
    th[:k] = rng.uniform(0, 0.05, k); ps[:k] = np.pi/2 - ph[:k] + rng.uniform(0, 0.01, k)
    th[k:2*k] = np.pi/2 - rng.uniform(0, 0.05, k); ph[k:2*k] = rng.uniform(0, 0.05, k); ps[k:2*k] = np.pi/2 - rng.uniform(0, 0.002, k)
    st, ct, sf, cf, sp_, cp = np.sin(th), np.cos(th), np.sin(ph), np.cos(ph), np.sin(ps), np.cos(ps)
    p = np.stack([sf*cp+cf*ct*sp_, -cf*cp+sf*ct*sp_, st*sp_], 1); q = np.stack([sf*sp_-cf*ct*cp, cf*sp_+sf*ct*cp, st*cp], 1)
    c = np.stack([st*cf, st*sf, ct], 1)
    ok = np.all(p >= 0, 1) & np.all(q >= 0, 1) & np.all(p+q <= 1, 1) & np.all(c > 0, 1)
    E = 1 + c[ok, 1]*q[ok, 1] + c[ok, 2]*p[ok, 2] - c[ok].sum(1)
    # random cubes of side s containing the face z = 0, placed as high as possible: highest point = sum_k c_k (min_S u_k.x + s)
    from scipy.spatial.transform import Rotation as Rot
    worst = -1.0; cnt = 0
    for s in (0.9, 0.99, 0.999, 0.9999):
        R = Rot.random(200000, random_state=int(rng.integers(1 << 30))).as_matrix()
        U = np.transpose(R, (0, 2, 1))                                  # rows = axes
        U = U*np.where(U[:, :, 2:3] < 0, -1, 1)
        W = np.abs(U[:, :, 0]) + np.abs(U[:, :, 1]); fit = np.all(W <= s, 1)
        m = np.minimum(0, U[:, :, 0]) + np.minimum(0, U[:, :, 1])       # min over the square of u_k . x
        top = (U[:, :, 2]*(m + s)).sum(1)
        if fit.any(): worst = max(worst, float((top[fit] - s).max())); cnt += int(fit.sum())
    return dict(frames=int(ok.sum()), min_E=float(E.min()), cubes=cnt, max_of_highest_point_minus_s=worst)

if __name__ == "__main__":
    allok = True
    print("(a) symbolic identities")
    for k, v in symbolic_checks().items():
        print("    %-90s %s" % (k, v)); allok &= v
    print("(b) exact rational checks")
    for k, v in exact_checks():
        print("    %-110s %s" % (k, v)); allok &= v
    print("(c) floating-point spot checks (not part of the proof):", spot_checks(int(sys.argv[1]) if len(sys.argv) > 1 else 600000))
    print("ALL EXACT CHECKS PASSED:", allok)
