#!/usr/bin/env python3
"""facereach.py -- numerics for note section 6.7 (not a proof).

A unit cube with axes u_1, u_2, u_3 (columns of R) contains a finite point set S (after a translation) exactly when
the width of S in each direction u_k is at most 1. For a set S consisting of the face x = 0 of Q and extra points we
minimise the largest width over rotations R whose frame angle (smallest rotation angle to a symmetry of Q) is at least
d0, by Nelder-Mead from random starts. A minimum <= 1 means that a turned unit cube contains S; a minimum > 1 found by
the search is only evidence that none does.

    python3 facereach.py table [d0]     # the reach vectors of section 6.7 (frame angle >= d0, default 0.05)
    python3 facereach.py tradeoff [d0]  # largest reach along e01 when the reaches along e00 and e10 are both R
    python3 facereach.py gaps [d0]      # case (1) of Proposition 47 at the level of the x-edges (section 6.7): reaches of
                                        # M (from x = 0) and E (from x = 1) with Lemma 34, Lemma 50 and the trade-off
                                        # (1 + min)(1 + max) <= 2 for the edge pairs y = const and z = const; then the
                                        # best reach vector of M is tested with the width search
    python3 facereach.py paths [d0]     # case (2) of Proposition 47: unit cubes M containing 000, 010, 001 but not 011,
                                        # at any position; with q the largest height of M on e11 (0 if none), maximise
                                        # min(max(r00, r10) + max(r01, q), max(r00, r01) + max(r10, q)) and r00 + q;
                                        # then such cubes that meet e11 at (h, 1, 1)
    python3 facereach.py example        # the edge-level example of section 6.7: is there a turned cube with these reaches?
    python3 facereach.py meets [d0]     # case (2), cubes M that meet e11 in [p, q]: for each frame the largest value over
                                        # the positions with p <= q (and c_j >= s_j for some axis, the closure of "011 not
                                        # in M") is a linear programme; maximise over frames the laws r00 + q,
                                        # r10 + min(r00, q), r01 + min(r00, q), q + min(r10, r01) of section 6.7
"""
import sys
import itertools
import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Rot

G = []
for perm in itertools.permutations(range(3)):
    for sg in itertools.product((1, -1), repeat=3):
        M = np.zeros((3, 3))
        for i in range(3):
            M[i, perm[i]] = sg[i]
        if np.linalg.det(M) > 0:
            G.append(M)


def frame_angle(R):
    return min(np.linalg.norm(Rot.from_matrix(R @ g).as_rotvec()) for g in G)


F0 = [(0, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1)]


def maxwidth(rv, S):
    P = S @ Rot.from_rotvec(rv).as_matrix()
    return np.max(P.max(0) - P.min(0))


def pen(rv, S, d0):
    fa = frame_angle(Rot.from_rotvec(rv).as_matrix())
    return maxwidth(rv, S) + (10 * (d0 - fa) if fa < d0 else 0)


def best_width(S, d0, rng, tries=40, stop=None):
    best = 9
    for _ in range(tries):
        x0 = Rot.random(random_state=int(rng.integers(1 << 30))).as_rotvec()
        r = minimize(pen, x0, args=(S, d0), method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-12, maxiter=3000))
        best = min(best, r.fun)
        if stop is not None and best <= stop:
            break
    return best


EDGES = ["00", "10", "01", "11"]


def gap_slacks(v):
    """slacks of the edge-level conditions of case (1); all >= 0 means feasible"""
    r = dict(zip(EDGES, v[:4]))
    p = dict(zip(EDGES, v[4:]))
    out = []
    for R in (r, p):
        out += [2 - (1 + min(R["00"], R["10"])) * (1 + max(R["01"], R["11"])),
                2 - (1 + min(R["01"], R["11"])) * (1 + max(R["00"], R["10"])),
                2 - (1 + min(R["00"], R["01"])) * (1 + max(R["10"], R["11"])),
                2 - (1 + min(R["10"], R["11"])) * (1 + max(R["00"], R["01"])),
                1 - R["00"] - R["11"], 1 - R["10"] - R["01"]]
    b = {e: 1 - p[e] for e in EDGES}
    for i in range(4):
        for j in range(i + 1, 4):
            e, f = EDGES[i], EDGES[j]
            out.append(max(r[e], r[f]) - min(b[e], b[f]))      # the gaps (r_e, 1 - rho_e) are disjoint
    out.append(max(b["00"] - r["00"], b["11"] - r["11"]))        # pair {e00, e11} has a gap
    out.append(max(b["10"] - r["10"], b["01"] - r["01"]))        # pair {e10, e01} has a gap
    return np.array(out + list(v) + list(1 - v))


def gaps(rng, starts=500):
    best = (-9, None)
    for _ in range(starts):
        res = minimize(lambda v: -np.min(gap_slacks(np.clip(v, 0, 1))), rng.uniform(0, 1, 8), method='Nelder-Mead',
                       options=dict(xatol=1e-9, fatol=1e-12, maxiter=6000))
        if -res.fun > best[0]:
            best = (-res.fun, np.clip(res.x, 0, 1))
    v = best[1]
    S = np.array(F0 + [(v[0], 0, 0), (v[1], 1, 0), (v[2], 0, 1), (v[3], 1, 1)], float)
    print("width search for the reaches of M (frame angle >= 0.05): smallest max-width %.5f"
          % best_width(S, 0.05, rng), flush=True)
    return best[0], np.round(v[:4], 3).tolist(), np.round(v[4:], 3).tolist()


L3 = np.array([(0, 0, 0), (0, 1, 0), (0, 0, 1)], float)


def path_cube(v):
    """v = (rotation vector, 3 position parameters).  The cube with these axes (signs with alpha_k >= 0) and slabs
    lo_k <= u_k.p <= lo_k + 1, lo_k inside the interval that keeps L3 in the cube.  Returns (r00, r10, r01, p, q) with
    [p, q] = cube ∩ e11 (None, None if empty), or None if L3 does not fit."""
    R = Rot.from_rotvec(v[:3]).as_matrix()
    U = R * np.where(R[0] < 0, -1, 1)
    proj = L3 @ U
    lo_min, lo_max = proj.max(0) - 1, proj.min(0)
    if np.any(lo_min > lo_max + 1e-12):
        return None
    lo = lo_min + (lo_max - lo_min) / (1 + np.exp(-v[3:6]))
    A = U[0]
    reach = [min([1.0] + [(lo[k] + 1 - proj[i, k]) / A[k] for k in range(3) if A[k] > 1e-13]) for i in range(3)]
    c = np.array([0, 1, 1.]) @ U
    lo_h, hi_h = 0.0, 1.0
    for k in range(3):
        if A[k] > 1e-13:
            lo_h, hi_h = max(lo_h, (lo[k] - c[k]) / A[k]), min(hi_h, (lo[k] + 1 - c[k]) / A[k])
        elif not lo[k] - 1e-12 <= c[k] <= lo[k] + 1 + 1e-12:
            return reach + [None, None]
    return reach + ([lo_h, hi_h] if lo_h <= hi_h else [None, None])


def paths(rng, d0, starts=200):
    def objective(v, which):
        R = Rot.from_rotvec(v[:3]).as_matrix()
        fa = frame_angle(R)
        if fa < d0:
            return 3 + d0 - fa
        e = path_cube(v)
        if e is None:
            return 3.0
        r00, r10, r01, p, q = e
        if p is not None and p <= 1e-9:
            return 3.0                                           # contains 011
        q = 0.0 if q is None else q
        if which == 0:
            return -min(max(r00, r10) + max(r01, q), max(r00, r01) + max(r10, q))
        return -(r00 + q)
    for which, name in ((0, "largest smaller plane sum with q in place of r11:"), (1, "largest r00 + q:")):
        best = (9, None)
        for _ in range(starts):
            v0 = np.concatenate([Rot.random(random_state=int(rng.integers(1 << 30))).as_rotvec(), rng.normal(size=3) * 2])
            if objective(v0, which) >= 3:
                continue
            res = minimize(objective, v0, args=(which,), method='Nelder-Mead',
                           options=dict(xatol=1e-10, fatol=1e-12, maxiter=3000))
            if res.fun < best[0]:
                best = (res.fun, res.x)
        e = path_cube(best[1])
        print(name, "%.5f (frame angle >= %.2f) at (r00, r10, r01, p, q) = %s"
              % (-best[0], d0, [None if z is None else round(float(z), 4) for z in e]), flush=True)
    def separated(v, S):
        """largest width of S over the axes, penalised unless some axis with alpha > 0 has beta, gamma <= -0.01 (such
        an axis can separate 011 from S = {000, 010, 001, (h, 1, 1)}) and unless the frame angle is >= d0"""
        R = Rot.from_rotvec(v).as_matrix()
        U = R * np.where(R[0] < 0, -1, 1)
        P = S @ U
        neg = np.max(np.minimum(-U[1], -U[2]) * (U[0] > 1e-9))
        fa = frame_angle(R)
        return np.max(P.max(0) - P.min(0)) + (10 * (d0 - fa) if fa < d0 else 0) + (10 * (0.01 - neg) if neg < 0.01 else 0)
    for h in (0.02, 0.1, 0.3, 0.6):
        S = np.array([(0, 0, 0), (0, 1, 0), (0, 0, 1), (h, 1, 1)], float)
        best = min(minimize(separated, Rot.random(random_state=int(rng.integers(1 << 30))).as_rotvec(), args=(S,),
                            method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-12, maxiter=3000)).fun
                   for _ in range(60))
        print("cubes containing 000, 010, 001, (%.2f, 1, 1) and not 011: smallest largest width %.5f (<= 1: they exist)"
              % (h, best), flush=True)


PTS = {'00': (0, 0), '10': (1, 0), '01': (0, 1), '11': (1, 1)}
LAWS = [('r00 + q', '00', ['11']), ('r10 + min(r00, q)', '10', ['00', '11']), ('r01 + min(r00, q)', '01', ['00', '11']),
        ('q + min(r10, r01)', '11', ['10', '01'])]


def law_lp(U, x, ys):
    """Largest value of r_x + min(r_y : y in ys) over the unit cubes with the axes U (columns, alpha_k = U[0, k] >= 0)
    that contain 000, 010, 001 and meet e11, where r_11 means q = max(cube ∩ e11).  The cube is
    {c_k <= u_k.y <= c_k + 1}; every reach is a minimum of affine functions of c, and p <= q is a set of linear
    inequalities, so for each j (011 is cut off by the slab j: c_j >= s_j) this is a linear programme in (c, t1, t2)."""
    from scipy.optimize import linprog
    a, b, g = U[0], U[1], U[2]
    s = b + g
    lo_max = np.minimum(0, np.minimum(b, g))
    lo_min = np.maximum(0, np.maximum(b, g)) - 1
    if np.any(lo_min > lo_max + 1e-12):
        return None, None
    pos = [k for k in range(3) if a[k] > 1e-12]
    best = (None, None)
    for j in range(3):
        A, B = [], []
        for k in pos:
            for t, keys in ((0, [x]), (1, ys)):
                for key in keys:
                    pk = PTS[key][0] * b[k] + PTS[key][1] * g[k]
                    row = [0.0] * 5
                    row[k], row[3 + t] = -1 / a[k], 1.0
                    A.append(row)
                    B.append((1 - pk) / a[k])
            for l in pos:
                row = [0.0] * 5
                row[k] += 1 / a[k]
                row[l] -= 1 / a[l]
                A.append(row)
                B.append(s[k] / a[k] + (1 - s[l]) / a[l])
            row = [0.0] * 5
            row[k] = 1 / a[k]
            A.append(row)
            B.append(1 + s[k] / a[k])
            row = [0.0] * 5
            row[k] = -1 / a[k]
            A.append(row)
            B.append((1 - s[k]) / a[k])
        bounds = []
        for k in range(3):
            lo, hi = lo_min[k], lo_max[k]
            if k not in pos:
                lo, hi = max(lo, s[k] - 1), min(hi, s[k])
            if k == j:
                lo = max(lo, s[k])
            if lo > hi + 1e-12:
                break
            bounds.append((lo, max(lo, hi)))
        else:
            res = linprog([0, 0, 0, -1, -1], A_ub=np.array(A), b_ub=np.array(B), bounds=bounds + [(None, 1), (None, 1)],
                          method='highs')
            if res.status == 0 and (best[0] is None or -res.fun > best[0]):
                best = (-res.fun, res.x[:3])
    return best


def meets(d0, seed=1, starts=600, refine=8):
    def f(v, x, ys):
        R = Rot.from_rotvec(v).as_matrix()
        fa = frame_angle(R)
        if fa < d0:
            return 5 + d0 - fa
        val, _ = law_lp(R * np.where(R[0] < 0, -1, 1), x, ys)
        return 3.0 if val is None else -val
    V = Rot.random(starts, random_state=seed).as_rotvec()
    for name, x, ys in LAWS:
        cand = sorted((f(v, x, ys), i) for i, v in enumerate(V))[:refine]
        best = (9, None)
        for val, i in cand:
            if val < 3:
                r = minimize(f, V[i], args=(x, ys), method='Nelder-Mead',
                             options=dict(xatol=1e-9, fatol=1e-11, maxiter=1500))
                if r.fun < best[0]:
                    best = (r.fun, r.x)
        R = Rot.from_rotvec(best[1]).as_matrix()
        print("cubes meeting e11, frame angle >= %g: largest %s = %.5f (at frame angle %.4f)"
              % (d0, name, -best[0], frame_angle(R)), flush=True)


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "table"
    d0 = float(sys.argv[2]) if len(sys.argv) > 2 else (0.05 if mode == "table" else 0.02)
    rng = np.random.default_rng(3)
    if mode == "table":
        for r in [(0.9, 0.1, 0.1, 0.05), (0.9, 0.05, 0.05, 0.05), (0.8, 0.2, 0.0, 0.0), (0.6, 0.6, 0.0, 0.0),
                  (0.6, 0.0, 0.0, 0.3), (0.3, 0.7, 0.0, 0.5)]:
            r00, r10, r01, r11 = r
            S = np.array(F0 + [(r00, 0, 0), (r10, 1, 0), (r01, 0, 1), (r11, 1, 1)], float)
            print("reaches (e00, e10, e01, e11) = %s: smallest max-width %.5f" % (r, best_width(S, d0, rng)), flush=True)
    elif mode == "paths":
        paths(rng, d0)
    elif mode == "meets":
        meets(d0)
    elif mode == "example":
        S = np.array(L3.tolist() + [(0.437, 0, 0), (0.714, 1, 0), (0.157, 0, 1), (0.157, 1, 1), (0.437, 1, 1)], float)
        print("path cube with reaches (0.437, 0.714, 0.157) and M ∩ e11 = [0.157, 0.437]: smallest largest width %.5f"
              " (frame angle >= 0.02)" % best_width(S, 0.02, rng, tries=40), flush=True)
    elif mode == "gaps":
        print("largest min slack %.5f at reaches of M %s, of E %s" % gaps(rng))
    else:
        for R in (0.95, 0.9, 0.8, 0.7, 0.6):
            lo, hi = 0.0, 0.5
            for _ in range(7):
                mid = (lo + hi) / 2
                S = np.array(F0 + [(R, 0, 0), (R, 1, 0), (mid, 0, 1)], float)
                if best_width(S, d0, rng, tries=25, stop=1 + 1e-7) <= 1 + 1e-7:
                    lo = mid
                else:
                    hi = mid
            print("reaches R = %.2f along e00, e10: largest reach along e01 about %.4f, (1-R)/(1+R) = %.4f"
                  % (R, lo, (1 - R) / (1 + R)), flush=True)


if __name__ == "__main__":
    main()
