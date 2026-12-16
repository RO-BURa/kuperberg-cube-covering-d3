#!/usr/bin/env python3
"""cornerlaw.py -- checks for Lemma 51 (corner law), Corollary 52 (plane-sum law) and Proposition 53 (note-en.md, section 4).
   A closed unit cube K with axes u_k (signs chosen so that alpha_k = u_k.e1 >= 0, beta_k = u_k.e2, gamma_k = u_k.e3) contains
   the face F = {x = 0} of Q exactly when |beta_k| + |gamma_k| <= 1 for all k, and then the largest reach along the x-edge
   e_ab = {(x, a, b)} over all positions of K is
       r_ab = min(1, min over k with alpha_k > 0 of (1 - [beta_k^+ if a = 1 else beta_k^-] - [gamma_k^+ if b = 1 else gamma_k^-]) / alpha_k)
   (each slab of K is pushed as far in the direction +e1 as F allows; the three slabs move independently).
   (a) exact: the two numerical facts used in the proof of Lemma 51,
       p(t) = 2 - 3t - 2t^2 + 2t^3 > 0 on [0, 1/2]   and   sqrt((sqrt 2 - 1)/2) < 1/2;
   (b) random frames (fixed seed; uniform, near the frame of Q, prisms and tilted prisms): the reach formula against direct
       membership tests, every step of the proof of Lemma 51 at all four corners (through the eight symmetries of F), the corner
       law itself and the plane-sum law of Corollary 52; also the largest values of the (unproved) product laws of 6.7;
   (c) the combinatorial core of Proposition 53 on random reach vectors: if both cubes satisfy the plane-sum law, the four gaps
       on adjacent x-edges are never pairwise disjoint.
   usage: cornerlaw.py"""
import itertools
import numpy as np
from fractions import Fraction as Fr
from scipy.spatial.transform import Rotation as Rot

CORNERS = [(0, 0), (1, 0), (0, 1), (1, 1)]                      # r vector order: r00, r10, r01, r11
NB = {0: (1, 2), 1: (0, 3), 2: (0, 3), 3: (1, 2)}               # neighbours of a corner in the square F

def flip(R):
    return R * np.where(R[0] < 0, -1.0, 1.0)

def fits(R):
    U = flip(R)
    return bool(np.all(np.abs(U[1]) + np.abs(U[2]) <= 1 + 1e-12))

def reaches(R):
    U = flip(R); al, be, ga = U
    out = []
    for a, b in CORNERS:
        num = 1 - (np.maximum(be, 0) if a else np.maximum(-be, 0)) - (np.maximum(ga, 0) if b else np.maximum(-ga, 0))
        q = [num[k] / al[k] for k in range(3) if al[k] > 1e-14]
        out.append(min([1.0] + q))
    return np.array(out)

def membership_check(R, r):
    """build K in the maximal position and test the points (r_ab, a, b) and (r_ab + 1e-7, a, b)"""
    U = flip(R)
    Fp = np.array([[0, a, b] for a, b in CORNERS], float)
    lo = (Fp @ U).min(0)
    inside = lambda p, tol: bool(np.all(p @ U >= lo - tol) and np.all(p @ U <= lo + 1 + tol))
    ok = all(inside(f, 1e-9) for f in Fp)
    for (a, b), x in zip(CORNERS, r):
        ok &= inside(np.array([x, a, b]), 1e-9)
        if x < 1 - 1e-5: ok &= not inside(np.array([x + 1e-6, a, b]), 0.0)
    return ok

def frame_angle(R):
    """angle between the frame R and the nearest frame of Q"""
    best = np.pi
    for perm in itertools.permutations(range(3)):
        for sg in itertools.product((-1, 1), repeat=3):
            P = np.zeros((3, 3))
            for i, j in enumerate(perm): P[j, i] = sg[i]
            if np.linalg.det(P) < 0: continue
            best = min(best, float(np.arccos(np.clip((np.trace(P.T @ R) - 1) / 2, -1, 1))))
    return best

def symmetries():
    """the eight symmetries of the square F, as matrices acting on (x, y, z) that fix e1"""
    out = []
    for swap in (False, True):
        for sy, sz in itertools.product((1, -1), repeat=2):
            M = np.diag([1.0, sy, sz])
            if swap: M = M[[0, 2, 1]]
            out.append(M)
    return out

def steps_at_00(R, stats):
    """the proof of Lemma 51 at the corner 00, run on the maximal reaches (which satisfy the corner law, so the proof's
       contradiction hypothesis x + min(y, z) >= 1 is never met; we check that every implication used holds)"""
    r = reaches(R); x, y, z = r[0], r[1], r[2]; t = min(y, z)
    U = flip(R); al, be, ga = U
    if np.any(al < 1e-9):                                          # Case 1: an axis is +-e2 or +-e3, a prism
        k = int(np.argmin(al)); j = 1 if abs(be[k]) > 0.5 else 2
        assert abs(abs(U[j, k]) - 1) < 1e-9
        assert abs(x - (y if j == 1 else z)) < 1e-9                # r00 = r10 (axis e2) or r00 = r01 (axis e3)
        stats["prism"] += 1; return
    mm = [k for k in range(3) if be[k] <= 0 and ga[k] <= 0]
    for k in range(3):                                             # the thresholds of Case 2
        if be[k] <= 0 and ga[k] <= 0:
            assert al[k] >= 2 * x / (1 + x * x) - 1e-9
        elif t < 0.5:                                              # (+,-), (-,+), (+,+): from (B), (C), (W)
            assert al[k] >= 2 * t / (1 + 2 * t * t) - 1e-9
    if mm:                                                          # Case 2a
        stats["(-,-)"] += 1
        if x > max(y, z) and 0 < t < 0.5:
            k = mm[0]; Tx = 2 * x / (1 + x * x)
            for j in range(3):
                if j != k: assert al[k] ** 2 + al[j] ** 2 <= 1 + 1e-12      # so (x, t) is not in the contradiction range
            stats["min 1 - Tx^2 - Tt^2"] = min(stats["min 1 - Tx^2 - Tt^2"], 1 - Tx * Tx - (2 * t / (1 + 2 * t * t)) ** 2)
        return
    k = [i for i in range(3) if be[i] < 0][0]; l = [i for i in range(3) if ga[i] < 0][0]; m = 3 - k - l   # Case 2b
    assert ga[k] > 0 and be[l] > 0 and be[m] > 0 and ga[m] > 0
    B, G, A = -be[k], ga[k], al[k]; b, g, a = be[l], -ga[l], al[l]
    assert abs(al[m] - abs(B * g - b * G)) < 1e-9 and B * g - b * G > 0
    assert (B - G) ** 2 + (b - g) ** 2 >= 1 - 1e-12 and B >= G - 1e-12 and g >= b - 1e-12 and B * B + g * g >= 1 - 1e-12
    assert A * A >= 2 * B * (1 - B) - 1e-12 and a * a >= 2 * g * (1 - g) - 1e-12
    assert x <= min((1 - B) / A, (1 - g) / a) + 1e-12 and x <= np.sqrt((np.sqrt(2) - 1) / 2) + 1e-12
    stats["pattern"] += 1; stats["max r00 in pattern"] = max(stats["max r00 in pattern"], x)

def sample_frames(rng):
    out = []
    while len(out) < 6000:                                          # uniform
        for R in Rot.random(20000, random_state=int(rng.integers(1 << 30))).as_matrix():
            if len(out) < 6000 and fits(R): out.append(R)
    for scale in (1e-1, 1e-2, 1e-3):                                # near the frame of Q
        cnt = 0
        while cnt < 1500:
            w23 = rng.uniform(-scale, scale, 2); w1 = rng.uniform(-0.6, 0.6) * (w23 ** 2).sum()
            R = Rot.from_rotvec([w1, *w23]).as_matrix()
            if fits(R): out.append(R); cnt += 1
    for j in (1, 2):                                                # prisms with axis e2, e3, and small tilts of them
        for th in rng.uniform(0.01, np.pi / 2 - 0.01, 300):
            v = np.zeros(3); v[j] = th; R = Rot.from_rotvec(v).as_matrix(); out.append(R)
            for eps in (1e-2, 1e-3):
                for _ in range(4):
                    R2 = Rot.from_rotvec(rng.normal(0, eps, 3)).as_matrix() @ R
                    if fits(R2): out.append(R2)
    return out

def part_a():
    t = Fr(1, 2); p = 2 - 3 * t - 2 * t * t + 2 * t ** 3
    # p'(t) = -3 - 4t + 6t^2 <= -3 + 6t^2 <= -3/2 on [0, 1/2], so p decreases there and p >= p(1/2)
    ok = p == Fr(1, 4) and -3 + 6 * Fr(1, 4) < 0
    # sqrt((sqrt2 - 1)/2) < 1/2  <=>  sqrt2 - 1 < 1/2  <=>  2 < 9/4
    ok2 = Fr(2) < Fr(9, 4)
    print("(a) p(1/2) = %s, p' <= -3/2 on [0, 1/2]: %s ; sqrt((sqrt2 - 1)/2) < 1/2: %s" % (p, ok, ok2))
    return ok and ok2

def part_b(rng):
    frames = sample_frames(rng)
    stats = {"prism": 0, "(-,-)": 0, "pattern": 0, "max r00 in pattern": 0.0, "min 1 - Tx^2 - Tt^2": 9.0}
    mem = True; worst_cl = -9.0; worst_spl = -9.0; ratio = 9.0; worst_prod = 0.0; worst_dprod = 0.0
    for R in frames:
        r = reaches(R)
        mem &= membership_check(R, r)
        cl = max(r[c] + min(r[NB[c][0]], r[NB[c][1]]) for c in range(4))
        spl = min(max(r[0], r[1]) + max(r[2], r[3]), max(r[0], r[2]) + max(r[1], r[3]))
        assert r[0] + r[3] < 1 and r[1] + r[2] < 1 and cl < 1 and spl < 1
        worst_cl = max(worst_cl, cl); worst_spl = max(worst_spl, spl); ratio = min(ratio, (1 - max(cl, spl)) / frame_angle(R))
        prod = min((1 + max(r[0], r[1])) * (1 + max(r[2], r[3])), (1 + max(r[0], r[2])) * (1 + max(r[1], r[3])))
        worst_prod = max(worst_prod, prod); worst_dprod = max(worst_dprod, (1 + r[0]) * (1 + r[3]), (1 + r[1]) * (1 + r[2]))
        for M in symmetries(): steps_at_00(M @ R, stats)
    print("(b) %d frames containing F (x 8 symmetries); reach formula = membership test: %s" % (len(frames), mem))
    print("    cases at the corner 00: prism %d, an axis in (-,-) %d, pattern (-,+),(+,-),(+,+) %d" % (stats["prism"], stats["(-,-)"], stats["pattern"]))
    print("    largest r00 in the pattern case %.4f (bound sqrt((sqrt2-1)/2) = %.4f)" % (stats["max r00 in pattern"], np.sqrt((np.sqrt(2) - 1) / 2)))
    print("    corner law: 1 - max(r_p + min(r_p', r_p'')) >= %.2e ; plane-sum law: 1 - max(min(...)) >= %.2e" % (1 - worst_cl, 1 - worst_spl))
    print("    smallest (1 - largest of the two) / (angle between K and the frame of Q) = %.4f" % ratio)
    print("    not proved, for 6.7: largest min{(1+max(r00,r10))(1+max(r01,r11)), (1+max(r00,r01))(1+max(r10,r11))} = %.6f,"
          " largest (1+r00)(1+r11), (1+r10)(1+r01) = %.6f" % (worst_prod, worst_dprod))
    return mem

def part_c(rng):
    """random reach vectors: r for M (face x = 0), rho for E (face x = 1), both satisfying the plane-sum law"""
    n = 0; viol = 0
    for _ in range(40):
        v = rng.uniform(0, 1, (200000, 8)) ** rng.uniform(0.3, 3)
        r, p = v[:, :4], v[:, 4:]
        def spl(w): return (np.maximum(w[:, 0], w[:, 1]) + np.maximum(w[:, 2], w[:, 3]) < 1) | (np.maximum(w[:, 0], w[:, 2]) + np.maximum(w[:, 1], w[:, 3]) < 1)
        ok = spl(r) & spl(p); r, p = r[ok], p[ok]; n += len(r)
        a, b = r, 1 - p                                               # gap on e_ab is (a, b)
        def disj(i, j): return (np.maximum(a[:, i], a[:, j]) >= np.minimum(b[:, i], b[:, j])) | (a[:, i] >= b[:, i]) | (a[:, j] >= b[:, j])
        allok = disj(0, 1) & disj(2, 3) & disj(0, 2) & disj(1, 3)     # e00-e10 (z=0), e01-e11 (z=1), e00-e01 (y=0), e10-e11 (y=1)
        viol += int(allok.sum())
    print("(c) %d pairs of reach vectors satisfying the plane-sum law; with the four adjacent gaps pairwise disjoint: %d" % (n, viol))
    return viol == 0

if __name__ == "__main__":
    rng = np.random.default_rng(51)
    ok = part_a() & part_b(rng) & part_c(rng)
    print("all checks pass:", bool(ok))
