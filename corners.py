#!/usr/bin/env python3
"""corners.py -- exact checks for Example 33, Lemma 35, Corollary 36 and Proposition 45 (note, section 4).

P_v is the reflection of Q in the plane through the three neighbours of the vertex v. A point p lies in P_v exactly
when its mirror image lies in Q. All computations are in exact rational arithmetic (the mirror images have
denominators 3). The script prints, for every v: the vertices of Q in P_v, the edges of Q met by P_v with the
parameter interval of the intersection, and the intersection of P_v with every face of Q as a polygon. It then checks
the statements used in Example 33, Corollary 36 and Proposition 45."""
import itertools
from fractions import Fraction as F

VERTS = list(itertools.product((0, 1), repeat=3))


def plane(v):
    """normal n and offset d of the plane n.x = d through the three neighbours of v"""
    n = tuple(1 if c == 0 else -1 for c in v)          # points from v into Q
    nb = [tuple(c if i != k else 1 - c for i, c in enumerate(v)) for k in range(3)]
    d = sum(n[i]*nb[0][i] for i in range(3))
    assert all(sum(n[i]*w[i] for i in range(3)) == d for w in nb)
    return n, d


def mirror(p, n, d):
    t = F(2*(sum(n[i]*p[i] for i in range(3)) - d), 3)   # |n|^2 = 3
    return tuple(F(p[i]) - t*n[i] for i in range(3))


def inside(p):
    return all(0 <= c <= 1 for c in p)


def segment(v, p0, e):
    """exact parameter interval {x in [0,1] : p0 + x e in P_v} (or None)"""
    n, d = plane(v)
    lo, hi = F(0), F(1)
    # mirror(p0 + x e) = mirror(p0) + x * L(e), with L the linear part
    m0 = mirror(p0, n, d)
    me = tuple(a - b for a, b in zip(mirror(e, n, d), mirror((0, 0, 0), n, d)))
    for i in range(3):
        a, b = m0[i], me[i]
        # 0 <= a + x b <= 1
        if b == 0:
            if not (0 <= a <= 1):
                return None
            continue
        x1, x2 = (0 - a)/b, (1 - a)/b
        lo, hi = max(lo, min(x1, x2)), min(hi, max(x1, x2))
    return (lo, hi) if lo <= hi else None


def face_polygon(v, ax, t):
    """vertices of P_v intersected with the face x_ax = t, as points (q_a, q_b) of the square (exact)"""
    n, d = plane(v)
    oth = [k for k in range(3) if k != ax]
    # half-planes: 0 <= mirror_i(p) <= 1 and 0 <= q <= 1, p = point with p[ax] = t
    def pt(qa, qb):
        p = [0, 0, 0]; p[ax] = t; p[oth[0]] = qa; p[oth[1]] = qb
        return tuple(p)
    cons = []   # (A, B, C): A qa + B qb <= C
    base = mirror(pt(0, 0), n, d)
    ga = [a - b for a, b in zip(mirror(pt(1, 0), n, d), base)]
    gb = [a - b for a, b in zip(mirror(pt(0, 1), n, d), base)]
    for i in range(3):
        cons.append((ga[i], gb[i], 1 - base[i]))
        cons.append((-ga[i], -gb[i], base[i]))
    cons += [(F(-1), F(0), F(0)), (F(1), F(0), F(1)), (F(0), F(-1), F(0)), (F(0), F(1), F(1))]
    pts = set()
    for (a1, b1, c1), (a2, b2, c2) in itertools.combinations(cons, 2):
        det = a1*b2 - a2*b1
        if det == 0:
            continue
        qa = (c1*b2 - c2*b1)/det; qb = (a1*c2 - a2*c1)/det
        if all(a*qa + b*qb <= c for a, b, c in cons):
            pts.add((qa, qb))
    return sorted(pts)


def name(p):
    return "".join(str(int(c)) for c in p)


ok = True
EDGES = []
for ax in range(3):
    oth = [k for k in range(3) if k != ax]
    for a in (0, 1):
        for b in (0, 1):
            p0 = [0, 0, 0]; p0[oth[0]] = a; p0[oth[1]] = b
            e = [0, 0, 0]; e[ax] = 1
            EDGES.append(("%s-edge %s=%d,%s=%d" % ("xyz"[ax], "xyz"[oth[0]], a, "xyz"[oth[1]], b), tuple(p0), tuple(e)))
for v in VERTS:
    n, d = plane(v)
    inv = [w for w in VERTS if inside(mirror(w, n, d))]
    nbrs = [w for w in VERTS if sum(abs(w[i] - v[i]) for i in range(3)) == 1]
    ok &= sorted(inv) == sorted([v] + nbrs)
    print("P_%s: vertices of Q inside: %s" % (name(v), " ".join(name(w) for w in inv)))
    for nm, p0, e in EDGES:
        iv = segment(v, p0, e)
        if iv is not None:
            print("    %-18s parameter in [%s, %s]" % (nm, iv[0], iv[1]))
    for ax in range(3):
        for t in (0, 1):
            poly = face_polygon(v, ax, t)
            print("    face %s=%d: %s" % ("xyz"[ax], t, " ".join("(%s,%s)" % q for q in poly) if poly else "empty"))
print("each P_v contains exactly v and its three neighbours:", ok)

# Example 33: P_000 meets each face x_j = 0 in the triangle q_a + q_b <= 1 and the face x_j = 1 only in q = (0,0);
# P_111 meets x_j = 1 in q_a + q_b >= 1 and x_j = 0 only in (1,1)
tri0 = [(F(0), F(0)), (F(0), F(1)), (F(1), F(0))]
tri1 = [(F(0), F(1)), (F(1), F(0)), (F(1), F(1))]
ex = True
for ax in range(3):
    ex &= face_polygon((0, 0, 0), ax, 0) == sorted(tri0) and face_polygon((0, 0, 0), ax, 1) == [(F(0), F(0))]
    ex &= face_polygon((1, 1, 1), ax, 1) == sorted(tri1) and face_polygon((1, 1, 1), ax, 0) == [(F(1), F(1))]
print("Example 33 (traces of P_000 and P_111 on the faces):", ex)
# Corollary 36 (C): on e10 = {(x,1,0)}, P_000 and P_011 contain only x = 0, P_111 and P_100 only x = 1;
# on e01 = {(x,0,1)}, P_100 contains only x = 1
c = (segment((0, 0, 0), (0, 1, 0), (1, 0, 0)) == (0, 0) and segment((0, 1, 1), (0, 1, 0), (1, 0, 0)) == (0, 0)
     and segment((1, 1, 1), (0, 1, 0), (1, 0, 0)) == (1, 1) and segment((1, 0, 0), (0, 1, 0), (1, 0, 0)) == (1, 1)
     and segment((1, 0, 0), (0, 0, 1), (1, 0, 0)) == (1, 1))
print("Corollary 36 (C) (corner cubes on the edges e10, e01):", c)
# Proposition 45: P_000 meets the four x-edges in e00 (whole), e10 and e01 (only x = 0) and not e11;
# P_011 contains the whole edge e11 = {(x,1,1)}
p45 = (segment((0, 0, 0), (0, 0, 0), (1, 0, 0)) == (0, 1) and segment((0, 0, 0), (0, 1, 0), (1, 0, 0)) == (0, 0)
       and segment((0, 0, 0), (0, 0, 1), (1, 0, 0)) == (0, 0) and segment((0, 0, 0), (0, 1, 1), (1, 0, 0)) is None
       and segment((0, 1, 1), (0, 1, 1), (1, 0, 0)) == (0, 1))
print("Proposition 45 (P_000 on the four x-edges; P_011 contains e11):", p45)
print("all checks pass:", ok and ex and c and p45)
