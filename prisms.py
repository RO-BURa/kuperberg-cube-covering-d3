#!/usr/bin/env python3
"""prisms.py -- exact checks for Example 41 and Corollary 42 (note, section 4).

Example 41: for c in {1/6, 1/2, 5/6} the unit cube K_c with centre (1/2, c, 1/2) and axes u = (21, 20, 0)/29,
v = (-20, 21, 0)/29, e3 contains the box [0,1] x [c - 1/6, c + 1/6] x [0,1]; the three boxes make up Q, so three unit
cubes that are not translates of Q cover Q. The script checks the eight vertices of each box in exact rational
arithmetic (a convex set that contains the vertices of a box contains the box), prints the largest values of
|u.(p - centre)|, |v.(p - centre)|, |e3.(p - centre)|, and checks that the three boxes tile Q.

Corollary 42 uses that a unit square that is not parallel to the axes contains at most two corners of [0,1]^2. For
the three cross-sections of Example 41 the script lists the corners they contain (each contains at most two, so the
eight incidences that Corollary 10 would need in direction e3 are not there)."""
import itertools
from fractions import Fraction as F

U = (F(21, 29), F(20, 29), F(0))
V = (F(-20, 29), F(21, 29), F(0))
E3 = (F(0), F(0), F(1))
AXES = (U, V, E3)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


assert all(dot(a, a) == 1 for a in AXES) and dot(U, V) == 0 and dot(U, E3) == 0 and dot(V, E3) == 0


def in_cube(p, centre):
    d = tuple(F(a) - b for a, b in zip(p, centre))
    return all(abs(dot(a, d)) <= F(1, 2) for a in AXES)


ok = True
for c in (F(1, 6), F(1, 2), F(5, 6)):
    centre = (F(1, 2), c, F(1, 2))
    box = [(x, y, z) for x in (F(0), F(1)) for y in (c - F(1, 6), c + F(1, 6)) for z in (F(0), F(1))]
    good = all(in_cube(p, centre) for p in box)
    mu = max(abs(dot(U, tuple(F(a) - b for a, b in zip(p, centre)))) for p in box)
    mv = max(abs(dot(V, tuple(F(a) - b for a, b in zip(p, centre)))) for p in box)
    me = max(abs(dot(E3, tuple(F(a) - b for a, b in zip(p, centre)))) for p in box)
    print("K_c, c = %s: box [0,1] x [%s, %s] x [0,1] inside: %s; max |u.d| = %s, |v.d| = %s, |e3.d| = %s"
          % (c, c - F(1, 6), c + F(1, 6), good, mu, mv, me))
    ok &= good and mu == F(83, 174) and mv == F(27, 58) and me == F(1, 2)
tiles = [(c - F(1, 6), c + F(1, 6)) for c in (F(1, 6), F(1, 2), F(5, 6))]
tile_ok = tiles[0][0] == 0 and tiles[0][1] == tiles[1][0] and tiles[1][1] == tiles[2][0] and tiles[2][1] == 1
print("the three boxes tile Q:", tile_ok)

# Corollary 42: corners of the square [0,1]^2 in the cross-sections D_c (all three cubes have the axis e3 and meet
# every plane z = h, 0 <= h <= 1, in the same square D_c)
inc = 0
for c in (F(1, 6), F(1, 2), F(5, 6)):
    centre = (F(1, 2), c, F(1, 2))
    corners = [q for q in itertools.product((0, 1), repeat=2) if in_cube((q[0], q[1], F(1, 2)), centre)]
    print("D_c, c = %s, contains the corners %s" % (c, corners))
    ok &= len(corners) <= 2
    inc += len(corners)
print("corner incidences: %d (Corollary 10 would need 8)" % inc)
print("all checks pass:", ok and tile_ok and inc < 8)
