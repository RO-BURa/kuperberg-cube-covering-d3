#!/usr/bin/env python3
"""frames.py -- (floating point) structure of stored configurations.

For each cube: the angle between its frame and the nearest of the 24 frames of Q (minimum over the rotation group
of the cube of the rotation angle of R*g), in radians and in units of sqrt(1-s); the vertices of Q it contains; the faces of Q on which
its trace has area at least 0.9; and the uncovered area of each face of Q under the three cubes (polygon clipping, as
in exact.py).
usage: frames.py config.json [config.json ...]"""
import sys, json, itertools, math, numpy as np
from scipy.spatial.transform import Rotation as Rot
from exact import uncovered_area, sections
from shapely.geometry import Polygon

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


NAMES = ["x=0", "x=1", "y=0", "y=1", "z=0", "z=1"]


VERTS = [np.array(v, float) for v in itertools.product((0, 1), repeat=3)]


def contains(c, R, s, p):
    return bool(np.all(np.abs((p - c) @ R) <= s/2 + 1e-12))


for fn in sys.argv[1:]:
    d = json.load(open(fn))
    s = float(d["side"])
    e = math.sqrt(1 - s)
    k = len(d["cubes"])
    x = []
    for c in d["cubes"]:
        x += list(c["centre"]) + list(c["rotvec"])
    secs = sections(np.array(x), k, s)
    print("%s  (s = %s)" % (fn.split("/")[-1], d["side"]))
    for i, c in enumerate(d["cubes"]):
        ce = np.array(c["centre"], float)
        R = Rot.from_rotvec(c["rotvec"]).as_matrix()
        fa = frame_angle(R)
        verts = ["%d%d%d" % tuple(int(t) for t in v) for v in VERTS if contains(ce, R, s, v)]
        big = []
        for f in range(6):
            p = secs[f][i]
            a = Polygon(p).area if p is not None else 0.0
            if a >= 0.9:
                big.append("%s %.3f" % (NAMES[f], a))
        print("  cube %d: frame angle %.3f rad = %4.1f deg = %5.1f sqrt(1-s); vertices %s; traces >= 0.9: %s"
              % (i + 1, fa, math.degrees(fa), fa/e, " ".join(verts) if verts else "-", ", ".join(big) if big else "-"))
    tot, det = uncovered_area(np.array(x), k, s, detail=True)
    print("  uncovered area per face: " + ", ".join("%s %.4f" % (NAMES[f], det[f]) for f in range(6)) + "; total %.4f" % tot)
