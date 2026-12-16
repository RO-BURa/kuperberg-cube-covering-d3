#!/usr/bin/env python3
"""traces.py -- (floating point, grid estimate) for each cube of a configuration and each pair of opposite faces of Q: the areas a0, a1
   of its traces on the two faces, and the bound of Lemma 29, a0 + a1 <= 1 + sqrt(2) w with w = (s - cos tau)/sin tau, where tau is
   the angle between the face normal and the closest axis of the cube (w = 0 if cos tau > s).
   usage: traces.py config.json [N]      (N x N grid on each face, default 400)"""
import sys, json, math, numpy as np
from scipy.spatial.transform import Rotation as Rot
d = json.load(open(sys.argv[1])); s = float(d["side"]); N = int(sys.argv[2]) if len(sys.argv) > 2 else 400
g = (np.arange(N) + 0.5)/N; A, B = np.meshgrid(g, g, indexing="ij"); A = A.ravel(); B = B.ravel()
for i, c in enumerate(d["cubes"]):
    ce = np.array(c["centre"], float); R = Rot.from_rotvec(c["rotvec"]).as_matrix()
    out = []
    for j in range(3):
        o = [k for k in range(3) if k != j]; area = []
        for t in (0, 1):
            P = np.zeros((A.size, 3)); P[:, o[0]] = A; P[:, o[1]] = B; P[:, j] = t
            area.append(np.all(np.abs((P - ce) @ R) <= s/2, axis=1).mean())
        ct = np.abs(R[j, :]).max(); w = 0.0 if ct > s else (s - ct)/math.sqrt(1 - ct*ct)
        out.append("faces %s=0,1: %.3f + %.3f = %.3f <= %.3f" % ("xyz"[j], area[0], area[1], area[0] + area[1], 1 + math.sqrt(2)*w))
    print("cube %d: " % (i + 1) + "; ".join(out))
