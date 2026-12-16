#!/usr/bin/env python3
"""flvcover.py -- how configs/flv_skeleton_cover_s0.9995.json was built (floating point; the exact check is
   rat_skel.py on configs/flv_skeleton_cover_1999_2000_rational.json, made from it by mkcert.py).
   Pattern FLV at s = 0.9995: K1 contains the face x = 0, K2 the vertices 100, 101, 110, K3 the vertex 111.
   K3: the cube with axes e1 and the (y,z)-axes turned by just over arccos(s) about e1, placed so that it contains the edge from 110 to 111
       and as much as possible of the edge from 111 to 101; it covers the x-edges at 110 and 111 from x = 1 - s and the edge 111-101 from y = 0.0318.
   K1: a cube containing the face x = 0, the points (h,0,0), (h,0,1) and (g,1,0), (g,1,1) with g = 1 - s + 0.002 (so that it meets K3 on the
       x-edges at y = 1) and h as large as possible (Nelder-Mead over rotations); the best rotation is about 45 degrees about the y-axis, h = 0.379.
   K2: a cube containing 100, 110, 101, the point (1, 0.0348, 1) of the edge 101-111 and the points (1-r,0,0), (1-r,0,1) with r as large as
       possible; r = 0.643 > 1 - h.
   All three are built for the side s - 4e-6, so that every containment has room 2e-6 at side s.
   usage: flvcover.py out.json [seed]          (a few minutes)"""
import sys, json, numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Rot
s = 0.9995; sb = s - 4e-6
FACE = np.array([[0,0,0],[0,1,0],[0,0,1],[0,1,1]], float)
def fits(P, R): pr = P @ R; return (pr.max(0) - pr.min(0)).max()
def centre(P, R): pr = P @ R; return R @ ((pr.max(0) + pr.min(0))/2)
def bisect(f, R):
    if fits(f(0), R) > sb: return -1
    lo, hi = 0.0, 1.0
    for _ in range(48):
        m = (lo + hi)/2
        if fits(f(m), R) <= sb: lo = m
        else: hi = m
    return lo
def search(f, n, rng):
    best = (-1, None)
    def neg(v):
        R = Rot.from_rotvec(v).as_matrix(); h = bisect(f, R)
        return -h if h >= 0 else 10 + fits(f(0), R)
    for t in range(n):
        r = minimize(neg, Rot.random(random_state=rng.integers(1 << 30)).as_rotvec(), method='Nelder-Mead',
                     options=dict(xatol=1e-12, fatol=1e-14, maxiter=5000))
        if -r.fun > best[0]: best = (-r.fun, r.x)
    return best[0], Rot.from_rotvec(best[1]).as_matrix()
if __name__ == "__main__":
    out = sys.argv[1]; rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 7)
    tau3 = np.arccos(sb) + 1e-7; R3 = Rot.from_rotvec([-tau3, 0, 0]).as_matrix()
    y0 = next(y for y in np.linspace(0.02, 0.06, 4001) if fits(np.array([[1,1,0],[1,1,1],[1,y,1]], float), R3) <= sb)
    P3 = np.array([[1,1,0],[1,1,1],[1,y0,1],[1-sb,1,0],[1-sb,1,1]], float); c3 = centre(P3, R3)
    g = (1 - sb) + 0.002; tau = y0 + 0.003
    h, R1 = search(lambda t: np.vstack([FACE, [[t,0,0],[t,0,1],[g,1,0],[g,1,1]]]), 120, rng)
    c1 = centre(np.vstack([FACE, [[h,0,0],[h,0,1],[g,1,0],[g,1,1]]]), R1)
    r, R2 = search(lambda t: np.array([[1,0,0],[1,1,0],[1,0,1],[1,tau,1],[1-t,0,0],[1-t,0,1]], float), 200, rng)
    c2 = centre(np.array([[1,0,0],[1,1,0],[1,0,1],[1,tau,1],[1-r,0,0],[1-r,0,1]], float), R2)
    print("K3 covers the edge 111-101 from y = %.5f; K1: h = %.5f; K2: r = %.5f (needs > %.5f), edge 101-111 up to y = %.5f" % (y0, h, r, 1 - h, tau))
    d = dict(side=s, note="pattern FLV skeleton cover (flvcover.py)",
             cubes=[dict(centre=[float(v) for v in c], rotvec=[float(v) for v in Rot.from_matrix(R).as_rotvec()]) for c, R in ((c1, R1), (c2, R2), (c3, R3))])
    with open(out, "w") as f: json.dump(d, f, indent=1); f.write("\n")
