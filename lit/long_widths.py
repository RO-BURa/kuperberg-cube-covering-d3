"""Shared numerics for the checks of W. Long, arXiv:2612.26604 (numerical, not a proof).
width(P, rv): largest coordinate width of the points P in the frame given by the rotation vector rv.
minw(P): smallest width over rotations found by Nelder-Mead from the coordinate frame and random starts.
A list of points fits in a closed cube of side < 1 exactly when its minimal width is < 1."""
import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Rot
rng = np.random.default_rng(7)
def width(P, rv):
    Q = P @ Rot.from_rotvec(rv).as_matrix().T
    return (Q.max(0) - Q.min(0)).max()
def minw(P, starts=12):
    best = 9
    for s in range(starts):
        rv = Rot.random(random_state=int(rng.integers(1 << 30))).as_rotvec() if s else np.zeros(3)
        r = minimize(lambda q: width(P, q), rv, method='Nelder-Mead',
                     options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 4000})
        best = min(best, r.fun)
    return best
