#!/usr/bin/env python3
"""f1num.py -- numerics for the (unproved) statement F1:
       if a cube of side s < 1 contains the unit square S = [0,1]^2 x {0} and the points (v_j, h_j) above its four corners v_j, then h_1+h_2+h_3+h_4 < 1.
   For a frame R (rows = axes of the cube in the coordinates of S) the largest heights are h_j = min_k (s - pos_k(j)) / |c_k|, where c_k is the third entry of row k and
   pos_k(j) is the position of corner j, measured along axis k from the lowest corner in the direction sign(c_k).  The sum is maximised over random frames.
   usage: f1num.py [samples]"""
import sys, math, numpy as np
from scipy.spatial.transform import Rotation as Rot
def heights(R,s):
    a=R[:,0]; b=R[:,1]; c=R[:,2]
    if np.any(np.abs(a)+np.abs(b)>s): return None                     # the square itself does not fit
    h=[]
    for (x,y) in ((0,0),(1,0),(0,1),(1,1)):
        best=np.inf
        for k in range(3):
            if abs(c[k])<1e-15: continue
            sg=np.sign(c[k]); vals=[sg*(a[k]*X+b[k]*Y) for X in (0,1) for Y in (0,1)]
            pos=sg*(a[k]*x+b[k]*y)-min(vals); best=min(best,(s-pos)/abs(c[k]))
        h.append(max(best,0.0))
    return np.array(h)
def sample(rng,it):
    m=it%4
    if m==0: return Rot.random(random_state=int(rng.integers(1<<30))).as_matrix()
    if m==1: return Rot.from_rotvec(rng.normal(0,0.3,3)).as_matrix()
    if m==2: return Rot.from_rotvec(rng.normal(0,0.05,3)).as_matrix()
    j=int(rng.integers(3)); ax=np.zeros(3); ax[j]=1
    return (Rot.from_rotvec(rng.normal(0,0.05,3))*Rot.from_rotvec(ax*rng.uniform(0,math.pi/2))).as_matrix()
if __name__=="__main__":
    N=int(sys.argv[1]) if len(sys.argv)>1 else 400000; rng=np.random.default_rng(1)
    for s in (1.0,0.999,0.99):
        best=0; cnt=0; bh=None
        for it in range(N):
            h=heights(sample(rng,it),s)
            if h is None: continue
            cnt+=1
            if h.sum()>best: best=h.sum(); bh=h
        print("s=%.3f: %d frames in which the square fits; largest sum of the four heights = %.5f  (heights %s)"%(s,cnt,best,np.round(bh,4)),flush=True)
