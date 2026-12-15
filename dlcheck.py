#!/usr/bin/env python3
"""dlcheck.py -- numerical check of every step in the proof of the Diagonal Lemma (note-en.md, section 3) on random frames.
   In the frame of the cube put mu = (1,1,0), c = e3 and flip axes so that c >= 0.  When |mu_k| <= s for all k (the cube can contain a horizontal diagonal),
   the signs of mu are two-against-one; l = the odd index, nu = |mu_l|.  The largest admissible t+ and t- (the two diagonal vectors mu + t+ c, mu - t- c must lie
   in [-s,s]^3) are computed exactly and compared with the bounds of the proof:
       (c) c_l^2 >= 1 - nu^2 ;   t+ + t-  <=  nu/(1+c_l) + (s-nu)/c_l  <=  s.
   usage: dlcheck.py [samples]"""
import sys, numpy as np
from scipy.spatial.transform import Rotation as Rot
N=int(sys.argv[1]) if len(sys.argv)>1 else 400000
rng=np.random.default_rng(5); n=0; worst_c=1e9; worst_gap=1e9; worst_s=-1e9
for it in range(N):
    s=float(rng.choice([1.0,0.9999,0.999,0.99,0.95]))
    R=(Rot.random(random_state=int(rng.integers(1<<30))) if it%2 else Rot.from_rotvec(rng.normal(0,0.1,3))).as_matrix()
    mu=R.T@np.array([1.0,1.0,0.0]); c=R.T@np.array([0.0,0.0,1.0]); sg=np.where(c<0,-1.0,1.0); mu=mu*sg; c=c*sg
    if np.any(np.abs(mu)>s) or np.any(np.abs(mu)<1e-9): continue
    pos=mu>0
    if pos.sum()==2: l=int(np.where(~pos)[0][0])
    elif pos.sum()==1: l=int(np.where(pos)[0][0])
    else: raise SystemExit("all components of mu have the same sign: %s %s"%(mu,c))
    nu=abs(mu[l]); n+=1
    tp=min((s-mu[k])/c[k] for k in range(3) if c[k]>1e-12); tm=min((s+mu[k])/c[k] for k in range(3) if c[k]>1e-12)
    bound=nu/(1+c[l])+(s-nu)/c[l]
    worst_c=min(worst_c,c[l]**2-(1-nu**2)); worst_gap=min(worst_gap,bound-(tp+tm)); worst_s=max(worst_s,(tp+tm)-s)
    assert bound<=s+1e-12 and tp+tm<=bound+1e-12 and c[l]**2>=1-nu**2-1e-12
print("frames tested: %d ; min of c_l^2-(1-nu^2) = %.2e (>= 0) ; min of bound-(t+ + t-) = %.2e (>= 0) ; max of (t+ + t-) - s = %.2e (<= 0)"%(n,worst_c,worst_gap,worst_s))
