#!/usr/bin/env python3
"""f1check.py -- numerical test of a reduced form of F1 (side s = 1).  F1 is proved in note-en.md section 5 (checks: f1proof.py);
   this script is kept as a floating-point illustration of the bound G of section 5.1.
   Write the rows of the frame as (a_k, b_k, c_k), flip axes so that c_k >= 0, and reflect/reorder so that the signs of (a_k, b_k) are (+,+), (+,-), (-,+).
   With p_k=|a_k|, q_k=|b_k|, W_k=p_k+q_k <= 1 the four heights satisfy
       h_(1,1) <= (1-W_1)/c_1,  h_(1,0) <= (1-W_2)/c_2,  h_(0,1) <= (1-W_3)/c_3,  h_(0,0) <= min( 1/c_1, (1-q_2)/c_2, (1-p_3)/c_3 ),
   and the claim tested is that the sum of these four bounds is <= 1.      usage: f1check.py [samples]"""
import sys, itertools, numpy as np
from f1num import heights, sample
def canon(R):
    M=R.copy(); M[M[:,2]<0]*=-1
    sg=[(np.sign(M[k,0]),np.sign(M[k,1])) for k in range(3)]
    if any(0 in t for t in sg) or len(set(sg))!=3: return None
    miss=[t for t in itertools.product((1.0,-1.0),repeat=2) if t not in set(sg)][0]
    M[:,0]*=-miss[0]; M[:,1]*=-miss[1]; order=[None]*3
    for k in range(3): order[{(1,1):0,(1,-1):1,(-1,1):2}[(np.sign(M[k,0]),np.sign(M[k,1]))]]=k
    M=M[order]; return np.abs(M[:,0]),np.abs(M[:,1]),M[:,2]
if __name__=="__main__":
    N=int(sys.argv[1]) if len(sys.argv)>1 else 600000; rng=np.random.default_rng(3); worst=-1; worstH=-1; n=0
    for it in range(N):
        R=sample(rng,it)
        if np.any(np.abs(R[:,0])+np.abs(R[:,1])>1): continue
        cn=canon(R)
        if cn is None: continue
        p,q,c=cn; n+=1
        base=sum((1-p[k]-q[k])/c[k] for k in range(3)); worst=max(worst,base+min((1-q[1])/c[1],(1-p[2])/c[2],1/c[0])); worstH=max(worstH,heights(R,1.0).sum())
    print("frames tested: %d ; largest value of the reduced bound = %.5f ; largest sum of the four heights = %.5f  (both should stay below 1)"%(n,worst,worstH))
