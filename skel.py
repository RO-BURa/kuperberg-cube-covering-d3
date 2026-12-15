#!/usr/bin/env python3
"""skel.py -- exact uncovered length of the 1-skeleton of the unit cube under k cubes of side s:  U(config) = sum over the 12 edges of the length not covered.
   Each cube: centre c (3), rotation vector r (3).  Edge = {p0 + t d, t in [0,1]};  cube slab k:  |R_k.(p0 - c) + t R_k.d| <= s/2  ->  an interval of t."""
import sys, os, math, time, itertools, numpy as np
import conf
from scipy.spatial.transform import Rotation as Rot
EDGES=[]
for ax in range(3):
    o=[i for i in range(3) if i!=ax]
    for a in (0,1):
        for b in (0,1):
            p=np.zeros(3); p[o[0]]=a; p[o[1]]=b; d=np.zeros(3); d[ax]=1.0; EDGES.append((p,d))
P0=np.array([e[0] for e in EDGES]); D0=np.array([e[1] for e in EDGES])
def intervals(x,k,s):
    """(k,12,2) array of [lo,hi] (lo>hi means empty)"""
    X=x.reshape(k,6); c=X[:,:3]; R=Rot.from_rotvec(X[:,3:]).as_matrix()          # R[i][:,j] = axis j of cube i
    u=np.einsum("iej,ijk->iek",P0[None,:,:]-c[:,None,:],R)                          # (k,12,3) coordinates of p0 in the cube frame
    v=np.einsum("ej,ijk->iek",D0,R)                                                 # (k,12,3) direction in the cube frame
    lo=np.zeros((k,12)); hi=np.ones((k,12))
    with np.errstate(divide="ignore",invalid="ignore"):
        t1=(-s/2-u)/v; t2=(s/2-u)/v
    a=np.minimum(t1,t2); b=np.maximum(t1,t2)
    par=np.abs(v)<1e-14
    a=np.where(par,np.where(np.abs(u)<=s/2,-np.inf,np.inf),a); b=np.where(par,np.where(np.abs(u)<=s/2,np.inf,-np.inf),b)
    lo=np.maximum(lo,a.max(axis=2)); hi=np.minimum(hi,b.min(axis=2))
    return np.stack([lo,hi],axis=2)
def uncovered(x,k,s,detail=False):
    I=intervals(x,k,s); tot=0.0; det=[]
    for e in range(12):
        iv=sorted([(I[i,e,0],I[i,e,1]) for i in range(k) if I[i,e,1]>I[i,e,0]]); cur=0.0; unc=0.0
        for (a,b) in iv:
            if a>cur: unc+=a-cur
            cur=max(cur,b)
        unc+=max(0.0,1.0-cur); tot+=unc; det.append(unc)
    return (tot,det) if detail else tot
def aligned(k,rng,sig_r,sig_c):
    return np.concatenate([np.concatenate([0.5+rng.normal(0,sig_c,3),rng.normal(0,sig_r,3)]) for _ in range(k)])
def rand(k,rng):
    return np.concatenate([np.concatenate([rng.uniform(0.2,0.8,3),Rot.random(random_state=int(rng.integers(1<<30))).as_rotvec()]) for _ in range(k)])
def search(k,s,runs=20,seed=0,maxfev=30000,verbose=False):
    import cma
    rng=np.random.default_rng(seed); best=(1e9,None); eta=1-s
    for r in range(runs):
        m=r%3
        if m==0: x0=rand(k,rng); sig=0.3
        elif m==1: x0=aligned(k,rng,2*math.sqrt(eta),math.sqrt(eta)); sig=2*math.sqrt(eta)
        else:
            x0=rand(k,rng); x0[:6]=aligned(1,rng,2*math.sqrt(eta),math.sqrt(eta)); sig=0.2
        es=cma.CMAEvolutionStrategy(x0,sig,dict(verbose=-9,maxfevals=maxfev,popsize=40,seed=int(rng.integers(1<<30))+1,tolfun=1e-13,tolx=1e-12))
        es.optimize(lambda x: uncovered(np.asarray(x),k,s))
        if es.result.fbest<best[0]: best=(es.result.fbest,np.array(es.result.xbest))
        if verbose: print("   run %d (%s): U = %.5f"%(r,("random","aligned","mixed")[m],es.result.fbest),flush=True)
        if best[0]<1e-12: break
    return best
if __name__=="__main__":
    k=int(sys.argv[1]); runs=int(sys.argv[2])
    for s in [float(v) for v in sys.argv[3:]]:
        t0=time.time(); f,x=search(k,s,runs=runs,verbose=True); tot,det=uncovered(x,k,s,detail=True)
        print("k=%d s=%.4f: min uncovered skeleton length found = %.6f  (= %.3f * sqrt(1-s));  per edge %s  (%.0fs)"%(k,s,f,f/math.sqrt(1-s),np.round(det,3),time.time()-t0),flush=True)
        os.makedirs("out",exist_ok=True); conf.save("out/best_k%d_s%.4f.json"%(k,s),x,s,"best skeleton coverage found by skel.py")
