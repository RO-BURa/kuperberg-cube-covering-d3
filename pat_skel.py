#!/usr/bin/env python3
"""pat_skel.py -- for a vertex pattern (partition of the 8 vertices into 3 parts, cube i must contain part i), minimise the exact uncovered length of the 1-skeleton.
   usage: pat_skel.py <pattern index 0..6> <s> <runs> <seed>          (pattern indices as printed by patterns.py)
   Seeds are of three types: A almost aligned with the unit cube, P prism about a coordinate axis, G generic."""
import sys, os, math, time, numpy as np, cma
from scipy.spatial.transform import Rotation as Rot
from skel import uncovered
from patterns import pats, V, kind
import conf
VA=np.array(V,dtype=float)
def pen(x,parts,s):
    """total amount by which the prescribed vertices stick out of their cubes"""
    X=np.asarray(x).reshape(3,6); p=0.0
    for i,P in enumerate(parts):
        if not P: continue
        R=Rot.from_rotvec(X[i,3:]).as_matrix(); u=(VA[sorted(P)]-X[i,:3])@R
        p+=np.maximum(np.abs(u)-s/2,0).sum()
    return p
def fit_centre(R,pts,s,rng):
    u=pts@R; lo=u.min(axis=0); hi=u.max(axis=0)
    if np.any(hi-lo>s): return None
    c=np.array([rng.uniform(hi[k]-s/2,lo[k]+s/2) for k in range(3)])       # centre in the frame of the cube
    return R@c
def seed_cube(P,s,rng):
    eps=math.sqrt(1-s); pts=VA[sorted(P)] if P else None
    for _ in range(4000):
        t=rng.choice(["A","P","G"],p=[0.4,0.35,0.25])
        if t=="A": R=Rot.from_rotvec(rng.normal(0,rng.choice([1.5,3,6])*eps,3))
        elif t=="P":
            j=int(rng.integers(3)); ax=np.zeros(3); ax[j]=1; R=Rot.from_rotvec(rng.normal(0,rng.choice([1.5,3,6])*eps,3))*Rot.from_rotvec(ax*math.radians(rng.uniform(5,85)))
        else: R=Rot.random(random_state=int(rng.integers(1<<30)))
        Rm=R.as_matrix()
        if pts is None: return np.concatenate([rng.uniform(0.2,0.8,3),R.as_rotvec()]),t
        c=fit_centre(Rm,pts,s,rng)
        if c is not None: return np.concatenate([c,R.as_rotvec()]),t
    return np.concatenate([pts.mean(axis=0),Rot.random(random_state=int(rng.integers(1<<30))).as_rotvec()]),"x"
def obj(x,parts,s): return uncovered(np.asarray(x),3,s)+20*pen(x,parts,s)
if __name__=="__main__":
    n=int(sys.argv[1]); s=float(sys.argv[2]); runs=int(sys.argv[3]); seed=int(sys.argv[4]); parts=pats[n]; rng=np.random.default_rng(seed); eps=math.sqrt(1-s)
    best=(1e9,None,None); t0=time.time(); os.makedirs("out",exist_ok=True)
    for r in range(runs):
        sc=[seed_cube(P,s,rng) for P in parts]; x0=np.concatenate([a for a,_ in sc]); ty="".join(t for _,t in sc)
        sig={"A":2*eps,"P":0.03,"G":0.08,"x":0.2}; sig0=max(sig[t] for t in ty)
        es=cma.CMAEvolutionStrategy(x0,sig0,dict(verbose=-9,maxfevals=16000,popsize=32,seed=int(rng.integers(1<<30))+1,tolfun=1e-14,tolx=1e-13,
                                                 CMA_stds=list(np.concatenate([[sig[t]/sig0]*6 for t in ty]))))
        es.optimize(lambda y: obj(y,parts,s)); f=es.result.fbest; xb=np.array(es.result.xbest)
        if f<best[0]: best=(f,xb,ty); conf.save("out/ps_%d_%.4f_%d.json"%(n,s,seed),xb,s,"pat_skel.py pattern %d"%n)
        print("pat %d %s start %s: U=%.5f pen=%.2e | best %.5f (%s) [%.0fs]"%(n,"".join(kind(p) for p in parts),ty,uncovered(xb,3,s),pen(xb,parts,s),best[0],best[2],time.time()-t0),flush=True)
        if best[0]<1e-13: print("SKELETON COVERED",flush=True); break
    tot,det=uncovered(best[1],3,s,detail=True)
    print("RESULT pat %d s=%.4f best U=%.6f = %.3f*sqrt(eta); per-edge %s"%(n,s,best[0],best[0]/eps,np.round(det,4)),flush=True)
