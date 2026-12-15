#!/usr/bin/env python3
"""camp.py -- campaign: search for a covering of the whole boundary of the unit cube by 3 cubes of side s, from structured seeds.
   objective G = uncovered boundary area + lam * uncovered skeleton length.   Seed types: A almost aligned, P prism about a coordinate axis, G generic.
   usage: camp.py <s> <seed> <time budget in seconds> <lam> <tag>
   (Three convex sets cover the unit cube if and only if they cover its boundary, so G = 0 would be a covering.)"""
import sys, os, math, time, numpy as np, cma
from scipy.spatial.transform import Rotation as Rot
from exact import uncovered_area
from skel import uncovered
import conf
def seed_cube(t,rng,eps):
    if t=="A":
        c=rng.choice([1.0,2.0,4.0]); return np.concatenate([0.5+rng.normal(0,c*eps,3),rng.normal(0,c*eps,3)])
    if t=="P":
        j=int(rng.integers(3)); th=math.radians(rng.uniform(8,82)); ax=np.zeros(3); ax[j]=1.0
        R=Rot.from_rotvec(rng.normal(0,2*eps,3))*Rot.from_rotvec(ax*th); c=0.5+rng.uniform(-0.45,0.45,3); c[j]=0.5+rng.normal(0,2*eps)
        return np.concatenate([c,R.as_rotvec()])
    return np.concatenate([rng.uniform(0.15,0.85,3),Rot.random(random_state=int(rng.integers(1<<30))).as_rotvec()])
def G(x,s,lam): return uncovered_area(x,3,s)+lam*uncovered(np.asarray(x),3,s)
if __name__=="__main__":
    s=float(sys.argv[1]); seed=int(sys.argv[2]); budget=float(sys.argv[3]); lam=float(sys.argv[4]); tag=sys.argv[5]
    rng=np.random.default_rng(seed); eps=math.sqrt(1-s); t0=time.time(); best={}; allbest=(1e9,None,None); os.makedirs("out",exist_ok=True)
    combos=["AAA","AAP","AAG","APP","APG","AGG","PPP","PPG","PGG","GGG"]; r=0
    while time.time()-t0<budget:
        cb=combos[r%len(combos)]; r+=1
        x0=np.concatenate([seed_cube(t,rng,eps) for t in cb]); sig={"A":2*eps,"P":0.05,"G":0.15}
        sig0=max(sig[t] for t in cb) if "G" in cb or "P" in cb else 3*eps
        es=cma.CMAEvolutionStrategy(x0,sig0,dict(verbose=-9,maxfevals=24000,popsize=36,seed=int(rng.integers(1<<30))+1,tolfun=1e-15,tolx=1e-13,
                                                 CMA_stds=list(np.concatenate([[sig[t]/sig0]*6 for t in cb]))))
        es.optimize(lambda y: G(y,s,lam)); f=es.result.fbest; xb=np.array(es.result.xbest); a=uncovered_area(xb,3,s); u=uncovered(xb,3,s)
        if cb not in best or f<best[cb][0]: best[cb]=(f,a,u)
        if f<allbest[0]: allbest=(f,xb,cb); conf.save("out/camp_%s.json"%tag,xb,s,"camp.py best")
        print("%s run %d: G=%.5e area=%.5e skel=%.3e | best %.5e (%s) [%.0fs]"%(cb,r,f,a,u,allbest[0],allbest[2],time.time()-t0),flush=True)
        if allbest[0]<1e-13: print("EXACT ZERO FOUND",flush=True); break
    print("SUMMARY",{k:tuple(round(float(v),6) for v in val) for k,val in best.items()},flush=True)
