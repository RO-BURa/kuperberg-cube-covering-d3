#!/usr/bin/env python3
"""deep.py -- deeper pattern-constrained search for a cover of the 1-skeleton: many structured starts, then iterated small-step polishing of the best few.
   usage: deep.py <pattern index 0..6> <s> <starts> <seed>
   "pen" in the output is the amount by which prescribed vertices stick out of their cubes; a result with U=0 and pen>0 is a skeleton cover of another pattern."""
import sys, os, math, time, numpy as np, cma
from skel import uncovered
from patterns import pats, kind
from pat_skel import pen, seed_cube, obj
import conf
def run(x0,sig0,stds,parts,s,rng,maxfev):
    es=cma.CMAEvolutionStrategy(x0,sig0,dict(verbose=-9,maxfevals=maxfev,popsize=32,seed=int(rng.integers(1<<30))+1,tolfun=1e-15,tolx=1e-14,CMA_stds=stds))
    es.optimize(lambda y: obj(y,parts,s)); return es.result.fbest,np.array(es.result.xbest)
if __name__=="__main__":
    n=int(sys.argv[1]); s=float(sys.argv[2]); starts=int(sys.argv[3]); seed=int(sys.argv[4]); parts=pats[n]; rng=np.random.default_rng(seed); eps=math.sqrt(1-s)
    pool=[]; t0=time.time(); tag="".join(kind(p) for p in parts); os.makedirs("out",exist_ok=True)
    for r in range(starts):
        sc=[seed_cube(P,s,rng) for P in parts]; x0=np.concatenate([a for a,_ in sc]); ty="".join(t for _,t in sc)
        sig={"A":2*eps,"P":0.03,"G":0.08,"x":0.2}; sig0=max(sig[t] for t in ty)
        f,xb=run(x0,sig0,list(np.concatenate([[sig[t]/sig0]*6 for t in ty])),parts,s,rng,12000); pool.append((f,ty,xb))
    pool.sort(key=lambda t:t[0]); print("pat %d %s s=%.5f: stage 1 best values %s [%.0fs]"%(n,tag,s,[round(p[0],5) for p in pool[:8]],time.time()-t0),flush=True)
    best=(1e9,None)
    for (f,ty,x) in pool[:6]:
        for sg in (0.01,0.003,0.001,0.0003,0.0001,0.003,0.0003):
            f2,x2=run(x,sg,[1.0]*18,parts,s,rng,16000)
            if f2<f: f,x=f2,x2
            if f<1e-13: break
        print("   polished (%s): U=%.6f pen=%.1e [%.0fs]"%(ty,uncovered(x,3,s),pen(x,parts,s),time.time()-t0),flush=True)
        if f<best[0]: best=(f,x); conf.save("out/deep_%d_%.5f_%d.json"%(n,s,seed),x,s,"deep.py pattern %d"%n)
        if f<1e-13: print("SKELETON COVERED",flush=True); break
    tot,det=uncovered(best[1],3,s,detail=True)
    print("RESULT pat %d %s s=%.5f best U=%.6f = %.3f*sqrt(eta); pen %.1e; per-edge %s"%(n,tag,s,tot,tot/eps,pen(best[1],parts,s)," ".join("%.4f"%d for d in det)),flush=True)
