#!/usr/bin/env python3
"""rat_skel.py -- exact (rational) verification that k cubes of side s cover the 12 edges of the unit cube; also lists, exactly, the
   vertices of the unit cube contained in each cube.
   Each cube: centre c (rationals), rotation matrix from a rational quaternion q (exactly orthogonal with rational entries), side s (rational)."""
import sys, json, itertools
from fractions import Fraction as Fr
def rot(q):
    w,x,y,z=q; n=w*w+x*x+y*y+z*z
    return [[(w*w+x*x-y*y-z*z)/n, 2*(x*y-w*z)/n, 2*(x*z+w*y)/n],
            [2*(x*y+w*z)/n, (w*w-x*x+y*y-z*z)/n, 2*(y*z-w*x)/n],
            [2*(x*z-w*y)/n, 2*(y*z+w*x)/n, (w*w-x*x-y*y+z*z)/n]]
def check_orth(R):
    for i in range(3):
        for j in range(3):
            assert sum(R[k][i]*R[k][j] for k in range(3))==(1 if i==j else 0)
def interval(c,R,s,p0,d):
    """exact parameter interval of {p0 + t d, 0<=t<=1} inside the cube; None if empty"""
    lo=Fr(0); hi=Fr(1)
    for j in range(3):
        u=sum((p0[k]-c[k])*R[k][j] for k in range(3)); v=sum(d[k]*R[k][j] for k in range(3))
        if v==0:
            if abs(u)>s/2: return None
            continue
        t1=(-s/2-u)/v; t2=(s/2-u)/v; a,b=min(t1,t2),max(t1,t2); lo=max(lo,a); hi=min(hi,b)
    return (lo,hi) if lo<=hi else None
def verify(cert,verbose=True):
    s=Fr(cert["side"]); cubes=[([Fr(v) for v in cu["centre"]],rot([Fr(v) for v in cu["quaternion"]])) for cu in cert["cubes"]]
    for c,R in cubes: check_orth(R)
    ok=True; minov=None
    for ax in range(3):
        o=[i for i in range(3) if i!=ax]
        for a in (0,1):
            for b in (0,1):
                p0=[Fr(0)]*3; p0[o[0]]=Fr(a); p0[o[1]]=Fr(b); d=[Fr(0)]*3; d[ax]=Fr(1)
                iv=sorted([I for I in (interval(c,R,s,p0,d) for c,R in cubes) if I is not None]); cur=None; good=bool(iv) and iv[0][0]==0
                if good:
                    cur=iv[0][1]
                    for (lo,hi) in iv[1:]:
                        if lo>cur: good=False; break
                        if hi>cur:
                            ov=cur-lo; minov=ov if minov is None else min(minov,ov); cur=hi
                    good=good and cur==1
                ok=ok and good
                if verbose: print("edge %s at (%d,%d): %s  %s"%("xyz"[ax],a,b,"covered" if good else "NOT COVERED",[(float(l),float(h)) for l,h in iv]))
    return ok,minov
def vertices(cert):
    """exact list, for each cube, of the vertices of [0,1]^3 that it contains"""
    s=Fr(cert["side"]); out=[]
    for cu in cert["cubes"]:
        c=[Fr(v) for v in cu["centre"]]; R=rot([Fr(v) for v in cu["quaternion"]])
        out.append(["".join(map(str,v)) for v in itertools.product((0,1),repeat=3)
                    if all(abs(sum((v[k]-c[k])*R[k][j] for k in range(3)))<=s/2 for j in range(3))])
    return out
if __name__=="__main__":
    cert=json.load(open(sys.argv[1])); ok,minov=verify(cert); print("vertices in each cube (exact):",vertices(cert)); print("ALL 12 EDGES COVERED (exact rational arithmetic):",ok,"; smallest overlap between consecutive intervals:",float(minov) if minov is not None else None)
