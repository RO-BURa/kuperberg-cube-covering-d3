#!/usr/bin/env python3
"""exact.py -- uncovered area of the boundary of the unit cube under k cubes of side s (polygon clipping on each of the 6 faces)."""
import sys, math, numpy as np
from scipy.spatial.transform import Rotation as Rot
from shapely.geometry import Polygon
from shapely.ops import unary_union
FACES=[]
for ax in range(3):
    o=[i for i in range(3) if i!=ax]
    for a in (0.0,1.0):
        p0=np.zeros(3); p0[ax]=a; eu=np.zeros(3); eu[o[0]]=1.0; ev=np.zeros(3); ev[o[1]]=1.0; FACES.append((p0,eu,ev))
SQ=[(0.0,0.0),(1.0,0.0),(1.0,1.0),(0.0,1.0)]; SQP=Polygon(SQ)
def clip(poly,a,b,c):
    """keep the part with a*u + b*v <= c"""
    out=[]; n=len(poly)
    for i in range(n):
        p=poly[i]; q=poly[(i+1)%n]; fp=a*p[0]+b*p[1]-c; fq=a*q[0]+b*q[1]-c
        if fp<=0: out.append(p)
        if (fp<0 and fq>0) or (fp>0 and fq<0):
            t=fp/(fp-fq); out.append((p[0]+t*(q[0]-p[0]),p[1]+t*(q[1]-p[1])))
    return out
def sections(x,k,s):
    X=np.asarray(x).reshape(k,6); c=X[:,:3]; R=Rot.from_rotvec(X[:,3:]).as_matrix(); out=[]
    for (p0,eu,ev) in FACES:
        polys=[]
        for i in range(k):
            w0=(p0-c[i])@R[i]; wu=eu@R[i]; wv=ev@R[i]; poly=SQ
            for j in range(3):
                poly=clip(poly,wu[j],wv[j],s/2-w0[j])
                if len(poly)<3: break
                poly=clip(poly,-wu[j],-wv[j],s/2+w0[j])
                if len(poly)<3: break
            polys.append(poly if len(poly)>=3 else None)
        out.append(polys)
    return out
def uncovered_area(x,k,s,detail=False):
    tot=0.0; det=[]
    for polys in sections(x,k,s):
        ps=[Polygon(p) for p in polys if p is not None]; ps=[p for p in ps if p.is_valid and p.area>0]
        if ps: rem=SQP.difference(unary_union(ps)); a=rem.area
        else: a=1.0
        tot+=a; det.append(a)
    return (tot,det) if detail else tot
if __name__=="__main__":
    import conf
    x,s=conf.load(sys.argv[1]); tot,det=uncovered_area(x,len(x)//6,s,detail=True); print("uncovered boundary area: %.6e ; per face (x0,x1,y0,y1,z0,z1): %s"%(tot,np.array2string(np.array(det),precision=6)))
