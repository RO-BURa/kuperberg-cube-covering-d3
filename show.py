#!/usr/bin/env python3
"""show.py -- describe a configuration: axes of each cube (written as close to the identity as possible), vertices of the unit cube it contains, and the
   intervals it covers on the 12 edges.   usage: show.py config.json"""
import sys, itertools, numpy as np
from scipy.spatial.transform import Rotation as Rot
from skel import uncovered, EDGES, intervals
from patterns import V
import conf
def canon_axes(R):
    """reorder / flip the axes of the cube (columns of R) so that the matrix is as close to the identity as possible"""
    best=None
    for perm in itertools.permutations(range(3)):
        M=R[:,perm]; sg=np.sign(np.diag(M)); sg[sg==0]=1; M=M*sg; t=np.trace(M)
        if best is None or t>best[0]: best=(t,M)
    return best[1]
def vertices_inside(x,s):
    X=np.asarray(x).reshape(-1,6); VA=np.array(V,float); out=[]
    for r in X:
        u=(VA-r[:3])@Rot.from_rotvec(r[3:]).as_matrix(); out.append([V[j] for j in range(8) if np.all(np.abs(u[j])<=s/2)])
    return out
def show(x,s):
    X=np.asarray(x).reshape(-1,6); k=len(X); vin=vertices_inside(x,s)
    for i in range(k):
        M=canon_axes(Rot.from_rotvec(X[i,3:]).as_matrix()); ang=np.degrees(np.arccos(np.clip(np.diag(M),-1,1)))
        print("cube %d centre %s  axes (columns):"%(i,np.round(X[i,:3],4))); print(np.round(M,4)); print("   angles of the axes to e_x,e_y,e_z (deg): %s ; vertices inside: %s"%(np.round(ang,2),vin[i]))
    tot,det=uncovered(np.asarray(x),k,s,detail=True); I=intervals(np.asarray(x),k,s)
    print("uncovered skeleton length %.6f"%tot)
    for e,(p,d) in enumerate(EDGES):
        print("  edge from %s dir %s : "%(p.astype(int),"xyz"[int(np.argmax(d))])+"  ".join("K%d[%.4f,%.4f]"%(i,max(I[i,e,0],0),min(I[i,e,1],1)) if I[i,e,1]>I[i,e,0] else "K%d[--]"%i for i in range(k))+"   uncovered %.4f"%det[e])
if __name__=="__main__":
    x,s=conf.load(sys.argv[1]); show(x,s)
