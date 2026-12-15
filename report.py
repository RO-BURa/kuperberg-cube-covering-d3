#!/usr/bin/env python3
"""report.py -- table for the stored configurations: vertices contained in each cube, uncovered skeleton length, uncovered boundary area per face.
   (floating point; the two skeleton covers are also verified in exact arithmetic by rat_skel.py)        usage: report.py config.json [config.json ...]"""
import sys, numpy as np
from skel import uncovered
from exact import uncovered_area
from show import vertices_inside
import conf
from scipy.spatial.transform import Rotation as Rot
def interior_margin(x,s,n=40):
    """largest value over an n^3 grid of  min_i ( sup-norm distance of the point from the centre of cube i, in the frame of cube i,  minus s/2 );  negative = every grid point is inside some cube"""
    X=np.asarray(x).reshape(-1,6); g=(np.arange(n)+0.5)/n; P=np.stack(np.meshgrid(g,g,g,indexing="ij"),-1).reshape(-1,3); best=np.full(len(P),np.inf)
    for r in X: best=np.minimum(best,np.abs((P-r[:3])@Rot.from_rotvec(r[3:]).as_matrix()).max(axis=1)-s/2)
    return best.max()
if __name__=="__main__":
    for path in sys.argv[1:]:
        x,s=conf.load(path); k=len(x)//6; u=uncovered(x,k,s); a,det=uncovered_area(x,k,s,detail=True); vin=vertices_inside(x,s)
        print("%s\n   side %g, %d cubes, vertices per cube %s\n   uncovered skeleton length %.6f ; uncovered boundary area %.6f ; per face (x0,x1,y0,y1,z0,z1) %s"%(path,s,k,[len(v) for v in vin],u,a,np.array2string(np.array(det),precision=4,suppress_small=True)))
        if a==0: print("   boundary fully covered in floating point; interior grid 40^3: largest margin %.4f (negative = all grid points covered)"%interior_margin(x,s))
