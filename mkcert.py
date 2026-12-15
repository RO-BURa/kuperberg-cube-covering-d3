#!/usr/bin/env python3
"""mkcert.py -- turn a floating-point configuration into a rational certificate for rat_skel.py.
   usage: mkcert.py config.json side_as_fraction out.json [digits]
   Centres and the (unnormalised) quaternions are rounded to `digits` decimals (default 10); the rotation used by rat_skel.py is the exact
   rational rotation matrix of that quaternion, so nothing is approximate in the certificate itself."""
import sys, json
from fractions import Fraction as Fr
from scipy.spatial.transform import Rotation as Rot
import conf
if __name__=="__main__":
    x,s=conf.load(sys.argv[1]); side=sys.argv[2]; digits=int(sys.argv[4]) if len(sys.argv)>4 else 10; D=10**digits
    X=x.reshape(-1,6); cubes=[]
    for r in X:
        q=Rot.from_rotvec(r[3:]).as_quat()                      # (x,y,z,w)
        quat=[q[3],q[0],q[1],q[2]]
        cubes.append({"centre":[str(Fr(round(float(v)*D),D)) for v in r[:3]],"quaternion":[str(Fr(round(float(v)*D),D)) for v in quat]})
    cert={"side":side,"cubes":cubes,"note":"cubes of side %s; rotation matrix = that of the (unnormalised) rational quaternion (w,x,y,z)"%side}
    with open(sys.argv[3],"w") as f: json.dump(cert,f,indent=1); f.write("\n")
    print("wrote",sys.argv[3])
