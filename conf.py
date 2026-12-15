#!/usr/bin/env python3
"""conf.py -- reading and writing configurations.
   A configuration is a JSON file {"side": s, "cubes": [{"centre": [x,y,z], "rotvec": [rx,ry,rz]}, ...]}:
   cube i is  centre_i + R_i [-s/2, s/2]^3  with R_i the rotation of rotation vector rotvec_i (axis times angle).
   Internally a configuration is a flat array x = [centre(3), rotvec(3)] per cube."""
import json, numpy as np
def load(path):
    with open(path) as f: d=json.load(f)
    x=np.array([v for c in d["cubes"] for v in (list(c["centre"])+list(c["rotvec"]))],dtype=float)
    return x,float(d["side"])
def save(path,x,s,note=""):
    X=np.asarray(x,dtype=float).reshape(-1,6)
    d={"side":float(s),"note":note,"cubes":[{"centre":[float(v) for v in r[:3]],"rotvec":[float(v) for v in r[3:]]} for r in X]}
    with open(path,"w") as f: json.dump(d,f,indent=1); f.write("\n")
