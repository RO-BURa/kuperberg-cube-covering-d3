#!/usr/bin/env python3
"""draw.py -- draw the traces of the cubes on the six faces of the unit cube and the uncovered part (black).   usage: draw.py config.json out.png"""
import sys, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MP
from shapely.geometry import Polygon
from shapely.ops import unary_union
from exact import sections, SQP
import conf
NAMES=["x=0 (u=y,v=z)","x=1 (u=y,v=z)","y=0 (u=x,v=z)","y=1 (u=x,v=z)","z=0 (u=x,v=y)","z=1 (u=x,v=y)"]
def draw(x,s,out):
    k=len(x)//6; sec=sections(x,k,s); fig,axs=plt.subplots(2,3,figsize=(13.5,9)); cols=["tab:red","tab:blue","tab:green","tab:orange"]
    for f,polys in enumerate(sec):
        ax=axs[f%2][f//2]; ps=[]
        for i,p in enumerate(polys):
            if p is None: continue
            ax.add_patch(MP(p,closed=True,facecolor=cols[i%4],alpha=0.28,edgecolor=cols[i%4],lw=1.5)); ps.append(Polygon(p))
        ps=[p for p in ps if p.is_valid and p.area>0]; rem=SQP.difference(unary_union(ps)) if ps else SQP
        geoms=[rem] if rem.geom_type=="Polygon" else list(getattr(rem,"geoms",[]))
        for g in geoms:
            if g.geom_type=="Polygon" and g.area>1e-12: ax.add_patch(MP(list(g.exterior.coords),closed=True,facecolor="black",alpha=0.85))
        ax.set_xlim(-0.03,1.03); ax.set_ylim(-0.03,1.03); ax.set_aspect("equal"); ax.set_title("%s  uncovered %.4f"%(NAMES[f],rem.area),fontsize=10)
        ax.plot([0,1,1,0,0],[0,0,1,1,0],"k-",lw=0.8)
    fig.suptitle("traces of K0 (red), K1 (blue), K2 (green) on the faces; black = uncovered;  s=%g"%s); fig.tight_layout(); fig.savefig(out,dpi=70); plt.close(fig)
if __name__=="__main__":
    x,s=conf.load(sys.argv[1]); draw(x,s,sys.argv[2])
