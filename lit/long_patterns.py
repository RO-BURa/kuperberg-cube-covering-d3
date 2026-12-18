"""Independent recount of Table 1 and Appendix D.3 of W. Long, arXiv:2612.26604: vertex owners and edge
insertions for three cubes covering the edges of [0,1]^3, filtered by the necessary conditions of Lemma 3 as
described in Appendix D.2.  Expected: 87840, 6624, 5760, 2808 labeled patterns, 16 orbits.  Code written for
this repository from the description in the paper (exact, combinatorial)."""
import itertools
V=list(range(8)); bits=lambda v:((v>>2)&1,(v>>1)&1,v&1)  # string xyz, x = high bit
def vid(x,y,z): return 4*x+2*y+z
edges=[]  # order x00,x01,x10,x11, 0y0,0y1,1y0,1y1, 00z,01z,10z,11z
for a,b in [(0,0),(0,1),(1,0),(1,1)]: edges.append((vid(0,a,b),vid(1,a,b),0,(a,b)))
for a,b in [(0,0),(0,1),(1,0),(1,1)]: edges.append((vid(a,0,b),vid(a,1,b),1,(a,b)))
for a,b in [(0,0),(0,1),(1,0),(1,1)]: edges.append((vid(a,b,0),vid(a,b,1),2,(a,b)))
opp={}
for i,(u,w,d,f) in enumerate(edges):
  for j,(u2,w2,d2,f2) in enumerate(edges):
    if d==d2 and f2==(1-f[0],1-f[1]): opp[i]=j
par=lambda v:sum(bits(v))%2
def ham(u,v): return sum(a!=b for a,b in zip(bits(u),bits(v)))
nedges=lambda S:sum(1 for (u,w,_,_) in edges if u in S and w in S)
def ok_owner(S):
  for u in S:
    if 7-u in S: return False
  for p in (0,1):
    if sum(1 for v in S if par(v)==p)>=3: return False
  if len(S)==4 and nedges(S)!=4: return False
  return True
# faces: fix coord k to value c
faces=[(k,c) for k in range(3) for c in (0,1)]
def onface(v,f): return bits(v)[f[0]]==f[1]
def edge_on_face(e,f):
  u,w,_,_=edges[e]; return onface(u,f) and onface(w,f)
L='ABD'
rows=[0]*4; surv=[]
for word in itertools.product(range(3),repeat=8):
  S=[set(v for v in V if word[v]==J) for J in range(3)]
  if not all(ok_owner(s) for s in S): continue
  M=[i for i,(u,w,_,_) in enumerate(edges) if word[u]!=word[w]]
  for r in range(len(M)+1):
    for ins in itertools.combinations(M,r):
      ins=set(ins)
      E=[set(i for i,(u,w,_,_) in enumerate(edges) if word[u]==J or word[w]==J or i in ins) for J in range(3)]
      rows[0]+=1
      bad=False
      for J in range(3):
        for u,w in itertools.combinations(S[J],2):
          if ham(u,w)==2:  # face diagonal
            k=[i for i in range(3) if bits(u)[i]==bits(w)[i]][0]
            f=(k,1-bits(u)[k])
            if any(edge_on_face(e,f) for e in E[J]): bad=True
      if bad: continue
      rows[1]+=1
      for J in range(3):
        for i,(u,w,_,_) in enumerate(edges):
          if u in S[J] and w in S[J] and opp[i] in E[J]: bad=True
      if bad: continue
      rows[2]+=1
      for d in range(3):
        tot=0; strict=False
        for J in range(3):
          es=[i for i in E[J] if edges[i][2]==d]
          n=len(es); o=sum(1 for i in es if opp[i] in es)//2
          U=1 if o==2 else n-o; tot+=U; strict|= o>0
        if tot<4 or (tot==4 and strict): bad=True
      if bad: continue
      rows[3]+=1; surv.append((word,frozenset(ins)))
print('labeled counts',rows)
# orbits under 48 symmetries x 6 renamings
syms=[]
for perm in itertools.permutations(range(3)):
  for fl in itertools.product((0,1),repeat=3):
    def g(v,perm=perm,fl=fl):
      b=bits(v); nb=[b[perm[i]]^fl[i] for i in range(3)]; return vid(*nb)
    syms.append(g)
eidx={frozenset((u,w)):i for i,(u,w,_,_) in enumerate(edges)}
seen=set(); orbits=[]
survset=set(surv)
def canon(p):
  word,ins=p; out=[]
  for g in syms:
    for ren in itertools.permutations(range(3)):
      nw=[None]*8
      for v in V: nw[g(v)]=ren[word[v]]
      ni=frozenset(eidx[frozenset((g(edges[i][0]),g(edges[i][1])))] for i in ins)
      out.append((tuple(nw),ni))
  return out
for p in surv:
  if p in seen: continue
  orb=set(canon(p)); seen|=orb; orbits.append((p,len(orb & survset)))
print('orbits',len(orbits),'sizes sum',sum(s for _,s in orbits))
def name(p):
  word,ins=p
  m=sum(1<<i for i in ins); return ''.join(L[c] for c in word)+'/%03x'%m
best=[]
for p,s in orbits:
  orb=canon(p); rep=min(orb,key=lambda q:(''.join(L[c] for c in q[0]),sum(1<<i for i in q[1])))
  best.append((name(rep),s))
for n,s in sorted(best): print(n,s)
