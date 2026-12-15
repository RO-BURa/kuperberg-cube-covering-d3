#!/usr/bin/env python3
"""patterns.py -- the vertex patterns.
   A cube of side < 1 contains no two antipodal vertices of the unit cube and no three vertices pairwise at distance sqrt 2 (see note-en.md).
   (1) every such vertex set lies in one face (checked here over all 255 non-empty subsets);
   (2) the partitions of the 8 vertices into at most 3 parts, each inside one face, are listed up to the 48 symmetries: there are 7.
   Kinds of parts: F face (4 vertices), L path of 3 vertices, E edge, D face diagonal, V single vertex, - empty."""
import itertools
V=[(x,y,z) for x in (0,1) for y in (0,1) for z in (0,1)]
idx={v:i for i,v in enumerate(V)}
FACES=[frozenset(i for i,v in enumerate(V) if v[a]==b) for a in range(3) for b in (0,1)]
def adm(S): return len(S)==0 or any(S<=F for F in FACES)
def syms():
    out=[]
    for perm in itertools.permutations(range(3)):
        for fl in itertools.product((0,1),repeat=3):
            out.append([idx[tuple((v[perm[a]]^fl[a]) for a in range(3))] for v in V])
    return out
S48=syms()
def canon(parts):
    best=None
    for m in S48:
        q=tuple(sorted(tuple(sorted(m[i] for i in P)) for P in parts))
        if best is None or q<best: best=q
    return best
def kind(P):
    P=sorted(P); n=len(P)
    if n==0: return "-"
    if n==1: return "V"
    if n==2:
        d=sum(abs(a-b) for a,b in zip(V[P[0]],V[P[1]])); return "E" if d==1 else "D"
    return "L" if n==3 else "F"
def lemma_check():
    """number of vertex sets with no antipodal pair and no three vertices pairwise at distance sqrt 2 that are NOT inside a face (must be 0)"""
    d2=lambda a,b: sum((x-y)**2 for x,y in zip(V[a],V[b])); bad=0
    for r in range(1,9):
        for S in itertools.combinations(range(8),r):
            if any(d2(a,b)==3 for a,b in itertools.combinations(S,2)): continue
            if any(d2(a,b)==2 and d2(a,c)==2 and d2(b,c)==2 for a,b,c in itertools.combinations(S,3)): continue
            if not adm(frozenset(S)): bad+=1
    return bad
seen={}
for lab in itertools.product(range(3),repeat=8):
    parts=[frozenset(i for i in range(8) if lab[i]==k) for k in range(3)]
    if all(adm(P) for P in parts): seen.setdefault(canon(parts),parts)
pats=[sorted(parts,key=lambda p:(-len(p),sorted(p))) for c,parts in sorted(seen.items(),key=lambda kv: sorted([-len(p) for p in kv[1]]))]
if __name__=="__main__":
    print("vertex sets allowed by the vertex lemma but not inside a face:",lemma_check())
    print("patterns up to symmetry:",len(pats))
    for n,ps in enumerate(pats): print(n,"".join(kind(p) for p in ps),[sorted(V[i] for i in p) for p in ps])
