"""Independent exact checks of two constructions in W. Long, arXiv:2612.26604 (2026), sections 2 and 3.1.
Section 2: four cubes of side < 1 cover [0,1]^3 (here: exact rational membership of the 8 vertices and of
random rational sample points; a sample check, not a proof).  Section 3.1: three cubes of side < 1 cover all
twelve edges (exact check on a grid of 4001 points per edge) and all miss the point (1, 1/200, 1/2).
Written for this repository from the formulas printed in the paper."""
from fractions import Fraction as Fr
import random, itertools
def cs(r): return ((1-r*r)/(1+r*r), 2*r/(1+r*r))
t=Fr(1,1000); eps=Fr(1,300)
cA,sA=cs(t); cB,sB=cs(t/4); L=cB
assert L==Fr(15999999,16000001)
P=lambda c,s,v:(c*v[0]+s*v[2], -s*v[0]+c*v[2], v[1])
M=[(1356,-75,560),(0,1456,195),(-565,-180,1344)]
for i in range(3):
  for j in range(3):
    assert sum(M[i][k]*M[j][k] for k in range(3))==(1469**2 if i==j else 0)
mul=lambda v:tuple(sum(M[i][k]*v[k] for k in range(3)) for i in range(3))
cubes=[ (lambda v:P(cA,sA,v), (0,-sA,0), L),
        (lambda v:P(cB,sB,(1-v[0],v[1],1-v[2])), (0,-sB,0), L),
        (lambda v:mul((v[0],1-v[2],v[1])), (-80,-5,-750), 1466),
        (lambda v:mul((v[0],1-v[2],1-v[1])), (-80,-5,-750), 1466)]
def inside(k,v):
  f,b,d=cubes[k]; p=f(v); return all(b[i]<=p[i]<=b[i]+d for i in range(3))
# random exact rational points, plus biased near the thin regions
random.seed(1); bad=0; N=0
def rnd(): return Fr(random.randrange(0,10**6+1),10**6)
for it in range(20000):
  v=[rnd(),rnd(),rnd()]
  m=it%4
  if m==1: v[0]=v[0]*Fr(1,100); v[2]=1-v[2]*Fr(1,100)
  if m==2: v[1]=1-v[1]*Fr(1,10**5)
  if m==3: v[0]=v[0]*Fr(1,100); v[2]=1-v[2]*Fr(1,100); v[1]=1-v[1]*Fr(1,10**5)
  N+=1
  if not any(inside(k,v) for k in range(4)): bad+=1; print('MISS',[float(x) for x in v])
# all 8 vertices exactly
for v in itertools.product([Fr(0),Fr(1)],repeat=3):
  assert any(inside(k,v) for k in range(4)),v
print('sec2 points',N,'missed',bad,'sides',float(L),1466/1469)

# ---- section 3.1 ----

c,s=cs(Fr(1,20000)); d,t=cs(Fr(1,100))
N=[(120,0,35),(-21,100,72),(-28,-75,96)]
V=[(c,s,0),(-s*d,c*d,t),(s*t,-c*t,d)]
mv=lambda A,v:tuple(sum(A[i][k]*v[k] for k in range(3)) for i in range(3))
for A,n2 in ((N,125**2),(V,1)):
  for i in range(3):
    for j in range(3): assert sum(A[i][k]*A[j][k] for k in range(3))==(n2 if i==j else 0)
def in1(v):
  p=mv(N,v); lo=(0,-21,-103); return all(lo[i]<=p[i]<=lo[i]+Fr(125*99,100) for i in range(3))
def in2(v):
  p=mv(V,(v[0],v[1],1-v[2])); lo=(0,-s*d,-c*t); return all(lo[i]<=p[i]<=lo[i]+c for i in range(3))
in3=lambda v:in2((1-v[0],1-v[1],v[2]))
cov=lambda v:in1(v) or in2(v) or in3(v)
n=4000;miss=0
for e in range(12):
  ax=e//4; o=[(0,0),(0,1),(1,0),(1,1)][e%4]
  for k in range(n+1):
    v=[None]*3; v[ax]=Fr(k,n); others=[i for i in range(3) if i!=ax]
    v[others[0]],v[others[1]]=Fr(o[0]),Fr(o[1])
    if not cov(v): miss+=1; print('edge miss',ax,o,k)
p=(Fr(1),Fr(1,200),Fr(1,2)); print('edges grid missed',miss,'; point p covered?',cov(p))
# side of cube 1: 125*99/100/125 = .99
