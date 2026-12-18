"""Independent recomputation of two certificates printed in W. Long, arXiv:2612.26604:
Lemma C.1 (midpoint lemma): 8 sign patterns x 4 position vertices x 64 coefficients = 2048 integer
coefficients, all <= 0 (expected 1902 negative, 146 zero); also checks that the printed formula for F_abi
agrees with the quaternion rotation q v q^-1.  Section 6: the identity H - 37A - 17B = (20b+37c)R(1+TS) +
(54+37S)TR(1-R) with b+c+d = 1.  Exact (sympy)."""
import sympy as sp, itertools, re
x,y,z,u,v,w2,h,m,t=sp.symbols('x y z u v w2 h m t')
def qmul(a,b):
  a0,a1,a2,a3=a; b0,b1,b2,b3=b
  return (a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0)
P=[(0,0,0),(1,1,0),(0,sp.Rational(1,2),0),(0,0,h),(1,0,m),(1,0,t)]
def Fformula(Q,a,b,i):
  wq=Q[0]; p=Q[1:]; i-=1; j=(i+1)%3; k=(i+2)%3
  D=[2*P[a][c]-2*P[b][c] for c in range(3)]; X,Y,Z=D[i],D[j],D[k]
  return (wq**2+p[i]**2)*(2-X)+(p[j]**2+p[k]**2)*(2+X)+2*(wq*p[k]-p[i]*p[j])*Y-2*(wq*p[j]+p[i]*p[k])*Z
def Fquat(Q,a,b,i):
  D=(0,)+tuple(2*P[a][c]-2*P[b][c] for c in range(3)); Qb=(Q[0],-Q[1],-Q[2],-Q[3])
  r=qmul(qmul(Q,D),Qb); n2=sum(c*c for c in Q); return 2*n2-r[i]
rows={'+++':'132 152x','++-':'2*101z 101x 501XZ 501XY 132xZ 152Z 152y 152Xy 313yz 343yZ',
'+-+':'431xZ 132 152Z 152y 103xy','+--':'4*131 2*431xZ 6*152yZ 4*252yz 2*103xy 2*503yz 3*503Xy',
'-++':'421xY 521 521YZ 2*102z 313y 313xz 513xz','-+-':'101z 501 501YZ 313y',
'--+':'3*421xY 5*431 6*431Z 5*102z 313xz 3*513xz 6*513xy 2*523y 6*523yZ','---':'131 131Y 503y'}
var={'x':x,'y':y,'z':z}
neg=zero=tot=0; same=True
for sg,terms in rows.items():
  s=[1 if c=='+' else -1 for c in sg]
  Q=(12,5*s[0]*x,5*s[1]*y,5*s[2]*z)
  G=0; G2=0
  for term in terms.split():
    mt=re.fullmatch(r'(?:(\d+)\*)?(\d)(\d)(\d)([a-zA-Z]*)',term)
    co=int(mt.group(1) or 1); a,b,i=int(mt.group(2)),int(mt.group(3)),int(mt.group(4))
    f=co
    for ch in mt.group(5): f*= var[ch] if ch.islower() else 1-var[ch.lower()]
    G+=f*Fformula(Q,a,b,i); G2+=f*Fquat(Q,a,b,i)
  if sp.expand(G-G2)!=0: same=False
  for vert in [(0,0,1),(1,0,0),(1,1,1),(1,0,1)]:
    g=G.subs({h:vert[0],m:vert[1],t:vert[2]})
    g=sp.expand(sp.together(g.subs({x:u/(1+u),y:v/(1+v),z:w2/(1+w2)})*((1+u)*(1+v)*(1+w2))**3))
    g=sp.cancel(g); Pg=sp.Poly(g,u,v,w2)
    cs=[Pg.coeff_monomial(u**a*v**b*w2**c) for a in range(4) for b in range(4) for c in range(4)]
    assert sp.Poly(g,u,v,w2).degree(u)<=3
    tot+=len(cs); neg+=sum(1 for c in cs if c<0); zero+=sum(1 for c in cs if c==0)
    assert all(c<=0 for c in cs),(sg,vert)
print('formula==quaternion conj:',same,' coeffs',tot,'negative',neg,'zero',zero)

T,R,S,b,c,d=sp.symbols('T R S b c d')
A=T*(1+R**2)-(1-d)*R*(1+T*S)-(1-T*R**2*S)
B=T*(1+R**2)-(1-b)*R*(1+T*S)
H=54*T-37+R*(54*T-17+20*T*S)
rhs=(20*b+37*c)*R*(1+T*S)+(54+37*S)*T*R*(1-R)
print("section 6 identity, difference:",sp.simplify((H-37*A-17*B-rhs).subs(d,1-b-c)))
