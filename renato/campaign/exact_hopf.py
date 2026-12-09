"""Exact algebraic sign certificate on the positive-h Hopf surface.
Coordinates X=x/gamma-1, Y=(y-x)/gamma, Z=z-(r-1).
q_X=1 (positive change of normalization relative to Euclidean norm).
j=i*omega, j^2=-W; calculations in Q(k,t,b)[j].
"""
import sympy as S
from sympy.polys.fields import field
from sympy.polys.domains import QQ
K,k,t,b=field('k,t,b',QQ)
s=k-1; e=t/b; c=b*k*(k+t)/(k-2-t); W=2*t*k*s/(k-2-t)
class J:
 def __init__(self,a=0,d=0): self.a=K(a);self.d=K(d)
 def __add__(self,o):
  if not isinstance(o,J):o=J(o)
  return J(self.a+o.a,self.d+o.d)
 __radd__=__add__
 def __neg__(self):return J(-self.a,-self.d)
 def __sub__(self,o):return self+-o if isinstance(o,J) else self+J(-o)
 def __rsub__(self,o):return -self+o
 def __mul__(self,o):
  if not isinstance(o,J):o=J(o)
  return J(self.a*o.a-W*self.d*o.d,self.a*o.d+self.d*o.a)
 __rmul__=__mul__
 def __truediv__(self,o):
  if not isinstance(o,J):o=J(o)
  den=o.a**2+W*o.d**2
  return self*J(o.a/den,-o.d/den)
 def __rtruediv__(self,o):return J(o)/self
 def conj(self):return J(self.a,-self.d)
j=J(0,1); zero=J(); q=[J(1),j/s,(W-j*k)/s];qb=[u.conj() for u in q]
def B(x,y):
 a,d,z=x; u,v,h=y
 return [zero,-a*h-u*z,(2*a*u+a*v+u*d)*(e*c)+(z*(2*u+v)+h*(2*a+d))*c-z*h*(2*b)]
def C(x,y,z):
 a,d,h=x; u,v,j=y; l,m,n=z
 return [zero,zero,(h*(2*u*l+u*m+l*v)+j*(2*a*l+a*m+l*d)+n*(2*a*u+a*v+u*d))*c]
L=[J(2*e*c)/j,-j-t,J(1)];norm=sum(u*v for u,v in zip(L,q));L=[u/norm for u in L]
A=[[zero,J(s),zero],[zero,J(-k),J(-1)],[J(2*e*c),J(e*c),J(-t)]]
def mv(A,v):return [sum(x*y for x,y in zip(row,v)) for row in A]
def check(x,y):assert all(v.a==w.a and v.d==w.d for v,w in zip(x,y))
check(mv(A,q),[j*u for u in q])
check(mv(list(zip(*A)),L),[j*u for u in L])
f=B(q,qb); z=-f[1];h11=[(f[2]+z*t)/(2*e*c),zero,z]
check(mv(A,h11),f)
f=B(q,q);lam=2*j
D=J(-2*e*c)-lam*(e*c/s)-(lam+t)*(lam+k)*lam/s
a=(f[2]-(lam+t)*f[1])/D;d=lam*a/s;z=f[1]-(lam+k)*d;h20=[a,d,z]
check([lam*u-v for u,v in zip(h20,mv(A,h20))],f)
G=[u-2*v+w for u,v,w in zip(C(q,q,qb),B(q,h11),B(qb,h20))]
val=sum(u*v for u,v in zip(L,G));expr=S.factor(val.a.as_expr())
k,t,b=S.symbols('k t b')
W=2*t*k*(k-1)/(k-2-t)
den=(k-2-t)**3*((k+t)**2+4*W)*((k+t)**2+W)
P=S.factor(expr*den/(2*k*t))
P=S.Poly(P,b)
bm=t*(k-2-t)/(k*(k+t))
assert S.factor(P.nth(2)-2*k**2*(t-k)*(k-2)*(k+t)**2)==0
# Constant and endpoint. Dividing out positive factors keeps polynomial.
F0=S.cancel(P.nth(0)/(t*(k-2-t)))
F1=S.cancel(P.as_expr().subs(b,bm)*(k+t)/(t*(k-2-t)))
a,v=S.symbols('a v')
for F in [F0,F1]:
 deg=S.degree(F,t)
 poly=S.Poly(S.cancel((1+v)**deg*F.subs(t,(k-2)*v/(1+v))).subs(k,a+2).expand(),a,v)
 assert all(co>0 for co in poly.coeffs())
 print('positive coefficients:',deg,len(poly.terms()),'degree a',poly.degree(a))
 print(S.Poly(poly.as_expr(),v))
print('P coefficients:')
for i in range(3):print(i,S.factor(P.nth(i)))
print('F0',F0)
print('F1',F1)
print('SUCCESS: strict concavity and positive endpoints for all sigma>1,h>0.')
# Compare sign-normalization with the original coordinates at the two Hopf points.
import numpy as np
from hopf import calcular
for r in [40-10*np.sqrt(3),40+10*np.sqrt(3)]:
 omega,ell=calcular(r);gamma=np.sqrt(.1*(r-1))
 # in physical coordinates, q=(gamma,gamma*(1+j/s), Z)
 qnorm2=gamma**2*(2+(omega/10)**2)+((omega**2/10)**2+(11*omega/10)**2)
 val=float(expr.subs({k:11,t:.1*r,b:.1}))
 v=val/(2*omega*qnorm2)
 print(r,omega,ell,v, 'relative error',abs(v/ell-1))
 assert abs(v/ell-1)<1e-9
