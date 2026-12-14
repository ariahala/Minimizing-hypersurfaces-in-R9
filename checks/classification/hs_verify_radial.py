"""Exact arithmetic check for a nonlinear two-plane radial deformation."""
from fractions import Fraction as Q
from math import comb
def r(x):return Q(str(x))
class Poly(tuple):
 def __new__(cls,a):
  if not isinstance(a,(tuple,list)):a=(a,)
  return tuple.__new__(cls,map(r,a))
 def v(self,j):return self[j] if j<len(self) else Q(0)
 def __add__(self,y):
  y=Poly(y)
  return Poly([self.v(i)+y.v(i) for i in range(max(len(self),len(y)))])
 __radd__=__add__
 def __neg__(self):return Poly([-x for x in self])
 def __sub__(self,y):return self+(-y)
 def __rsub__(self,y):return (-self)+y
 def __mul__(self,y):
  y=Poly(y); z=[0]*(len(self)+len(y)-1)
  for i,v in enumerate(self):
   for j,w in enumerate(y):z[i+j]+=v*w
  return Poly(z)
 __rmul__=__mul__
 def __pow__(self,n):
  assert n>=0
  return Poly(1) if n==0 else self*(self**(n-1))
 def deriv(self):return Poly([i*x for i,x in enumerate(self) if i])
 def at(self,t):
  v=0
  for x in reversed(self):v=t*v+x
  return v
 def bez(self,n):return [sum(self.v(i)*Q(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]
a=Poly([0,1]);d=1-a;n=Q(5,3)
def bern(c):
 b=len(c)-1
 return sum(r(x)*comb(b,j)*a**j*d**(b-j) for j,x in enumerate(c))
k=bern([2.7,1.42,1.24,1]); h=n*k+d*k.deriv()
L=n+d*bern([-1.4679,-1.1307,.0524,-1.0611,.0522,-.4541,-.1507,-.3089])
for p in [k,h,L]:assert min(p.bez(len(p)-1))>0
def numerator(D=0,W=0,V=0,R=0):
 Y=Q(1,6)+D; Z=2-7*Y
 A=a**2*(a**2+(1-a**2)*Z)
 B=a*(a**2*Y+(1-a**2)*W)
 C=a**2*(Q(1,6)+Q(2,3)*D-2*V-Q(1,3)*W)+(1-a**2)*R
 F=a*(1+d*(1-7*Y))
 P=h*F+d*k*F.deriv()
 U=A*h*h+14*B*d*h*k+49*C*d*d*k*k+L*L-2*P*L
 t=Poly([0,1])
 p=U.at(1-t**3)
 assert all(z==0 for z in p[:6])
 return Poly(p[6:])*Q(3,2)
def split(b):
 l=[b[0]];r=[b[-1]]
 for _ in range(len(b)-1):
  b=[(x+y)/2 for x,y in zip(b,b[1:])]
  l.append(b[0]);r.append(b[-1])
 return l,r[::-1]
def integrate(H,F,depth):
 # enclose H/F on [0,1] against the line interpolating its endpoint values.
 if depth:
  terms=[integrate(h,f,depth-1) for h,f in zip(split(H),split(F))]
  return tuple((x+y)/2 for x,y in zip(*terms))
 n=len(H)
 x,y=H[0]/F[0],H[-1]/F[-1]
 assert min(F)>0
 v=[Q(0)]+[((n-j)*H[j]+j*H[j-1]-(n-j)*x*F[j]-j*y*F[j-1])/((n-j)*F[j]+j*F[j-1]) for j in range(1,n)]
 m=10**10
 return Q(int((((x+y)/2+min(v))*m)//1),m),-Q(int(((-(x+y)/2-max(v))*m)//1),m)
def verify(depth=7):
 p=numerator()
 t=Poly([0,1])
 f=L.at(1-t**3)
 lo=[]
 for h in [p]+[numerator(*[int(i==j) for j in range(4)])-p for i in range(4)]:
  N=max(len(h),len(f))-1
  a0,a1=integrate(h.bez(N),f.bez(N),depth)
  print(float(a0),float(a1))
  lo.append((a0,a1))
 a,b,c,d,e=lo
 assert b[0]>0 and b[1]<r(51.86) and -a[1]>r(.001566)*b[1]
 assert c[1]<r(.437)*b[0] and e[1]<r(1.802)*b[0]
 assert d[1]<-r(1.358)*b[1]
 print('Radial cut verified.')
if __name__=='__main__':verify()
