"""Exact upper bound E[(S−6)^2]+15 E[S−6] ≤ 4.32 for the squared curvature S."""
from fractions import Fraction as Q
from math import comb
f=list(map(Q,'3.0543148009 -.3337964660 2.3049572322 1.8528578356 -14.5222232323 22.8560278256 -15.1069049043 4.5648514136 -.5216953114'.split()))
n=2*len(f)
D=Q('4.32')
x=Q(5,2)
p=[Q(0)]*(n+1)
p[0]=D+54
p[2]=-18
p[4]=-36
for i,a in enumerate(f):
 for j,b in enumerate(f):
  m=i+j
  u=1-Q(3*i*j,3*m-2)
  p[m]-=a*b*(6*u+Q(1,4))
  p[m+2]+=6*a*b*u

def positive(b):
 if min(b)>0:return
 assert min(b[0],b[-1])>0
 v,w=[b[0]],[b[-1]]
 while len(b)>1:
  b=[(r+t)/2 for r,t in zip(b,b[1:])]
  v.append(b[0]);w.append(b[-1])
 positive(v)
 positive(w[::-1])
b=[sum(p[k]*x**k*comb(j,k)/comb(n,k) for k in range(j+1)) for j in range(n+1)]
F=sum(a*x**i for i,a in enumerate(f))
print('tail gap',float(F**2-24*x**2))
assert F**2>24*x**2
positive(b)
print('verified')
