"""Anisotropic angular radius in the two-plane radial comparison."""
from hs_verify_envelope import Poly,Q,a,r,upper,qx,n,bases
from hs_verify_radial import split
from hs_verify_vrows import rows
from math import isqrt
def coeff2(y,z,w,N=40):
 args=(1,z,y,y*y+y*z-w,w,y*w)
 ts=[1-Q(j*j,N*N) for j in range(N,-1,-1)]
 R=[0]
 for t in ts[1:]:
  v=sum(x*f for x,f in zip(args,qx(t)))
  R.append((Q(isqrt((v*10**24)//1),10**12)-n)/t**3)
 R[0]=R[1]
 S=[0]*8
 for t0,t1,j0,j1 in zip(ts,ts[1:],R,R[1:]):
  D,A,B=bases(t0,t1)
  J=Poly([(j0+j1)/2,(j1-j0)/2]);L=n+J*D
  H=[u+v*J+(J*J if not i else 0) for i,(u,v) in enumerate(zip(A,B))]
  H.extend([-H[2],-H[3]])
  for i,u in enumerate(upper(H,L)):S[i]+=Q(3,2)*(t1-t0)*u
 for j in [2,3]:assert S[j]+S[j+4]<Q(1,10**7)
 return [val*r(1.424578)/r(51.86) for val in S[:6]]
def bz3(p):
 l,a,b,r=p
 return [l,-Q(5,6)*l+3*a-Q(3,2)*b+r*Q(1,3),l*Q(1,3)-Q(3,2)*a+3*b-Q(5,6)*r,r]
def pos(b,k=0):
 if min(min(v) for v in b)>=0:return
 assert k<18,(k,float(min(min(v) for v in b)))
 v=list(zip(*map(split,b)))
 for m in v:
  if min(min(u) for u in m)>=0:continue
  for t in zip(*map(split,zip(*m))):pos(list(zip(*t)),k+1)
def positive(f):
 q=[f(Q(i,3)) for i in range(4)];N=max(map(len,q))-1
 pos([p.bez(N) for p in bz3(q)])
def check(s0,c0,s1,c1,cut):
 a0,a1,a2,a3,a4,a5,a6,a7,*b=map(r,cut)
 y=s0+(s1-s0)*a;dy=y-Q(1,6)
 co=[x+(z-x)*a for x,z in zip(c0,c1)]
 f=1+dy+dy*dy;df=1+2*dy
 M=f-(1-y)*df
 assert min(M.bez(5))>=0 and min(f.bez(5))>0
 K=(2*co[2]+4*y*co[3])*Q(1,7)
 dK=K.deriv()*(1/(s1-s0))
 H=(2*co[4]+4*y*co[5])*Q(1,7)
 A=4*co[3]*y*(1-y)*Q(1,49)
 B=4*co[5]*y*Q(1,49)
 g=Poly(b);dg=g.deriv().at(y);g=g.at(y)
 for z,w in [(0,0),(1-y,0),(1,y)]:
  j=y*(1-y-z)+w
  I=sum(q*p for q,p in zip(co,[1,z,y,y*y+y*z-w,w,y*w]))
  h=f*(I+K*(2-7*y-z)*Q(1,2)+dK*j)+M*H*w
  def test(t):
   R=t*(1-y)
   p=a0+a1*dy+a2*w+a3*dy*dy+R*(a4+a5*dy+a6*(z-Q(5,6))+a7*R)
   p+=g*(7*y+z-2)-2*dg*j
   return (p-I-R*h-Q(1,10**7))*(1+f*R)-R*(A*(f*f*(1-R)+R*y*df*((1-y)*df-2*f))+B*w*R*M*M)
  try:positive(test)
  except AssertionError as e:raise AssertionError((float(s0),float(s1),z,w,e))
cut=(-.00209,1.1121449,1.3596658,-1.514014,.0062421,.7608449,-.0198385,-.0073821,-.25833,.431749,-1.520228,3.8161813,-4.3057721,1.8055397)
def verify():
 pts=rows[0][1]
 vals=[(r(t),coeff2(*map(r,p))) for t,p in pts]
 for (u,v),(x,y) in zip(vals,vals[1:]):check(u,v,x,y,cut)
 print('Anisotropic radial comparison verified.',flush=True)
if __name__=='__main__':verify()
