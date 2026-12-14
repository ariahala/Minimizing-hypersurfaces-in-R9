"""Anisotropic angular radius in the two-plane radial comparison."""
from hs_verify_envelope import Poly,Q,a,r,upper,qx,n,bases
from hs_verify_radial import split
from hs_verify_vrows import rows
from math import isqrt
from hs_verify_envelope import ints,lcm
def upper(H,L,scale=10**11):
 # Integrate H/L with normalized measure on [-1,1]
 li,ld=ints(L);c=li[0];g=sum(abs(x) for x in li[1:])
 assert g<c
 k=0
 while (g**(k+1))*10**16>c**(k+1):k+=1
 hsize=max(map(len,H));size=hsize+k*(len(li)-1)
 z=lcm(*range(1,size+1))
 base=[z//(j+1) if not j%2 else 0 for j in range(size)]
 v=base.copy();w=1
 for _ in range(k):
  w*=c
  v=[w*base[j]-sum(x*v[j+i] for i,x in enumerate(li) if i) for j in range(len(v)-len(li)+1)]
 for p in H:
  hi,hd=ints(p)
  mid=sum(x*y for x,y in zip(v,hi));s=sum(abs(x) for x in hi)
  up=Q((mid*(c-g)+s*g**(k+1)*z)*ld,w*z*c*(c-g)*hd)
  yield -((-scale*up)//1)/Q(scale)

def coeff2(y,z,w,N=40):
 args=(1,z,y,y*y+y*z-w,w,y*w)
 ts=[1-Q(j*j,N*N) for j in range(N,-1,-1)]
 R=[0]
 for t in ts[1:]:
  v=sum(x*f for x,f in zip(args,qx(t)))
  R.append((Q(isqrt((v*10**24)//1),10**12)-n)/t**3)
 R[0]=R[1]
 S=[0]*10
 for t0,t1,j0,j1 in zip(ts,ts[1:],R,R[1:]):
  D,A,B=bases(t0,t1)
  J=Poly([(j0+j1)/2,(j1-j0)/2]);L=n+J*D
  H=[u+v*J+(J*J if not i else 0) for i,(u,v) in enumerate(zip(A,B))]
  H.extend([-H[2],-H[3],-H[4],-H[5]])
  for i,u in enumerate(upper(H,L)):S[i]+=Q(3,2)*(t1-t0)*u
 for j in [2,3,4,5]:assert S[j]+S[j+4]<Q(1,10**6)
 return [val*r(1.424578)/r(51.86) for val in S[:6]]
from hs_verify_theta import positive
cuts=[(0.3, -0.0021912, 1.0228493, 0.7668843, -1.1711498, -0.0014968, -0.0016934, 0.5189063, 0.0009997, 0.6247212, -0.5935912, 0.1147627, 0.0039859, 0.0109287, -0.0101167, 0.1215925, 0.2559977, 0.0224451, -0.2276786, 0.2247517, -0.5796252, 1.5596912, -2.1225918, 1.3779117), (0.45, -0.0021774, 1.0254158, 0.78807, -0.9624844, -0.0031279, -0.002828, 0.8124272, 0.0004431, 0.958978, -1.1746859, 0.211725, 0.0089616, 0.0327077, -0.0129608, 0.2816232, 0.4439371, 0.0345135, -0.2326705, 0.2898494, -0.9629265, 2.5279828, -3.1831666, 2.0230342), (0.5, -0.0021706, 0.9867698, 0.7121903, -0.6632172, -0.0027562, -0.0032593, 0.9130399, -0.0030348, 1.0690924, -1.0619631, 0.4713556, 0.0110514, 0.0471551, -0.008674, 0.3894108, 0.1207394, -0.1013498, -0.2236307, 0.3552433, -2.1877715, 8.6098288, -14.798663, 9.1396709), (0.7, -0.0021364, 0.9812528, 0.7270949, -0.3331738, -0.0084777, -0.0048248, 1.3161254, -0.0003082, 1.5574556, -1.9362718, 0.7617749, 0.0217933, 0.1011173, -0.01586, 0.793776, 0.348535, -0.2227467, -0.228609, 0.4622069, -2.9844986, 11.2757379, -19.124004, 11.75016)]

def check(s0,c0,s1,c1,cut):
 mu,a0,a1,a2,a3,a4,*b=map(r,cut)
 assert 0<mu<=Q(7,10)
 y=s0+(s1-s0)*a;dy=y-Q(1,6)
 co=[x+(z-x)*a for x,z in zip(c0,c1)]
 K=(2*co[2]+4*y*co[3])*Q(1,7)
 dK=K.deriv()*(1/(s1-s0))
 H=(2*co[4]+4*y*co[5])*Q(1,7)
 A=4*co[3]*y*(1-y)*Q(1,49)
 B=4*co[5]*y*Q(1,49)
 g=Poly(b[12:]);dg=g.deriv().at(y);g=g.at(y)
 for z,w in [(0,0),(1-y,0),(1,y)]:
  j=y*(1-y-z)+w
  I=sum(q*p for q,p in zip(co,[1,z,y,y*y+y*z-w,w,y*w]))
  h=I+K*(2-7*y-z)*Q(1,2)+dK*j+H*w
  terms=(1,dy,z-Q(5,6),w,dy**2,dy*(z-Q(5,6)))
  G,J=[sum(u*v for u,v in zip(terms,p)) for p in [b,b[6:]]]
  for p0 in [0,1]:
   def test(t):
    x=2*t-1
    R=x*(1-y);R2=(1-y)*(x*x if p0==0 else 1)
    p=a0+a1*dy+a2*w+a3*dy*dy+a4*R**2+G*R+J*R2
    p+=g*(7*y+z-2)-2*dg*j
    return p-I-(2*mu*R+mu**2*R**2)*h-mu**2*R**2*H*w-4*mu**2*(A*(R2-R**2)+B*R**2*w)-Q(1,10**6)
   try:positive(test)
   except AssertionError as e:raise AssertionError((float(s0),float(s1),z,w,e))
if __name__=='__main__':
 pts=rows[0][1]
 vals=[(r(t),coeff2(*map(r,p))) for t,p in pts]
 for cut in cuts:
  for (u,v),(x,y) in zip(vals,vals[1:]):check(u,v,x,y,cut)
  print('Certified signed test',cut[0],flush=True)
