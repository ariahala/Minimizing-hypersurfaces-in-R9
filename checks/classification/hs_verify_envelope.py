"""Certified piecewise AM-GM upper bounds for the radial Jacobian."""
from hs_verify_radial import Poly,Q,a,d,n,k,h,r
from math import comb,lcm,isqrt
from functools import lru_cache
T=a
zeros=Poly(0)
QX=[a**4*h**2,a*a*(1-a*a)*h*h,14*a**3*d*h*k,49*d*d*a*a*k*k,14*d*h*k*a*(1-a*a),49*d*d*k*k*(1-a*a)]
PX=[h*a*a-2*d*d*k,h*a*d+2*d*d*k,7*d*k,zeros,zeros,zeros]
def div(p,i):
 assert not any(p[:i])
 return Poly(p[i:] or [0])
U=[];V=[]
for j,(x,y) in enumerate(zip(QX,PX)):
 U.append(div((x-2*n*y+(n*n if not j else 0)).at(1-T**3),6))
 V.append(div(((2*n if not j else 0)-2*y).at(1-T**3),3))
@lru_cache(None)
def bases(t0,t1):
 t=Poly([(t1+t0)/2,(t1-t0)/2])
 def comp(p):
  u,w=t
  return Poly([w**j*sum(v*comb(i,j)*u**(i-j) for i,v in enumerate(p) if i>=j) for j in range(len(p))])
 return t**3,[comp(p) for p in U],[comp(p) for p in V]
def ints(p):
 den=lcm(*(Q(x).denominator for x in p))
 return [int(den*x) for x in p],den
def upper(H,L,scale=10**11):
 # Integrate H/L with normalized measure on [-1,1]
 li,ld=ints(L);c=li[0];g=sum(abs(x) for x in li[1:])
 assert g<c
 k=0
 while (g**(k+1))*10**10>c**(k+1):k+=1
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
@lru_cache(None)
def qx(t):return [p.at(1-t**3) for p in QX]
def coeff(y,z,w,N=40):
 args=(1,z,y,y*y+y*z-w,w,y*w)
 ts=[1-Q(j*j,N*N) for j in range(N,-1,-1)]
 R=[0]
 for t in ts[1:]:
  v=sum(x*f for x,f in zip(args,qx(t)))
  R.append((Q(isqrt((v*10**24)//1),10**12)-n)/t**3)
 R[0]=R[1]
 S=[0]*6
 for t0,t1,j0,j1 in zip(ts,ts[1:],R,R[1:]):
  D,A,B=bases(t0,t1)
  J=Poly([(j0+j1)/2,(j1-j0)/2]);L=n+J*D
  H=[u+v*J+(J*J if not i else 0) for i,(u,v) in enumerate(zip(A,B))]
  for i,u in enumerate(upper(H,L)):S[i]+=Q(3,2)*(t1-t0)*u
 return S
def bounds():
 for i in [2,6,10,14,18,22,26,30,34,38,42,48,54,60,66,72,78,84,90,96,102,108,114,120,126,132,138,144,150,156,160,164,168]:
  y=Q(i,1000)
  yield y,min(5*y,1-y),Q(1,10000)
 for row in [(.2,.8,.0005),(.24,.76,.003),(.3,.75,.04),(.4,.82,.17),(.6,.95,.4)]:yield tuple(map(r,row))
def polynomial(co,row):
 wt,ell,scale,*f=map(r,row)
 f=Poly(f);df=f.deriv()
 u,v,j,k,l,m=co
 y=T
 la=scale/r(51.86)
 G=r(1.2)+(5*wt-r(.2))*y-ell-la*(u+j*y+k*y*y)-f*(7*y-2)+2*df*y*(1-y)
 Z=-la*(v+l*y+m*y*y)-f+wt-1
 C=-la*(k-l-m*y)-2*df
 b2=(1+5*wt)**2/5
 e=G+Z*(1-y)+C*y*(1-y)
 tests=[e,e*e-4*b2*y*(1-y)]
 for g,s,p in [(G,y,C*y+Z),(G+Z,1-y,C*(1-y)-Z)]:
  tests.extend([g,p,p*g-b2*s,-p,b2*s-p*p*(1-s)])
 return tests
def scaled(f):
 b=f.bez(len(f)-1)
 return ints(b)[0]
def split(b):
 n=len(b)-1;l=[b[0]<<n];r=[b[-1]<<n]
 for j in range(n-1,-1,-1):
  b=[x+y for x,y in zip(b,b[1:])]
  l.append(b[0]<<j);r.append(b[-1]<<j)
 return l,r[::-1]
def passes(b):
 if min(b[0])<0 or min(b[1])<0:return False
 ok=lambda j:min(b[j])>=0
 return all(ok(i) and ((ok(i+1) and ok(i+2)) or ok(i+3) or ok(i+4)) for i in (2,7))
def recurse(v,x=0,k=0):
 if any(passes(b) for b in v):return 1
 assert k<18,(x/2**k,(x+1)/2**k)
 w=[list(zip(*(split(a) for a in b))) for b in v]
 l,r=zip(*w)
 return recurse(l,2*x,k+1)+recurse(r,2*x+1,k+1)
rows=[(1,.019,12.85,.3545,-.324),(.3,.0165,11.26,.2368,-.0657,.1261),(.2,.0145,10.5115,.18147,.10395,.20747,-.61103)]
anchors=[list(bounds()),[(1e-05, 3e-07, 3e-07), (1.0, 0.9986768, 1.0), (0.0356093, 0.3062158, 3e-07), (0.2228055, 0.7972826, 0.0200601), (0.5217996, 0.8922978, 0.4137009), (0.0816084, 0.5611244, 4e-07), (0.3470031, 0.807476, 0.1545176), (0.1134077, 0.7235142, 4.38e-05), (0.7395952, 0.9620891, 0.7012366), (0.1414072, 0.859119, 0.0004595), (0.0048099, 0.0770209, 3e-07), (0.052009, 0.40176, 3e-07), (0.2756045, 0.7880203, 0.0635568), (0.0148097, 0.1665263, 3e-07), (0.1636067, 0.83843, 0.0018865), (0.0894082, 0.6016259, 1.9e-06), (0.1810064, 0.8234668, 0.0044903), (0.1236075, 0.7743273, 0.0001164), (0.0628087, 0.4614475, 3e-07), (0.0954081, 0.6323867, 4.8e-06), (0.0232095, 0.2269012, 3e-07), (0.1952061, 0.812949, 0.0080746), (0.0090098, 0.1186177, 3e-07), (0.00161, 0.0348249, 3e-07), (0.1690066, 0.8337549, 0.0025139), (0.1730065, 0.8303329, 0.0030784), (0.1304074, 0.8079441, 0.0002054), (0.0030099, 0.0552818, 3e-07)]
,[(1e-05, 3e-07, 3e-07), (1.0, 0.9986768, 1.0), (0.0354093, 0.3581757, 3e-07), (0.2264055, 0.8077015, 0.0342107), (0.5227995, 0.9370016, 0.4595901), (0.0822084, 0.6469386, 2e-06), (0.352003, 0.8565004, 0.2083719), (0.7425951, 0.9785369, 0.7206505), (0.1170077, 0.8463078, 0.0001245), (0.6273975, 0.9623423, 0.5891778), (0.0036099, 0.0918133, 3e-07), (0.2834043, 0.8183101, 0.1017435), (0.1462071, 0.855116, 0.0012029), (0.4316014, 0.9007377, 0.3325061), (0.0526089, 0.4688467, 3e-07), (0.0122098, 0.1842837, 3e-07), (0.1694066, 0.8352599, 0.0044395), (0.0942081, 0.7166688, 1.1e-05), (0.5735985, 0.9509354, 0.5243359), (0.1888062, 0.8216341, 0.0103649), (0.0206096, 0.2530295, 3e-07), (0.0634087, 0.5353398, 3e-07), (0.2038059, 0.8140639, 0.0177407), (0.600198, 0.956652, 0.5569775), (0.547799, 0.9442101, 0.491915), (0.0070099, 0.1334807, 3e-07), (0.4758005, 0.920358, 0.3961559), (0.00081, 0.0394153, 3e-07), (0.2534049, 0.8088299, 0.0621684), (0.1764065, 0.8298608, 0.0061646), (0.5867983, 0.9539884, 0.5404173), (0.1026079, 0.7647441, 3.04e-05), (0.1526069, 0.8492182, 0.0017916), (0.5605988, 0.9477167, 0.5079968), (0.1576068, 0.8449295, 0.0023928), (0.00181, 0.0623596, 3e-07), (0.5801984, 0.9527244, 0.5324071), (0.1616068, 0.8415839, 0.0029807)]
]
if __name__=='__main__':
 for row,pts in zip(rows,anchors):
  tests=[[scaled(f) for f in polynomial(coeff(*map(r,xyz)),row)] for xyz in pts]
  print('Verified row',row,'on',recurse(tests),'subintervals.',flush=True)
