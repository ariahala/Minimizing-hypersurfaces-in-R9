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
 for j in [2,3,4,5]:assert S[j]+S[j+4]<Q(1,10**8)
 return [val*r(1.424578)/r(51.86) for val in S[:6]]
from hs_verify_theta import positive
cutsflex=[[-0.43, 4.43, 0.84, 3.8, -1.12, -0.00106933, 1.0464233, 3.84839166, -2.03266468, 0.00744957, -0.0185432, 1.54655086, 0.00234938, -9.64214349, 7.05443501, 0.32961836, 0.0325016, 0.47737649, -0.05988377, 4.49724939, 3.60121315, -0.73850178, 12.77027322, -2.73441715, -0.24790971, 0.34233415, -0.95539242, 1.57643569, 0.37663038, -2.87696128, 2.59976098], [-0.165, 1.03, 0.65, 1.64, 0.63, -0.00201735, 1.02468534, 1.47957334, -1.59002973, -0.019175, -0.00490645, 1.03877987, -0.000663, -2.16764606, 2.3782682, 0.30274665, 0.01957433, 0.22712078, -0.03142506, 1.52057744, 2.06600853, -0.36616485, 1.80770773, 0.18611195, -0.22576689, 0.22598271, -0.84277375, 2.90145591, -3.77474315, 1.26523243, 0.40094985], [-0.18, 0.74, 0.8, 1.7, 1.4, -0.00194887, 1.05621662, 1.46686451, -1.66863722, -0.03120243, -0.00587594, 1.2892867, 5.121e-05, -0.68534756, 1.43186009, 0.25763707, 0.02938893, 0.29247575, -0.03875945, 0.31772393, 2.27246328, -0.21362227, 1.20318899, 1.16607214, -0.2399101, 0.30611528, -0.83318582, 0.84966227, 3.89027584, -9.74080983, 5.95887692], [-0.16, 0.0, 0.72, 2.0, 0.0, -0.00204024, 1.04733638, 1.5868974, -1.5798118, -0.02147152, -0.0055824, 1.13300666, 0.00131484, -3.08015334, 2.35339159, 0.26133443, 0.02389352, 0.26578358, -0.04083984, 2.38150922, 2.00607814, -0.30236786, 0.64229041, 2.56484713, -0.23572805, 0.28662616, -0.85053758, 1.69916991, 0.03760499, -3.42361476, 2.5530514], [-0.08, 0.8, 0.58, 1.25, 0.66, -0.00216502, 1.02532101, 1.31108651, -1.4257891, -0.01642979, -0.00327791, 0.91925605, -0.00052034, -1.61576042, 1.826121, 0.24759758, 0.01554555, 0.15270681, -0.02831047, 1.27550494, 1.10662884, -0.25128166, 1.37933018, 0.18997579, -0.22700279, 0.26390404, -1.22448398, 4.72428745, -8.07991422, 6.16614821, -1.73131595]]
def check(s0,c0,s1,c1,cut):
 aa,bb,cc,ee,qq,a0,a1,a2,a3,a4,*b=map(r,cut)
 assert abs(aa)<=1 and abs(bb)<=5 and abs(cc)<=1 and abs(ee)<=4 and abs(qq)<=2
 y=s0+(s1-s0)*a;dy=y-Q(1,6)
 co=[x+(z-x)*a for x,z in zip(c0,c1)]
 K=(2*co[2]+4*y*co[3])*Q(1,7)
 dK=K.deriv()*(1/(s1-s0))
 H=(2*co[4]+4*y*co[5])*Q(1,7)
 A=4*co[3]*y*(1-y)*Q(1,49)
 B=4*co[5]*y*Q(1,49)
 g=Poly(b[14:]);dg=g.deriv().at(y);g=g.at(y)
 for z,w in [(0,0),(1-y,0),(1,y)]:
  j=y*(1-y-z)+w
  I=sum(q*p for q,p in zip(co,[1,z,y,y*y+y*z-w,w,y*w]))
  h=I+K*(2-7*y-z)*Q(1,2)+dK*j
  terms=(1,dy,z-Q(5,6),w,dy**2,dy*(z-Q(5,6)))
  G,J=[sum(u*v for u,v in zip(terms,p)) for p in [b,b[6:]]]
  for p0 in [0,1]:
   def test(t):
    x=2*t-1
    R=x*(1-y);R2=(1-y)*(x*x if p0==0 else 1)
    p=a0+a1*dy+a2*w+a3*dy*dy+a4*R**2+G*R+J*R2+b[12]*dy**3+b[13]*dy*w
    p+=g*(7*y+z-2)-2*dg*j
    u=cc+ee*dy+qq*dy**2
    v=aa+2*bb*dy+R*(ee+2*qq*dy)
    ff=1+aa*dy+bb*dy**2+R*u
    mm=R*u-(1-y)*v
    pressure=u*u*(R2-R*R)-2*u*v*y*R+v*v*y*(1-y)
    return p-I-(ff*ff-1)*h-2*ff*mm*H*w-4*(A*pressure+B*w*mm*mm)-Q(1,10**6)
   try:positive(test)
   except AssertionError as e:raise AssertionError((float(s0),float(s1),z,w,e))
if __name__=='__main__':
 pts=rows[0][1]
 vals=[(r(t),coeff2(*map(r,p))) for t,p in pts]
 for cut in cutsflex:
  for (u,v),(x,y) in zip(vals,vals[1:]):check(u,v,x,y,cut)
  print('Certified signed test',cut[:5],flush=True)
