from hs_verify_theta import coeff2,positive,Poly,Q,r,a,rows
def check(s0,c0,s1,c1,cut):
 mu,a0,a1,a2,a3,a4,a5,a6,a7,a8,a9,a10,*b=map(r,cut)
 y=s0+(s1-s0)*a;dy=y-Q(1,6)
 co=[x+(z-x)*a for x,z in zip(c0,c1)]
 f=Poly(mu);df=Poly(0)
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
   p=a0+a1*dy+a2*w+a3*dy*dy+R*(a4+a5*dy+a6*(z-Q(5,6))+a7*R+a8*w+a9*dy**2+a10*dy*(z-Q(5,6)))
   p+=g*(7*y+z-2)-2*dg*j
   return (p-I-R*h-Q(1,10**7))*(1+f*R)-R*(A*(f*f*(1-R)+R*y*df*((1-y)*df-2*f))+B*w*R*M*M)
  try:positive(test)
  except AssertionError as e:raise AssertionError((float(s0),float(s1),z,w,e))

cuts6=[
(.5,-.00216,1.012765,.7518865,-1.3514307,.0010175,.412887,-.0076582,-.0014865,.5262319,.1658425,.0992908,-.2228485,.1908967,-.507498,1.7490189,-2.5175185,1.3301596),
(.9,-.00205,.9925071,.7012992,-1.2611011,.0043145,.7785598,-.0128496,-.0041477,1.0189956,.5731691,.2772305,-.2162873,.1308763,-.1085487,.3772762,-.5101122,.2525579),
(1.4,-.00170,.9810862,.7011019,-1.1872198,.009758,1.2882787,-.0155927,-.0065041,1.5608575,1.1219473,.4259044,-.2190594,.194605,-.5883528,1.9655431,-2.9029023,1.5823864)]
if __name__=='__main__':
 pts=rows[0][1]
 vals=[(r(t),coeff2(*map(r,p))) for t,p in pts]
 for cut in cuts6:
  for (u,v),(x,y) in zip(vals,vals[1:]):check(u,v,x,y,cut)
  print('Certified weighted comparison with mu =',cut[0],flush=True)
