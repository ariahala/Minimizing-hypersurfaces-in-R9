"""Exact symbolic assembly of the linear pencil. Requires NumPy only."""
from fractions import Fraction
import numpy as np

def qnum(x):
 if isinstance(x,np.integer):x=int(x)
 if type(x) in (int,str,Fraction):return Fraction(x)
 raise TypeError((type(x),x))

class L:
 # A sparse linear combination of the variables, including the unit.
 def __init__(self,q):
  self.q=q
 def __bool__(self):return bool(self.q)
 def __neg__(self):
  return L({i:-v for i,v in self.q.items()})
 def __mul__(self,r):
  if isinstance(r,np.ndarray):return NotImplemented
  t=qnum(r)
  if not t:return L({})
  if t==1:return self
  return L({i:v*t for i,v in self.q.items()})
 __rmul__=__mul__
 def __truediv__(self,r):return self*(1/qnum(r))
 def __add__(self,r):
  if not isinstance(r,L):
   assert not qnum(r)
   return self
  if not self:return r
  if not r:return self
  a=self.q.copy()
  for j,t in r.q.items():
   u=a.get(j,0)+t
   if u:a[j]=u
   elif j in a:del a[j]
  return L(a)
 __radd__=__add__
 def __sub__(self,r):return self+(-r)
 def __rsub__(self,r):return r+(-self)

def eye(n):return np.eye(n,dtype=object)*qnum(1)
def zeros(s):return np.full(s,qnum(0),dtype=object)
def dot(v,a):
 return (v@a[:,:,0])[:,None]
def act(a,v):
 return (a[:,:,0]@v)[:,None]
def tr(a):return a.swapaxes(0,1)
def box(v,w,a):
 return np.array([v@a[:,:,0]@w],dtype=object)
def lift(r,a,s=None):
 if s is None:s=r
 return (r@a[:,:,0]@s.T)[:,:,None]

class SDP:
 def __init__(self,nb):
  self.arr=np.array([[L({j: qnum(1)})] for j in range(nb+1)],dtype=object)
  self.idx=1
  self.one=self.arr[0]
  self.eq=[];self.ge=[];self.psd=[]
 def alloc(self,n):
  j=self.idx;self.idx+=n
  return self.arr[j:j+n]
 def vec(self,p):
  p=np.asarray(p,dtype=int)
  a=zeros((*p.shape,1))
  a[p>0]=self.alloc(int((p>0).sum()))
  return a
 def sym(self,n,par=None,odd=False):
  if par is None:par=np.ones(n,dtype=int)
  i,j=np.triu_indices(n)
  a=self.vec(np.asarray(par)[i]*np.asarray(par)[j]*(-1 if odd else 1))
  z=zeros((n,n,1));z[i,j]=z[j,i]=a
  self.psd.append(z)
  return z
 def finish(self):
  # Split the matrix into disconnected blocks.
  out=[]
  for a in self.psd:
   n=len(a);seen=set()
   for j in range(n):
    if j in seen:continue
    seen.add(j);ix=[j]
    for k in ix:
     for l in range(n):
      if l not in seen and (a[k,l,0] or a[l,k,0]):
       seen.add(l);ix.append(l)
    if len(ix)==1:self.ge.append(a[j,j])
    else:
     ix.sort();out.append(a[np.ix_(ix,ix)])
  self.psd=out
  self.ge=[s for s in self.ge]+[k*s for s in self.eq for k in (1,-1)]
  self.ge=[s for s in self.ge if s[0]]
  self.eq=[]
def build(xi,xu,mi,m,rlo=0,rhi=1,model="q"):
 # xi≤p+q≤xu,  mi≤error≤m,  rlo≤p/(p+q)≤rhi.
 xi,xu,mi,m,rlo,rhi=map(qnum,(xi,xu,mi,m,rlo,rhi))
 j=2;nr=2;h=7;nums=[2,6];d=5;N=6;lam=qnum('3.75');loss=1;level=3
 assert model in ('q','n','sx','nx','ja','jan')
 lset=[945,882,820,764,704,645,586,529,472,410,354]
 if model=='n':lset=[740,666,593,522,452,383,315,249,185,121,59]
 if model=='jan':
  assert xu<=qnum('.063')
  lset=[1008,949,892,840,784,730,676,623,572,514,464]
 za=min(m,qnum(1)/15)
 zzdir=qnum('.52')
 for ica,lim in enumerate(lset,53):
  ll=qnum(ica)/100
  if 14*(qnum('.25')+qnum('7.96')*za)*1000<=lim*(1-za)*((qnum('7.4')+ll)*(1-ll))**2:zzdir=ll
 lam=zzdir*(7+zzdir)
 mug=qnum([830,832,834,837,839,841,843,845,847,848,850,852][int(100*zzdir)-52])/100
 if model in ('q','n'):mug=qnum('8.2')
 if model=='q':lam=qnum('3.75')
 vls=np.array([qnum('2.236068'),-qnum('.4472136')])
 # deviations are measured from rational centers, not necessarily Clifford slopes.
 density=min(qnum('1.771'),qnum('1.525')/(1-qnum(5)/6*(xu+qnum('.000001')))) if xu<=qnum('.1') else qnum('1.771')
 if not model.startswith('j'):density=qnum('1.771')
 cap=[xu*rhi,xu*(1-rlo)]
 bd=np.array([[qnum(0),qnum('2.355')],[-qnum('2.355'),qnum(0)]])
 smin=[]
 def ubroot(f):
  n=10**6
  if f<=0:return qnum(0)
  from math import isqrt
  return qnum(isqrt(int(f*n*n))+1)/n
 for i in range(nr):
  hmin=qnum('.558')/7
  limit=min(cap[i],xu-mi)
  for it in range(5):
   rad=ubroot(limit/hmin)
   bd[i,0]=max(bd[i,0],vls[i]-rad)
   bd[i,1]=min(bd[i,1],vls[i]+rad)
   hmin=max(hmin,(1-min(cap[i],m))/(7+max(bd[i]**2)))
  smin.append(hmin)
 scale=np.maximum(qnum('.05'),np.max(abs(bd-vls[:,None]),axis=1))
 l,u=((bd-vls[:,None])/scale[:,None]).T
 W=SDP(2900);co=W.one
 idx=np.arange(N).reshape(nr,-1);f=eye(N)[idx]
 pro=f[:,0];one=pro.sum(0)
 U1=vls[:,None]*pro+scale[:,None]*f[:,1];U=U1.sum(0)
 U21=vls[:,None]**2*pro+2*(vls*scale)[:,None]*f[:,1]+scale[:,None]**2*f[:,2];U2=U21.sum(0)
 T=eye(N)[:,[0,1,2,4,5]];T[3,0]=-qnum(1)
 T3=np.kron(eye(3),T)
 # lift means in basis 1,p,q,m,d+,A3+,A3-,d1+,d1-,C2+,C2-
 P=W.sym(11)
 W.eq.append(P[0,0]-co)
 unit,p1var,p2var,mm,dp,*more=eye(11)
 la,be=vls
 ap=(be*(p1var-j*unit)+la*(p2var+(j-1-be**2)*unit))/(be*(la**2-7)+la*(7-be**2))
 bp=(j*unit+(la**2-7)*ap-p1var)/(2*la)
 a3,d1,c2=np.array(more).reshape(3,2,-1)
 a0=np.stack([ap,unit-ap]);b0=np.stack([bp,-bp]);c0=np.array(nums)[:,None]*unit-7*a0
 d0=np.stack([dp,mm-dp])
 rr=scale[:,None];vv=vls[:,None]
 a1=(b0-vv*a0)/rr
 pq=c0-2*vv*b0+vv**2*a0
 a2=(pq-d0)/rr**2
 Ax=np.stack([a0,a1,a2],axis=1)
 Bx=np.stack([b0,vv*a1+rr*a2,vv*a2+rr*a3],axis=1)
 Cx=np.stack([c0,vv**2*a1+2*vv*rr*a2+rr**2*a3+d1,c2],axis=1)
 R=np.vstack([Ax.reshape(N,-1),Bx.reshape(N,-1),Cx.reshape(N,-1)])
 pp=lift(R,P)
 AA0,BB0,CC0=(R@P[0]).reshape(3,N,-1)
 a46=W.alloc(6).reshape(2,3,-1)
 d2=c2@P[0]-(vv**2*a2+2*vv*rr*a3)@P[0]-rr**2*a46[:,0]
 A0=np.concatenate([(Ax.reshape(N,-1)@P[0]).reshape(nr,3,-1),(a3@P[0])[:,None],a46],1)
 DD=np.concatenate([z[:,None] for z in [d0@P[0],d1@P[0],d2]]+[W.alloc(4).reshape(2,2,-1)],1)
 def xtimes(x):return vls[:,None,None]*x[:,:-1]+scale[:,None,None]*x[:,1:]
 B0=xtimes(A0);C0=xtimes(B0)+DD
 cv=lift(T3,W.sym(3*d));raw=cv+pp
 def split(arr):return arr.reshape(3,N,3,N,-1).transpose(0,2,1,3,4)
 a,b,y=0,1,2
 C=split(cv);F=split(raw);E=split(pp)
 def val0(v):return v@P[0]
 def prodlin(v,w):return box(v,w,P)
 m0=val0(mm)
 mass=pq.sum(0)
 wplus=box(pro[0],pro[0],F[a,y]-F[b,b])
 delta0=val0(ap)-co/6
 varplus=box(pro[0],pro[0],F[a,a])-val0(ap)/3+co/36
 W.ge.extend([delta0+qnum('.7')*wplus-qnum('1.25')*varplus-qnum('.00217')*co,delta0+qnum('.65')*wplus-qnum('.00260')*co])
 extra=[pq[1]+qnum(i)*pq[0]-qnum(v)*unit for i,v in [('1','.01899'),('.3','.01649'),('.2','.01449')]]
 cuts=[*extra,unit,mm-mi*unit,m*unit-mm,mass-xi*unit,xu*unit-mass,pq[0]-rlo*mass,rhi*mass-pq[0],*d0,*(pq-d0),mass-mm]
 for i,v in enumerate(cuts):
  for w in cuts[i:]:
   W.ge.append(prodlin(v,w))
 W.ge.append(co/15-m0+qnum('.449')*prodlin(mm,mm))
 W.ge.append(2*qnum('2.355')*val0(bp)-co+m0)
 for i in range(nr):
  # block residual moments and remaining rank
  v=vls[i];r=scale[i];ks=nums[i]
  coeff=eye(11)
  for cut in cuts:
   w=P[:,:,0]@cut
   W.psd.append(np.array([[Ax[i,0]@w,Ax[i,1]@w],[Ax[i,1]@w,Ax[i,2]@w]])[:,:,None])
   W.ge.append((-l[i]*u[i]*Ax[i,0]+(l[i]+u[i])*Ax[i,1]-Ax[i,2])@w[:,None])
   W.ge.append((d1[i]-l[i]*d0[i])@w[:,None])
   W.ge.append((u[i]*d0[i]-d1[i])@w[:,None])
 def hankel(X,n=3):
  i=np.arange(n);return X[i[:,None]+i]
 def full(X,n=3):
  out=zeros((n*nr,n*nr,len(co)))
  for i,x in enumerate(X):out[i*n:(i+1)*n,i*n:(i+1)*n]=hankel(x,n)
  return out
 def local(x,i):
  return -l[i]*u[i]*x[:-2]+(l[i]+u[i])*x[1:-1]-x[2:]
 def interval(X,n):
  for i,x in enumerate(X):
   W.psd.extend([hankel(x,n),hankel(local(x,i),n-1)])
 interval(A0,4)
 for ar in [DD,m*7/qnum('.558')*A0[:,:5]-DD,qnum('.442')*7/qnum('.558')*A0[:,:5]-C0]:
  interval(ar,3)
 S,M,H=map(full,[A0,B0,C0])
 Tr=7*AA0+CC0
 Tr2=49*E[a,a]+7*(E[y,a]+E[a,y])+E[y,y]
 # trace-product with a singleton removed
 tr0=7*R[:N]+R[2*N:]
 Kt=lift(tr0,P,R).reshape(N,3,N,-1).transpose(1,0,2,3)
 for i in range(nr):
  for j0 in range(nr):
   aa=Kt[:,3*i:3*i+3,3*j0:3*j0+3].copy()
   if i==j0:
    for k0,X in enumerate([A0,B0,C0]):aa[k0]-=hankel(X[i],3)
   ids=np.array([(r,s,k0) for r in range(2) for s in range(2) for k0 in range(2)])
   sm=lambda x:x[:,None]+x
   ii,jj,kk=map(sm,ids.T)
   W.psd.append(aa[kk,ii,jj])
   for x0,ib in [(aa,i),(aa.transpose(0,2,1,3),j0)]:
    y0=-l[ib]*u[ib]*x0[:,0]+(l[ib]+u[ib])*x0[:,1]-x0[:,2]
    W.psd.append(y0[kk[:4,:4],jj[:4,:4]])
  W.psd.append(hankel(A0[i],3)-lift(Ax[i],P))
  W.psd.append(m*hankel(DD[i],2)-lift(np.stack([d0[i],d1[i]]),P))
 # exact equations from phase and laplacian
 f1=9*C[a,a]+2*C[b,b]+C[y,a] - 2*(S-E[a,a]-E[b,b])
 f2=8*(C[a,b]-C[b,a])-(E[y,b]-E[a,b]-E[b,y]+E[b,a])
 W.eq.extend(lift(T.T,f1).reshape(d*d,-1));W.eq.extend(lift(T.T,f2)[np.triu_indices(d,1)])
 # PSD tangential Gram of fX and fnu
 Gxx=S-F[a,a]-F[b,b]
 Gxy=M-F[a,b]-F[b,y]
 Gyy=H-F[b,b]-F[y,y]
 def bl(a,b,c):
  return np.concatenate([np.concatenate([a,b],1),np.concatenate([tr(b),c],1)],0)
 T2=np.kron(eye(2),T)
 W.psd.append(lift(T2.T,bl(Gxx,Gxy,Gyy)))
 # Poincare and the gap off the coordinates
 W.psd.append(lift(T.T,4*Gxx-6*C[a,a]))
 for ww in [qnum('0.'),-qnum('1.'),qnum('1.'),-qnum('2.')]:
  r=1+ww
  W.psd.append(lift(T.T,4*Gxx-mug*C[a,a]+(mug-6)*(C[y,y]+r*(C[a,y]+C[y,a])+r*r*C[a,a])/(3-ww)**2))
 # (p+ww*a) projection is (-3+ww) times projection a
 # moment positivity tensor for multiplication by triangle of X,nu
 # Products of raw moments on block pairs via localizing in two slope variables
 def prod(e,h,i,j,f0,f1,n1,n2):
  ix=np.array([(v,w,a,b) for v in range(n1) for w in range(n2) for a in range(2) for b in range(2)])
  sm=lambda i:i[:,None]+i
  v,w,ix0,ix1=map(sm,ix.T)
  return sum(lh*rh*e[ix0,ix1,3*i+v+li,3*j+w+ri] for li,lh in enumerate(f0) for ri,rh in enumerate(f1))
 def fullprod(e):
  basis=[[[1],[1,-1]] for _ in l]
  for i in range(nr):
   for j in range(i,nr):
    ans=prod(e,h,i,j,[1],[1],2,2)
    if i==j:
     ids=np.arange(16).reshape(2,2,2,2).transpose(1,0,3,2).ravel()
     for sign in [1,-1]:
      proj=eye(16)+sign*eye(16)[ids]
      Q=proj[(ids>np.arange(16))|((ids==np.arange(16))&(sign==1))]
      W.psd.append(lift(Q,ans))
    else:W.psd.append(ans)
    loc=lambda i:[-l[i]*u[i],l[i]+u[i],-1]
    W.psd.append(prod(e,h,i,j,loc(i),[1],1,2))
    if i!=j:W.psd.append(prod(e,h,i,j,[1],loc(j),2,1))
    W.psd.append(prod(e,h,i,j,loc(i),loc(j),1,1))
 # axis-level moment diagonal PSD blocks
 def mat3(X):return X.transpose(0,2,1,3,4).reshape(3*X.shape[2],3*X.shape[2],-1)
 Edall=np.zeros_like(E);Fdall=np.zeros_like(F)
 for ib in range(2):
  da=W.alloc(7);rr=scale[ib];vv=vls[ib];ka=nums[ib]
  dB=vv*da[:6]+rr*da[1:7]
  dC=vv*dB[:5]+rr*dB[1:6]
  sv=A0[ib,:5];bv=B0[ib,:5];yv=C0[ib,:5]
  ac0=sv-7*da[:5];bc0=bv-7*dB[:5];cc0=yv-7*sv+49*da[:5]
  Ed=np.array([[da[:5],dB[:5],ac0],[dB[:5],dC,bc0],[ac0,bc0,cc0]])
  axx,ab0,byy,yyy=W.alloc(20).reshape(4,5,-1)
  abb=sv-3*axx
  Fd=np.array([[axx,ab0,abb],[ab0,abb,byy],[abb,byy,yyy]])
  def hh0(X,mx=3):
   jt=np.arange(mx)
   return X[:,:,jt[:,None]+jt]
  for t0 in [da,ac0-dC-smin[ib]*DD[ib],DD[ib]/7-ac0+dC]:
   rc=(len(t0)+1)//2
   W.psd.extend([hankel(t0,rc),hankel(local(t0,ib),rc-1)])
  b0=slice(3*ib,3*ib+3)
  for DX,XT in [(Ed,E),(Fd,F),(Fd-Ed,C)]:
   M0=mat3(hh0(DX))
   A1=(l[ib]+u[ib])*DX[:,:,1:4]-DX[:,:,2:]-l[ib]*u[ib]*DX[:,:,:3]
   W.psd.extend([M0,ka*M0-mat3(XT[:,:,b0,b0]),mat3(hh0(A1,2))])
  Edall[:,:,b0,b0]=hh0(Ed);Fdall[:,:,b0,b0]=hh0(Fd)
 fullprod(F-Fdall)
 fullprod(E-Edall)
 if level>=1:
  loss=1
  # raw integrals S on columns (1, a, b, c)
  D0=zeros((3*N,1+3*d))
  D0[:,1:]=T3/(T3*T3).sum(0)
  D0[:N,0]=one/(one@one);D0[2*N:,0]=one/(one@one)
  SW=W.sym(3*d+1)
  FS=split(lift(D0,SW))
  FV=FS-6*F
  eps=SW[0,0]-6*co
  W.ge.extend([eps,qnum('.25')*co-eps])
  W.eq.extend(T.T@(D0@SW[:,0])[N:2*N]-6*T.T@BB0)
  # S positivity on individual slope measures
  sv1=(D0@SW[:,0]).reshape(3,N,-1)


  WW=W.alloc(3*nr*5).reshape(3,nr,5,-1)
  SX,SM,SY=[full(row) for row in WW]
  for i0,H0 in enumerate([SX,SM,SY]):
   W.eq.extend(dot(one,H0)-sv1[i0])
  W.eq.extend((WW[1]-6*B0[:,:5]).reshape(-1,len(co)))
  W.psd.append(bl(SX,SM,SY))
  for i in range(nr):W.psd.append(bl(*[hankel(local(x[i],i),2) for x in WW]))

  W.psd.append(5*(qnum('6.25')*(7*S+H)-SX)-11*SY)
  if level>=2:fullprod(FS)
  Htt=7*(C[a,y]+C[y,a])/2+C[y,y]+2*Gyy+qnum('.25')*C[b,b]
  # raw H and N on scalar functions a,b
  Ha=4*Gxx+qnum('.25')*F[a,a]-FV[a,a]
  Hb=Htt+qnum('.25')*E[b,b]
  Hab=4*Gxy+qnum('.25')*F[a,b]
  HH=bl(Ha,Hab,Hb)
  NO=HH-qnum('.25')*bl(F[a,a],F[a,b],F[b,b])+2*bl(FV[a,a],FV[a,b],FV[b,b])
  T0=zeros((2*N,N+d));T0[:N,:N]=eye(N);T0[N:,N:]=T
  W.psd.append(lift(T0.T,HH))
  W.psd.append(lift(T0.T,NO))
  # Gram Bu and v
  Zuu=Gyy+FV[b,b]
  Zuv=(7*C[a,y]+C[y,y])*qnum('.5') # db_f dot v_g via dc_g
  W.psd.append(lift(T2.T,bl(Zuu,Zuv,Gyy)))
  # S tangent projection and tracefree
  Su=SX-FS[a,a]-FS[b,b];Sv=SY-FS[b,b]-FS[y,y];Suv=SM-FS[a,b]-FS[b,y]
  W.psd.append(lift(T2.T,bl(Su,Suv,Sv)))
  W.psd.append(lift(T.T,qnum(5)/6*Su-Zuu))
  W.psd.append(lift(T.T,qnum(5)/6*Sv))
  # gradient of c and lower via Laplacian cross
  Vv=W.sym(d);Vv=lift(T,Vv)
  W.psd.append(lift(T.T,qnum(5)/6*Sv-Vv))
  W.psd.append(lift(T2.T,bl(4*Gxx-6*C[a,a],4*Zuv-6*C[a,y],4*Vv-6*C[y,y])))
  # trace test Bs average versus matrix compression
  Tang=7*S+H-2*S-2*H+F[a,a]+2*F[b,b]+F[y,y]
  Trace=36*E[a,a]+C[a,a]+C[y,y]+C[a,y]+C[y,a]
  W.psd.append(lift(T.T,Tang-Trace/6-36/qnum('6.25')*E[b,b]))
  def sqbd(hh,xx,limit):
   n=len(hh);L0=zeros((n+1,n+1,len(co)))
   L0[:n,:n]=hh;L0[-1,:n]=L0[:-1,-1]=xx;L0[-1,-1]=limit
   W.psd.append(L0)
  Tr=7*AA0+CC0
  Tr2=49*E[a,a]+7*(E[y,a]+E[a,y])+E[y,y]
  # center with psi=trS3/S - E trS3/S

  # dual stress and trace
  tstress=(5*sv1[0]+3*sv1[2]-qnum('6.125')*Tr)/2
  dcorr=W.alloc(N)
  etaB=W.alloc(N)
  sqbd(Tr2,dcorr,qnum('.125')**2/4*co)
  sqbd(E[b,b],etaB,(qnum('10.')/3)*co)
  tl=tstress+dcorr-6*etaB
  c2=W.alloc(N)
  c3=W.alloc(N)
  cden=qnum('2.25')*qnum('1.5625')*co
  dH=W.alloc(1)[0]
  W.ge.extend([dH,qnum('49.')/24*cden-dH])
  sqbd(Tang,6*AA0-sv1[2]+6*etaB+c2,qnum('1.5')*co-qnum('.75')*eps)
  sqbd(SY,c2,cden)
  sqbd(F[b,b],c3,6*cden)
  sqbd(bl(Zuu,Zuv,Gyy),np.vstack([tl-c2,c3-c2]),cden)
  sqbd(Hb,c3/24+2*(c3-c2),dH)
  sqbd(NO[N:,N:],2*(tl-c2),qnum('49.')/24*cden-dH)
  sqbd(FS[b,b],tl,qnum('49.')/24*cden)
  # Insert inside 'if m>0 and level>=4', after Tang and Trace are defined.
  # B in this comment denotes the shape operator, not the matrix in the code.
  # u=(TX)^top, v=(Tnu)^top. Use the order (u,v,Bu,Bv).
  # div u=-7a^o-y^o, div v=B:T-6b, div(Bu-v)=-(S-6)b.
  # Hence <u,Bu>=E(7a^o+y^o)b-<u,v>, <Bu,Bv>=<v,Bv>+FV[b,y]/qnum('2.')
  Vbv=lift(T,W.sym(d))
  W.psd.pop()
  Ubu=7*C[a,b]+C[y,b]-Gxy
  Ubu=(Ubu+tr(Ubu))/2
  Zvb=Vbv+qnum('.5')*FV[b,y]
  Gjoint=bl(bl(Gxx,Gxy,Gyy),bl(Ubu,Zuv,Vbv),bl(Zuu,Zvb,Vv))
  T4=np.kron(eye(4),T)
  W.psd.append(lift(T4.T,Gjoint))
  W.psd.append(lift(T2.T,qnum(5)/6*bl(Su,Suv,Sv)-bl(Zuu,Zvb,Vv)))
  # Gram of trace-free T_tt against f B, f=(a,b,y).
  # E(B:T) f = 6 E b f - E v . df.
  fa=6*F[b,a]-2*tr(Gxy)
  fb=6*F[b,b]-tr(Zuv)-Gyy
  fy=6*F[b,y]-2*Vbv
  hh=np.hstack([fa,fb,fy])
  to3=np.hstack([np.r_[one,zeros(2*N)][:,None],T3])
  W.psd.append(bl(lift(T.T,Tang-Trace/6),lift(T.T,hh,to3.T),SW))
  # Gradients da=2u, db=v+Bu, dy=2Bv.
  gradmap=np.kron(np.array([[qnum('2.'),0,0,0],[0,1,1,0],[0,0,0,2]]),eye(N))
  graw=lift(gradmap,Gjoint)
  W.psd.append(lift(T3.T,graw-6*cv))
  W.psd.append(lift(to3.T,graw+qnum('6.25')*raw)-SW)
  NOjoint=lift(to3.T,graw-6*raw)+SW
  W.psd.append(NOjoint)
  sqbd(lift(to3.T,raw),SW[:,0]-6*lift(to3.T,raw)[:,0],qnum('4.32')*co-15*eps)
  # E(B:T)^2 bounded by 6 E |B T_t|^qnum('2.') Allow addition of identity to T
  TBT=SY-Zuu-Vv
  TT0=lift(to3.T,raw)
  Ogram=lift(T,W.sym(d))
  W.psd.append(bl(lift(T.T,Ogram),lift(T.T,hh,to3.T),TT0))
  TSt=qnum('6.25')*(7*S+H)-2*SX-2*SY+FS[a,a]+2*FS[b,b]+FS[y,y]
  W.psd.append(TSt-Ogram)
  # Weitzenbock for v_T, and Gram of symmetric tracefree T and TB versus fB
  fbs=(fb+tr(fb))*qnum('.5')
  dvd=TBT+3*Vv-FS[y,y]-30*F[b,b]+10*fbs+5*Gyy-Ogram
  W.psd.append(lift(T.T,dvd))
  TBS=TBT-qnum('.5')*dvd-Ogram/6
  TBX=6*M-Ubu-Vbv-7*E[a,b]-E[y,b]+tr(fa+fy)/6
  cb2=np.hstack([FS[y,a],FS[y,b],FS[y,y]])-graw[2*N:]/2
  W.psd.append(bl(lift(T2.T,bl(Tang-Trace/6,TBX,TBS)),lift(T2.T,np.vstack([hh,cb2]),to3.T),SW))
  # rotation versus quadratics
  rot=FS[a,b]-8*F[a,b]-2*F[b,y]-2*Ubu+2*M
  W.eq.extend(lift(T.T,rot).reshape(d*d,-1))
  # E f |d R|^2 with R=nu-U X for scalar f in (a,b,c)
  rl=np.r_[U2,-2*U,one]; el=np.r_[one,-U,0*one]
  VSraw=FS.transpose(0,2,1,3,4).reshape(3*N,3*N,-1)
  dRG=6*act(raw,rl)+act(VSraw-6*raw,el)-qnum('.5')*act(graw,rl)
  dRGi=dRG.reshape(3,nr,3,-1)
  for i in range(nr):
   W.psd.append(bl(*[hankel(x[i],2) for x in dRGi]))
   W.psd.append(bl(*[local(x[i],i).reshape(1,1,-1) for x in dRGi]))
  W.ge.append(4*rl@dRG-box(rl,rl,graw))
  # Sobolev with residual
  def sqbd(hh,xx,limit):
   W.psd.append(bl(hh,xx[:,None],limit[None,None]))
  # Codazzi h=grad shape. dz_T=h:T-2Bu_T-2B^2 v_T
  Zu=tr(7*fa+fy)-6*(7*E[a,b]+E[y,b])+2*Ubu+2*Zvb
  Zv=-Ogram+6*tr(fb)+2*Zuv+2*Vv
  W.psd.append(bl(lift(T2.T,bl(Gxx,Gxy,Gyy)),lift(T2.T,np.vstack([Zu,Zv]),T.T),qnum('3.24')*lift(T.T,7*S+H)))
  # Sobolev with g=R^qnum('2.') epsilon in [e0,qnum('.25')]
  ratio=2*m0+eps/6
  caplo=2*mi
  caphi=2*m+qnum('.25')/6
  sc2=(caplo+caphi)*ratio-caplo*caphi*co
  sqbd(lift(to3.T,raw+graw/6),to3.T@act(raw,rl),density*sc2)
  # Kato savings
  # Kato savings A for |R|
  h0=dot(one,VSraw[:N])-dot(U,hh)
  Ak=np.stack([one,U]);Bk=np.stack([U,U2]);Ok=np.zeros_like(Ak)
  hA=np.block([[-Bk,Ak,Ok],[Ok,-Bk,Ak]])
  Yk=np.block([[-Bk,Ok,Ak,Ok],[Ok,-Bk,Ok,Ak]])
  ua=np.r_[U,0*U,0*U,0*U];bua=np.r_[0*U,0*U,U,0*U]

  # hA·(a_U+y_U−trU) centered, E hA has only component for ν, Uν
  ur=np.r_[U,0*U,U]
  hk=hA@act(cv,ur)
  hk[2]+=m*0*co # trace p_U mean? extra term -6 Ea_U=0
  fr1=hk+Yk@act(Gjoint,ua)
  fr2=hA@h0+Yk@act(Gjoint,bua)
  def gGram(X):
   x1=X.reshape(3,N,-1);jj=np.array([[0,1],[1,2]])
   x1=np.stack([act(x1,v)[:,0] for v in [one,U,U2]],1)[:,:,None]
   return bl(*x1[:,jj])
  eg1,eg2=W.alloc(2)
  sqbd(6*gGram(act(raw,rl)),fr1,eg1)
  sqbd(gGram(act(VSraw,rl)),fr2,eg2)
  gained=eg1+eg2
  W.ge.append(qnum('6.25')*m0+eps-gained-(rl@(sv1.reshape(3*N,-1)-6*np.vstack([AA0,BB0,CC0]))))
  caplo2=mi
  W.ge.append(ratio-gained/6-caplo2*co)
  sqbd(lift(to3.T,raw+graw/6),to3.T@act(raw,rl),density*((caphi+caplo2)*(ratio-gained/6)-caphi*caplo2*co))
  # spectral projection test on (Dnu, fnu, hX); H,N0 on (DX,Dnu,fnu,hX)
  rg=lift(to3.T,raw);ggg=lift(to3.T,graw); zz=np.zeros_like(rg)
  pnu,px=2*N,0
  def rawcross(k0,raw=raw):
   return lift(eye(N),raw[k0*N:(k0+1)*N],to3.T)
  ma,mb,mc=[rawcross(k0) for k0 in range(3)]
  va,vb,vc=[rawcross(k0,VSraw-6*raw) for k0 in range(3)]
  cbm=lambda L0,R0:np.concatenate([L0,R0],1)
  hhX=np.concatenate([cbm(qnum('6.25')*mb-vb,qnum('6.25')*ma-va),cbm(qnum('6.25')*mc,qnum('6.25')*mb)],0)
  HVV=bl(bl(qnum('12.25')*S-SX,qnum('6.25')*M,qnum('6.25')*H),hhX,bl(ggg+qnum('6.25')*rg,zz,ggg+qnum('12.25')*rg-SW))
  NVV=bl(bl(SX,6*M,2*SY-6*H),np.concatenate([cbm(6*mb+vb,6*ma+va),cbm(6*mc+2*vc,6*mb+2*vb)],0),bl(ggg+2*SW-6*rg,zz,ggg+SW))
  WP=zeros((2*d+2*len(rg),2*N+2*len(rg)));WP[:2*d,:2*N]=T2.T;WP[2*d:,2*N:]=eye(2*len(rg))
  W.psd.append(lift(WP,HVV))
  W.psd.append(lift(WP,NVV))
  KVV=bl(SY-6*H,cbm(vc,vb),bl(NOjoint,zz,ggg))
  # Gradient products on all pairs of axes. Terms t^p X_i dnu_j, etc.
  dyf=7*E[a]+E[y]-F[a]-F[y]
  dfraw=np.array([dyf,hh.reshape(N,3,N,-1).transpose(1,0,2,3),cb2.reshape(N,3,N,-1).transpose(1,0,2,3)])
  fgraw=Gjoint.reshape(4,N,4,N,-1).transpose(0,2,1,3,4)
  def pairs(ia,ib,deg=0):
   num=deg+1
   ii,jj,kk,ll=np.array([(i,j,k,l) for i in range(num) for j in range(num) for k in range(2) for l in range(2)]).T
   ids=np.arange(len(ii)).reshape(num,num,2,2).transpose(1,0,3,2).ravel()
   def pl(l,r):return l[:,None]+r
   def block(l,r,p,q):
    return dfraw[pl(r,r),pl(l,l),q,p]
   it=3*ia+pl(ii,ii);jt=3*ib+pl(jj,jj)
   ds=block(kk,ll,it,jt)
   dt=block(ll,kk,jt,it)
   cross=fgraw[pl(kk,2*kk),pl(2*ll,ll),it,jt]
   XX=F[pl(kk,kk),pl(ll,ll),it,jt]
   SXX=FS[pl(kk,kk),pl(ll,ll),it,jt]
   if ia==ib:
    # same block, both orientations
    W.psd.extend([ds+cross[:,ids],ds-cross[:,ids]])
   else:
    W.psd.append(bl(ds,cross,dt))
   grad4=ds+dt+cross+tr(cross)
   W.psd.append(grad4+qnum('6.25')*XX-SXX)
   W.psd.append(grad4-6*XX+SXX)
   # Kato for pairs against (X_i dX_j + nu_j dX_i) etc
   if deg==0:
    n=2
    def dtprod(i,j):
     return nums[j]*np.stack([[sv1[0,3*i],sv1[1,3*i]],[sv1[1,3*i],sv1[2,3*i]]])-(FS[a]+FS[y])[(np.arange(2)[:,None]+np.arange(2)),3*j,3*i]
    Lc=bl(dtprod(ia,ib),np.stack([[Su[3*ia,3*ib],Suv[3*ia,3*ib]],[Suv[3*ib,3*ia],Sv[3*ia,3*ib]]]),dtprod(ib,ia))
    z0=np.array([1,3]);z1=np.array([2,3])
    Dc=bl(ds[z0][:,z0],cross[z0][:,z1],dt[z1][:,z1])
    W.psd.append(qnum(5)/6*Lc-Dc)
  for ia in range(nr):
   for ib in range(ia,nr):
    pairs(ia,ib)
    if level>=3:pairs(ia,ib,1)
  # K on fields Y=R_+,R_-,fnu,hX with f,h in scalar test list. 
  # Projection on the two block residuals, mean corrected.
  # f0 = 1, subsequent functions a,b,y of chosen T 
  tests=np.stack([pro[0],U,U2]);nt=len(tests)
  FSb=np.kron(eye(3),tests)
  # remove nuisances if desired
  HGram=graw+qnum('6.25')*raw-VSraw
  p1=np.r_[one,zeros(2*N)]
  Hmap=np.vstack([p1,FSb])
  muG=[];rmu=[];vmu=[];Ymu=[]
  gl=np.zeros_like(co)
  cme=lift(Hmap,cv);ggme=lift(Hmap,graw)
  Hme=lift(Hmap,HGram)
  nmm=[]
  # each block of n and vector 3rd moments
  for i in range(nr):
   C0a=eye(4*nt)
   nn=C0a[0];mu=C0a[1:1+3*nt]
   va0=-mu[nt:nt*2]/4;vy0=mu[nt:nt*2]
   vb0=np.vstack([mu[0]-(j-int(i==0))*nn/7,C0a[1+3*nt:]])
   v=np.vstack([va0,vb0,vy0]); v0=np.vstack([0*nn,v]);mu0=np.vstack([nn,mu])
   sig=W.sym(4*nt)
   nmm.append(sig[0,0])
   muG.append(lift(mu0,sig));rmu.append(lift(v0,sig))
   I2=eye(nr)[:,i,None]
   Ymu.append(lift(np.vstack([I2*nn,mu,v]),sig))
   # N<= diag((t²+7m)/(7+t²)), G<=diag(1/(7+t²))
   mmx=np.max(bd[i]**2)
   mi=0 if bd[i,0]*bd[i,1]<0 else np.min(bd[i]**2)
   vmu.append((7+mi)*rmu[-1])
  ncap=sum(nmm)
  W.ge.append(qnum('.01')*co-ncap)
  def nup(i):
   Hs=np.max(bd[i]**2);return (Hs+7*m)/(7+Hs)
  W.psd.append(Hme-qnum('6.25')*sum(muG[i]/nup(i) for i in range(nr)))
  W.psd.append(lift(Hmap,raw)-sum(muG[i]/nup(i) for i in range(nr)))
  W.psd.append((cme-sum(vmu))[1:,1:])
  W.psd.append((ggme-mug*cme+(mug-6)*sum((7+np.max(bd[i]**2))*rmu[i] for i in range(nr))/(1-m))[1:,1:])
  mf=lift(Hmap,raw)
  for ib in range(2):
   ks=nums[ib];vv=vls[ib]
   vv0=Ymu[ib];hcap=cap[ib]
   yid=np.r_[ib,np.arange(nr,nr+3*nt)]
   xid=np.r_[ib,np.arange(nr+3*nt,nr+6*nt)]
   mx=vv0[xid][:,yid].copy()
   mx[0]=qnum(0)
   W.psd.append(hcap*mf-muG[ib]+vv*(mx+tr(mx))-vv**2*rmu[ib])
   w=box(pro[ib],pro[ib],F[a,y]-F[b,b])
   ang=(vv*(ks-1)/7)**2
   W.ge.append(prodlin(pq[ib],pq[ib])/(1+vv**2)-ang*nmm[ib])
   W.ge.append(val0(pq[ib])/(1+vv**2)-w)
   W.ge.append(hcap*w-ang*nmm[ib])
  # Additional estimate, λ fixing the block of the residual
   valang=vv*(ks-1)/7
   idxa=np.zeros((1+3*nt,len(vv0)),dtype=object)
   # mean r f with block n,μ,v
   nC=eye(len(vv0))[ib]
   rvs=eye(len(vv0))[yid]
   rvs[1:]-=vv*eye(len(vv0))[xid[1:]]
   W.psd.append(bl(hcap*mf,zeros((len(mf),1,1)),(hcap*w)[None,None])-lift(np.vstack([rvs,valang*nC]),vv0))
  Qk=zeros((nr+2*len(FSb),N+2*len(rg)));Qk[:nr,:N]=pro
  Qk[nr:nr+len(FSb),N:N+len(rg)]=FSb@D0
  # FSb misses mean part in a,y since to3 spans functions modulo 1: restore
  
  Qk[nr+len(FSb):,N+len(rg):]=Qk[nr:nr+len(FSb),N:N+len(rg)]
  DXm=np.hstack([-U1,pro])
  By0=np.hstack([np.vstack([mb,mc]),np.vstack([ma,mb])])
  yy2=np.kron(eye(2),Qk[nr:nr+len(FSb),N:N+len(rg)])
  Ym=bl(lift(DXm,bl(S,M,H)),lift(DXm,By0,yy2),lift(yy2,bl(rg,zz,rg)))
  cell=Ym-sum(Ymu)
  k0=lift(Qk,KVV)+6*sum(Ymu)
  W.psd.append(cell)
  # L bound for coordinate loss 
  eta=qnum('0.449')*prodlin(mm,mm)
  def testgap(lm,rot):
   delta=W.alloc((len(k0)-nr)*nr).reshape(-1,nr,len(co))
   cp=W.alloc(nr)
   for i in range(nr):
    W.ge.append(cp[i])
    if rot:
     # row rotation loss <= ||T*||^2 per row * n²/(49*qnum('.138'))
     W.ge.append(eta+7*(nums[i]*(1-7*smin[i]))*ncap/(qnum('.558')*49*qnum('.138'))-cp[i])
   W.ge.append(eta+(qnum('1.86')*ncap if rot else 0)-sum(cp))
   cpt=eye(2)[:,:,None]*cp[None,:,:]
   cr=np.vstack([cpt,delta])
   W.psd.append(bl(cell,cr,cpt))
   W.psd.append(bl(k0,cell[:,:nr]-cr,(cell[:nr,:nr]-cpt)/lm))
  testgap((mug-6),False)
  if lam>0:testgap(lam,True)
  # full family of scalar test functions, and projection with corrections 
  n0=len(rg)
  Hjoint=lift(to3.T,HGram)
  ea=to3.T@act(raw,el)
  H0=bl(H,mc[:,1:],rg[1:,1:])
  K0=bl(SY-6*H,vc[:,1:],NOjoint[1:,1:])
  no=H0.shape[0]
  vm=W.sym(no)
  W.psd.append(H0-vm)
  vh=eye(no)[N-1:];vh[0,:N]=one
  V=lift(vh,vm)
  vv=V[0,0]
  W.eq.extend((lift(Hmap@D0,V)-sum(muG))[np.triu_indices(1+len(FSb))])
  W.ge.append(qnum('.01')*co-vv)
  W.psd.append(qnum('.442')*rg-V)
  W.psd.append(Hjoint-qnum('6.25')/qnum('.442')*V)
  W.psd.append(lift(T.T,C[a,a])*16/7-V[1+d:1+2*d,1+d:1+2*d])
  for t1 in [qnum(1),qnum(0),-qnum(2),qnum(3)]:
   fac=(t1-4)**2*7/16
   W.psd.append(lift(T.T,C[y,y]+t1*(C[y,a]+C[a,y])+t1*t1*C[a,a])-fac*V[1+d:1+2*d,1+d:1+2*d])
  Y=W.alloc(1)[0]
  W.ge.append(qnum('.442')*vv-Y)
  sqbd(rg,V[0],Y)
  sqbd(Hjoint,V[0],Y/qnum('6.25'))
  def directional():
   seq=W.alloc(10).reshape(2,5,-1)
   interval(seq,3)
   return full(seq)
  nn0=directional()
  W.eq.extend((nn0-vm[:N,:N])[np.triu_indices(N)])
  W.eq.extend([box(pro[ib],pro[ib],nn0)-nmm[ib] for ib in range(nr)])
  Dr=full(DD)
  W.psd.append(Dr-nn0)
  pc=4;ids=np.array([0,1,3,4])
  i4=eye(N)[ids];i4u=np.vstack([vls[i]*f[i,:2]+scale[i]*f[i,1:] for i in range(nr)])
  mn=lift(vh,vm[:,:N],i4)
  W.psd.append(bl(Hjoint-qnum('6.25')*V,mn,(lift(i4u,nn0)+7*m*lift(i4,nn0))/(qnum('43.75')*(1-m))))
  un=box(U,U,nn0)
  for a1 in [qnum('.25'),qnum('.5'),qnum('1.'),qnum('1.5'),qnum('2.'),qnum(4)]:
   W.ge.append((a1+7*m)/(7+a1)*vv+7*(1-m)/(7+a1)**2*(un-a1*vv)-Y)
  qdelta=directional()
  qell=directional()
  dd=box(one,one,qdelta);ell1=box(one,one,qell)
  W.ge.extend([qnum('1.85')*(vv-Y)-ell1,eta-dd,m*(U2@DD[:,:3].reshape(N,-1))/(14*(1-m))-dd])
  W.psd.append(K0+6*vm)
  # Directionwise bounds on the rotation correction
  def ellrows():
   n2u=qnum('.00966')
   Pv=np.vstack([vv,W.alloc(10)])
   v2=W.alloc(1)[0]
   W.psd.append(bl(P,Pv[:,None],v2[None,None]))
   W.ge.append(n2u*vv-v2)
   for cut in cuts:
    v0=cut@Pv
    W.ge.extend([v0,n2u*val0(cut)-v0])
   for i in range(nr):
    sl=slice(3*i,3*i+3)
    vtr=np.vstack([tr0[sl]@Pv,W.alloc(2)])
    subc=nn0[sl,sl]
    sub=subc[[0,0,0,1,2],[0,1,2,2,2]]
    tot=7*A0[i,:5]+C0[i]
    for ar in [vtr-sub,n2u*tot-vtr]:
     W.psd.extend([hankel(ar),hankel(local(ar,i),2)])
    mu=vtr-sub
    # row t_i e_i ^ n
    th=vls[i]**2*mu[:3]+2*vls[i]*scale[i]*mu[1:4]+scale[i]**2*mu[2:]
    ez=49*qell[sl,sl][0]
    dz=n2u*7/qnum('.558')*qdelta[sl,sl][0]
    for s0 in [qnum('.04'),qnum('.13'),qnum('.4')]:
     for ar in [(1+s0)*th+(1+1/s0)*dz-qnum('.138')*ez,(1+s0)*qnum('.169')*ez+(1+1/s0)*dz-th]:
      W.psd.append(hankel(ar,2))
      W.ge.append(local(ar,i)[0])
  if model not in ('q','sx'):ellrows()
  Q0=Dr-qdelta-nn0-qell
  W.psd.append(Q0)
  W.psd.append(SY-6*H+6*nn0-lam*Q0)
  gd=np.vstack([qdelta[:,ids],W.alloc(3*d*pc).reshape(3*d,pc,-1)])
  gl=np.vstack([qell[:,ids],W.alloc(3*d*pc).reshape(3*d,pc,-1)])
  idall=np.r_[qnum(1),qnum(0),qnum(1),qnum(0)]
  ell=act((vh@gl[:,:,0])[:,:,None],idall)
  delta=act((vh@gd[:,:,0])[:,:,None],idall)
  R0=np.vstack([Dr[:,ids],tr(mc[ids,1:]-lift(i4u,mb[:,1:],eye(3*d)))])-vm[:,ids]-gd
  W.psd.append(bl(K0+6*vm,R0-gl,lift(i4,Q0)/lam))
  W.psd.append(bl(H0,gd,lift(i4,qdelta)))
  W.psd.append(bl(H0-vm,np.concatenate([R0,gl],1),bl(lift(i4,Q0+qell),lift(i4,qell),qnum('.965')*lift(i4,qell))))
  Ey=box(U,U,F[y,y])
  Ee=box(el,el,raw)
  for ss in [qnum('.5'),qnum('1.5')]:
   sqbd(rg,ell+qnum('.94')*V[0],(1+ss)*(qnum('.309')+qnum('1.72')*m)**2*vv+(1+qnum('1.')/ss)*qnum('.94')**2*qnum('.01')*(Ey+Ee))
  gmin=(1-m)/(7+np.max(bd**2))
  gmax=qnum(1)/7
  kdel=2/(gmin+gmax)
  td=(gmax-gmin)/(gmax+gmin)

  for wdel in [qnum('.1'),qnum('.5')]:
   sqbd((1+wdel)*td*td*F[a,a]+(1+1/wdel)*(kdel/8)**2*gmax*m*Dr/14,D0[:N]@delta,dd)
  if model in ('ja','jan'):
   # Mean products and first-cycle derivative test against nu
   def npc():
    # Extend vm by the vectors (Ea)n and (tr T)n and Uv_a (T nonconstant)
    bb=5*d
    nx0=no+bb
    extra=W.sym(bb)
    Zc=W.alloc(no*bb).reshape(no,bb,1)
    Z=bl(vm,Zc,extra)
    W.psd.append(Z)
    CC=eye(nx0)
    nn=one@CC[:N]
    qm=vh@CC[:no]
    am=D0[:N]@qm;bm=D0[N:2*N]@qm;ym=D0[2*N:]@qm
    Va=-bm/4
    rc=eye(nx0)[no:].reshape(5,d,-1)
    tmap=T.T
    c0=rc[0];c1=rc[1];c2=rc[2]
    n2=qnum('.00966')
    sf=np.vstack([unit,tmap@R[:N],tmap@tr0])
    nr1=np.vstack([nn,c0,c1])
    W.psd.append(n2*lift(sf,P)-lift(nr1,Z))
    # symmetry and norm for Uv_a
    ids=np.array([0,1,3,4])
    xv=tmap@Va;xm=tmap@am;xy=tmap@ym
    xa=np.vstack([xv,xm+(tmap@CC[:N]-c1)/7,7*xm-c1+xy,CC[ids]])
    xu1=np.vstack([c2,rc[3],rc[4],i4u@CC[:N]])
    xs=lift(xa,Z,xu1)
    W.eq.extend((xs-tr(xs))[np.triu_indices(len(xs),1)])
    zl=np.min(bd);zu=np.max(bd)
    W.psd.append((zl+zu)*xs-zl*zu*lift(xa,Z)-lift(xu1,Z))
    # N0(nu, a)=22 μ_a+4μ_y-4 trT n
    xm=tmap@am; xy=tmap@ym
    nnm=np.vstack([-6*nn,22*xm+4*xy-4*c1])
    nnM=np.vstack([one,tmap])
    W.psd.append(lift(nnM,NO[:N,:N])-lift(nnm,Z)/(6*qnum('.442')+2*qnum('.31')))
    # K after subtracting projections
    ca=lift(tmap,C[a,a])
    ka=lift(tmap,4*Gxx-6*C[a,a])
    pair=8*xm+2*xy-2*c1+6*c0
    Bcor=xm-c0-c2
    ddmx=qnum('.449')*m*m
    QB=(lift(xv,Z)*7+lift(c2,Z))/(1-m)
    # Full third moments of b, y and beta=L:T
    vb=xm+(tmap@CC[:N]-c1)/7
    vy=tmap@bm
    vbeta=7*xm-c1+xy
    ubar=np.vstack([3*xv,6*vb-vbeta,vbeta,3*vy])
    W.psd.append(lift(T4.T,Gjoint)-qnum(7)/6*lift(ubar,Z))
    vtot=np.vstack([0*nn,xv,vb,vy])
    vU=np.vstack([0*nn,c2,rc[3],-4*c2])
    yU=np.vstack([vU,rc[4]])
    Rall=np.vstack([vtot,vbeta])
    Nall=np.vstack([qm,3*vy])
    GG=bl(rg,lift(to3.T,tr(hh),tmap),lift(tmap,Ogram))
    Vbase=7*lift(Rall,Z)+lift(yU,Z)
    W.psd.append(GG-Vbase)
    W.psd.append(qnum('.442')*GG-lift(Nall,Z))
    W.psd.append(GG-lift(Rall,Z)-lift(Nall,Z))
    W.psd.append(bl(Hjoint-qnum('6.25')*V,lift(qm,Z,Rall),(lift(yU,Z)+7*m*lift(Rall,Z))/(qnum('43.75')*(1-m))))
    W.psd.append(bl(GG-lift(Nall,Z),lift(Nall,Z,Rall),(lift(yU,Z)+7*m*lift(Rall,Z))/(7*(1-m))))
    W.psd.append((ggg-mug*lift(to3.T,cv)+(mug-6)*Vbase[:len(qm),:len(qm)]/(1-m))[1:,1:])
    for tt in [qnum('.08'),qnum('.33')]:
     W.psd.append(GG-Vbase*(1+qnum('.449')*m*(1+1/tt))**(-1)-lift(Nall-yU,Z)/((1+tt)*m))
    nh=2*vbeta
    hhx=qnum('12.25')*vb-nh
    W.psd.append(lift(tmap,Hb)-lift(hhx,Z)/qnum('1.75'))
    W.psd.append(lift(tmap,NO[N:,N:])-lift(nh,Z)/qnum('1.32'))
    W.psd.append(lift(tmap,FS[b,b])-lift(nh,Z)/qnum('1.32'))
    # S-weighted Gram against ν for all scalar a
    avs=np.vstack([0*nn,14*xm+2*xy-2*c1])
    W.psd.append(lift(nnM,FS[a,a])-lift(avs,Z)/qnum('2.85'))
    # H1 for each test a_T
    W.psd.append(ka-(mug-6)*(ca-QB))
    JF=lift(tmap,Dr)
    J1=m/qnum(448)*JF
    J2=n2*7/(49*qnum('.558'))*ca
    LA=(2*J1+2*J2)/qnum('.138')
    A=ka-lam*(ca-QB-LA)
    W.psd.append(A)
    pm=pair-lam*Bcor
    Kmin=eps+6*vv-lam*(m0-dd-vv-ell1)
    # Upper bound on the sum of the residual energies
    hcut=qnum('.31')
    loss=2*lam**2*(ddmx*ca+qnum('1.85')*n2*LA)
    for tt in [qnum('.3'),qnum('.8')]:
     W.psd.append((1+tt)*hcut*A+(1+1/tt)*loss-lift(pm,Z))
    W.psd.append(qnum('.31')*ka-lift(pair,Z))
   npc()
  # Nash on products and squares
  def nash2():
   # polynomials of degree <=1 on each block, first two powers from each
   ids=np.array([0,1,3,4])
   gp=7*qnum('6.98')**2/9*6435/19448
   Cp=gp**7*(2/(9*density)*(qnum(1980)/7)**2/19448)**2
   def down(n):
    lo,hi=0,100*10**5
    while hi-lo>1:
     m0=(lo+hi)//2
     if (qnum(m0)/10**5)**7 <= Cp*n**2:lo=m0
     else:hi=m0
    return qnum(lo)/10**5
   pl=np.array([0,0,3,3])[:,None]+np.array([0,1,0,1])[:,None]+np.array([0,1,0,1])
   z=pl.copy();same=(ids[:,None]//3==ids//3)
   mul=zeros((4,4,N));ii,jj=np.where(same)
   mul[ii,jj,z[ii,jj]]=qnum(1)
   def fg(w):
    sw=np.array([w[:4]@mul.reshape(4,-1),w[4:]@mul.reshape(4,-1)]).reshape(2,4,N)
    return np.block([[sw[0],sw[1],0*sw[1]],[0*sw[0],sw[0],sw[1]]])
   def plus(a0,b0):
    return np.r_[a0[ids],b0[ids]]
   rplus=plus(-U1[0],pro[0]);rminus=plus(-U1[1],pro[1])
   for w in [rplus+rminus,rplus,rminus,plus(-vls[0]*pro[0]-vls[1]*pro[1],one),plus(-vls[0]*pro[0],pro[0]),plus(-vls[1]*pro[1],pro[1])]:
    ss=fg(w)
    z=w@ss@R
    YW=R@P[:,:,0]@z
    YW=YW.reshape(3,N,-1)
    def weighted(q):return (mul.reshape(16,N)@q).reshape(4,4,1)
    testN=bl(*[weighted(f0) for f0 in YW])
    for n0 in [5,10,17,25,38,60,105]:
     hn=down(n0)/7
     W.psd.append(lift(ss,graw+(13-9*hn)*raw)+2*n0*hn*testN)
  if model not in ('q','sx'):nash2()
 # Exact anisotropic angular comparison. Slots 0,1,2,3 are (1,Y,L,Z).
 def rank_two_area():
  from hs_verify_flex import cutsflex
  from hs_verify_sign import cuts as cutss
  from hs_verify_sign6 import cuts6s
  from hs_verify_theta6 import cuts6
  q=lambda x:qnum(str(x))
  sixth=q(1)/6
  def moments(fr,s1,s0):
   H0={}
   def term(*k):return H0[tuple(sorted(i for i in k if i))]
   H0[()]=s0
   for i in range(1,4):
    H0[(i,)]=s1[i-1,0]
    for j1 in range(i,4):
     H0[(i,j1)]=fr[i-1,j1-1,0,0]
     for k1 in range(j1,4):H0[(i,j1,k1)]=W.alloc(1)[0]
   def block(a0,b0,c0):
    return np.vstack([np.hstack([a0,b0]),np.hstack([b0,c0])])
   unit=np.array([[term(i,j1) for j1 in range(4)] for i in range(4)])
   FY,FL,FZ=[np.array([[term(k,i,j1) for j1 in range(4)] for i in range(4)]) for k in range(1,4)]
   pos=block(FY,FL,FZ)
   neg=block(unit-FY,-FL,unit-FZ)
   W.psd.extend([pos,neg])
   M=[[unit-FY,-FL,unit-FZ]]
   M0=[neg]
   for p0 in range(1,3):
    k=3+p0
    items=[]
    for ik in range(3):
     mt=zeros((4,4,1));mt[0,0]=s1[ik,k]
     for i in range(1,4):
      mt[0,i]=mt[i,0]=fr[ik,i-1,k,0]
      for j1 in range(i,4):mt[i,j1]=mt[j1,i]=W.alloc(1)[0]
     items.append(mt)
    M.append(items)
    M0.append(block(*items))
   def ps(P):
    W.psd.extend([block(*P),-l[1]*u[1]*P[0]+(l[1]+u[1])*P[1]-P[2]])
   ps(M0)
   M=np.array(M)
   def weighted(x):
    ws=x[:,:,1,3]-x[:,:,2,2]
    return [ws,x[:,:,0,0]-x[:,:,0,1]-x[:,:,0,3]+ws]
   for x in weighted(np.array([[FY,FL,FZ]])):
    W.psd.append(np.array([[x[0,0],x[0,1]],[x[0,1],x[0,2]]]))
   for x in weighted(M):ps([np.array([[t[0],t[1]],[t[1],t[2]]]) for t in x])
   return term,M
  T0,DM=moments(F,np.vstack([AA0,BB0,CC0]).reshape(3,N,1),co)
  W.eq.append(6*T0(1,1)-11*T0(1,1,1)-T0(1,1,3)-4*T0(1,2,2))
  for p0 in range(1,3):
   A,B,D=DM[p0]
   W.eq.append(4*A[0,1]-11*A[1,1]-A[1,3]-2*A[2,2]-2*B[1,2])
  h=delta0;v=varplus;w=wplus
  yw=T0(1,1,3)-T0(1,2,2)-sixth*w
  y3=T0(1,1,1)-3*sixth*T0(1,1)+3*sixth**2*T0(1)-sixth**3*co
  A=DM[:,0]
  tabs=np.stack([A[:,0,0],A[:,0,1]-sixth*A[:,0,0],A[:,0,3]-5*sixth*A[:,0,0],
      A[:,1,3]-A[:,2,2],A[:,1,1]-2*sixth*A[:,0,1]+sixth**2*A[:,0,0],
      A[:,1,3]-5*sixth*A[:,0,1]-sixth*A[:,0,3]+5*sixth**2*A[:,0,0]],axis=1)
  def lin(vec,row):
   return sum((t*b for t,b in zip(row,vec@tabs[:,:,0])),q(0))
  def rad2(vec):
   return box(vec,vec,F[0,0,3:,3:])
  for rows0,n0,extras in [(cutsflex,5,True),(cuts6s,1,True),(cutss,1,False)]:
   for row in rows0:
    a0,a1,a2,a3,a4,*vs=map(q,row[n0:])
    core=a0*co+a1*h+a2*w+a3*v
    if extras:core=core+vs[12]*y3+vs[13]*yw
    for c0 in [-.2,0.,.15,.3]:
     beta=1/(1+abs(q(c0)))
     alpha=q(c0)*beta
     vec=np.array([alpha,beta,q(0)])
     vec2=np.array([alpha*alpha,2*alpha*beta,beta*beta])
     W.ge.append(core+a4*rad2(vec)+np.array([lin(vec,vs)+lin(vec2,vs[6:])]))
  for row in cuts6:
   a0,a1,a2,a3,a4,a5,a6,a7,a8,a9,a10,*_=map(q,row[1:])
   for k0 in [0.,-.2,-.4,-.6,-.8,-1]:
    t=q(k0)
    vec=np.array([t*t,-2*t,q(1)])/(1-t)**2
    W.ge.append(a0*co+a1*h+a2*w+a3*v+a7*rad2(vec)+np.array([lin(vec,[a4,a5,a6,a8,a9,a10])]))
 if model!='q':rank_two_area()
 W.finish()
 return W
