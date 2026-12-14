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
 def sym(self,n,par,odd=False):
  i,j=np.triu_indices(n)
  a=self.vec(np.asarray(par)[i]*np.asarray(par)[j]*(-1 if odd else 1))
  z=zeros((n,n,1));z[i,j]=z[j,i]=a
  self.psd.append(z)
  return z
 def finish(self):
  # The parity and other zero off-blocks permit graph decomposition.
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
def build(xi,xu,mi,m,rlo=0,rhi=1):
 xi,xu,mi,m,rlo,rhi=map(qnum,(xi,xu,mi,m,rlo,rhi))
 # xi..xu bound r=p+q.  rlo..rhi bound |q-p|/(p+q)
 d=5;N=6;lam=qnum('3.75');loss=1;level=1
 W=SDP(1000);co=W.one
 T=eye(N)[:,1:]
 tp=(-1)**np.arange(N)
 tp1=tp[1:]
 Tpar=np.r_[tp1,-tp1,tp1]
 qpar=np.r_[1,Tpar]
 Vpar=np.r_[tp1,tp1,-tp1]
 one,sgn,dev,sdev,dev2,sdev2=eye(N)
 U=sgn+sdev
 U2=one+2*dev+dev2
 P=W.sym(11,np.array([1,1,1,-1,-1,1,-1,1,-1,1,-1]))
 W.eq.append(P[0,0]-co)
 zz,mm,ddm,delp,ds,ae,ao,de,do,h4e,h4o=eye(11)
 uu=np.array([zz,delp/6,-ddm/2,-delp/6,ddm-mm,-delp-ds,ae,ao])
 dd0=np.array([mm,ds,de,do])
 def fl(a0):return a0[np.arange(len(a0))^1]
 def shift(a0):return fl(a0[2:]+a0[:-2])
 R=np.vstack([uu[:6],shift(uu),uu[:6]+2*uu[2:]+np.vstack([uu[4:]+dd0,h4e,h4o])])
 pp=lift(R,P)
 AA0,BB0,CC0=(R@P[0]).reshape(3,N,-1)
 A0=np.vstack([uu@P[0],W.vec([1,-1,1,-1,1,-1])])
 DD=np.vstack([dd0@P[0],np.array([h4e,h4o])@P[0]-A0[8:10],W.vec([1,-1,1,-1])])
 B0=shift(A0)
 C0=A0[:-4]+2*A0[2:-2]+A0[4:]+DD
 T3=np.kron(eye(3),T)
 cv=lift(T3,W.sym(3*d,Tpar))
 raw=cv+pp
 def split(arr):return arr.reshape(3,N,3,N,-1).transpose(0,2,1,3,4)
 a,b,y=0,1,2
 C=split(cv);F=split(raw);E=split(pp)
 def pair(j,k):
  return j+k-2*((j&k)&1)
 def hankel(arr,p):
  j=np.arange(p+1)
  return arr[pair(j[:,None],j)]
 def hloc(X,lo,hi):
  return -lo*hi*X[:-4]+(lo+hi)*X[2:-2]-X[4:]
 def interval(arr,p):
  W.psd.append(hankel(arr,p));W.psd.append(hankel(hloc(arr,lo,hi),p-2))
 def prodlin(v1,v2):return box(v1,v2,P)
 def val0(v1):return prodlin(v1,zz)
 def blk(X,j):return (X[::2]+j*X[1::2])/2
 m0=val0(mm);x0=val0(ddm)
 # support
 lo,hi=-qnum(1),qnum('1.355')
 # use only x >= mi for upper radius
 for it in range(4):
  # s_i dev_i^2 <= xu-mi
  def possible(t):
   return (1-m)*t*t<=(xu-mi)*(7+(1+t)**2)
  for sign in [-1,1]:
   l,h=qnum(0),(-lo if sign<0 else hi)
   if possible(sign*h):continue
   for v in range(18):
    k=(l+h)/2
    if possible(sign*k):l=k
    else:h=k
   if sign<0:lo=-h
   else:hi=h
 interval(A0,7)
 interval(DD,5)
 interval(m*7/qnum('.558')*A0[:10]-DD,5)
 interval(qnum('.442')*7/qnum('.558')*A0[:10]-C0,5)
 S,M,H=[hankel(x,d) for x in (A0,B0,C0)]
 cuts=[zz,m*zz-mm,mm-mi*zz,ddm-xi*zz,xu*zz-ddm,ddm-mm]
 for ij in [-1,1]:
  cuts.extend([mm+ij*ds,ddm-mm-ij*(ds+delp),rhi*ddm+ij*delp])
 for i,f in enumerate(cuts):
  for g in cuts[i:]:W.ge.append(prodlin(f,g))
 W.ge.extend([prodlin(delp,delp)-rlo*rlo*prodlin(ddm,ddm),qnum(1)/15*co-m0+qnum('.449')*prodlin(mm,mm)])
 W.psd.append(m*hankel(DD,3)-lift(dd0,P))
 W.psd.append(hankel(A0,7)-lift(uu,P))
 for v in cuts:
  for arr,order in [(uu,3),(dd0,1)]:
   X=arr@act(P,v)
   W.psd.extend([hankel(X[2:]-lo*X[:-2],order),hankel(hi*X[:-2]-X[2:],order)])
 # Integral count removes diagonal from the product (7*S+H) times S,M,H
 tr0=7*R[:N]+R[2*N:]
 Q=lift(tr0,P,R).reshape(N,3,N,-1).transpose(1,0,2,3)
 for i in [1,-1]:
  for j in [1,-1]:
   AA=blk(blk(Q.transpose(1,2,0,3),i).transpose(1,0,2,3),j).transpose(2,1,0,3)
   if i==j:
    for k,X in enumerate((A0,B0,C0)):
     idx=np.arange(3)
     AA[k]-=blk(X,i)[idx[:,None]+idx]
   def liftmoment(arr):
    ids=np.array([(k0,k1,j1) for k0 in range(2) for k1 in range(2) for j1 in range(2)])
    sm=lambda x:x[:,None]+x
    o,p,l=map(sm,ids.T)
    W.psd.append(arr[l,o,p])
    W.psd.append(hloc_dummy(arr,lo,hi)[l[0:4,0:4],p[0:4,0:4]])
   def hloc_dummy(arr,l,h):
    return -l*h*arr[:,0]+(l+h)*arr[:,1]-arr[:,2]
   liftmoment(AA)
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
 # Poincare + refined: X projection p=-3a
 W.psd.append(lift(T.T,4*Gxx-6*C[a,a]))
 for ww in [qnum('0.'),-qnum('1.'),qnum('1.'),-qnum('2.')]:
  r=1+ww
  W.psd.append(lift(T.T,4*Gxx-qnum('8.2')*C[a,a]+qnum('2.2')*(C[y,y]+r*(C[a,y]+C[y,a])+r*r*C[a,a])/(3-ww)**2))
 # (p+ww*a) projection is (-3+ww) times projection a
 # moment positivity tensor for multiplication by triangle of X,nu
 def scaleM(X,i,j):
  return (X[:,:,::2,::2]+i*X[:,:,1::2,::2]+j*X[:,:,::2,1::2]+i*j*X[:,:,1::2,1::2])/4
 def pp0(X):
  ids=np.array([(k0,k1,j1,j2) for k0 in range(2) for k1 in range(2) for j1 in range(2) for j2 in range(2)])
  sm=lambda x:x[:,None]+x
  o,p,l,v=map(sm,ids.T)
  W.psd.append(X[l,v,o,p])
  L=-lo*hi*X[:,:,0]+(lo+hi)*X[:,:,1]-X[:,:,2]
  W.psd.append(L[l[:8,:8],v[:8,:8],p[:8,:8]])
  J0=-lo*hi*L[:,:,0]+(lo+hi)*L[:,:,1]-L[:,:,2]
  W.psd.append(J0[l[:4,:4],v[:4,:4]])
 for sg in [-1,1]:
  pp0(scaleM(F,1,sg))
  pp0(scaleM(E,1,sg))
 for ss in [qnum('.0'),qnum('.1'),qnum('.2'),qnum('.3'),qnum('.4'),qnum('.6'),qnum('1.')]:
  cst=(qnum('2.82')+qnum('.25')*ss)*x0+qnum('.25')*ss**2*co-qnum('3.38')*prodlin(delp,delp)
  W.ge.append(cst/(1+ss)**2+qnum('3.59')*49/36*(prodlin(ddm,ddm)+prodlin(delp,delp))-lam*(m0-qnum('.449')*prodlin(mm,mm)))
 # Extra cuts on extremal slopes
 diags=W.vec(np.ones(7,dtype=int))
 s22=diags
 Ed=np.array([[s22[:5],s22[:5]+s22[1:6],A0[:10:2]-7*s22[:5]],
   [s22[:5]+s22[1:6],s22[:5]+2*s22[1:6]+s22[2:7],B0[1:10:2]-7*(s22[:5]+s22[1:6])],
   [A0[:10:2]-7*s22[:5],B0[1:10:2]-7*(s22[:5]+s22[1:6]),C0[:10:2]-7*A0[:10:2]+49*s22[:5]]])/2
 ab0,axx,byy,yyy=W.alloc(20).reshape(4,5,-1)
 abb=A0[:10:2]/2-3*axx
 Fd=np.array([[axx,ab0,abb],[ab0,abb,byy],[abb,byy,yyy]])
 def hs(arr,p=2):
  j=np.arange(p+1)
  return arr[j[:,None]+j]
 def bounds(X):
  W.psd.append(hs(X))
  W.psd.append(hs(-lo*hi*X[:-2]+(lo+hi)*X[1:-1]-X[2:],1))
 Dsd=A0[:10:2]-8*s22[:5]-2*s22[1:6]-s22[2:]
 for X in [s22[:5],Dsd-qnum('.558')/7*DD[::2],DD[::2]/7-Dsd,m*A0[:10:2]-Dsd]:
  bounds(X)
 for X0,diag in ((E,Ed),(F,Fd),(C,Fd-Ed)):
  X=scaleM(X0,1,1)
  ii=np.arange(3)
  Xd=diag[:,:,ii[:,None]+ii]
  def asmat(Y):
   l1=3*len(Y[0,0])
   return Y.transpose(0,2,1,3,4).reshape(l1,l1,-1)
  W.psd.append(asmat(Xd))
  W.psd.append(4*asmat(Xd)-asmat(X))
  W.psd.append(asmat(-lo*hi*Xd[:,:,:2,:2]+(lo+hi)*Xd[:,:,1:,:2]-Xd[:,:,1:,1:]))
  if X0 is not C:
   pp0(X-Xd)
 # sharpen upper bound m x using reflection test
 W.ge.append(qnum('1.')*x0-qnum('1.25')*(m0-qnum('.449')*prodlin(mm,mm)))
 Htt=7*(C[a,y]+C[y,a])/2+C[y,y]+2*Gyy+qnum('.25')*C[b,b]
 score=0*co
 if level>=1:
  # main
  # signs
  # raw integrals S on columns (1, a, b, c)
  D0=zeros((3*N,1+3*d))
  D0[:,1:]=T3/np.sum(T3*T3,axis=0)
  D0[:N,0]=one/(one@one);D0[2*N:,0]=one/(one@one)
  SW=W.sym(3*d+1,qpar)
  FS=split(lift(D0,SW))
  FV=FS-6*F
  eps=SW[0,0]-6*co
  W.ge.extend([eps,qnum('.25')*co-eps])
  W.eq.extend(T.T@(D0@SW[:,0])[N:2*N]-6*T.T@BB0)
  # S positivity on individual slope measures
  sv1=(D0@SW[:,0]).reshape(3,N,-1)
  WW=W.vec(np.array([1,-1,1])[:,None]*(-1)**np.arange(10))
  SX,SM,SY=[hankel(row,d) for row in WW]
  for i0,H0 in enumerate([SX,SM,SY]):
   W.eq.extend(dot(one,H0)-sv1[i0])
  W.eq.extend(WW[1]-6*B0[:10])
  W.psd.append(bl(SX,SM,SY))
  def int2(Z):return -lo*hi*Z[:-2,:-2]+(lo+hi)*Z[2:,:-2]-Z[2:,2:]
  W.psd.append(bl(int2(SX),int2(SM),int2(SY)))
  W.psd.append(qnum('5.')*(qnum('6.25')*(7*S+H)-SX)-qnum('11.')*SY)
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
  W.psd.append(lift(T.T,qnum('5.')/6*Su-Zuu))
  W.psd.append(lift(T.T,qnum('5.')/6*Sv))
  # gradient of c and lower via Laplacian cross
  Vv=W.sym(d,tp1);Vv=lift(T,Vv)
  W.psd.append(lift(T.T,qnum('5.')/6*Sv-Vv))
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
  dcorr=W.vec(tp)
  etaB=W.vec(tp)
  sqbd(Tr2,dcorr,qnum('.125')**2/4*co)
  sqbd(E[b,b],etaB,(qnum('10.')/3)*co)
  tl=tstress+dcorr-6*etaB
  c2=W.vec(tp)
  c3=W.vec(tp)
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
  Vbv=lift(T,W.sym(d,tp1,True))
  W.psd.pop()
  Ubu=7*C[a,b]+C[y,b]-Gxy
  Ubu=(Ubu+tr(Ubu))/2
  Zvb=Vbv+qnum('.5')*FV[b,y]
  Gjoint=bl(bl(Gxx,Gxy,Gyy),bl(Ubu,Zuv,Vbv),bl(Zuu,Zvb,Vv))
  T4=np.kron(eye(4),T)
  W.psd.append(lift(T4.T,Gjoint))
  W.psd.append(lift(T2.T,qnum('5.')/6*bl(Su,Suv,Sv)-bl(Zuu,Zvb,Vv)))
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
  e3=np.vstack([AA0,BB0,CC0])-act(raw[:,N:2*N],U)
  ea=to3.T@e3
  n0=len(ea)
  if loss==0:
   # n=0 comparison only
   sqbd(NOjoint,ea,m0/lam-score)
   W.psd.append(SY-6*H-lam*hankel(DD,d))
  else:
   rg=lift(to3.T,raw)
   Hjoint=lift(to3.T,graw+qnum('6.25')*raw)-SW
   V=W.sym(n0,qpar);vv=V[0,0]
   ell=W.vec(qpar);ell1=ell[0]
   delta=W.vec(qpar);dd=delta[0]
   W.ge.append(qnum('49.')/36*(prodlin(ddm,ddm)+prodlin(delp,delp))-vv)
   W.ge.extend([qnum('.01')*co-vv,vv])
   Y=W.alloc(1)[0]
   W.ge.extend([qnum('.442')*vv-Y,qnum('1.85')*(vv-Y)-ell1,ell1,qnum('.449')*prodlin(mm,mm)-dd])
   W.psd.append(qnum('.442')*rg-V)
   W.psd.append(Hjoint-qnum('6.25')/qnum('.442')*V)
   sqbd(rg,V[0],Y)
   sqbd(Hjoint,V[0],Y/qnum('6.25'))
   sqbd(rg,delta,dd)
   # residual projection
   E0=ea-V[0]-delta
   sqbd(NOjoint+6*V,E0-ell,(m0-dd-vv-ell1)/lam-score)
   W.psd.append(bl(rg-V,np.stack([E0,ell],1),np.array([[m0-dd-vv,ell1],[ell1,qnum('.965')*ell1]])))
   Ey=box(U,U,F[y,y])
   Ee=box(np.r_[one,-U,0*U],np.r_[one,-U,0*U],raw)
   vlim=qnum('.05')
   # vlim removed
   
   for ss in [qnum('.5'),qnum('1.5')]:
    sqbd(rg,ell+qnum('.94')*V[0],(1+ss)*(qnum('.309')+qnum('1.72')*m)**2*vv+(1+qnum('1.')/ss)*qnum('.94')**2*qnum('.01')*(Ey+Ee))
   smin=(1-m)/(7+(1+hi)**2)
   smax=qnum(1)/7
   kdel=2/(smin+smax)
   td=(smax-smin)/(smax+smin)
   for wdel in [qnum('.1'),qnum('.5')]:
    sqbd((1+wdel)*td*td*F[a,a]+(1+1/wdel)*(kdel/8)**2*smax*m*hankel(DD,d)/14,delta[:N],dd)
   # third moments
   Vb=V[1+d:1+2*d,1+d:1+2*d]
   W.psd.append(lift(T.T,C[a,a])*16/7-Vb)
   for t1 in [qnum('1.'),qnum('0.'),-qnum('2.'),qnum('3.')]:
    fac=(t1-4)**2*7/16
    W.psd.append(lift(T.T,C[y,y]+t1*(C[y,a]+C[a,y])+t1*t1*C[a,a])-fac*Vb)
   Va=V[1:1+d,1:1+d]
   # q residual mean Gram for a_T,b_T,c_T
   ib=np.arange(1+d,1+2*d)
   ib=ib.astype(int)
   L1=W.vec(qpar[:,None]*Vpar)
   L2=W.sym(3*d,Vpar)
   V0=bl(V,L1,L2)
   W.psd.append(V0)
   zmu=eye(n0+3*d)[:n0]
   z_v=zmu*qnum('0.')
   z_v[1:1+d,ib]=-qnum('.25')*eye(d)
   z_v[ib,n0:n0+d]=eye(d)
   z_v[1+2*d:,ib]=eye(d)
   z_uv=np.zeros_like(z_v)
   z_uv[1:1+d,n0+d:n0+2*d]=-qnum('.25')*eye(d)
   z_uv[ib,n0+2*d:]=eye(d)
   z_uv[1+2*d:,n0+d:n0+2*d]=eye(d)
   hi1=1+hi
   lo1=1+lo
   ib1=np.r_[1:1+2*d]
   Vx=lift(z_v,V0)
   UVx=lift(z_uv,V0)
   UXb=lift(z_v[ib1],V0,z_uv[ib1])
   W.eq.extend((UXb-tr(UXb))[np.triu_indices(2*d,1)])
   W.psd.extend([(hi1**2*Vx-UVx)[np.ix_(ib1,ib1)],(UVx-lo1**2*Vx)[np.ix_(ib1,ib1)]])
   W.psd.append(m*rg-lift(zmu-z_uv,V0))
   W.psd.append(rg-7*Vx-UVx)
   W.psd.append(lift(to3.T,graw-qnum('8.2')*cv)+qnum('2.2')*(7*Vx+UVx)/(1-m))
   W.psd.append(bl(Hjoint-qnum('6.25')*V,lift(zmu,V0,z_v[ib1]),(UVx+7*m*Vx)[np.ix_(ib1,ib1)]/(qnum('43.75')*(1-m))))
   W.ge.append(m*(U2@DD[:N])/(14*(1-m))-dd)
   yhi=min(qnum('.442'),(hi1*hi1+7*m)/(7+hi1**2))
   W.psd.append(Hjoint-qnum('6.25')/yhi*V)
   W.ge.append(yhi*vv-Y)
   W.psd.append(rg/7-Vx)
   W.psd.append(lift(to3.T,graw-qnum('8.2')*cv)+qnum('2.2')*7/qnum('.558')*Vx)
   # μν and μX simultaneously
   W.psd.append(rg-V-Vx)
   # X projection of y and a means
   W.psd.append(lift(T3.T,cv)/7-Vx[1:,1:])
  # E(B:T)^2 bounded by 6 E |B T_t|^qnum('2.') Allow addition of identity to T
  TBT=SY-Zuu-Vv
  TT0=lift(to3.T,raw)
  Ogram=lift(T,W.sym(d,tp1))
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
  Rd=[hankel(x,3) for x in dRG.reshape(3,N,-1)]
  W.psd.append(bl(*Rd))
  W.psd.append(bl(*[int2(x) for x in Rd]))
  W.ge.append(4*rl@dRG-box(rl,rl,graw))
  # full tensor of W_ij = X_i dX_j, X_i dnu_j, nu_i dX_j, nu_i dnu_j
  dyf=7*E[a]+E[y]-F[a]-F[y]
  dfraw=np.array([dyf,hh.reshape(N,3,N,-1).transpose(1,0,2,3),cb2.reshape(N,3,N,-1).transpose(1,0,2,3)])
  fgraw=Gjoint.reshape(4,N,4,N,-1).transpose(0,2,1,3,4)
  def tensors(sg):
   i,j,k,l=np.array([(i,j,k,l) for i in range(2) for j in range(2) for k in range(2) for l in range(2)]).T
   ids=np.arange(len(i)).reshape(2,2,2,2).transpose(1,0,3,2).ravel()
   def pl(l,r):return l[:,None]+r
   it,jt=pl(i,i),pl(j,j)
   ds=scaleM(dfraw,sg,1)[pl(l,l),pl(k,k),jt,it]
   dt=scaleM(dfraw,1,sg)[pl(k,k),pl(l,l),it,jt]
   cross=scaleM(fgraw,1,sg)[pl(k,2*k),pl(2*l,l),it,jt]
   XX=scaleM(F,1,sg)[pl(k,k),pl(l,l),it,jt]
   SXX=scaleM(FS,1,sg)[pl(k,k),pl(l,l),it,jt]
   signs=(-1)**(k+l)
   cr=cross[:,ids]
   if sg==-1:cr=cr*signs[None,:,None]
   W.psd.extend([ds+cr,ds-cr])
   grad4=ds+dt+cross+tr(cross)
   proj=eye(len(i))[ids]
   if sg==-1:proj=proj*signs
   for si in [1,-1]:
    U0=eye(len(i))+si*proj
    Q=U0[(ids>np.arange(len(i)))|((ids==np.arange(len(i)))&(si==1))]
    W.psd.append(lift(Q,grad4+qnum('6.25')*XX-SXX))
    W.psd.append(lift(Q,grad4-6*XX+SXX))
  tensors(1);tensors(-1)
  # Codazzi h=grad shape. dz_T=h:T-2Bu_T-2B^2 v_T
  Zu=tr(7*fa+fy)-6*(7*E[a,b]+E[y,b])+2*Ubu+2*Zvb
  Zv=-Ogram+6*tr(fb)+2*Zuv+2*Vv
  W.psd.append(bl(lift(T2.T,bl(Gxx,Gxy,Gyy)),lift(T2.T,np.vstack([Zu,Zv]),T.T),qnum('3.24')*lift(T.T,7*S+H)))

  ratio=2*m0+eps/6
  caplo=2*mi
  caphi=2*m+qnum('.25')/6
  sc2=(caplo+caphi)*ratio-caplo*caphi*co
  sqbd(lift(to3.T,raw+graw/6),to3.T@act(raw,rl),qnum('1.771')*sc2)
  # spectral test against vector residual and normal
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
  if loss>0:
   # vector projection Cnu, hnu for C numerator degree <=d
   # U_hk=E Y_h . E Y_k. entries qnum('0.')..N-1 are Cnu, N... are hnu excluding h=1
   H0=bl(H,mc[:,1:],rg[1:,1:])
   K0=bl(SY-6*H,vc[:,1:],NOjoint[1:,1:])
   no=H0.shape[0]
   vm=W.sym(no,np.r_[tp,Tpar])
   W.psd.append(H0-vm)
   vh=eye(no)[N-1:];vh[0,:N]=one
   W.eq.extend((lift(vh,vm)-V)[np.triu_indices(n0)])
   def directional():
    seq=W.vec((-1)**np.arange(10))
    M0=hankel(seq,d)
    W.psd.append(M0)
    W.psd.append(int2(M0))
    return M0
   nn0=directional()
   W.eq.extend((nn0-vm[:N,:N])[np.triu_indices(N)])
   W.psd.append(hankel(DD,d)-nn0)
   pc=4
   iu=np.arange(pc)^1
   projU=eye(N)[iu]+eye(N)[iu+2]
   Usq=lift(projU,nn0)
   W.psd.extend([hi1**2*nn0[:pc,:pc]-Usq,Usq-lo1**2*nn0[:pc,:pc]])
   mn=lift(vh,vm[:,:pc],eye(pc))
   W.psd.append(bl(Hjoint-qnum('6.25')*V,mn,(Usq+7*m*nn0[:pc,:pc])/(qnum('43.75')*(1-m))))
   un=box(U,U,nn0)
   for a1 in [qnum('.25'),qnum('.5'),qnum('1.'),qnum('1.5'),qnum('2.')]:
    W.ge.append((a1+7*m)/(7+a1)*vv+7*(1-m)/(7+a1)**2*(un-a1*vv)-Y)
   qdelta=directional()
   qell=directional()
   D0=hankel(DD,d)
   W.eq.extend([box(one,one,qdelta)-dd,box(one,one,qell)-ell1])
   W.psd.append(D0-qdelta)
   W.psd.append(K0+6*vm)
   Q0=D0-qdelta-nn0-qell
   W.psd.append(Q0)
   W.psd.append(SY-6*H+6*nn0-lam*Q0)
   W.psd.append(qell*qnum('.965')+(qnum('.965')*Q0-qnum('.965')*qell))
   # extend cross terms to hnu
   gdel=W.vec(Tpar[:,None]*tp[:pc])
   gell=W.vec(Tpar[:,None]*tp[:pc])
   gd=np.vstack([qdelta[:,:pc],gdel])
   gl=np.vstack([qell[:,:pc],gell])
   W.eq.extend(act(gd[N:],one[:pc])-delta[1:])
   W.eq.extend(act(gl[N:],one[:pc])-ell[1:])
   R0=np.vstack([D0[:,:pc],tr(mc[:pc,1:]-mb[iu,1:]-mb[iu+2,1:])])-vm[:,:pc]-gd
   Kcross=R0-gl
   W.psd.append(bl(K0+6*vm,Kcross,Q0[:pc,:pc]/lam))
   W.psd.append(bl(H0,gd,qdelta[:pc,:pc]))
   W.psd.append(bl(H0-vm,np.concatenate([R0,gl],1),bl((Q0+qell)[:pc,:pc],qell[:pc,:pc],qnum('.965')*qell[:pc,:pc])))
   # V coordinate moments
   W.ge.append(qnum('1.85')*vv-ell1)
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
   x1=x1[:,:6]
   x1=np.stack([x1@zeros((1,1)) if False else x1[:,0],x1[:,1]+x1[:,3],x1[:,0]+2*x1[:,2]+x1[:,4]],1)
   return bl(*x1[:,jj])
  eg1,eg2=W.alloc(2)
  sqbd(6*gGram(act(raw,rl)),fr1,eg1)
  sqbd(gGram(act(VSraw,rl)),fr2,eg2)
  gained=eg1+eg2
  W.ge.append(qnum('6.25')*m0+eps-gained-(rl@(sv1.reshape(3*N,-1)-6*np.vstack([AA0,BB0,CC0]))))
  caplo2=mi
  W.ge.append(ratio-gained/6-caplo2*co)
  sqbd(lift(to3.T,raw+graw/6),to3.T@act(raw,rl),qnum('1.771')*((caphi+caplo2)*(ratio-gained/6)-caphi*caplo2*co))
 W.finish()
 return W
