"""Rational checker for the scalar and Dirac bootstrap, with assertions enabled."""
from verify_dirac_rows import Q, row_number, square, addpoly, negative, scale, isqrt, rotations, maxx
from pathlib import Path
import json

LIMITS = [816,945,882,820,764,704,645,586,529,472,410,354]
GAPS = [830,832,834,837,839,841,843,845,847,848,850,852]

def certificate(mu, z, tests):
    x,y,d,b,c,w=z
    p,q,r,s,t,l,m,kap=tests
    Z=b+c+(7-mu)*d-y+2*w
    Q0=(y-7*d-w)/2
    P=Q0+(mu*d-b)/2
    B0=2+(mu-7)*x-y
    T=B0+Q('12.25')*x
    h=(mu+Q('5.25'))*d-c+y-w
    j=(7*x+y-2)/2+Q0
    G=p*p*Z+q*q*(y-d)+r*r*b+2*(p*q*w+p*r*P+q*r*Q0)
    H=s*s*(T-Q('1.2')*Z-c)+t*t*(b+Q('12.25')*d+c)+2*s*t*h
    D=l*l*(1-x-y+d)+m*m*(B0-b)+2*l*m*j
    L=(1+kap**2)*b+Q('12.25')*d+2*kap**2*c
    return L+G+H+D

def scalar(ell,mu,weights):
    tests=list(map(row_number,weights))
    s,t=tests[3:5]
    kap=tests[7]
    assert kap>0 and Q('8.2')<=mu<Q('8.75')
    def coeff(x):
        z=certificate(x,[Q(0)]*6,tests)
        return [z]+[certificate(x,[Q(i==j) for j in range(6)],tests)-z for i in range(6)]
    v=coeff(mu)
    lo=coeff(Q(6))
    assert all(v[i]>=lo[i] for i in (1,3))
    assert all(v[i]==lo[i] for i in (0,2,4,5,6))
    assert 2+mu+Q('5.25')<16
    upper=v[0]+16*sum(map(abs,v[1:]))
    k2=upper/(4*(Q('12.25')-mu+kap*(12-mu))**2+Q('6.25')*(s+t)**2)
    assert k2>0
    q=6+ell
    a=ell/q
    delta=1/(1+5*a)
    rho=1-delta
    sigma=1/(1+2*a)-delta
    loss=Q('.00966')*max((delta+rho/7)**2/(Q('.558')*delta),
                         (delta+2*rho/7+5*sigma/7)**2/(Q('.99')*delta))
    U=q+6
    V=30*q
    A=(25+5/a)*q*q
    B=(1-1/a)*q*q+10*q+2*q/a
    C=1/a-1
    assert A>0 and B<0 and C>0
    D=A+B*mu-C*mu**2
    assert D>0
    u=Q(6)
    assert U*C*u**3+3*C*V*u**2+(A*U-2*B*V)*u-A*V>0
    ratio=(U*mu+V)**2/(mu*D)
    assert delta+rho*2*Q('.558')/7-loss>(ratio-36*rho/mu)*k2

def spinor(ell,X,mu,groups,L,sob):
    q=6+ell
    h=7+ell
    b=Q('1.4')
    d=1-ell
    assert Q('.5')<ell<1 and 0<X<2
    assert (q+b)**2/(h*h*(Q('7.75')+b*b))<Q('.16')
    assert 2*d/h>d*d*(Q('.16')+Q(1,7))
    assert 1/h**2>d*d*Q('.16')/7
    c=5*ell+Q(5,6)*ell**2
    Mstar=4/(X/46+(2-X)/(mu+40))
    s0=Mstar-80-10*ell-2*ell**2
    M=[Q(0)]*13
    V=M.copy()
    J=M.copy()
    assert len(groups)==4
    for f,group in enumerate(groups):
        for data in group:
            assert len(data)==7
            t=list(map(row_number,data))
            if f>=2:
                k=t.pop()
                t=[Q(0)]+t
            D=[(i-2*(f==3))*v for i,v in enumerate(t)]
            addpoly(J,square(D),Q(1,2) if f==3 else Q(1,4))
            if f==0:
                addpoly(M,square(t),Q('6.25'))
                addpoly(V,square(t),-1)
            if f==1:
                addpoly(M,square(t),-6)
                addpoly(V,square(t))
            if f==2:
                for i,v in enumerate(t):
                    M[i+4]+=2*mu*k*v
                    M[i]-=2*mu*k*v
                M[0]+=mu*k*k
                M[4]-=2*mu*k*k
                M[8]+=mu*k*k
                w=Q('.245')
                assert 7/(3*Q('.558'))<Q('4.182')
                h=mu*(mu-6)*k*k/6
                M[0]+=h*(1-w+Q('3.182')/(4*w))
                M[8]+=h*w
            if f==3:
                addpoly(M,square(t),-s0)
                addpoly(V,square(t))
                t[2]-=k
                addpoly(M,square(t),Mstar)
    assert J[0]==J[1]==0
    g=[v/(Q(i,2)-Q('.8')) for i,v in enumerate(J)]
    addpoly(M,g,c)
    addpoly(V,g,Q(1,4))
    M[4]+=row_number(L)
    M[0]-=row_number(L)
    assert len(sob)==5
    for i,x in enumerate(sob,8):
        alpha=Q(i,6)
        W=alpha**2*(Q('6.25')+4*c)/(4*(2*alpha-Q('.8'))-alpha**2)
        r2=Q('1.771')*(1+W/6)**3
        r=Q(isqrt(int(r2*scale**2))+1,scale)
        assert W>0 and r*r>=r2 and x>=0
        M[i-2]+=r*row_number(x)
        M[i]-=row_number(x)
    negative(M)
    negative(V)

def verify():
    data=json.loads(Path(__file__).with_name('boost_rows.json').read_text())
    assert len(data)==len(LIMITS)==len(GAPS)
    for i,(a,b,c,weights,groups) in enumerate(data):
        assert a==52+i and b==LIMITS[i] and c==GAPS[i]
        ell=Q(a,100)
        if i:
            spinor(ell,Q(b,1000),Q(GAPS[i-1],100),*groups)
            if i>1:
                assert b<LIMITS[i-1] and maxx(ell,0,Q(1,4))>maxx(ell-Q('.01'),0,Q(1,4))
        else:
            assert maxx(ell,Q(1,15),Q(1,4))<=Q(b,1000)
        rotations(ell)
        scalar(ell,Q(c,100),weights)
        print(a,b,c,'verified')

if __name__=='__main__':
    verify()
