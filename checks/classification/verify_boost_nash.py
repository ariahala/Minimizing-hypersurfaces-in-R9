"""Rational checker for the scalar and Dirac bootstrap, with assertions enabled."""
from verify_dirac_rows import Q, row_number, square, addpoly, negative, scale, isqrt, rotations, maxx
from pathlib import Path
import json

from verify_bootstrap import GAPS
LIMITS = [816,1008,949,892,840,784,730,676,623,572,514,464]

def nash_factor(n):
    gp=7*Q('6.98')**2/9*6435/19448
    Cp=gp**7*(2/(9*Q('1.61'))*(Q(1980)/7)**2/19448)**2
    lo,hi=0,100*scale
    while hi-lo>1:
        k=(lo+hi)//2
        if Q(k,scale)**7<=Cp*n**2:
            lo=k
        else:
            hi=k
    assert Q(lo,scale)**7<=Cp*n**2
    return Q(lo,7*scale)

def spinor(ell,X,mu,groups,L,sob,nash):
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
    assert len(nash)==6
    for n,group in zip((5,7,9,12,16,22),nash):
        hn=nash_factor(n)
        for data in group:
            assert len(data)==5
            f=[Q(0),Q(0)]+list(map(row_number,data))
            addpoly(J,square([i*p for i,p in enumerate(f)]),Q(1,4))
            addpoly(M,square(f),13-9*hn)
            addpoly(M,square(f[2:]),2*n*hn)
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
        r2=Q('1.61')*(1+W/6)**3
        r=Q(isqrt(int(r2*scale**2))+1,scale)
        assert W>0 and r*r>=r2 and x>=0
        M[i-2]+=r*row_number(x)
        M[i]-=row_number(x)
    negative(M)
    negative(V)

def verify():
    data=json.loads(Path(__file__).with_name('boost_nash.json').read_text())
    assert len(data)==len(LIMITS)-1==len(GAPS)-1
    d=Q('.063001')
    assert (Q(15,8)*Q(355,113))**2 * Q(5,6)**5 /6 < Q('1.525')**2
    assert Q('1.525')/(1-5*d/6)<Q('1.61')
    for i,(a,b,groups) in enumerate(data,1):
        assert a==52+i and b==LIMITS[i]
        ell=Q(a,100)
        if i>1:
            assert b<LIMITS[i-1] and maxx(ell,0,Q(1,4))>maxx(ell-Q('.01'),0,Q(1,4))
        spinor(ell,Q(b,1000),Q(GAPS[i-1],100),*groups)
        print(a,b,GAPS[i],'verified')

if __name__=='__main__':
    verify()
