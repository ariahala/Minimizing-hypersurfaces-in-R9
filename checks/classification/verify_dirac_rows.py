"""Rational check for the conditional Dirac and projected scalar gaps."""
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path
import json

scale = 10**10
def row_number(k):
    assert type(k) is int
    return Q(k,scale)

def square(A):
    out=[Q(0)]*13
    for i,s in enumerate(A):
        for j,t in enumerate(A):
            out[i+j]+=s*t
    return out

def addpoly(P,Q0,c=1):
    for k,s in enumerate(Q0):
        P[k]+=c*s

def negative(P):
    # t=x/(1-x). Use the Bernstein coefficients on [0,1].
    def visit(B,d):
        if max(B)<0:return
        assert d>0 and B[0]<0 and B[-1]<0
        left=[B[0]];right=[B[-1]]
        while len(B)>1:
            B=[(u+v)/2 for u,v in zip(B,B[1:])]
            left.append(B[0]);right.append(B[-1])
        visit(left,d-1);visit(right[::-1],d-1)
    visit([p/comb(12,i) for i,p in enumerate(P)],22)

def spinor(ell,X,groups,L,sob):
    q=6+ell
    h=7+ell
    b=Q('1.4')
    d=1-ell
    assert Q('.5')<ell<1 and 0<X<2
    assert (q+b)**2/(h*h*(Q('7.75')+b*b))<Q('.16')
    assert 2*d/h>d*d*(Q('.16')+Q(1,7))
    assert 1/h**2>d*d*Q('.16')/7
    c=5*ell+Q(5,6)*ell**2
    Mstar=24*Q('8.2')/(12+Q('2.2')*X)
    s0=Mstar-10*ell-2*ell**2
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
                    M[i+4]+=12*k*v
                    M[i]-=12*k*v
                M[0]+=6*k*k
                M[4]-=12*k*k
                M[8]+=6*k*k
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

def rotations(ell):
    q=6+ell
    a=ell/q
    delta=1/(1+5*a)
    rho=1-delta
    sigma=1/(1+2*a)-delta
    k=q*(q+1)/(6*(1+ell))
    n2=Q('.00966')
    assert Q(10,11)*Q('6.25')+Q('.442')/4 < 4*Q('12.25')**2*n2
    loss=n2*max((delta+rho/7)**2/(Q('.558')*delta),
                (delta+2*rho/7+5*sigma/7)**2/(Q('.99')*delta))
    lower=(delta+rho*2*Q('.558')/7-loss)/k
    assert lower>=Q('.138') and lower*7*Q('.558')*Q('1.85')>=1
    assert rho>sigma and (delta+2*rho/7+5*sigma/7-loss)/k<=Q('.169')
    al=Q('.72236448')
    be=Q('.558')
    for y in [Q(0),Q('.884')]:
        x=(2-y)/7
        d=(Q('7.058')+Q('11.6')*al/7+(Q('5.8')/al-Q('5.8')*al/7-9)*y)
        d/=(Q('5.8')/al)*(1+al*al+12*be-6*be*be)
        D=(delta+rho*x+sigma*(1-x-y+d)-loss)/k
        assert d<=Q('.965')*D and Q('.965')*sigma<k

def maxx(ell,z,eps):
    return 14*(eps+Q('7.96')*z)/((1-z)*((Q('7.4')+ell)*(1-ell))**2)

def verify():
    records=json.loads(Path(__file__).with_name('dirac_rows.json').read_text())
    assert len(records)==12
    for i,(a,b,groups,L,sob) in enumerate(records,52):
        assert a==i
        ell=Q(a,100)
        X=Q(b,1000)
        spinor(ell,X,groups,L,sob)
        rotations(ell)
        if a==52:assert maxx(ell,Q(1,15),Q(1,4))<=X
        if a==57:assert maxx(ell,Q('.03'),Q('.12'))<=X
        print(a,b,'verified')

if __name__=='__main__':
    verify()
