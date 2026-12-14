"""Independent rational roundings in the rounding and isolation arguments of Appendix H."""
from fractions import Fraction as Q
def q(x):
    return Q(str(x))

z = q(.00006)
v = q(.0737)
m = q(.00006001)
c = q(.485)
assert (1-q(.484))/7 > v and 1/(28*v)<c
assert z/(1-c*z/(1-c))<m<q(.00775)**2
s = q(.0626)
assert (s-8*q(.00775))**2 > 7/v*m*m
assert s*s<q(.231)**2*v
assert q(.484)/v<q(2.57)**2
assert (1/q(.534)-1)**2 < 1-q(.231)
assert q(.534)*q(.231)<q(.124)
assert q(2.57)+q(.124)<q(2.70)
assert q(2.70)-1/q(2.70)<q(2.33)
assert (q(1.5)+4*q(4.90)+q(.124))*m + (q(2.70)+9+3*q(.124))*q(.534)**2*s*s<q(.015)
assert q(2.236)**2<5<q(2.237)**2 and q(1.415)**2>2
assert q(2.237)*q(.015)<q(.04) and q(1.415)*q(.015)<q(.03)
lo=q(2.236)-q(.015)
assert lo+1/lo > q(2.67)
assert (2/q(.39)-q(2.67))**2 < q(2.67)**2-4*q(.231)
for j,l,h in [(2,4.96,5.04),(3,1.97,2.03),(4,1,1.015)]:
    assert (j*q(h)**2+8-j)/(7*((j-1)*q(l)+7-j)**2)<q(.30)**2
assert q(.0737)*(1/q(2.70)-q(.124))>q(.018)>q(2.57)/7*m
assert Q(36,35)*(q(2.57)/(7*q(.018)))**2 < 21**2
for rho,t,r in [(q(.39),q(.000974),q(.02994)),(q(.534),q(.00160),q(.03873))]:
    assert m+(rho*s+q(.0045))**2<r*r and (r+21*m)**2<t

# Two-plane minimizing comparison, with w <= g_+/6 and EYw <= Ew.
assert q(.001)*(Q(5,36)+q(2.239)/6)<q(.001566)
coefs = list(map(q,[0,0,.892,4,10.688,25.067,67.709]))
for k in range(2,7):
    t=Q(7-k,k-1)
    a=k*(4+t)/(4*(7+t))
    assert 0<a<1
    b=(4*(7+t)/(k*(1+t)))**2/t*(a*a*(1-Q(1,k))+2*(1-a)/(1+t))
    assert b<=coefs[k]
assert (q(.44)-Q(1,4))**2 > Q(5,144)
assert 7/(1-q(.484))<q(13.57)
r0=Q(1,15000)
for j,B in [(2,925),(3,360),(4,155)]:
    b=q(13.57)*(max(coefs[j],coefs[8-j])+q(.44)**2*(Q(1,j)+Q(1,8-j))+Q(5,64))
    assert b<B
    for r in [r0,q(.001) if j==2 else q(.0017)]:
        assert r-B*r*r > z
assert q(1.25)*(1-155*r0)>1

# Pointwise square and the small-mass bounds at j=3.
k = q(2.88)
sigma=40/(3+k)**2
A,B,C,U=4*k-sigma*k*k,k/2-10+2*sigma*k,1-sigma,(k-q(.25))/8
assert A>0
for L in (2,-1):
    assert 4*(A+U)*(C+L*L*U)-(B-2*L*U)**2>q(.014)
    assert (2*A*L+B)/L>0
assert 100*2*q(1.771)*(2+q(4.88)/6)**3*q(.0001)<q(.90)**2
assert q(9.2736)+q(29.33)/(7*(1-q(.484)))<18
assert q(3.2736)*(1-360*r0)>q(3.15)+18*Q(49,12)*r0

# Optional shifted estimates for stable links at j=2.
assert (Q(79,8)+4-Q(3,2)*q(2.617))**2<99
assert q(10.867)*r0<q(.084)
assert q(1.771)*(2+q(10.867)/6)**3<100
d=q(3.710025)
K=q(34.45)
assert d==q(.495)*(7+q(.495))
assert d/(1-d/12)<q(5.38)
assert K*q(13.57)/49/(1-K/42)<54
assert Q(49,6)<q(8.17)<q(2.86)**2 and Q(5,9)<q(.75)**2
assert q(5.38)*925+54*q(8.17)+(6+d)*q(3.61)**2<5600
assert q(1.7)-5600*r0>0 and (q(1.7)-5600*r0)**2>160**2*r0
print("All scalar roundings pass.")
