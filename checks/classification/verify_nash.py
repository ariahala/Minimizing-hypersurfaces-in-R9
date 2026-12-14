"""Exact elementary checks for the Nash inequality and curvature estimate in Section F.4."""
from fractions import Fraction as Q
from math import comb, factorial

def verify():
    j=Q('6.98')
    coef=[Q(1)]
    # J_(7/2)(j sqrt(x)), apart from the positive leading factor.
    for k in range(1,14):
        coef.append(-coef[-1]*j*j/(2*k*(2*k+7)))
    # Lower bound by the odd partial sum for 0 <= x <= 1.
    assert min(sum(coef[k]*comb(i,k)/comb(13,k) for k in range(i+1)) for i in range(14))>0
    def beta(a,b):
        return Q(factorial(a)*factorial(b),factorial(1+a+b))
    assert beta(8,3)==Q(1,1980)
    assert 7*beta(10,6)==Q(1,19448)
    assert 7*beta(8,6)==Q(1,6435)
    assert 4*beta(8,6)-12*beta(9,5)+9*beta(10,4)==13*beta(8,6)

    def L4(s):
        return (4/(9*Q('1.771'))*Q(1980,7)**2/19448)**2*(7*j*j/9*6435/(19448*(13+s)))**7
    def B2(s):
        return Q(1,4)/(Q(4,25)+1/(2*s-6))
    for a,b,D,H in [('9.75','10','1.211','1.04'),('10','12','1.317','1.08'),
                    ('12','150','1.64','1.25')]:
        a,b,D,H=map(Q,[a,b,D,H])
        assert min((u-Q('6.25'))**4*L4(u) for u in [a,b])>D**4
        assert B2(b)<H**2 and D-H>Q('.17')
    s=Q('9.765')
    assert L4(s)>Q('.3577')**4
    assert (s-6)*(s-Q('9.75'))<Q('.238')**2
    A=(s-6)*Q('.3577')-Q('.238')
    assert (A-Q('.3577')/4)**2/Q('6.25')+A*A/(2*s-6)>Q('.25')
    print("Nash, variance and curvature checks passed")

if __name__=='__main__':
    verify()
