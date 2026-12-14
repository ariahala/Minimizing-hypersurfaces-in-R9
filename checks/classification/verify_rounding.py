"""Exact numerical checks for the phase estimate in Section H.1."""
from fractions import Fraction as Q


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def verify():
    z, mu, floor = map(Q, ('.00003', '.00548', '.0737'))
    factor = Q('1.00003')
    m0 = factor*z
    check(Q('.485')*28*floor > 1, 'Skew error coefficient')
    check(factor*(1-Q('.485')*z/Q('.515')) > 1 and m0 < mu**2, 'Symmetric error')
    check(Q('2.57')**2*floor > Q('.484'), 'Maximum eigenvalue')
    check(Q('.054')**2*floor > 7*mu**2, 'Phase estimate')
    check((Q('8.054')*mu)**2 < floor*Q('.163')**2, 'Operator bound')
    check(56+1/floor < Q('69.6')*(1-m0) and Q('69.6') < Q('8.35')**2,
          'Sum of inverse weights')
    check(Q('.9148')**2 < Q('.837') and Q('.086')*Q('1.9148') > Q('.163')
          and Q('4.207')*Q('1.9148') > Q('8.054'), 'First rounding')
    check(Q('8.35')*Q('4.207')*mu < Q('.194'), 'Sum of root errors')
    for j, values in [
        (2, ('2.236067', '2.236068', '.106', '2.79', '3.18')),
        (3, ('1.414213', '1.414214', '.064', '1.76', '4.01')),
        (4, ('1', '1', '.047', '1.54', '4.21'))
    ]:
        lo, hi, radius, B, C = map(Q, values)
        check(lo**2 <= Q(7-j,j-1) <= hi**2, 'Root interval')
        check(Q('.194') < radius*(j-1+(7-j)/(Q('2.66')*hi)), 'Radius')
        A = max(Q(1),lo-radius)
        hmin, hmax = lo*A, hi*(hi+radius)
        Hmin, Hmax = j-1+(7-j)/hmax, j-1+(7-j)/hmin
        L = A+1/A
        eta_sq = (j/(7+(A-Q('.086'))**2)+(8-j)/(7*hmin**2))/Hmin**2
        trace = Q('69.6')*eta_sq-2*(1+1/hmax)/Hmax
        check(max(1,trace) < B, 'Plane and complement')
        check(max(0,Q('16.108')/C-L)**2 < L**2-Q('.652'), 'Other-root distance')
        check(1+B*C**2 < Q('5.42')**2, 'Rounded error')
        print('Verified row',j)
    check(floor*(1/Q('2.66')-Q('.086')) > Q('.021'), 'Diagonal separation')
    check(Q('2.57')/7 < 18*Q('.021') and Q(36,5)*18**2 < 7*19**2,
          'Change of projection')
    check(Q('5.42')*mu+19*m0 < Q('.031') and Q('.031')**2 < Q('.001'),
          'Final error')
    print('Rounding checks passed')


if __name__ == '__main__':
    verify()
