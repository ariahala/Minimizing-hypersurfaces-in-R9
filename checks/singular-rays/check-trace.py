"""Exact coefficient checks for the estimates in two-sided.tex.

Run with Python 3.8+ using only the standard library. The substitution is
x=t/(1+t). Differences at consecutive integers give Newton coefficients.
"""
from fractions import Fraction
from math import factorial


def polynomials(p, x):
    q = 6 - p
    w = x * (5 - 7*x + 4*x**2) / 2
    derivative = (10*x - 21*x**2 + 16*x**3) / 2  # (xw)'
    A, B = q + p*x**2, p + q*x**2*w**2
    P = B*(1-w) - derivative*(1-x**2*w)
    Z = 1 + x + x**2 - 3*x**3/2 + 2*x**4
    if (1-x)*Z != 1-x**2*w:
        raise ArithmeticError("division by (1-x)")
    return (
        8*(14*A*P - B*(1-x**2*w)),
        16*(8*(q+p*x)**2*P - (1-x)*B*(B+6)),
        64*(8*(q+p*x)*Z*A*(41*B**2 - 15*x**2*(q*w+p)**2*derivative)
            - (49*A*B + 30*p*q*(1-x**2*w)**2)*B*(A+B)),
    )


def side_polynomials(x):
    k = Fraction(13, 4)
    A = 4+2*x**2
    w = x*(1-(1-x)/4+37*(1-x)**2/20)
    dw = 2*w+x*x*(Fraction(1,4)-37*(1-x)/10)
    B = 2+4*x**2*w**2
    P = B*(1-w) - dw*(1-x**2*w)
    return (A*P - Fraction(3,52)*B*(1-x*x*w), (k-1)*B-A*dw, 1-x*x*w)


def transform(values):
    degree = len(values)-1
    coeffs = [Fraction(0)] * (degree+1)
    basis = [1]  # falling factorial polynomial
    for k in range(degree+1):
        for i, c in enumerate(basis):
            coeffs[i] += c*values[0]/factorial(k)
        values = [b-a for a, b in zip(values, values[1:])]
        basis = [a-k*b for a, b in zip([0]+basis, basis+[0])]
    return coeffs


if __name__ == "__main__":
    for p in (2, 3, 4):
        for j, (degree, last) in enumerate(((13, 11), (17, 15), (26, 25))):
            terms = transform([(1+t)**degree * polynomials(p, Fraction(t, 1+t))[j]
                               for t in range(degree+1)])
            if any(v.denominator != 1 for v in terms):
                raise ArithmeticError("unexpected denominator")
            if min(terms[:last+1]) <= 0 or any(terms[last+1:]):
                raise ArithmeticError((p, j, terms))
            print(f"p={p}  P{j+1}  positive 0..{last}  "
                  f"minimum {min(terms[:last+1])}  remaining terms zero")


    for k in (0, 1):
        for j, (degree, last) in enumerate(((13, 11), (8, 7), (5, 4))):
            terms = transform([(1+t)**degree * side_polynomials((k+Fraction(t, 1+t))/2)[j]
                               for t in range(degree+1)])
            end = degree if k == 0 else last
            if min(terms[:end+1]) <= 0 or any(terms[end+1:]):
                raise ArithmeticError((k, j, terms))
            print(f"modified p=2, half {k}, polynomial {j+1}, positive 0..{end}, remaining terms zero")
