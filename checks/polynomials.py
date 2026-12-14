from fractions import Fraction as Q
from math import comb

def residual(i, s, v):
    h = 1-s
    q = s*s+h*h
    lo, hi = q-Q(5,8)*h*h, q-Q(5,8)*s*s
    den = q+v*hi
    A = (lo+v*q)/den
    g, f = Q(17,3)*(s-Q(5,16)*h), Q(17,3)*h
    dg, df = Q(119,16), -Q(17,3)
    D, L = h+A*s, h*h+(A*s)**2
    P1 = (3*h-s*h)*f+(3*s-s*h)*g+s*h*(h*df-s*dg)
    P2 = (h-A*s)*(h*g-A*s*f)+s*h*(1+A)*(h*dg-A*s*df)
    N = (2*i*L*D**2*P1 + 2*i*i*s*h*D**2*P2
         -4*s*h*L**2*(f*f+g*g)-i*i*D**3*(3*(A*h+s)+D/1000))
    return den**4*N

def coefficients(values, step):
    # Newton interpolation at 0, step, ..., returned in monomials.
    n = len(values)
    out, basis = [Q(0)]*n, [Q(1)]
    for k in range(n):
        for j, b in enumerate(basis):
            out[j] += values[0]*b
        values = [b-a for a,b in zip(values,values[1:])]
        term = [Q(0)]*(len(basis)+1)
        for j, b in enumerate(basis):
            term[j] -= k*b/Q(k+1)
            term[j+1] += b/((k+1)*step)
        basis = term
    return out

def positive(b, depth):
    if min(b) > 0:
        return True
    if depth == 0:
        return False
    rows = [b]
    while len(rows[-1]) > 1:
        a = rows[-1]
        rows.append([(x+y)/2 for x,y in zip(a,a[1:])])
    return (positive([a[0] for a in rows], depth-1)
            and positive([a[-1] for a in rows[::-1]], depth-1))

for i in (1,2):
    data = [coefficients([residual(i,Q(t,16),Q(k)) for k in range(5)],
                         Q(1)) for t in range(17)]
    for samples in zip(*data):
        a = coefficients(samples,Q(1,16))
        b = [sum(a[j]*Q(comb(k,j),comb(16,j)) for j in range(k+1))
             for k in range(17)]
        assert positive(b,5)
