"""Verify the C_{2,4} barriers and the coefficient ratio with exact arithmetic."""
from fractions import Fraction as Q
from math import comb


def bernstein(v, x):
    n = len(v) - 1
    return sum(comb(n, i) * a * x**i * (1-x)**(n-i) for i, a in enumerate(v))


def power_coefficients(values):
    """Newton interpolation on 0, ..., N, using the basis binom(y, k)."""
    out = [Q(0)] * len(values)
    basis = [Q(1)]
    for k in range(len(values)):
        for j, a in enumerate(basis):
            out[j] += values[0] * a
        # Multiply binom(y, k) by (y-k)/(k+1).
        basis = [(a - k*b)/(k+1) for a, b in zip([Q(0)]+basis, basis+[Q(0)])]
        values = [b-a for a, b in zip(values, values[1:])]
    return out


def check(s, q, entries, sign):
    v = [Q(a, 10**8) for a in entries]
    n = len(v) - 1
    delta = Q(sign, 20000 if q == 2 else 200000)
    alpha = Q(4, 5) if q == 2 else Q(0)
    v = [a + delta * i/n * (1 - alpha*(i-1)/(n-1)) for i, a in enumerate(v)]
    dv = [n*(b-a) for a, b in zip(v, v[1:])]
    assert min(v) > 0 and v[0] == 3 and sign*(v[-1] - (q+1)*(1+s)/(7*s)) > 0
    N = 3*n + 9

    def transformed(y):
        x = Q(y, 1+y)
        u = x**3
        D, P, H = 1-u, 1+s*u, 1+s*u*u
        w, wp = bernstein(v, x), bernstein(dv, x)
        rhs = 3*((D**2+s*u**2*w**2)*(7*P*w-6*(2+(s-1)*u))-H*P*w**2)
        return sign * (1+y)**N * (rhs - x*D*H*P*w*wp)

    c = power_coefficients([transformed(y) for y in range(N+1)])
    assert c[:2] == [0, 0] and min(c[2:]) > 0
    print(f"q={q}, sign={sign}: W'(0)={dv[0]}, minimum in degrees 2..{N} = {min(c[2:])}")
    return dv[0]


plus = [
    300000000, 300921040, 301818471, 302471049, 302658745,
    302162955, 300769668, 298282591, 294529604, 289400938,
    282834173, 274898314, 265691033, 255480367, 244458206,
    232903542, 221001139, 208950854, 196885205, 184920393,
    173132841, 161578232, 150289848, 139285715, 128571429,
]
minus = [
    300000000, 295735992, 290966932, 285587498, 279496083,
    272598052, 264821942, 256138746, 246600664, 236316970,
    225554618, 214496139, 203585082, 192807120, 182567287,
    172748928, 163603156, 155022303, 147106765, 139786101,
    133069270, 126907975, 121273977, 116126491, 111428578, 107142857,
]
p_lo, p_hi = [check(Q(1, 2), 2, plus, sign) for sign in (-1, 1)]
m_lo, m_hi = [check(Q(2), 4, minus, sign) for sign in (-1, 1)]
assert p_lo > 0 > m_hi
assert 2*Q(88, 23)**3 < (-m_hi/p_hi)**3 < (-m_lo/p_lo)**3 < 2*Q(134, 35)**3
print("Verified 88/23 < |b_-| / b_+ < 134/35.")
