"""Exact certificate for excluding 0 < ell <= .38 in the Dirac spectrum.

Write r = |psi|, E r^2 = 1, t = sqrt(r), z = t^4 - 1, g = |grad r|^2,
S = |B|^2 and Dp = t p'(t). Use stability on h(t), Nifa on n(t), and
Yau's inequality in the form E[|grad p|^2 + 12 a p z + 6 a^2 z^2] >= 0
(subtract the mean of p and complete a square). Also use

 E[(S - s0) r^2 F^2 + 2 r^2 |grad F|^2 + 6.6 r^2 (F - b)^2] >= 0

with F = j(t)/r. This follows from Yau applied to F psi and F nu psi
and the Clifford Gram bound 1 + |E nu| <= 1.1 for their joint means.
The total coefficient of g/r^2 is J(t). Solve (D/2 - .8)k = J by
k(t) = 2 int_0^1 J(t v) v^(-2.6) dv, which is nonnegative since J is
nonnegative and starts in degree two. Multiply the twistor estimate
r Delta r >= .2 g - (c + S/4) r^2 by k/r^2 and integrate to cancel
the whole derivative coefficient.

To justify at zeros, r_delta = sqrt(r^2 + delta) satisfies the same
twistor estimate with its own gradient. Use these smoothed arguments
in all tests. In the mixed inequality enlarge the gradient coefficient
from 2r^2 to 2r_delta^2. After cancellation only lower-order terms
remain, with limits obtained by dominated convergence.

Finally add E[L z] = 0 and E[3.08 t^6 - t^8] >= 0 from sharp Sobolev.
The result is E[M(t) + S V(t)] >= 0, whereas both polynomials are
strictly negative for t >= 0. This script checks the scalar constants
and polynomial signs in exact rational arithmetic.
"""
from fractions import Fraction as Q
from math import comb


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def add(*polys):
    out = [Q(0)] * max(map(len, polys))
    for poly in polys:
        for i, coefficient in enumerate(poly):
            out[i] += coefficient
    return out


def times(a, p):
    return [a * x for x in p]


def mul(p, q):
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


def sq(p):
    return mul(p, p)


def D(p, shift=0):
    return [(i - shift) * x for i, x in enumerate(p)]


def mills(*values):
    return [Q(x, 1000) for x in values]


def check_sign(poly, name):
    check(len(poly) == 9, 'Expected degree at most eight')
    points = list(map(Q, ('0', '1/8', '1/4', '1/2', '3/4', '1',
                          '3/2', '7/4', '2', '4')))
    for a, b in zip(points, points[1:]):
        # Coefficients of (1+x)^8 P((a+b*x)/(1+x)).
        coeffs = [
            sum(poly[i] * comb(i, j) * comb(8 - i, k - j) * a**(i-j) * b**j
                for i in range(9)
                for j in range(max(0, k + i - 8), min(k, i) + 1))
            for k in range(9)
        ]
        check(max(coeffs) < 0, f'{name} sign on [{a}, {b}]')
    coeffs = [sum(poly[i] * comb(i, k) * 4**(i-k) for i in range(k, 9))
              for k in range(9)]
    check(max(coeffs) < 0, f'{name} sign from 4 to infinity')
    print(f'{name} has strictly negative coefficients after all ten transformations')


def verify():
    ell, c, s0 = map(Q, ('.38', '2.021', '7.911'))
    check(5 * ell + Q(5, 6) * ell**2 <= c, 'Twistor constant')
    check(12 - 2 * ell * (5 + ell) >= s0, 'Mixed spinor constant')

    # Cauchy on (1,w) in both forms and E S w^2 <= 5/6 E S (1-w^2)
    # for w = e.nu, |e| = 1.
    mean_sq = (Q(10, 11) * Q('6.25') + Q('.25')) / (4 * Q('12.25')**2)
    check(mean_sq <= Q('.01'), 'Normal mean')

    # E |grad r^alpha|^2 <= U E r^(2 alpha), by stability and twistor.
    # Sharp Sobolev and (E r^(8/3))^(3/2) <= E r^3 give the ratio.
    alpha = Q(4, 3)
    denom = 4 * (2 * alpha - Q('.8')) - alpha**2
    check(denom > 0, 'Power estimate denominator')
    U = alpha**2 * (Q('6.25') + 4 * c) / denom
    check(Q('1.771') * (1 + U / 6)**3 < Q('3.08')**2, 'Sobolev ratio')

    h = mills(6553, -46, 191, 409, 379)
    n = mills(6552, -189, 893, -930, 18)
    p = mills(0, 223, -603, -461, -541)
    j = mills(0, 31, 4497, -721, 60)
    a, b, L = mills(896, 3601, 16181)
    z = [-1, 0, 0, 0, 1]

    J = add(times(Q(1, 4), add(sq(D(h)), sq(D(n)), sq(D(p)))),
            times(Q(1, 2), sq(D(j, 2))))
    check(J[0] == J[1] == 0, 'Dilation integral at zero')
    k = [v / (Q(i, 2) - Q('.8')) for i, v in enumerate(J)]
    V = add(sq(n), times(-1, sq(h)), sq(j), times(Q(1, 4), k))
    M = add(times(Q('6.25'), sq(h)), times(-6, sq(n)),
            times(-s0, sq(j)), times(Q('6.6'), sq(add(j, [0, 0, -b]))),
            mul(add(times(12 * a, p), [L]), z), times(6 * a**2, sq(z)),
            times(c, k), [0] * 6 + [Q('3.08'), 0, -1])
    check_sign(V, 'V')
    check_sign(M, 'M')
    print('All rational checks passed for ell <= 19/50')


if __name__ == '__main__':
    verify()
