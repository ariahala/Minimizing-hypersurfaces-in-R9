"""Exact continuation of verify_spinor_gap.py from .38 up to .44.

Additional hypotheses: lambda_9 >= 7.3 on the complement of 1 and X,
and E|nu - T X|^2 <= .0892 for the L2 projection T X. Neither hypothesis
is checked by this script. All E are normalized surface averages.

Set chi = (psi,nu psi), xi = X nu chi, P = Pi_X chi, u = |psi|^2.
In coordinates diagonalizing A = G^(-1/2) M G^(-1/2), G=E XX^T,
M=E nu X^T, r=G^(-1/2)(nu-E nu-T X), the X projections obey

  -(d+a_i^2/h)P_i = E r_i xi + (a_i/h) E r_i chi,
  d = 1-ell,  h = 7+ell,  q = 6+ell.

The second expectation has squared norm <= 2 E r_i^2. For the first,
write xi=(zeta,-nu zeta) and L zeta=-q zeta. Test zeta against
(L-b)[r_i(p+nu c)] = (X dr_i-b r_i)(p+nu c), |p|^2+|c|^2=1.
This bounds the squared norm by 2 E(|dr_i|^2+b^2 r_i^2)/(q+b)^2.
Weighted Cauchy gives

  (7+a_i^2)|P_i|^2 <= C E(|dr_i|^2+b^2 r_i^2) + W E r_i^2.

The polynomial check in x = a_i^2 is below. Sum using
(1-z)G^(-1) <= 7I+A^2 for z=E|nu-T X|^2, E|d(nu-T X)|^2=6 z+epsilon.

For F scalar let a=E uF, Z=(F-a)chi, v=E u(F-a)^2, m=|EZ|^2<=1.1v.
Then Z is orthogonal to chi, giving |<Z,P>|^2<= (2v-m)/2 by projecting
P off chi and using x-x^2/2<=1/2. Hence for kappa=.2, gamma=1.3,

  (6+gamma)m + gamma ||Pi_X(F chi)||^2
   <= 6m+2 gamma v+gamma [(||P||^2+kappa)a^2+(2v-m)/(2 kappa)].

Use a^2=E uF^2-v and v<=E u(F-beta)^2 for any beta. Thus in the
mixed Yau inequality replace s0 by s0+gain and 6.6 by
6.6+gain+.45 gamma/kappa. The remaining certificate follows exactly
the first script, with a finer rational subdivision for polynomial signs.
"""
from math import comb
from verify_spinor_gap import Q, check, times, D, mul, sq, add


def check_sign(poly, name):
    for n in range(64):
        a, b = Q(n, 16), Q(n+1, 16)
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
    print(f'{name} has strictly negative coefficients after all 65 transformations')


def constants():
    lo, hi, z, b = map(Q, ('.38', '.44', '.0892', '1.35'))
    # C and W can be evaluated using the true d,h,q first. The
    # product d*h decreases in ell and is less than 7, so W is bounded
    # above at hi. The denominator d*(q+b) decreases as ell increases.
    d, h, q = 1-hi, 7+hi, 6+hi
    check((1-lo)*(7+lo) < 7 and d*h > 0, 'Range of d*h')
    C = 14 / (d*(q+b))**2
    W = Q('2') / (1-(1-d*h/7)**2)
    poly = add(sq([d, 1/h]),
               times(-1, mul([7, 1], [2/((q+b)**2*C), Q('2')/(W*h**2)])))
    check(min(poly) >= 0, 'Weighted Cauchy')
    P2 = Q('1.004')
    check((C*(Q('.25')+(6+b*b)*z)+W*z)/(1-z) < P2, 'X projection')
    gamma, kappa = Q('1.3'), Q('.2')
    check(6 - gamma/(2*kappa) > 0, 'Mean coefficient')
    gain = gamma * (2-P2-kappa)
    c, s0, mixed, ratio = map(Q, ('2.362', '8.247', '10.56', '3.262'))
    check(5*hi + Q(5, 6)*hi**2 < c, 'Twistor constant')
    check(12-10*hi-2*hi**2+gain > s0, 'Mixed potential constant')
    check(Q('6.6')+gain+Q('.45')*gamma/kappa < mixed, 'Mixed variance')
    alpha = Q(4, 3)
    U = alpha**2*(Q('6.25')+4*c)/(4*(2*alpha-Q('.8'))-alpha**2)
    check(Q('1.771')*(1+U/6)**3 < ratio**2, 'Sobolev ratio')
    return c, s0, mixed, ratio

def coeffs(*values):
    return [Q(x, 100000) for x in values]

def verify():
    c, s0, mixed, ratio = constants()
    h = coeffs(540500, -6164, 24443, 51223, 14889)
    n = coeffs(540480, -20936, 94935, -75264, -822)
    p = coeffs(0, 17759, -70971, -42519, -16357)
    j = coeffs(0, 3309, 350586, -52445, 6340)
    a, b, L = coeffs(54227, 286862, 968008)
    z = [-1, 0, 0, 0, 1]

    J = add(times(Q(1, 4), add(sq(D(h)), sq(D(n)), sq(D(p)))),
            times(Q(1, 2), sq(D(j, 2))))
    check(J[0] == J[1] == 0, 'Dilation integral at zero')
    k = [v / (Q(i, 2) - Q('.8')) for i, v in enumerate(J)]
    V = add(sq(n), times(-1, sq(h)), sq(j), times(Q(1, 4), k))
    M = add(times(Q('6.25'), sq(h)), times(-6, sq(n)),
            times(-s0, sq(j)), times(mixed, sq(add(j, [0, 0, -b]))),
            mul(add(times(12 * a, p), [L]), z), times(6 * a**2, sq(z)),
            times(c, k), [0] * 6 + [ratio, 0, -1])
    check_sign(V, 'V')
    check_sign(M, 'M')
    print('All rational checks passed for 19/50 <= ell <= 11/25')


if __name__ == '__main__':
    verify()
