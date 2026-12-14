"""Exact coefficient checks for the two suspensions and the proposed link tests.

This verifies algebra only. The hypotheses, regularity, integration by parts
and the transfer from the smooth transverse model require the written proofs.
"""
from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def check_suspension():
    # I_2k divided by pi, I_2k+1 unscaled, for I_j = integral sin^j.
    I = [Q(1), Q(2)]
    for j in range(2, 9):
        I.append(Q(j - 1, j) * I[j - 2])
    assert I[6] == Q(5, 16)
    assert I[7] / I[6] == Q(512, 175)
    assert I[8] / I[6] == Q(7, 8)
    for p, q in [(3, 3), (2, 4)]:
        rp, rq = Q(p, 6), Q(q, 6)
        sp, sq = Q(q, p), Q(p, q)  # squared normal slopes
        assert rp + rq == rp*sp + rq*sq == 1
        assert p*sp + q*sq == 6 and p*p*sp == q*q*sq
        # Each component in a block has equal mean square.
        for n, radius, slope in [(p, rp, sp), (q, rq, sq)]:
            G = Q(7, 8) * radius / (n+1)
            N = slope * radius / (n+1)
            assert 8*G + N == 1
        assert 6 * I[4] / I[6] == Q(36, 5)  # E[S] on either suspension
    print("Both products: suspension moments, linear fit factors and curvature checked.")


def check_jacobi():
    # P/rho^k differentiates to ((1-t^2)P'+ktP)/rho^(k+2).
    # All cleared numerators below have degree at most six.
    # Seven distinct interpolation points suffice for polynomial identity.
    for i in range(-3, 4):
        t = Q(i, 4)
        r2 = 1-t*t
        for k, P, dP, ddP, expected in [
            (3, 8*t**4-8*t*t+1, 32*t**3-16*t, 96*t*t-16, 15-36*r2+8*r2**2),
            (2, 2*t**3-t, 6*t*t-1, 12*t, 2*t*(3+t*t)),
        ]:
            first = r2*dP + k*t*P
            second = r2*(r2*ddP+(k-2)*t*dP+k*P) + (k+2)*t*first
            assert second == expected
            assert second - 7*t*first + (7*r2+6)*P == 0
    assert Q(23, 88)**3 < Q(57, 100)**7  # implies norm deficit > .43
    print("Both Jacobi tests: exact ODEs, second derivatives and the 0.43 lower threshold checked.")


def check_ray_coefficient():
    # d * (lower bound for the curvature coefficient - axial coefficient)
    # at lambda = x+7/5. Recover powers from seven exact evaluations by
    # Newton forward differences, since the degree is at most six.
    values = []
    for i in range(7):
        x = Q(7, 5) + i
        d = (2*x+1)*(2*x+2)
        m = (x+2)*(x+3)
        values.append(d*(4*(x*x-1)*(x*x+3*x+3)-(x-1)**2) - (3*d-12)*(m-3))
    basis, coefficients = [Q(1)], [Q(0)]*7
    for k in range(7):
        for j, a in enumerate(basis):
            coefficients[j] += a*values[0]
        values = [b-a for a,b in zip(values, values[1:])]
        basis = [(a-k*b)/(k+1) for a,b in zip([Q(0)]+basis, basis+[Q(0)])]
    assert min(coefficients) > 0
    assert 61 > (2*Q(7, 5)+5)**2
    print("Ray coefficient, increasing powers of lambda-7/5:", *coefficients)


def check_phases():
    # Y restricted to S^7 has two eigenvalues B and -A, with T=|xi_+|^2.
    # The projected gradient has squared norm quadratic in T.
    for p, q in [(3, 3), (2, 4), (4, 2)]:
        B, A = Q(1, p), Q(1, q)
        for T in (Q(0), Q(1, 2), Q(1), Q(p, 6)):
            Y = B*T - A*(1-T)
            grad2 = 4*(B*B*T+A*A*(1-T)-Y*Y)
            assert grad2 == 4*(B-Y)*(Y+A)
            if T == Q(p, 6):
                assert Y == 0 and grad2 == Q(4, p*q)
        # Leading coefficients divided by I. Strip the reciprocal factors
        # of c and the powers of beta from M and J before multiplying.
        ell2 = Q(4, p*q)
        D2, M, J = ell2/4, Q(1, 2), ell2/2
        cost = 2*ell2*Q(1, 2)*Q(1, 2)
        assert J == cost and M*J == D2
    print("Both orientations: angular gradient and leading phase cost checked.")


def check_kernels():
    # P=K', H=G''. Check H=(t+7P)/(1-t^2), using P'=(1+7tP)/(1-t^2).
    # Clear all denominators. Degree <= 4 in t, affine in formal P.
    for i in range(-5, 6):
        t = Q(i, 6)
        r2 = 1-t*t
        for P in [Q(0), Q(1)]:
            dP = (1+7*t*P)/r2
            H = (t+7*P)/r2
            dH = (1+7*dP+2*t*H)/r2
            assert dP-t*H == 1
            assert r2*dH-9*t*H == 8
        # rho^(2j) * f = integral_{-1}^t (1-v^2)^k dv, j=k+1=5.
        primitive = sum(Q((-1)**j*comb(4,j), 2*j+1)*(t**(2*j+1)+1)
                        for j in range(5))
        f = primitive / r2**5
        # The differentiated polynomial has degree eight.
        derivative = sum((-1)**j*comb(4,j)*t**(2*j) for j in range(5))
        assert derivative == r2**4
        df = derivative/r2**5 + 10*t*primitive/r2**6
        assert r2*df - 10*t*f == 1
        # Verify the contact-test conversion before averaging,
        # modulo the zero-mean relation 1-8t^2-u^2.
        for u2 in [Q(0), Q(1)]:
            grad2 = t*t*(1-u2/r2)
            assert 7*r2-grad2-6-u2/r2 == 1-8*t*t-u2
    print("Kernel reductions and contact identity checked by rational arithmetic.")


if __name__ == "__main__":
    check_suspension()
    check_kernels()
    check_phases()
    check_jacobi()
    check_ray_coefficient()
