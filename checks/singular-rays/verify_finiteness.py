"""Exact algebra in the proposed argument. Does not verify the geometry."""
from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")


def check_spectrum():
    for p, q in [(2, 4), (3, 3)]:
        def eigen(i, j):
            return Q(6*i*(i+p-1), p) + Q(6*j*(j+q-1), q)
        # Monotonicity in i,j excludes every pair outside this square.
        assert min(eigen(3, 0), eigen(0, 3)) > 16
        pairs = {(i, j): eigen(i, j) for i in range(3) for j in range(3)}
        assert {k: v for k, v in pairs.items() if v <= 12} == {
            (0, 0): 0, (0, 1): 6, (1, 0): 6, (1, 1): 12}
        next_mu = min(v for v in pairs.values() if v > 12)
        assert next_mu == (15 if p == 2 else 16)
        assert Q(10, 3) * Q(13, 3) < next_mu
    # (d-2)(d+4) is the indicial product in dimension eight.
    for d in range(4):
        assert (d-2)*(d+4) == (-4-d)*(2-d)
        assert 8+2*(d-2) == 2*(d+2) and 8+2*(-4-d) <= 0
    assert (8+8+3*5) == 9+comb(9, 2)-comb(3, 2)-comb(5, 2)-1
    print("Both spectra, 31 affine directions and squared-norm powers checked.")


def check_flux():
    # J on r^i y^j in the scalar sector of P.
    terms = {}
    for i, j, a in [(-2, 3, 1), (0, 1, -1)]:
        for index, value in [((i-2, j), a*(i*(i+5)+6)), ((i, j-2), a*j*(j-1))]:
            terms[index] = terms.get(index, 0)+value
    assert not any(terms.values())
    # Applying J to rho^(-8) eta(log rho) Phi, Phi homogeneous degree one.
    h = -8
    assert h*(h+6+2) == 0 and 2*h+6+2 == -8
    # Coefficients in z^6(-z^-2 U' - 2 z^-3 U).
    def flux_term(power):
        return 6-3-power, power-2
    assert flux_term(2)[1] == 0
    assert flux_term(3) == (0, 1) and flux_term(5)[0] == -2
    # Test each orientation with arbitrary rational coefficient pairs.
    for positive, negative in [(Q(1), Q(-4)), (Q(-4), Q(1))]:
        for c in (-1, 1):
            flux = 0
            for y in (-1, 1):
                sign = c*y**3
                b = positive if sign > 0 else negative
                flux += y**3 * sign * b
            assert -c*flux == -(positive+negative) > 0
    # D/|Sigma| = mean of sin^2(t) cos^2(t) cos^2(2t) times pi.
    moment = lambda j: Q(comb(2*j, j), 4**j)
    assert sum(a*moment(i) for i, a in enumerate([0, 1, -5, 8, -4])) == Q(1, 32)
    print("Cubic Jacobi equation, log convolution, flux signs and norm checked.")


def check_density():
    # Sphere areas as rational coefficients times a power of pi.
    sphere = [(Q(2), 0), (Q(2), 1)]
    for n in range(2, 8):
        a, b = sphere[n-2]
        sphere.append((2*a/(n-1), b+1))

    def squared(p, q):
        a, i = sphere[p]
        b, j = sphere[q]
        d, k = sphere[p+q]
        return (a*b/d)**2 * Q(p, p+q)**p * Q(q, p+q)**q, 2*(i+j-k)
    assert squared(3, 3) == (Q(15, 32)**2, 2)
    assert squared(2, 4) == (Q(40, 27)**2, 0)
    # Classic rational bounds 3.14 < pi < 22/7 suffice.
    def bounds(p, q):
        a, k = squared(p, q)
        return sorted([a*Q(314, 100)**k, a*Q(22, 7)**k])
    order = [(3, 4), (3, 3), (2, 5), (2, 4)]
    for x, y in zip(order, order[1:]):
        assert bounds(*x)[1] < bounds(*y)[0]
    print("Density order verified: C34 < C33 < C25 < C24.")


if __name__ == "__main__":
    check_spectrum()
    check_flux()
    check_density()
