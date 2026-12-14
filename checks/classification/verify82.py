"""Rational checks for the scalar gap in Section E.4. Run with python3 verify82.py."""

from fractions import Fraction as F


def R(decimal):
    return F(str(decimal))


def vector(*entries):
    return [R(x) for x in entries]


def certificate(mu, z):
    x, y, d, b, c, w = z
    Z = b + c + (7 - mu)*d - y + 2*w
    Q = (y - 7*d - w)/2
    P = Q + (mu*d - b)/2
    B0 = 2 + (mu - 7)*x - y
    T = B0 + R(12.25)*x
    h = (mu + R(5.25))*d - c + y - w
    j = (7*x + y - 2)/2 + Q
    p, q, r = vector(.464187, 2.260991, .981181)
    G = p*p*Z + q*q*(y-d) + r*r*b + 2*(p*q*w + p*r*P + q*r*Q)
    p, q = vector(-.963439, .330535)
    H = p*p*(T - R(1.2)*Z - c) + q*q*(b + R(12.25)*d + c) + 2*p*q*h
    p, q = vector(-1.546427, 1.121764)
    D = p*p*(1 - x - y + d) + q*q*(B0 - b) + 2*p*q*j
    L = (1 + R(.735)**2)*b + R(12.25)*d + 2*R(.735)**2*c + R(.54)*(x - d)
    return L + G + H + D


def coefficients(mu):
    zero = [F(0)]*6
    eye = [[F(i == j) for i in range(6)] for j in range(6)]
    f0 = certificate(mu, zero)
    return [f0] + [certificate(mu, e) - f0 for e in eye]


mu = R(8.2)
v = coefficients(mu)
v0 = coefficients(F(6))
assert all(v[i] >= v0[i] for i in (1, 3))
assert all(v[i] == v0[i] for i in (0, 2, 4, 5, 6))
assert v[0] < R(10.23403)
assert max(map(abs, v[1:])) < R(.000007)
assert R(10.23403) + (3+48)*R(.000007) < R(10.236)
assert 2 + mu + R(5.25) < 16
assert R(12.25) - mu + R(.735)*(12 - mu) == R(6.843)
assert R(1.58)*(1/R(.54) + R(.484)/R(6.25)) < R(3.07)
assert R(3.07)*R(6.843)**2/R(10.236) > R(14.04)
assert R(3.07)/4 == R(.7675)

a = R(.48)/(6 + R(.48))
delta = 1/(1 + 5*a)
rho = 1 - delta
assert (a, delta, rho) == (F(2, 27), F(27, 37), F(10, 37))
assert 2*(1 - R(.484))/7 >= R(.1474)
assert (delta + rho/7)**2/(R(.516)*delta) < R(1.58)
assert (delta + 2*rho/7)**2/(R(.99)*delta) < R(1.58)
assert delta + rho*R(.1474) > R(.7675)
assert 36*rho/mu + R(14.04) > R(15.203)

# q(s)^2 / [ ||P_0||^2 - Q_0/a ] = (U s + V)^2 / (s D(s)).
t = R(6.25)
U, V = t + 6, 30*t
A = (25 + 5/a)*t*t
B = (1 - 1/a)*t*t + 10*t + 2*t/a
C = 1/a - 1


def D(s):
    return A + B*s - C*s*s


def cleared_difference(s):
    Q0 = t*t*(1 - 5/s) + s - 2*t
    P0 = t*t + s*(1 + 5*t/s)**2
    return s*(P0 - Q0/a)


assert all(D(F(i)) == cleared_difference(F(i)) for i in (6, 7, 8))
assert A > 0 and B < 0 and C > 0 and D(mu) > 0
# The derivative has the sign of the cubic below. All nonconstant
# coefficients are positive, so only the left endpoint needs testing.
s = F(6)
assert U*C*s**3 + 3*C*V*s**2 + (A*U - 2*B*V)*s - A*V > 0
assert (U*mu + V)**2 < R(15.203)*mu*D(mu)
print("All rational tests passed.")
