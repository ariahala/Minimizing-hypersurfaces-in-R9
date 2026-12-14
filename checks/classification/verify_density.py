"""Integer certificate for the two normal directions of an embedded minimal link.

Run with Python 3.9 or later, no packages required. Scaled values use UNIT
unless a different scale is specified. All comparisons use integers.
"""
from functools import lru_cache
from math import isqrt

UNIT = 10**8
Q = 1000                 # mesh denominator for q = |B|/k
M = 100                  # mesh denominator for s = |B|
E = 2**16                # denominator for rounded Hermite exponent
ROOT_LOW = isqrt(UNIT**2 // 3)
ROOT_HIGH = ROOT_LOW + 1
EXTREME = 91300000       # upper bound for sqrt(5/6), scaled


def ceildiv(a, b):
    return -(-a // b)


def opposite_bound(a):
    """Upper bound on the opposite normalized extremum given the larger one >= a."""
    return ceildiv(a + 2 * (isqrt(5 * UNIT**2 - 6 * a**2) + 1), 5)


def power_lower(v, exponent):
    """Floor-rounded lower bound on UNIT * (v/UNIT)**(exponent/E)."""
    result = UNIT
    whole, bits = divmod(exponent, E)
    for _ in range(whole):
        result = result * v // UNIT
    for bit in range(15, -1, -1):
        v = isqrt(v * UNIT)
        if bits & (1 << bit):
            result = result * v // UNIT
    return result


@lru_cache(None)
def table(c):
    """Bounds at right endpoints j/Q, with c an upper bound scaled by UNIT."""
    exponent = ceildiv(6 * E * UNIT**2, UNIT**2 + 6 * c**2)
    rows = []
    for j in range(1, isqrt(3 * Q**2) + 2):
        if c * j >= UNIT * Q:
            product = 0
            root_sum = min(2 * UNIT, isqrt(UNIT**2 + UNIT**4 // (6 * c**2)))
        else:
            b = 6 * c * Q + j * UNIT
            ratio = 6 * c * (UNIT * Q - c * j) // b
            product = power_lower(ratio, exponent) * b**6 // (6 * c * Q)**6
            r1 = isqrt(UNIT * (UNIT * Q - c * j) // Q)
            r2 = isqrt(UNIT**2 * b // (6 * c * Q))
            root_sum = min(2 * UNIT, r1 + r2)
        rows.append((j, product, 2 * root_sum**2 * Q**2))
    return rows


@lru_cache(None)
def side(i, a_low, c):
    """Lower bound on UNIT*(G+200L), s in [i/M,(i+1)/M], q in [0,1/h]."""
    h_low = max(ROOT_LOW, a_low)
    h_high = max(ROOT_HIGH, c)
    s_low = Q * i // M        # scaled by Q
    s_high = Q * (i + 1) // M
    s7 = s_high**7
    s2 = s_high**2
    volume = 0
    best = 10**12
    for j, product, den in table(c):
        num_high = UNIT * Q - h_low * (j - 1)
        if num_high <= 0:
            break
        # p / den bounds 6 - (s^2 + q^2) * d/(2q^2) from below.
        p = 6 * den - (s2 + j**2) * UNIT**2
        if p >= 0:
            num = s_low * max(UNIT * Q - h_high * j, 0)
            div = UNIT * Q * j
        else:
            num = s_high * num_high
            div = UNIT * Q * (j - 1)  # zero gives the limit F(infinity)=16
        g = 16 * num**2 * p * UNIT // ((num**2 + 16 * div**2) * den)
        best = min(best, g + 200 * volume)
        # Add this cell only after using the volume up to its left endpoint.
        volume += s7 * product // (s2 + j**2)**4
    return min(best, 200 * volume)


def target(i):
    """Upper bound on UNIT*H(s^2) for s >= i/M."""
    return (7175700000 - 9 * i**2 * UNIT // (5 * M**2)
            - 2 * i**4 * UNIT // (25 * M**4))


def verify():
    if Q % M or 6 * EXTREME**2 < 5 * UNIT**2:
        raise ValueError("Invalid mesh or bound")
    small = side(M - 1, EXTREME, EXTREME) - target(0)
    if small <= 0:
        raise ArithmeticError("Small curvature check failed")
    print("Margin for s <= 1, scaled by UNIT:", small, flush=True)
    boxes = [(0, 70800000, 0, 70800000)]
    for a in range(70700000, EXTREME, 1000000):
        boxes.append((a, min(a + 1000000, EXTREME), 0, opposite_bound(a)))
    least = (10**12,)
    for i in range(M, 8 * M):
        if i >= 350:
            boxes = [(0, EXTREME, 0, EXTREME)]
        for left, right, other_left, other_right in boxes:
            margin = (side(i, left, right) + side(i, other_left, other_right)
                      - 2 * target(i))
            if margin <= 0:
                raise ArithmeticError((i, left, right, other_left, other_right, margin))
            least = min(least, (margin, i, left, right, other_left, other_right))
    print("Minimum margin for 1 <= s <= 8, scaled by 2*UNIT:", least[0])
    print("At mesh index and extremum bounds:", least[1:])
    print("All inequalities passed.")


if __name__ == "__main__":
    verify()
