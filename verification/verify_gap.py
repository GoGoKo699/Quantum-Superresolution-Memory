#!/usr/bin/env python3
"""Check the coherent-state discrimination gap with exact rational arithmetic.

Run with Python 3.8 or later. No dependencies, numerical eigensolver, or inputs.
The single-mode overlaps are r = exp(-9/32) and t = r**4. For z != 0
the conditional Bob operator is divided by z**2. Write x for the normalized
even amplitude and y for the square of the normalized odd amplitude.
The lower polynomial for det(q I - H) is A + B*y + C*y**2.

Expected output
    PASS  All six interval checks have coefficients greater than 0.00068.
    PASS  One-way success < 0.871139174
    PASS  Global success > 0.875485178
    PASS  Success gap > 0.004346004
"""

from fractions import Fraction as F
from math import factorial


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exp_partial(n):
    return sum(F(-9, 32)**j / factorial(j) for j in range(n + 1))


# A polynomial is a tuple of coefficients in order of increasing degree.
def add(*terms):
    result = [0] * max(map(len, terms))
    for term in terms:
        for i, coeff in enumerate(term):
            result[i] += coeff
    return tuple(result)


def mul(*factors):
    result = (1,)
    for factor in factors:
        if isinstance(factor, (int, F)):
            factor = (factor,)
        out = [0] * (len(result) + len(factor) - 1)
        for i, a in enumerate(result):
            for j, b in enumerate(factor):
                out[i+j] += a*b
        result = tuple(out)
    return result


def positive_on(name, poly, left, right):
    """Map u >= 0 to the given interval, with None denoting infinity.

    For a bounded interval [a,b], x = (a + b*u)/(1 + u). Multiply by
    (1 + u)**degree, whose sign is positive. The leading coefficient
    checks the right endpoint. For a ray, x = b - u or x = a + u.
    """
    if left is None:
        num, den = (right, -1), (1,)
    elif right is None:
        num, den = (left, 1), (1,)
    else:
        num, den = (left, right), (1, 1)
    degree = len(poly) - 1
    terms = [mul(c, *([num]*j + [den]*(degree-j))) for j, c in enumerate(poly)]
    coefficients = add(*terms)
    check(min(coefficients) > F("0.00068"),
          f"{name} failed on [{left}, {right}]")


def verify():
    # Alternating Taylor series with decreasing term magnitudes.
    r_lo, r_hi = exp_partial(13), exp_partial(12)
    t_lo, t_hi = r_lo**4, r_hi**4
    check(0 < r_lo < r_hi < 1, "overlap bounds")

    # q = a + b*x + c*x**2. Replace the three overlap-dependent
    # constants in the determinant in the direction of a lower bound.
    a, b, c = F("1.316"), F("-1.054"), F("0.335")
    k, m, n = F("0.43022"), F("0.22365"), F(1, 32)
    check(1 - r_lo**2 < k, "upper bound for 1-r^2")
    check((1 - t_hi**2)/4 > m, "lower bound for (1-t^2)/4")
    # 1 + t - 2*r**2 = (1-r**2)**2 since t = r**4.
    check((1-t_lo)*(1-r_lo**2)**2/4 < n, "Gram determinant bound")
    check(c > 0 and m > 0 and m*(a-b*b/(4*c)) > n, "q > 0 and C > 0")

    q = (a, b, c)
    x2 = (0, 0, 1)
    C = add(mul(m, q), (-n,))
    A = add(mul(q, q, add(q, x2, (-1,))), mul(-k, q, x2), mul(C, x2, x2))
    B = add(mul(q, q), mul(-k, q), mul(-2, C, x2))
    # D = (4*A*C - B**2)/q, expanded to avoid polynomial division.
    D = add(mul(4, C, q, add(q, mul(2, x2), (-1,))),
            mul(-8, k, C, x2), mul(-1, q, add(q, (-k,)), add(q, (-k,))))
    check(mul(q, D) == add(mul(4, A, C), mul(-1, B, B)), "D identity")

    # On the middle interval A, B, C > 0 suffice for y >= 0.
    # On either side D > 0 and C > 0 suffice even for unrestricted y.
    positive_on("A", A, -1, F("0.62"))
    positive_on("A", A, F("0.62"), F("0.8"))
    positive_on("B", B, -1, F("0.8"))
    positive_on("D", D, None, -1)
    positive_on("D", D, F("0.8"), F("1.44"))
    positive_on("D", D, F("1.44"), None)

    # The sum of z**2*q over nonzero z is at most a + b*r + c*(1+t)/2.
    one_way = F("0.871139174")
    check((1 + a + b*r_lo + c*(1+t_hi)/2)/2 < one_way, "one-way bound")

    # The positive global eigenvalue is the positive root of
    # L**2 - (1-p)*L - p + t, where p = (1+t**2)/2.
    # For 0 < L < 1 the polynomial decreases with p.
    global_lower = F("0.875485178")
    L = 2*global_lower - 1
    p_lo = (1+t_lo**2)/2
    check(0 < L < 1 and L*L - (1-p_lo)*L - p_lo + t_hi < 0, "global bound")
    check(global_lower - one_way == F("0.004346004"), "gap")
    print("PASS  All six interval checks have coefficients greater than 0.00068.")
    print("PASS  One-way success < 0.871139174")
    print("PASS  Global success > 0.875485178")
    print("PASS  Success gap > 0.004346004")


if __name__ == "__main__":
    verify()
