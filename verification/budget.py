"""Finite-budget bounds for the 4:1 pair, evaluated with guard digits.

Python 3.11+ (Decimal.ln). The analytic inequalities are in science/finite.md.
The output rounds for display and is not an interval certificate.
"""
from decimal import Decimal as D, localcontext


def bounds(power):
    """N = 10**power, power a positive multiple of six, at least six."""
    if not isinstance(power, int) or power < 6 or power % 6:
        raise ValueError("choose a multiple of six at least six")
    with localcontext() as ctx:
        ctx.prec = 2 * power + 20
        N = 10 ** power
        m = 10 ** (5 * (power // 6))
        n = N - m
        b = D(10) ** (-(power // 6))
        v = D(10) ** (-(power // 2))
        K = int((1 - b) * n * v)
        u = D(9) * v / (8 + 4 * v**2)
        C = (-D(K) * (1 + u).ln() / 2).exp()
        h = (K * ((1 - u).ln() - (1 + u).ln())).exp()
        V = (1 + h) / 2
        ideal = (3 - V + ((1 + V)**2 - 4 * C**2).sqrt()) / 4
        mu = (-9*v).exp() * v * n
        shortage = (-(max(D(0), mu-K)**2) / (2*mu)).exp()
        variance = (D("0.25") + v) / m
        mismatch = (K * variance * D("5.125") * (9*v).exp()).sqrt()
        lower = ideal - variance/v - shortage - mismatch
        return m, K, ideal, lower


if __name__ == "__main__":
    print("power  pilot  hits  ideal  lower")
    for exponent in (6, 12, 18, 24):
        pilot, hits, ideal, lower = bounds(exponent)
        print(exponent, pilot, hits, f"{ideal:.8f}", f"{lower:.8f}")
