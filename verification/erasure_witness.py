#!/usr/bin/env python3
"""Certify the two five-row instruments and the affine comparisons.

The endpoint and the classical bound are recomputed before comparing scores.
All tests use exact rational arithmetic or outward-rounded intervals.
"""

from erasure_endpoint import B, SCALE, Interval, bracket, g, h, verify as endpoint
from verify_gap import verify as classical_bound


def determinant(matrix):
    a, b, c = matrix
    return (a[0]*(b[1]*c[2] - b[2]*c[1]) - a[1]*(b[0]*c[2] - b[2]*c[0])
            + a[2]*(b[0]*c[1] - b[1]*c[0]))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def gram(columns):
    return [[dot(x, y) for y in columns] for x in columns]


def gain(G):
    """Bracket the positive eigenvalue of a signed three-column contrast.

    The physical matrix has at most one positive eigenvalue. Its nonzero
    spectrum agrees with diag(prior) G. Each bisection requires a proved
    determinant sign, including both initial endpoints.
    """
    prior = [Interval(1)/2, Interval(-1)/4, Interval(-1)/4]

    def test(x):
        return determinant([[(x if i == j else 0) - prior[i]*G[i][j]
                             for j in range(3)] for i in range(3)])

    left, right = 0, SCALE
    (-test(Interval(0))).positive()
    test(Interval(1)).positive()
    for _ in range(100):
        mid = (left+right)//2
        sign = test(Interval(mid, mid))
        if sign.lo > 0:
            right = mid
        else:
            (-sign).positive()
            left = mid
    return Interval(left, right)


def scores(tip):
    """Recompute the polar factor and both flag-conditioned success rates."""
    # A_in^T A_in has even block [[392,4],[4,406]]. Its inverse square
    # root is the adjugate of the block plus root*I, divided by den.
    root = Interval(392*406-16).sqrt()
    den = root * (798+2*root).sqrt()
    odd = (256+2*tip*tip).sqrt()
    rows = [(18, -8, 0), (6, 10, 0), (0, 0, 16), (4, 11, tip), (4, 11, -tip)]
    Q = [[(a*(406+root)-4*b)/den, (b*(392+root)-4*a)/den, d/odd]
         for a, b, d in rows]
    even = (1-h)/Interval(2).sqrt()
    kets = [[Interval(1), 0, 0], [g, even, B.sqrt()], [g, even, -B.sqrt()]]
    G = gram(kets)
    keep = lost = Interval(1)/2
    for K in (Q[:1], Q[1:3], Q[3:4], Q[4:]):
        # Surviving columns are Ka tensor a. After tracing out the qubit,
        # only their norms and the second-half kets enter the contrast.
        V = gram([[dot(row, a) for row in K] for a in kets])
        norms = [V[i][i].sqrt() for i in range(3)]
        keep += gain([[G[i][j]*V[i][j] for j in range(3)] for i in range(3)])
        lost += gain([[G[i][j]*norms[i]*norms[j] for j in range(3)] for i in range(3)])
    return keep, lost, (9*keep+lost)/10


def mix(eta, survival, fallback):
    return eta*survival + (1-eta)*fallback


def verify():
    classical_bound()
    cap = Interval("0.871139174")
    survival, fallback = endpoint()
    line = (9*survival+fallback)/10
    (line-cap).positive()

    keep, lost, total = scores(Interval(9))
    bracket("survival at tip 9", keep, "0.87485027623158", "0.87485027623159")
    bracket("erasure at tip 9", lost, "0.85540447606045", "0.85540447606046")
    bracket("total at 90%", total, "0.87290569621446", "0.87290569621448")
    bracket("margin at 90%", total-line, "0.00065477109813", "0.00065477109815")

    alt_keep, alt_lost, alt_total = scores(Interval(37)/4)
    bracket("survival at tip 37/4", alt_keep, "0.87483825975465", "0.87483825975466")
    bracket("erasure at tip 37/4", alt_lost, "0.85557263687059", "0.85557263687060")
    bracket("variant total at 90%", alt_total, "0.87291169746624", "0.87291169746626")
    (alt_total-total).positive()

    for eta in (Interval("0.81"), Interval("0.95")):
        score = mix(eta, keep, lost)
        (score-cap).positive()
        (score-mix(eta, survival, fallback)).positive()
    (mix(Interval("0.95"), survival, fallback)-cap).positive()
    (survival-fallback).positive()
    print("PASS  The original five rows beat both benchmarks on [0.81, 0.95].")
    print("PASS  The optimal-survival line exceeds the classical cap on [0.95, 1].")


if __name__ == "__main__":
    verify()
