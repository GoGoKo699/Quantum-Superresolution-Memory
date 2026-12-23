#!/usr/bin/env python3
"""Certify the best fallback at optimal survival in the two-half test.

See science/fallback-certificate.md for the reduction to a plane and the
three contact types. All bounds use integers or exact fractions. A decimal
string denotes the specified rational number. Run with Python 3.11+.
"""

from fractions import Fraction
from math import comb, factorial, isqrt, lcm

if not __debug__:
    raise RuntimeError("Run without -O so that every assertion is checked.")

SCALE = 10**74


class Interval:
    """Closed [lo/SCALE, hi/SCALE]. Two arguments are scaled endpoints."""

    def __init__(self, value, high=None):
        if high is not None:
            self.lo, self.hi = value, high
        elif isinstance(value, Interval):
            self.lo, self.hi = value.lo, value.hi
        else:
            x = Fraction(value) * SCALE
            self.lo, self.hi = x // 1, -((-x) // 1)
        assert self.lo <= self.hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        if isinstance(other, Polynomial):
            return NotImplemented
        b = Interval(other)
        return Interval(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Polynomial):
            return NotImplemented
        b = Interval(other)
        products = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return Interval(min(products) // SCALE, -((-max(products)) // SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = Interval(other)
        assert b.lo > 0, "Need a strictly positive denominator."
        return self * Interval(SCALE**2 // b.hi, -((-SCALE**2) // b.lo))

    def __rtruediv__(self, other):
        return Interval(other) / self

    def sqrt(self):
        assert self.lo >= 0
        return Interval(isqrt(self.lo * SCALE), isqrt(self.hi * SCALE) + 1)

    def positive(self):
        assert self.lo > 0, (self.lo, self.hi)

    def contains(self, other):
        return self.lo <= other.lo and other.hi <= self.hi

    def expanded(self, radius):
        return Interval(self.lo - radius, self.hi + radius)

    def magnitude(self):
        """Upper bound on absolute value, in scaled units."""
        return max(-self.lo, self.hi)


class Polynomial(dict):
    """Bivariate power coefficients indexed by the two nonnegative exponents."""

    def __init__(self, data):
        super().__init__(data if isinstance(data, dict) else {(0, 0): Interval(data)})

    def __neg__(self):
        return Polynomial({ij: -v for ij, v in self.items()})

    def __add__(self, other):
        b = Polynomial(other)
        return Polynomial({ij: self.get(ij, 0) + b.get(ij, 0)
                           for ij in self.keys() | b.keys()})

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        b = Polynomial(other)
        out = {}
        for (i, j), x in self.items():
            for (k, l), y in b.items():
                ij = (i+k, j+l)
                out[ij] = out.get(ij, 0) + x*y
        return Polynomial(out)

    __rmul__ = __mul__

    def __truediv__(self, scalar):
        return self * (1 / Interval(scalar))

    def __call__(self, t, w):
        def powers(x, n):
            values = [Interval(1)]
            for _ in range(n):
                values.append(values[-1] * x)
            return values

        tp = powers(t, max(i for i, j in self))
        wp = powers(w, max(j for i, j in self))
        return sum(a * tp[i] * wp[j] for (i, j), a in self.items())

    def dt(self):
        return Polynomial({(i-1, j): i*a for (i, j), a in self.items() if i})

    def dw(self):
        return Polynomial({(i, j-1): j*a for (i, j), a in self.items() if j})

    def bernstein(self):
        """Lower bounds on Bernstein coefficients on the unit square.

        The power-to-Bernstein weights are nonnegative. We take the lower
        endpoints and clear denominators by a common positive factor.
        """
        n = max(i for i, j in self)
        m = max(j for i, j in self)
        den = {(i, j): comb(n, i) * comb(m, j) for i, j in self}
        scale = lcm(*den.values())

        def coefficient(k, l):
            return sum(a.lo * comb(k, i) * comb(l, j) * (scale // den[i, j])
                       for (i, j), a in self.items() if i <= k and j <= l)

        return [[coefficient(k, l) for l in range(m+1)] for k in range(n+1)]


def halves(matrix):
    """Bisect the inner axis by de Casteljau, then transpose to swap axes."""
    left, right = [], []
    for v in matrix:
        # Scaling by 2**degree makes every midpoint exact.
        row = [x << (len(v)-1) for x in v]
        a, b = [], []
        while row:
            a.append(row[0])
            b.append(row[-1])
            row = [(x+y) // 2 for x, y in zip(row, row[1:])]
        left.append(a)
        right.append(b[::-1])
    return list(zip(*left)), list(zip(*right))


def partial(n):
    return sum(Fraction(-9, 32)**i / factorial(i) for i in range(n+1))


# The alternating series has decreasing term magnitudes. The interval
# [t0, t_plus] is the full feasible range of t = sqrt(e).
g = Interval(Interval(partial(39)).lo, Interval(partial(40)).hi)
h = g*g
A = (1+h*h)/2
B = 1-A
J = 1+A*A+B*B
k = 2*h / (J + (J*J - 4*h*h).sqrt())
q = g/J
u = k/g
R = (1-4*A*q*q).sqrt()
t0, t_plus = (1-R)/(2*A*q), (1+R)/(2*A*q)
e0 = t0*t0
X0 = (1-A*e0 + ((1-A*e0)*(1-A*e0) + 4*(A-h)*e0).sqrt()) / 2
T = Polynomial({(1, 0): Interval(1)})
W = Polynomial({(0, 1): Interval(1)})


def fmax(t):
    return (t/q - 1 - A*t*t) / B


def polynomials(a, b, t=T):
    """Form the plane, two lower bounds and partials of G in its slopes."""
    e = t*t
    f = W*fmax(t)
    x = X0 + a*(e-e0) + b*f
    s = e+f
    c = B*((x-1)*A+h)
    d = q*(1+A*e+B*f)
    D = 1-2*u*d+u*u*e
    L = x*(x-1)*(x+s) + h*s*x + c*(e-f)*(e-f)
    G = D*L + 4*c*f*(d-u*e)*(d-u*e)
    Lx = (2*x-1)*(x+s) + x*(x-1) + h*s + B*A*(e-f)*(e-f)
    Gx = D*Lx + 4*B*A*f*(d-u*e)*(d-u*e)
    return x, c, L, G, Gx*(e-e0), Gx*f


def system(v):
    """Five contact equations H and the Jacobian in order a,b,t1,t2,w2."""
    a, b, t1, t2, w2 = v
    G, Ga, Gb = polynomials(a, b)[3:]

    def equations(p):
        return [p(t1, Interval(1)), p.dt()(t1, Interval(1)),
                p(t2, w2), p.dt()(t2, w2), p.dw()(t2, w2)]

    cols = [equations(p) for p in (Ga, Gb, G.dt(), G.dw())]
    jac = []
    for i, (da, db, dt, dw) in enumerate(zip(*cols)):
        # The first contact has w fixed at 1. The second lies in the interior.
        jac.append([da, db, dt, 0, 0] if i < 2 else [da, db, 0, dt, dw])
    return equations(G), jac


def contact_box():
    """Enclose a unique root by contraction of v -> v - M0 H(v)."""
    center = list(map(Interval, [
        "0.19029174233960022606987200248908872846034418619",
        "-0.507640591872582418799640226126708575080912407302",
        "1.24745407802206140942338961590607669555963012884",
        "1.63470247769608006163282244680391107738850736488",
        "0.937993613124838229570991442140887844984496562625",
    ]))
    M0 = [list(map(Interval, row.split())) for row in [
        "-6.419 0 21.3862 0 0",
        "8.9997 0 -16.0812 0 0",
        "9.2912 3.4849 -17.9581 0 0",
        "41.7767 0 446.7401 64.3442 35.9922",
        "22.8124 0 262.7825 35.9922 20.9389",
    ]]

    def dot(row, col):
        return sum(x*y for x, y in zip(row, col, strict=True))

    radius = SCALE // 10**32
    box = [v.expanded(radius) for v in center]
    res, _ = system(center)
    _, jac = system(box)
    # The center moves by < radius/4 and the map contracts by < 1/2.
    # The derivative bound also implies that M0 is invertible.
    for i, row in enumerate(M0):
        assert 4 * dot(row, res).magnitude() < radius
        errors = [Interval(int(i == j)) - dot(row, col)
                  for j, col in enumerate(zip(*jac))]
        assert 2 * sum(x.magnitude() for x in errors) < SCALE
    print("PASS  Unique contact solution in the specified box")
    return box


def local_boxes(a, b, t1, t2, w2):
    """Certify the edge minimum and the interior minimum separately."""
    G = polynomials(a, b)[3]
    radius = SCALE // 10**11
    edge = t1.expanded(radius), Interval(SCALE-radius, SCALE)
    inner = t2.expanded(radius), w2.expanded(radius)
    # D >= (1 - u*t)^2 is strictly positive on both boxes.
    for t, _ in (edge, inner):
        (1-u*t).positive()
    (-G.dw()(*edge)).positive()
    G.dt().dt()(*edge).positive()
    tt = G.dt().dt()(*inner)
    tw = G.dt().dw()(*inner)
    ww = G.dw().dw()(*inner)
    tt.positive()
    (tt*ww - tw*tw).positive()
    return edge, inner


def cover(a, b, boxes):
    """Check all rectangles, including t=t0 and the singular point D=0."""
    x, c, L, G = polynomials(a, b, t0+(t_plus-t0)*T)[:4]
    # At z=0, t=t0, f=0, d=t0, x=X0 and
    # L=(x+B*e0)*(x*x-(1-A*e0)*x-(A-h)*e0).
    # This identity proves G(0,w)=0 for every w and permits exact division
    # by z. Enclosing the zero coefficients is an additional consistency test.
    assert all(v.lo <= 0 <= v.hi for (i, j), v in G.items() if i == 0)
    quotient = Polynomial({(i-1, j): v for (i, j), v in G.items() if i})

    def certify(mats, z, w, depth):
        ok = [min(map(min, mat)) > 0 for mat in mats]
        if ok[0] and ok[1]:
            # L > 0 suffices even at D=0. For z>0, G/z > 0 forces D>0.
            if ok[2] or ok[3]:
                return 1, depth, 0
            t = t0 + (t_plus-t0)*z
            if any(tb.contains(t) and wb.contains(w) for tb, wb in boxes):
                return 1, depth, 1
        assert depth < 145, (depth, z, w)
        left, right = zip(*(halves(mat) for mat in mats))
        split_w = depth % 2 == 0
        y = w if split_w else z
        yl = Interval(y.lo, (y.lo+y.hi+1)//2)
        yr = Interval((y.lo+y.hi)//2, y.hi)
        lz, lw = (z, yl) if split_w else (yl, w)
        rz, rw = (z, yr) if split_w else (yr, w)
        n1, d1, k1 = certify(left, lz, lw, depth+1)
        n2, d2, k2 = certify(right, rz, rw, depth+1)
        return n1+n2, max(d1, d2), k1+k2

    unit = Interval(0, SCALE)
    stats = certify([p.bernstein() for p in (x, c, L, quotient)], unit, unit, 0)
    print("PASS  Bernstein leaves, maximum depth, local leaves", *stats)


def bracket(name, value, lower, upper):
    """Check strict inequalities against two exact decimal rationals."""
    (value - Interval(lower)).positive()
    (Interval(upper) - value).positive()
    print(f"PASS  {lower} < {name} < {upper}")


def verify():
    """Prove the sharp endpoint and the first derivative under row rotation."""
    a, b, t1, t2, w2 = contact_box()
    cover(a, b, local_boxes(a, b, t1, t2, w2))
    e1, e2 = t1*t1, t2*t2
    f1, f2 = fmax(t1), w2*fmax(t2)
    for v in [t0, t1-t0, t2-t1, t_plus-t2, w2, 1-w2, f1, f2]:
        v.positive()
    for e, f in [(e0, Interval(0)), (e1, f1), (e2, f2)]:
        d = q*(1+A*e+B*f)
        (1-2*u*d+u*u*e).positive()

    # The masses give means A and B. Type 2 splits equally over the two
    # signs of y to make the mean of y vanish. The mean of d is then g.
    det = (e2-e0)*f1 - (e1-e0)*f2
    m1 = ((e2-e0)*B - (A-e0)*f2) / det
    m2 = ((A-e0)*f1 - (e1-e0)*B) / det
    m0 = 1-m1-m2
    for mass in (m0, m1, m2):
        mass.positive()

    survival = 1-k*h/2
    fallback = (1+X0+a*(A-e0)+b*B)/2
    bracket("S_star", survival, "0.875485178349001", "0.875485178349002")
    bracket("F_star", fallback, "0.843142646022295828", "0.843142646022295830")
    bracket("endpoint at 90%", (9*survival+fallback)/10,
            "0.872250925116330928", "0.872250925116330929")

    # Rotate the even rows of records 0 and 1. The fixed survival decoder
    # is stationary. For erasure, beta determines both likelihood velocities.
    beta = t0*t1

    def slope(y):
        z = 1-A*beta
        c = 1-A*y
        return (z + (c*z+2*(A-h)*(y+beta))/(c*c+4*(A-h)*y).sqrt())/2

    deriv = (m0*m1).sqrt() * (slope(e0) - slope(e1+f1))
    bracket("F'(0)", deriv, "0.10607546", "0.10607547")
    return survival, fallback


if __name__ == "__main__":
    verify()
