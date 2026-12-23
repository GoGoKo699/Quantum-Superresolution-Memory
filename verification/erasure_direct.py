#!/usr/bin/env python3
"""Floating-point cross-check of the two-half instruments in physical coordinates.

Construct product-space matrices directly, then trace out the memory.
The rigorous bounds are in erasure_endpoint.py and erasure_witness.py.
"""

import numpy as np

g = np.exp(-9/32)
v = np.array([g, (1-g*g)/np.sqrt(2), 0.0])
r = np.array([0.0, 0.0, np.sqrt((1-g**4)/2)])
z = np.array([1.0, 0.0, 0.0])
p, m = v+r, v-r
labels = [(0.5, z), (-0.25, p), (-0.25, m)]


def projector(a):
    return np.outer(a, a.conj())


def gain(H):
    return np.maximum(0, np.linalg.eigvalsh(H)).sum()


def evaluate(ops):
    """Return survival, erasure and total success for a complete instrument."""
    np.testing.assert_allclose(sum(K.conj().T @ K for K in ops), np.eye(3),
                               atol=3e-14, rtol=0)
    keep = lost = 0.5
    for K in ops:
        H = sum(c*projector(np.kron(K @ a, a)) for c, a in labels)
        H_lost = H.reshape(len(K), 3, len(K), 3).trace(axis1=0, axis2=2)
        keep += gain(H)
        lost += gain(H_lost)
    return np.array([keep, lost, 0.9*keep + 0.1*lost])


def five_rows(tip):
    matrix = np.array([[18., -8, 0], [6, 10, 0], [0, 0, 16],
                       [4, 11, tip], [4, 11, -tip]])
    U, _, Vt = np.linalg.svd(matrix, full_matrices=False)
    return U @ Vt


def endpoint():
    """Reconstruct a four-record receiver from the rounded contacts."""
    T_inv = np.linalg.inv(np.column_stack([z, v, r]))
    E = np.kron(v, v) + np.kron(r, r)
    O = np.kron(v, r) + np.kron(r, v)
    Z = np.kron(z, z)
    H = projector(Z) - projector(E) - projector(O)
    _, evec = np.linalg.eigh(H)
    # Recover the coefficient of E from the nine-dimensional positive ray.
    coef = np.linalg.lstsq(np.column_stack([Z, E]), evec[:, -1], rcond=None)[0]
    k = -coef[1]/coef[0]
    u = k/g
    A, B = v @ v, r @ r
    q = g/(1+A*A+B*B)
    contacts = [(0.603366564450062, 0.), (1.2474540780220614, 1.),
                (1.6347024776960801, 0.9379936131248382)]
    values = [(t*t, w*(t/q-1-A*t*t)/B) for t, w in contacts]
    mass = np.linalg.solve(np.array([[1, e, f] for e, f in values]).T, [1, A, B])

    branches = []
    for i, ((e, f), weight) in enumerate(zip(values, mass, strict=True)):
        d = q*(1+A*e+B*f)
        if i < 2:
            rows = [[1, d, 0], [0, 0, np.sqrt(f)]]
            branches.append(np.sqrt(weight) * np.array(rows[:i+1]) @ T_inv)
        else:
            D = 1-2*u*d+u*u*e
            y = np.sqrt(f*(e-d*d)/D)
            alt = np.sqrt(e-d*d)
            for sign in (-1, 1):
                rows = [[1, d, sign*u*y], [0, alt, sign*(1-u*d)*y/alt]]
                branches.append(np.sqrt(weight/2) * np.array(rows) @ T_inv)
    return branches


def rotate(branches, theta):
    """Rotate only the two even rows, before recording the first outcome."""
    a, b = branches[0][0], branches[1][0]
    c, s = np.cos(theta), np.sin(theta)
    return [np.array([c*a+s*b]), np.array([-s*a+c*b, branches[1][1]]), *branches[2:]]


def check(label, ops, expected):
    result = evaluate(ops)
    np.testing.assert_allclose(result, expected, atol=3e-13, rtol=0)
    print(label, *result)


def verify():
    print("Instrument, survival, erasure, total at 90%")
    Q = five_rows(9)
    check("Five rows", [Q[:1], Q[1:3], Q[3:4], Q[4:]],
          [0.874850276231583, 0.855404476060455, 0.872905696214470])
    # A different first measurement reports all five rows separately.
    # There is no coherent pair to store, so the flag has no effect.
    check("Five classical outcomes", [row[None, :] for row in Q],
          [0.86252235523148]*3)
    Q = five_rows(37/4)
    check("Variant", [Q[:1], Q[1:3], Q[3:4], Q[4:]],
          [0.87483825975465, 0.85557263687059, 0.87291169746625])
    branches = endpoint()
    check("Four-record endpoint", branches,
          [0.8754851783490014, 0.8431426460222958, 0.8722509251163309])
    step = 1e-5
    deriv = (evaluate(rotate(branches, step)) - evaluate(rotate(branches, -step))) / (2*step)
    np.testing.assert_allclose(deriv[:2], [0., 0.106075465], atol=2e-8, rtol=0)
    print("Rotation derivative estimate", *deriv)


if __name__ == "__main__":
    verify()
