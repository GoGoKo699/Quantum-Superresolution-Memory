"""A streaming Helstrom receiver for a fixed number of ideal two-mode hits.

The input is either |0> on every hit, or the same normalized (1, +s) or
(1, -s) on every hit. The three probabilities are 1/2, 1/4 and 1/4. The
decision is zero versus either sign. For the imaging model, set
s = abs(t) / sqrt(2 + v**2). This module starts *after* mode filtering.

Initialize the classical table with initial_table() and the qubit in |0>.
For each nonfinal hit call receiver.instrument(table, hits_left), counting
the current hit. Stack the two returned matrices as a two-qubit gate on
memory followed by hit. Measure the first output bit, keep the second as
memory and call update(table, selected_matrix). On the final hit measure
receiver.final_effect(table) against its complement. The effect means zero.

This is a floating-point construction. Roundoff can affect very weak signals
and tiny-probability branches. One path uses O(hits) small matrix operations
and no tensor storage growing with the number of hits.
"""

import argparse
from math import atanh, exp, expm1, hypot, inf, isfinite, log, log1p, sqrt

import numpy as np


def initial_table():
    """Columns describe the memory under labels 0, +, - in that order."""
    return np.array([[1., 1., 1.], [0., 0., 0.]])


# Basis of traceless real symmetric matrices on the three-column support.
_BASIS = np.array([
    [[1, 0, 0], [0, -1, 0], [0, 0, 0]],
    [[0, 0, 0], [0, 1, 0], [0, 0, -1]],
    [[0, 1, 0], [1, 0, 0], [0, 0, 0]],
    [[0, 0, 1], [0, 0, 0], [1, 0, 0]],
    [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
], dtype=float)


class Receiver:
    """Compute the next operation from a 2-by-3 classical table."""

    def __init__(self, hits, slope):
        if not isinstance(hits, (int, np.integer)) or hits < 1:
            raise ValueError("hits must be a positive integer")
        s = float(slope)
        if not isfinite(s) or s <= 0:
            raise ValueError("slope must be finite and positive")
        self.hits = int(hits)
        b = hypot(1., s)
        self.signals = np.array([[1., 1/b, 1/b], [0., s/b, -s/b]])

        # Logs prevent small per-hit rotations from being rounded away
        # before taking a large power. The +/- overlap can be negative.
        self._log_c = -0.5 * log1p(s*s) if s <= 1 else -log(b)
        q = (s if s <= 1 else 1/s)**2
        self._log_h = -2 * atanh(q) if q < 1 else -inf
        self._negative = s > 1

        # Write E = (|+>^K + |->^K)/2. Then ||E||^2 = 1 - d.
        # The positive ray is |0>^K - k E. Negative directions are
        # E - k |0>^K and the odd combination (ignore a zero vector).
        lc = self.hits * self._log_c
        c = exp(lc)
        d = self._odd_weight(self.hits)
        disc = (-2 * expm1(lc) - d) * (2 + 2*c - d)
        k = 2*c / (2 - d + sqrt(max(0., disc)))
        self.positive = np.array([1., -k/2, -k/2])
        self.negative = np.array([[-k, 0.5, 0.5], [0., 0.5, -0.5]])
        self.success = 1 - k*c/2

    def _odd_weight(self, n):
        value = -0.5 * expm1(n * self._log_h)
        return 1 - value if self._negative and n % 2 else value

    def _future_gram(self, n):
        c = exp(n * self._log_c)
        h = 1 - 2 * self._odd_weight(n)
        return np.array([[1., c, c], [c, 1., h], [c, h, 1.]])

    def append(self, table):
        """Add the next hit to each candidate qubit, memory first."""
        return (table[:, None, :] * self.signals[None, :, :]).reshape(4, 3)

    def instrument(self, table, hits_left):
        """Return two 2-by-4 Kraus matrices. hits_left includes this hit."""
        if not isinstance(hits_left, (int, np.integer)) or not 2 <= hits_left <= self.hits:
            raise ValueError("use instrument only for a nonfinal hit")
        q, r = np.linalg.qr(self.append(table), mode="complete")
        r = r[:3]
        future = self._future_gram(int(hits_left) - 1)

        # For each negative vector require <positive|H x I|negative> = 0.
        # The untouched tail enters only through the three-by-three Gram.
        rows = []
        for neg in self.negative:
            cross = (r * self.positive) @ future @ (r * neg).T
            rows.append(np.einsum("ijk,jk->i", _BASIS, cross))
        _, _, vh = np.linalg.svd(rows, full_matrices=True)
        perturbation = np.einsum("i,ijk->jk", vh[-1], _BASIS)

        # Split I on the three-dimensional support using affine functions
        # of H. Its two effects have eigenvalues (1, a, 0) and (0, 1-a, 1).
        # The fourth coordinate completes these two effects to one gate.
        (lo, mid, hi), vectors = np.linalg.eigh(perturbation)
        a = (hi - mid) / (hi - lo)
        u, v, w = (q[:, :3] @ vectors).T
        extra = q[:, 3]
        left = np.stack((u, sqrt(a)*v + sqrt(1 - a)*extra))
        right = np.stack((w, sqrt(1 - a)*v - sqrt(a)*extra))
        return left, right

    def update(self, table, selected):
        """Use the observed branch. A common scale preserves relative weights."""
        new = selected @ self.append(table)
        scale = np.max(np.abs(new))
        if not isfinite(scale) or scale == 0:
            raise ArithmeticError("zero or invalid branch weight")
        return new / scale

    def final_effect(self, table):
        """Projector for deciding zero, acting on memory and the final hit."""
        m = self.append(table)
        delta = (m * np.array([1., -0.5, -0.5])) @ m.T
        vals, vecs = np.linalg.eigh(delta)
        if vals[-1] <= 0:
            return np.zeros((4, 4))
        return np.outer(vecs[:, -1], vecs[:, -1])

    def sample(self, label, rng):
        """Simulate one trial. label = 0, 1 or 2. Return 0 or 1 for the scene."""
        if label not in (0, 1, 2):
            raise ValueError("label must be 0, 1 or 2")

        def actual_state(current):
            state = self.append(current)[:, label]
            length = hypot(*state)
            if not isfinite(length) or length == 0:
                raise ArithmeticError("unresolved trial amplitude")
            return state / length

        table = initial_table()
        for left in range(self.hits, 1, -1):
            gates = self.instrument(table, left)
            state = actual_state(table)
            prob0 = np.linalg.norm(gates[0] @ state)**2
            table = self.update(table, gates[int(rng.random() >= prob0)])
        state = actual_state(table)
        prob0 = state @ self.final_effect(table) @ state
        return int(rng.random() >= prob0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Simulate one fixed-sign receiver trial.")
    parser.add_argument("hits", type=int)
    parser.add_argument("slope", type=float)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    receiver = Receiver(args.hits, args.slope)
    random = np.random.default_rng(args.seed)
    true_label = random.choice(3, p=[0.5, 0.25, 0.25])
    print(f"Ideal collective success = {receiver.success:.12f}")
    print(f"True scene = {int(true_label != 0)}, decision = {receiver.sample(true_label, random)}")
