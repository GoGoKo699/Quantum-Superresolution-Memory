"""Small full-tensor checks of the streaming circuit. Run with Python 3 and NumPy."""

import unittest
from math import sqrt

import numpy as np

if __package__:
    from .receiver import Receiver, initial_table
else:
    from receiver import Receiver, initial_table


def tensor_columns(a, b):
    return np.column_stack([np.kron(x, y) for x, y in zip(a.T, b.T)])


def exhaustive(test, hits, slope):
    """Keep the full tensor states as the independent reference for each path."""
    rx = Receiver(hits, slope)
    rays = np.array([[1, 1, 1], [0, slope, -slope]], dtype=float)
    rays /= np.linalg.norm(rays, axis=0)
    powers = [np.ones((1, 3))]
    for _ in range(hits):
        powers.append(tensor_columns(powers[-1], rays))
    signals = powers[-1]
    rho0 = np.outer(signals[:, 0], signals[:, 0])
    rho1 = signals[:, 1:] @ signals[:, 1:].T / 2
    # Independent trace norm, with zero eigenvalues allowed.
    optimum = 0.5 + np.linalg.svd(rho0 - rho1, compute_uv=False).sum() / 4
    test.assertAlmostEqual(rx.success, optimum, delta=3e-12)

    def visit(table, actual, left):
        current = tensor_columns(actual, rays)
        if left == 1:
            effect = rx.final_effect(table)
            np.testing.assert_allclose(effect @ effect, effect, atol=3e-12, rtol=0)
            yes = np.sum((effect @ current)**2, axis=0)
            no = np.sum(((np.eye(4) - effect) @ current)**2, axis=0)
            return np.stack((yes, no))
        gates = rx.instrument(table, left)
        unitary = np.vstack(gates)
        np.testing.assert_allclose(unitary.T @ unitary, np.eye(4), atol=3e-12, rtol=0)
        probabilities = np.zeros((2, 3))
        for gate in gates:
            branch = gate @ current
            extended = tensor_columns(branch, powers[left - 1])
            cross = (extended @ rx.negative.T).T @ (extended @ rx.positive)
            np.testing.assert_allclose(cross, 0., atol=3e-12, rtol=0)
            if np.any(branch):
                probabilities += visit(rx.update(table, gate), branch, left - 1)
        return probabilities

    probs = visit(initial_table(), initial_table(), hits)
    np.testing.assert_allclose(probs.sum(axis=0), 1., atol=3e-12, rtol=0)
    success = 0.5 * probs[0, 0] + 0.25 * (probs[1, 1] + probs[1, 2])
    test.assertAlmostEqual(success, optimum, delta=3e-12)
    return success


class ReceiverTests(unittest.TestCase):
    def test_every_branch(self):
        for hits in range(1, 7):
            for slope in (0.1, 0.375, 1., 1.75):
                with self.subTest(hits=hits, slope=slope):
                    exhaustive(self, hits, slope)

    def test_shared_sign(self):
        # Re-randomizing the side per hit would diagonalize the alternative.
        hits, slope = 5, 0.4
        fixed = exhaustive(self, hits, slope)
        fresh = 1 - 0.5 * (1 + slope**2)**(-hits)
        self.assertGreater(fixed - fresh, 0.01)

    def test_stream(self):
        hits = 2048
        rx = Receiver(hits, 1.5 / sqrt(2 * hits))
        self.assertAlmostEqual(rx.success, 0.875485178349, delta=1e-4)
        self.assertIn(rx.sample(1, np.random.default_rng(12)), (0, 1))

    def test_bad_inputs(self):
        for k, s in [(0, 1.), (2, 0.), (2, np.inf), (2, np.nan)]:
            with self.assertRaises(ValueError):
                Receiver(k, s)
        rx = Receiver(2, 0.25)
        with self.assertRaises(ValueError):
            rx.instrument(initial_table(), 1)
        with self.assertRaises(ArithmeticError):
            rx.update(initial_table(), np.zeros((2, 4)))


if __name__ == "__main__":
    unittest.main()
