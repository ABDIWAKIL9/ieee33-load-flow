import unittest

import numpy as np

from load_flow import BASE_KV, HERE, read_feeder, solve


class LoadFlowTest(unittest.TestCase):
    def setUp(self):
        self.feeder = read_feeder(HERE / "feeder33.csv")

    def test_total_load(self):
        self.assertEqual(self.feeder[3].sum(), 3715 + 2300j)

    def test_published_base_case(self):
        v, loss, _ = solve(*self.feeder)
        self.assertAlmostEqual(loss.real, 202.68, delta=0.01)
        self.assertAlmostEqual(loss.imag, 135.14, delta=0.01)
        self.assertAlmostEqual(np.abs(v).min(), 0.9131, delta=0.0001)
        self.assertEqual(np.abs(v).argmin() + 1, 18)

    def test_nodal_power_balance(self):
        """The voltages must satisfy S = V conj(Y V), which the sweep never uses."""
        from_bus, to_bus, z, s = self.feeder
        v, loss, _ = solve(*self.feeder)
        y = np.zeros((33, 33), dtype=complex)
        for a, b, zk in zip(from_bus, to_bus, z):
            yk = BASE_KV**2 / zk
            y[a - 1, a - 1] += yk
            y[b - 1, b - 1] += yk
            y[a - 1, b - 1] -= yk
            y[b - 1, a - 1] -= yk
        injected = v * np.conj(y @ v) * 1000
        np.testing.assert_allclose(injected[np.array(to_bus) - 1], -s, atol=1e-3)
        self.assertAlmostEqual(injected[0], s.sum() + loss, delta=1e-3)

    def test_two_bus_exact_solution(self):
        # Resistive case: V^2 - V + R P = 0, with R P = 0.09 pu, so V = 0.9
        v, _, _ = solve([1], [2], np.array([0.09 + 0j]), np.array([1000 + 0j]), base_kv=1)
        self.assertAlmostEqual(abs(v[1]), 0.9, places=8)

    def test_overload_and_bad_topology_raise(self):
        from_bus, to_bus, z, s = self.feeder
        with self.assertRaises(RuntimeError):
            solve(from_bus, to_bus, z, 10 * s)
        with self.assertRaises(ValueError):
            solve([1, 2, 3], [2, 3, 1], z[:3], s[:3])


if __name__ == "__main__":
    unittest.main()
