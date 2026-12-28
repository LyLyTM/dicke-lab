import unittest
from fractions import Fraction
from math import exp, sqrt

from dicke_lab.core import (
    binomial_populations,
    harmonic,
    integrate,
    intensity_moments,
    mean_wait_full_inversion,
    n2_components,
    negativity,
    onset_time,
    pair_matrix,
    pair_state_t0,
    peak_negativity,
    rate,
    scan,
    slowest_sector_rates,
    var_wait_full_inversion,
)


class TestExact(unittest.TestCase):
    def test_rates(self):
        self.assertEqual([rate(4, k) for k in range(5)], [0, 4, 6, 6, 4])
        self.assertEqual(rate(128, 64), 64 * 65)
        # maximum near k=(N+1)/2, value floor((N+1)^2/4)
        for n in range(1, 21):
            self.assertEqual(max(rate(n, k) for k in range(n + 1)),
                             (n + 1) ** 2 // 4)

    def test_mean_wait_closed_form(self):
        for n in range(1, 15):
            self.assertEqual(mean_wait_full_inversion(n),
                             2 * harmonic(n) / (n + 1))

    def test_var_wait_positive_decreasing(self):
        vals = [var_wait_full_inversion(n) for n in range(2, 10)]
        self.assertTrue(all(v > 0 for v in vals))
        self.assertTrue(all(vals[i] > vals[i + 1]
                            for i in range(len(vals) - 1)))

    def test_binomial_populations(self):
        pops = binomial_populations(6, Fraction(1, 4))
        self.assertEqual(sum(pops), 1)
        self.assertEqual(pops[0], Fraction(3, 4) ** 6)
        mk, mk2, lam = intensity_moments(6, Fraction(1, 4))
        self.assertEqual(mk, Fraction(3, 2))
        self.assertEqual(mk2 - mk * mk, 6 * Fraction(1, 4) * Fraction(3, 4))
        # <lambda> = <k(N+1-k)> = (N+1)<k> - <k^2>
        self.assertEqual(lam, 7 * mk - mk2)

    def test_slowest_sector_rates(self):
        for n in range(3, 13):
            s = slowest_sector_rates(n)
            self.assertEqual(s[0], n)          # slowest excited population
            self.assertEqual(s[1], Fraction(n, 2))
            self.assertEqual(s[2], n - 1)      # one unit slower than s[0]

    def test_pair_state_t0_boundary(self):
        for p in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
            coh = pair_state_t0(p, coherent=True)
            rnd = pair_state_t0(p, coherent=False)
            self.assertEqual(coh["P_ee"] + 2 * coh["P_eg"] + coh["P_gg"], 1)
            # phase-randomised twin sits exactly on the boundary
            self.assertEqual(rnd["w"] ** 2, rnd["P_ee"] * rnd["P_gg"])
            self.assertEqual(rnd["u"], 0)
            self.assertEqual(coh["u"], coh["w"])

    def test_n2_components(self):
        p = Fraction(3, 4)
        comp = n2_components(p)
        for t in (0.0, 0.3, 1.7):
            x = exp(-t)
            p2 = sum(float(c) * x ** a * t ** b for c, a, b in comp["P2"])
            p1 = sum(float(c) * x ** a * t ** b for c, a, b in comp["P1"])
            rho20 = sum(float(c) * x ** a * t ** b
                        for c, a, b in comp["rho20"])
            self.assertAlmostEqual(p2, 0.5625 * x * x, places=12)
            self.assertAlmostEqual(rho20, 0.1875 * x, places=12)
            self.assertGreaterEqual(1.0 - p2 - p1, -1e-12)


class TestNumeric(unittest.TestCase):
    def test_pair_matrix_t0_product(self):
        for n, p in ((4, 0.25), (6, 0.5), (5, 0.75)):
            _, sectors = next(iter(integrate(n, p, 0.0, 0.01)))
            rho = pair_matrix(n, sectors)
            self.assertAlmostEqual(sum(rho[i][i] for i in range(4)), 1.0,
                                   places=10)
            self.assertAlmostEqual(rho[0][0], p * p, places=10)
            self.assertAlmostEqual(rho[3][3], (1 - p) ** 2, places=10)
            self.assertAlmostEqual(rho[0][3], p * (1 - p), places=10)
            self.assertAlmostEqual(rho[1][2], p * (1 - p), places=10)
            self.assertAlmostEqual(rho[0][1], p * sqrt(p * (1 - p)),
                                   places=10)
            neg, _ = negativity(n, sectors)
            self.assertLess(neg, 1e-9)

    def test_phase_randomised_never_entangled(self):
        for p in (0.25, 0.5, 0.75):
            series = scan(4, p, 2.0, 0.002, eta=0.0)
            self.assertLess(max(neg for _, neg, _ in series), 1e-9)

    def test_onset_regimes(self):
        # below / at equator: immediate; above: separable interval
        self.assertLess(onset_time(4, 0.25, t_max=1.0, dt=0.001), 0.01)
        self.assertLess(onset_time(4, 0.5, t_max=1.0, dt=0.001), 0.01)
        onset = onset_time(4, 0.75, t_max=4.0, dt=0.002)
        self.assertGreater(onset, 1.0)
        self.assertLess(onset, 2.5)

    def test_short_time_slopes(self):
        import math
        for p, expect in ((0.25, 1.0), (0.5, 2.0)):
            series = scan(6, p, 0.02, 0.0002)
            pts = [(t, neg) for t, neg, _ in series if t > 0 and neg > 1e-13]
            (t1, n1), (t2, n2) = pts[2], pts[20]
            slope = math.log(n2 / n1) / math.log(t2 / t1)
            self.assertAlmostEqual(slope, expect, delta=0.05)

    def test_peak_scaling_roughly_inverse_n(self):
        peaks = {}
        for n in (4, 16, 64):
            _, peaks[n] = peak_negativity(n, 0.5)
        self.assertGreater(peaks[4], peaks[16])
        self.assertGreater(peaks[16], peaks[64])
        # N * peak grows toward a constant ~0.12
        self.assertLess(4 * peaks[4], 16 * peaks[16])
        self.assertLess(16 * peaks[16], 64 * peaks[64])
        self.assertLess(64 * peaks[64], 0.13)

    def test_late_time_entangled(self):
        # every pair entangled at sufficiently late finite times
        series = scan(4, 0.75, 6.0, 0.005)
        late = [neg for t, neg, _ in series if t > 3.0]
        self.assertTrue(all(neg > 0 for neg in late))

    def test_populations_conserved_and_decay(self):
        last = None
        for t, sectors in integrate(6, 0.75, 3.0, 0.002):
            self.assertAlmostEqual(sum(sectors[0]), 1.0, places=8)
            last = sectors
        self.assertGreater(last[0][0], 0.99)  # mostly ground state


if __name__ == "__main__":
    unittest.main()
