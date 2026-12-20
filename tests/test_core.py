import os, sys, unittest
from fractions import Fraction as F
from math import ceil, floor

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from wbinom_lab.core import (  # noqa: E402
    a_k, bounds, cf_head, g, h, identity_lemma53, in_interval_k, k_of,
    lemma22_lower, lemma51_hypotheses, lemma51_upper, m1_m2, omega_k,
    periodic_e, r0, r0_bruteforce, r0_decimal, r0_irrational_bounds,
    ratio, row, s_stat, sqrt_bounds, t_ratio,
)

OMEGAS = [F(101, 100), F(11, 10), F(5, 4), F(3, 2), F(5, 3), F(7, 4),
          F(2), F(5, 2), F(3), F(4), F(10), F(100)]


class TestWbinom(unittest.TestCase):
    def test_row(self):
        c, s = row(10)
        self.assertEqual(c, [1, 10, 45, 120, 210, 252, 210, 120, 45, 10, 1])
        self.assertEqual(s[-1], 1024)
        self.assertEqual(s[2], 56)

    def test_g_endpoints(self):
        for w in OMEGAS:
            self.assertEqual(g(w, 17, 0), 1)
            self.assertEqual(g(w, 17, 17), (F(2, 1) / w) ** 17)

    def test_r0_two_oracles(self):
        for w in OMEGAS:
            for m in range(61):
                self.assertEqual(r0(w, m), r0_bruteforce(w, m))

    def test_theorem11_grid(self):
        for w in OMEGAS:
            for m in range(201):
                lo, up = bounds(w, m)
                self.assertLessEqual(lo, r0(w, m))
                self.assertLessEqual(r0(w, m), up)

    def test_k_values(self):
        self.assertEqual([k_of(w) for w in OMEGAS],
                         [-200, -20, -8, -4, -3, -2, -2, 0, 0, 2, 8, 98])

    def test_corollary62(self):
        for num in range(174, 301, 7):  # omega > sqrt(3)
            w = F(num, 100)
            for m in range(151):
                self.assertIn(r0(w, m) - bounds(w, m)[0], (0, 1))

    def test_gap_two_below_sqrt3(self):
        self.assertTrue(any(r0(F(3, 2), m) - bounds(F(3, 2), m)[0] == 2
                            for m in range(101)))
        self.assertTrue(all(r0(F(5, 3), m) - bounds(F(5, 3), m)[0] <= 1
                            for m in range(201)))

    def test_integer_omega_formula(self):
        for w in [3, 4, 5, 10]:
            for m in range(151):
                self.assertEqual(r0(F(w), m), floor(F(m + 2, w + 1)))

    def test_omega2_formula(self):
        exc = [m for m in range(151) if r0(F(2), m) != m // 3 + 1]
        self.assertEqual(exc, [0, 3, 6, 9, 12])

    def test_omega32_claim(self):
        for m in range(213, 700):
            self.assertEqual(r0(F(3, 2), m), (2 * m + 11) // 5)
        self.assertNotEqual(r0(F(3, 2), 212), (2 * 212 + 11) // 5)

    def test_h_decreasing_endpoints(self):
        for m in range(1, 41):
            hs = [h(m, r) for r in range(1, m + 1)]
            self.assertTrue(all(hs[i] > hs[i + 1] for i in range(m - 1)))
            self.assertEqual(hs[0], m)
            self.assertEqual(hs[-1], F(1, 2 ** m - 1))

    def test_t_decreasing(self):
        for m in range(2, 41):
            ts = [t_ratio(m, r) for r in range(m)]
            self.assertTrue(all(ts[i] > ts[i + 1] for i in range(m - 1)))
            for r in range(m):
                self.assertEqual(ts[r], 1 + h(m, r + 1))

    def test_unimodal_logconcave(self):
        for w in [F(11, 10), F(3, 2), F(2), F(7, 2)]:
            for m in range(31):
                gs = [g(w, m, r) for r in range(m + 1)]
                r = r0(w, m)
                self.assertTrue(all(gs[i] < gs[i + 1] for i in range(max(0, r - 1))))
                self.assertTrue(all(gs[i] > gs[i + 1] for i in range(r, m)))
                self.assertTrue(all(gs[i] ** 2 >= gs[i - 1] * gs[i + 1]
                                    for i in range(1, m)))

    def test_interval_partition(self):
        for den in range(1, 16):
            for num in range(den + 1, 61):
                w = F(num, den)
                self.assertTrue(in_interval_k(w, k_of(w)))
                self.assertGreater(a_k(w, k_of(w)), 0)
        self.assertAlmostEqual(omega_k(-2), 3 ** 0.5)
        self.assertAlmostEqual(omega_k(1), 3.0)
        self.assertAlmostEqual(omega_k(-1), 2.0)

    def test_m1_m2_signs_and_remark42(self):
        for w in [F(4), F(10), F(100)]:
            m1, m2 = m1_m2(w)
            self.assertLess(m2, 0)
        self.assertEqual(m1_m2(F(3))[1], 0)
        for q in [1, 2, 3, 5, 10]:
            w = 1 + F(1, q)
            self.assertEqual(k_of(w), -2 * q)
            self.assertEqual(m1_m2(w)[1], 8 * q ** 4 + 6 * q * q - 1)

    def test_cf_identity_and_ordering(self):
        for m, r in [(60, 20), (100, 40), (37, 11)]:
            self.assertEqual(m - 2 * r + cf_head(m, r, r), (m - r) * ratio(m, r))
            hs = {j: cf_head(m, r, j) for j in range(r + 1)}
            self.assertTrue(all(hs[j] < hs[j + 2] for j in range(0, r - 1, 2)))
            self.assertTrue(all(hs[j] > hs[j + 2] for j in range(1, r - 1, 2)))

    def test_lemma22(self):
        for m in range(1, 61):
            for r in range(1, m // 2 + 1):  # r=0 is equality 1=1
                self.assertLess(lemma22_lower(m, r), ratio(m, r))

    def test_lemma51(self):
        checked = 0
        for w in [F(5, 4), F(3, 2), F(2), F(3)]:
            for m in range(81):
                for r in range(m + 1):
                    h1, h2 = lemma51_hypotheses(w, m, r)
                    if h1 and h2:
                        checked += 1
                        self.assertLessEqual(ratio(m, r), lemma51_upper(w, m, r))
        self.assertGreater(checked, 1000)

    def test_lemma53_identity(self):
        for m in range(1, 51):
            for r in range(1, m + 1):
                lhs, rhs = identity_lemma53(m, r)
                self.assertEqual(lhs, rhs)

    def test_s_stat_bound(self):
        for m, r in [(100, 40), (100, 25), (60, 20)]:
            self.assertLess(s_stat(m, r), 1 / h(m, r))
            self.assertLess(2 * s_stat(m, r) - h(m, r), 2 / h(m, r) - h(m, r))

    def test_periodic_e_consecutive(self):
        for p, q in [(3, 2), (5, 3), (2, 1), (3, 1)]:
            vals = {}
            for m in range(600):
                vals[m % (p + q)] = periodic_e(p, q, m)
            ev = sorted(vals.values())
            self.assertEqual(ev, list(range(ev[0], ev[0] + p + q)))

    def test_decimal_matches_exact(self):
        for p, q in [(6, 5), (11, 10), (4, 3)]:
            for m in range(0, 301, 17):
                self.assertEqual(r0_decimal(p, q, m), r0(F(p, q), m))

    def test_irrational_sqrt3(self):
        lo, hi = sqrt_bounds(3)
        for m in range(121):
            a, b = r0_irrational_bounds(lo, hi, m)
            self.assertEqual(a, b)
            self.assertIn(a - floor(F(m + 2, 1) / (hi + 1)), (0, 1))

    def test_monotonicity(self):
        for w in OMEGAS:
            steps = [r0(w, m + 1) - r0(w, m) for m in range(150)]
            self.assertTrue(all(s in (0, 1) for s in steps))
        for m in range(61):
            vals = [r0(F(a, 10), m) for a in range(11, 41)]
            self.assertTrue(all(vals[i] >= vals[i + 1] for i in range(len(vals) - 1)))

    def test_lemma23_edge(self):
        # Lemma 2.3 as stated fails only at the tie (omega, m) = (2, 1)
        # on this grid: r0 = 1 but floor(1/2) + ceil(1/1) - 1 = 0.
        self.assertEqual(r0(F(2), 1), 1)
        self.assertEqual(g(F(2), 1, 0), g(F(2), 1, 1))
        for w in [F(11, 10), F(3, 2), F(5, 2), F(3)]:
            for m in range(121):
                self.assertLessEqual(r0(w, m),
                                     m // 2 + ceil(F(1, 1) / (w - 1)) - 1)

    def test_ties(self):
        self.assertEqual(h(2, 2), F(1, 3))   # omega = 4/3 tie
        self.assertEqual(g(F(4, 3), 2, 1), g(F(4, 3), 2, 2))
        self.assertEqual(r0(F(4, 3), 2), 2)


if __name__ == "__main__":
    unittest.main()
