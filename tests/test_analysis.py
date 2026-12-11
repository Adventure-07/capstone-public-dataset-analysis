import math
import unittest

from analyze_gse10072 import (
    benjamini_hochberg,
    paired_t_test,
    student_t_two_sided_p,
    welch_t_test,
)


class TestStats(unittest.TestCase):
    def test_student_t_two_sided_p_known_values(self) -> None:
        # At df=10, |t| = 2.2281 corresponds to two-sided alpha = 0.05
        p_05 = student_t_two_sided_p(2.22813885, 10.0)
        self.assertAlmostEqual(p_05, 0.05, places=4)

        # t = 0 gives p = 1.0
        self.assertAlmostEqual(student_t_two_sided_p(0.0, 25.0), 1.0, places=6)

        # Symmetry
        self.assertAlmostEqual(
            student_t_two_sided_p(-3.5, 15.0),
            student_t_two_sided_p(3.5, 15.0),
            places=10,
        )

    def test_welch_t_test_and_paired_t_test(self) -> None:
        xs = [10.2, 10.8, 10.5, 11.0, 10.4]
        ys = [7.1, 7.4, 7.2, 7.0, 7.3]
        mx, my, t_stat, df, p_val = welch_t_test(xs, ys)
        self.assertGreater(mx, my)
        self.assertGreater(t_stat, 10.0)
        self.assertGreater(df, 4.0)
        self.assertLess(p_val, 1e-4)

        diffs = [x - y for x, y in zip(xs, ys)]
        mean_d, pt, pdf, pp = paired_t_test(diffs)
        self.assertAlmostEqual(mean_d, mx - my, places=6)
        self.assertEqual(pdf, 4.0)
        self.assertGreater(pt, 10.0)
        self.assertLess(pp, 1e-3)

    def test_benjamini_hochberg_stepup_and_order(self) -> None:
        pvals = [0.04, 0.001, 0.02, 0.80]
        qvals = benjamini_hochberg(pvals)
        # Sorted p: [0.001 (r1), 0.02 (r2), 0.04 (r3), 0.80 (r4)]
        # Raw BH:   [0.004, 0.04, 0.0533..., 0.80]
        self.assertAlmostEqual(qvals[1], 0.004, places=6)
        self.assertAlmostEqual(qvals[2], 0.04, places=6)
        self.assertAlmostEqual(qvals[0], 0.04 * 4 / 3, places=6)
        self.assertAlmostEqual(qvals[3], 0.80, places=6)

        # Monotonicity clamp when a higher rank has smaller raw p*m/rank
        monotone = benjamini_hochberg([0.009, 0.01])
        self.assertEqual(monotone, [0.01, 0.01])


if __name__ == "__main__":
    unittest.main()
