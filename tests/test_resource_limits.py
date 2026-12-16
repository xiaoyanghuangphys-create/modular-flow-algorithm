"""Analytical zero-error cases and numerical-resolution boundaries."""
from collections import defaultdict
import math
import unittest

import numpy as np

from scripts.optimize_resources import bound_candidates, choose
from scripts.resource_scan import Scan, cmi_scale, steps, theorem_cost, widths
from scripts.validate_schedule import cmi_tree_budget
from src.modular_schedule import circuit_error, schedule


class ResourceLimits(unittest.TestCase):
    def test_exact_product_spatial_budgets(self):
        plan = schedule(17, 2)
        self.assertEqual(cmi_scale(0., 3, 9), 0.)
        self.assertIn(63, widths(256, .5, 1))
        for u, r in [(0., .1), (1., .5)]:
            scan = Scan(r, plan.n, None, u=u)
            scales, residual = scan.scales(plan)
            self.assertEqual(residual, 0.)
            self.assertEqual(theorem_cost(scales, 1024), 0.)
            self.assertEqual(cmi_tree_budget(plan, 1., r, u), (0., 0.))
            measured = scan.evaluate(plan, [.5], {.5: .001})
            self.assertEqual(measured[.5], [0., 0., len(plan.patches), 0])
            self.assertLess(circuit_error(plan, 1., 2, u, r)['error'], 1.e-12)
            grid = bound_candidates(plan.n, 1., [(plan.ell, 0.)], defaultdict(set))
            row = choose(plan.n, 1., r, .001, 1, 'cmi', 'residual', 1., grid)
            self.assertEqual(row['spatial'], 0.)
            self.assertEqual(row['implementation'], .001)
            # The prescribed oracle algorithm still implements modular phases.
            self.assertTrue(math.isfinite(row['log10_cost']))
            self.assertGreater(row['native_rotations'], 0)

    def test_zero_time_is_empty(self):
        n, r = 65, .01
        plan = schedule(n, 8)
        scan = Scan(r, n, None)
        self.assertEqual(steps(0.), [1])
        self.assertEqual(scan.evaluate(plan, [0.], {0.: 0.})[0.],
                         [0., 0., len(plan.patches), 0])
        self.assertEqual(cmi_tree_budget(plan, 0., r), (0., 0.))
        grid = bound_candidates(n, 0., [(8, .1)], defaultdict(set))
        for budget in ('global', 'empirical', 'cmi'):
            row = choose(n, 0., r, .001, 1, budget, 'residual', 1., grid)
            self.assertEqual(row['status'], 'identity')
            self.assertEqual(row['log10_cost'], -math.inf)
            self.assertIsNone(row['log10_ratio'])
            for key in ('m', 'M', 'J', 'native_rotations', 'global_rotations'):
                self.assertEqual(row[key], 0)

    def test_underflow_is_not_an_exact_zero(self):
        scan = Scan(.01, 17, None)
        scan.curves = [np.zeros(17), np.zeros(17)]
        with self.assertRaises(ArithmeticError):
            scan.scales(schedule(17, 2))
        for invalid in (-1., float('nan'), float('inf')):
            with self.assertRaises(ArithmeticError):
                cmi_scale(invalid, 1, 1)

    def test_large_time_finite_bound_and_one_slab(self):
        plan = schedule(65, 8)
        self.assertEqual(cmi_tree_budget(plan, 1024, .01)[0], 2.*len(plan.patches))
        self.assertEqual(cmi_tree_budget(schedule(64, 16), 1024, .01), (0., 0.))


if __name__ == '__main__':
    unittest.main()
