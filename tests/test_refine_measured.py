"""Check the near-threshold empirical scan without reading archived winners."""

import unittest

from scripts.refine_measured import (Discard, EPS, Scan, check, counts, select,
                                     solve, width_scan)
from scripts.resource_scan import steps
from src.modular_schedule import schedule


class RefinedMeasuredTests(unittest.TestCase):
    def test_coverage_and_neighbor_refinement(self):
        for T in [1, 16, 53, 177, 192]:
            self.assertIn(T, counts(T))
            self.assertTrue(set(steps(T)) <= set(counts(T)))
        scan = Scan(.1, 53, Discard())
        with self.assertRaises(ValueError):
            width_scan(scan, 52, 52, 13)  # fallback
        grid = width_scan(scan, 53, 53, 13)
        ms = [row[1] for row in grid]
        self.assertEqual(len(ms), len(set(ms)))
        chosen = select(.1, 53, 53, grid)
        self.assertEqual(chosen['status'], 'win')
        self.assertNotIn(chosen['m'], counts(53))
        for j in (-1, 1):
            self.assertIn(chosen['m']+j, ms)
        self.assertAlmostEqual(chosen['log10_ratio'], -.81175838, places=5)
        self.assertLess(check(chosen)['error'], chosen['spatial'])

    def test_loss_next_to_win(self):
        scan = Scan(.1, 33, Discard())
        for n, expected, width in [(32, 'loss', 7), (33, 'win', 8)]:
            row, records = solve(scan, n, 1)
            self.assertEqual([x['ell'] for x in records], list(range(1, width+1)))
            self.assertEqual(sum(x['searched'] for x in records), row['searched'])
            self.assertEqual(row['status'], expected)
            self.assertEqual(row['ell'], width)
            self.assertEqual(row['max_block'], max(schedule(n, width).sizes))
            self.assertAlmostEqual(row['spatial']+row['spatial_floor']
                                   + row['m']*row['M']*row['delta_min'], EPS)

    def test_unresolved_and_early_rejection(self):
        class Simulated:
            r = .01

            def evaluate(self, plan, times, limits):
                # An unresolved term and a tiny resolved partial sum.
                return {time: (0., 1e-9, len(plan.patches), 1) for time in times}

        picked, _ = solve(Simulated(), 16, 1)
        self.assertEqual(picked['status'], 'unresolved')
        self.assertEqual(picked['eligible'], 0)
        scan = Scan(.01, 16, Discard())
        grid = width_scan(scan, 16, 1, 1)
        self.assertTrue(all(row[4] == 'rejected_partial' and row[2] > EPS
                            for row in grid))


if __name__ == '__main__':
    unittest.main()
