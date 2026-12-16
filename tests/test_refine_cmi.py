"""Compare the bounded search with exhaustive integer schedules."""
import math
import unittest

from scripts.refine_cmi import best_steps, optimize, spatial
from scripts.resource_scan import Scan
from scripts.extend_dark import extend
from src.resource_cost import total
from src.modular_schedule import schedule


class RefineCMI(unittest.TestCase):
    def test_step_search_matches_brute_force(self):
        eps = .001
        for n, ell, T, ratio in [(65, 8, 65, .15), (33, 8, 1, .9999),
                                  (241, 60, 241, .885), (77, 6, 1, .001),
                                  (41, 7, 41, 0.)]:
            sizes = schedule(n, ell).sizes
            scale = eps*ratio/T
            winner = best_steps(sizes, T, eps, scale)
            hi = winner["excluded_from"]
            self.assertLess(hi, 50000)
            feasible = []
            for m in range(1, hi+2):
                x = math.pi*T/m
                if x > 700:
                    continue
                residual = eps - scale*m*math.sinh(x)/math.pi
                if residual > 0:
                    feasible.append((total(sizes,T,m,residual)[0], m))
            y, m = min(feasible)
            self.assertEqual(m, winner["m"])
            self.assertEqual(feasible[0][1], winner["first_feasible"])
            self.assertAlmostEqual(y, winner["log10_cost"], places=10)
            self.assertGreater(total(sizes,T,hi,eps-T*scale)[0], y)

    def test_asymptote_and_extreme_steps(self):
        self.assertIsNone(best_steps((4, 4), 100, .001, 1.e-5))
        self.assertGreaterEqual(spatial(1.e-160, 3200, 1), 1.)
        self.assertAlmostEqual(spatial(.05, 1, 10**12), .05)
        self.assertEqual(spatial(.05, 0, 1), 0.)
        with self.assertRaises(ValueError):
            best_steps((2,2), 1, .01, float("nan"))

    def test_every_width_near_transition(self):
        scan = Scan(.1, 69, None)
        for n, outcome in ((68, "infeasible"), (69, "win")):
            row = next(optimize(n, .1, [n], scan))
            self.assertEqual(row['widths'], (n-1)//4)
            self.assertEqual(row["status"], outcome)
            if outcome == "win":
                self.assertEqual(row["ell"], 17)
                self.assertEqual(row["m"], 339)
                self.assertAlmostEqual(row["spatial"]+row['M']*row["m"]*row['delta'], .001)

    def test_dark_extension(self):
        row = extend(64, check=True)
        self.assertEqual(row["status"], "infeasible")
        self.assertIsNone(row["log10_cost"])
        self.assertTrue(row["resolved"])
        self.assertLess(row["full_error"], row["spatial"])
        self.assertAlmostEqual(row["spatial"], .047314990647, places=10)
