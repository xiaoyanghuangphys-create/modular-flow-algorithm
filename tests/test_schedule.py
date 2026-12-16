"""Three-layer geometry, direct purification error, and real Givens compiler."""
import unittest

import numpy as np

from src.gaussian_modular import Marginal, Patch, covariance
from src.modular_schedule import circuit_error, gate_counts, givens_angles, patch_errors, schedule
from tests.test_gaussian_modular import density, flow, reduced


def fock_circuit_error(plan, total_time, steps, u, r):
    n = plan.n
    rho = density(covariance(n,u,r))
    step = np.eye(2**n, dtype=complex)
    for layer in plan.layers:
        for block in layer:
            left = block.start
            right = n-left-block.size
            marginal = reduced(rho,left,block.size,right)
            gate = flow(marginal,total_time/steps*block.sign)
            step = np.kron(np.eye(2**left),np.kron(gate,np.eye(2**right))) @ step
    diff = np.linalg.matrix_power(step,steps)-flow(rho,total_time)
    return float(np.sqrt(np.trace(diff.conj().T @ diff @ rho).real))


class ScheduleChecks(unittest.TestCase):
    def test_geometry(self):
        p = schedule(65,8)
        self.assertEqual(p.slabs,(22,22,21))
        self.assertEqual(p.sizes,(16,16,8,8,8,8,22,22,21))
        self.assertEqual(p.patches,((14,8,43,False),(8,8,35,True),
                                    (14,8,21,False),(8,8,13,True)))
        for n in range(1,81):
            for ell in range(1,21):
                plan = schedule(n,ell)
                self.assertEqual(sum(plan.slabs),n)
                self.assertEqual(len(plan.patches),2*(plan.k-1))
                self.assertEqual(len(plan.sizes),4*plan.k-3)
                for layer in plan.layers:
                    last = 0
                    for block in layer:
                        self.assertGreaterEqual(block.start,last)
                        last = block.start+block.size
                        self.assertLessEqual(last,n)

    def test_gaussian_vs_fock(self):
        for r in [0,0.01]:
            for n,ell,t,m in [(5,1,0.2,1),(6,1,-0.9,3),(6,2,0.5,2)]:
                p = schedule(n,ell)
                ref = fock_circuit_error(p,t,m,1,r)
                measured = circuit_error(p,t,m,1,r)
                self.assertAlmostEqual(ref,measured['error'],places=12)
                local = patch_errors(p,t/m,1,r)
                self.assertLessEqual(ref,m*sum(row['error'] for row in local)+1e-12)

    def test_limits_and_single_cut(self):
        self.assertAlmostEqual(Patch(8,8,8,1,.01).evaluate(.2)['error'],
                               .00272477113,places=10)
        p = schedule(17,1)
        self.assertLess(circuit_error(p,.3,3,0,.1)['error'],1e-13)
        self.assertEqual(circuit_error(p,0,5,1,.01)['error'],0)
        self.assertEqual(circuit_error(schedule(4,1),1,4,1,0)['error'],0)

    def test_nearest_neighbor_compiler(self):
        marginal = Marginal(7,1,.01)
        angles = givens_angles(marginal.q)
        counts = gate_counts((7,),1,1e-3)
        self.assertEqual(len(angles)*2,counts['givens'])
        elimination = np.eye(7)
        for i,angle in angles:
            cs, sn = np.cos(angle), np.sin(angle)
            elimination[i:i+2] = np.array([[cs,sn],[-sn,cs]]) @ elimination[i:i+2]
        phases = np.exp(-.2j*marginal.h)
        actual = elimination.T @ np.diag(phases) @ elimination
        np.testing.assert_allclose(actual,np.eye(7)+marginal.increment(.2),atol=3e-15)
        self.assertEqual(counts['total_rotations'],50)
