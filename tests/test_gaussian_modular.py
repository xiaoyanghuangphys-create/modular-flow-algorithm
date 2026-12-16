"""Run from repository root with python -m unittest discover -s tests -v."""
import unittest

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh, expm

from src.gaussian_modular import Patch, covariance, interval_stats


def annihilators(n):
    lower = np.array([[0., 1.], [0., 0.]])
    parity = np.diag([1., -1.])
    result = []
    for j in range(n):
        op = np.array([[1.]])
        for s in range(n):
            op = np.kron(op, parity if s < j else lower if s == j else np.eye(2))
        result.append(op)
    return result


def density(g):
    vals, q = eigh(g)
    h = (q*(np.log1p(-vals) - np.log(vals))) @ q.T
    annih = annihilators(len(g))
    total = sum(h[i,j]*(ci.T @ cj) for i,ci in enumerate(annih)
                for j,cj in enumerate(annih))
    rho = expm(-total)
    return rho / np.trace(rho)


def reduced(rho, a, width, c):
    # Trace left and right spectator intervals in the occupation product basis.
    tensor = rho.reshape((2**a,2**width,2**c)*2)
    return np.einsum("ijkilk->jl", tensor)


def flow(rho, t):
    vals, q = eigh(rho)
    return (q*np.exp(1j*t*np.log(vals))) @ q.conj().T


def fock_entropy(rho):
    vals = np.linalg.eigvalsh(rho)
    return -np.sum(vals*np.log(vals))


class ModularChecks(unittest.TestCase):
    def test_fourier_and_infinite_sections(self):
        for u,r in [(0.25,0.1),(1,0),(2,0.01)]:
            k = np.arange(4096)*2*np.pi/4096
            gk = 0.5 - (0.5-r)*np.exp(-2*u*np.cos(k/2)**2)
            g = covariance(30,u,r)
            np.testing.assert_allclose(g[:,0], np.fft.ifft(gk)[:30], atol=2e-15)
            np.testing.assert_array_equal(g[4:11,4:11], covariance(7,u,r))
            np.testing.assert_array_equal(g, g.T)
            vals = np.linalg.eigvalsh(g)
            self.assertGreater(vals[0], 0)
            self.assertLess(vals[-1], 1)

    def test_fock_trace_and_patch(self):
        for a,b,c,u,r in [(1,1,1,1,0),(2,2,2,1,0.01),(2,1,3,0.25,0)]:
            n = a+b+c
            g = covariance(n,u,r)
            rho = density(g)
            self.assertAlmostEqual(np.trace(rho), 1)
            annih = annihilators(n)
            for i in range(n):
                for j in range(n):
                    self.assertAlmostEqual(np.trace(rho @ annih[j].T @ annih[i]),g[i,j])
            ab = reduced(rho,0,a+b,c)
            bc = reduced(rho,a,b+c,0)
            rb = reduced(rho,a,b,c)
            for red,m in [(ab,a+b),(bc,b+c),(rb,b)]:
                np.testing.assert_allclose(red,density(covariance(m,u,r)),atol=2e-14)
                self.assertAlmostEqual(fock_entropy(red),interval_stats(m,u,r)[0])
            model = Patch(a,b,c,u,r)
            eta = fock_entropy(ab)+fock_entropy(bc)-fock_entropy(rb)-fock_entropy(rho)
            self.assertAlmostEqual(eta,model.eta)
            self.assertGreaterEqual(model.eta,-model.eta_floor)
            self.assertAlmostEqual(model.defect_mean,-eta)
            for t in [-0.4, 0.07, 1.3, 5]:
                left = np.kron(flow(ab,t),np.eye(2**c))
                middle = np.kron(np.kron(np.eye(2**a),flow(rb,-t)),np.eye(2**c))
                right = np.kron(np.eye(2**a),flow(bc,t))
                diff = flow(rho,t) - left @ middle @ right
                exact = np.sqrt(np.trace(diff.conj().T @ diff @ rho).real)
                reverse = flow(rho,t) - right @ middle @ left
                exact_reverse = np.sqrt(np.trace(reverse.conj().T @ reverse @ rho).real)
                self.assertAlmostEqual(exact_reverse,exact,places=12)
                value = model.evaluate(t)["error"]
                self.assertAlmostEqual(value,exact,places=12)
                self.assertTrue(0 <= value <= 2)
                rot = model.abc.increment(t) + np.eye(n)
                np.testing.assert_allclose(rot @ rot.conj().T, np.eye(n),atol=4e-14)

    def test_three_site_candidate_bound(self):
        t = 0.05
        rho = density(covariance(3, 1, 0.1))
        ab, bc = reduced(rho, 0, 2, 1), reduced(rho, 1, 2, 0)
        b = reduced(rho, 1, 1, 1)
        eta = fock_entropy(ab) + fock_entropy(bc) - fock_entropy(b) - fock_entropy(rho)
        patch = (np.kron(flow(ab, t), np.eye(2))
                 @ np.kron(np.eye(2), np.kron(flow(b, -t), np.eye(2)))
                 @ np.kron(np.eye(2), flow(bc, t)))
        delta = flow(rho, t) - patch
        error = np.sqrt(np.trace(delta.conj().T @ delta @ rho).real)
        candidate = np.sinh(np.pi*t) / np.pi * np.sqrt(eta)
        self.assertAlmostEqual(error, 0.004140753092881451, places=13)
        self.assertGreater(error / candidate, 1.34)

    def test_periodic_channel_normalization(self):
        # This finite periodic ring validates the channel only. Benchmark crops
        # use principal sections of the infinite symbol.
        n, u, r = 4, 0.7, 0.13
        ops = annihilators(n)
        jumps = [(ops[j]+ops[(j+1)%n])/np.sqrt(2) for j in range(n)]
        shape = ops[0].shape
        def generator(_, flat):
            rho = flat.reshape(shape)
            return sum((s @ rho @ s.T + s.T @ rho @ s - rho) / 2
                       for s in jumps).ravel()
        initial = np.array([1.])
        for _ in range(n):
            initial = np.kron(initial,[1-r,r])
        solve = solve_ivp(generator,(0,u),np.diag(initial).ravel(),method="DOP853",
                          atol=1e-13,rtol=1e-12,t_eval=[u])
        self.assertTrue(solve.success)
        k = 2*np.pi*np.arange(n)/n
        vals = 0.5 - (0.5-r)*np.exp(-u*(1+np.cos(k)))
        col = np.fft.ifft(vals).real
        g = col[(np.arange(n)[:,None]-np.arange(n))%n]
        np.testing.assert_allclose(solve.y[:,-1].reshape(shape),density(g),atol=3e-13)

    def test_product_and_tangent(self):
        for u,r in [(0,0.2),(2,0.5)]:
            p = Patch(2,3,1,u,r)
            self.assertLessEqual(abs(p.eta),p.eta_floor)
            self.assertLess(p.slope,1e-13)
            self.assertLess(p.evaluate(0.8)["error"],1e-13)
        for r in [0, 0.01]:
            p = Patch(4,8,3,1,r)
            self.assertEqual(p.evaluate(0)["error"],0)
            self.assertAlmostEqual(p.slope,p.evaluate(1e-6)["error"]/1e-6,places=10)


if __name__ == "__main__":
    unittest.main()
