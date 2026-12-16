"""Infinite-chain interval covariances and phase-sensitive modular patching."""
import math
from functools import lru_cache

import numpy as np
from scipy.linalg import eigh, eigvalsh, svdvals, toeplitz
from scipy.special import ive, xlog1py, xlogy


def covariance(n, u, r):
    """G_ij = <c_j^dagger c_i>. The returned matrix is a principal section."""
    if n < 1 or u < 0 or not 0 <= r <= 0.5:
        raise ValueError("require positive interval, u >= 0, and 0 <= r <= 1/2")
    orders = np.arange(n)
    column = -(0.5 - r) * (-1.)**orders * ive(orders, u)
    column[0] += 0.5
    return toeplitz(column)


def entropy(values):
    terms = -xlogy(values, values) - xlog1py(1 - values, -values)
    return math.fsum(terms)


def _check_spectrum(values):
    if not (0 < values[0] and values[-1] < 1):
        raise ValueError("finite marginal spectrum outside faithful range")


@lru_cache(maxsize=8192)
def interval_stats(n, u, r):
    values = eigvalsh(covariance(n, u, r), driver="evd")
    _check_spectrum(values)
    return entropy(values), values[0]


def _cmi_stats(stats, length):
    ab, bc, b, abc = stats
    eta = math.fsum([ab[0], bc[0], -b[0], -abc[0]])
    lowest = min(x[1] for x in stats)
    # Diagnostic double-precision guard, checked against independent quadrature.
    floor = 16 * np.finfo(float).eps * length * (1 - math.log(lowest))
    return eta, floor, lowest


def cmi(a, ell, c, u, r):
    sizes = (a+ell, ell+c, ell, a+ell+c)
    return _cmi_stats([interval_stats(n, u, r) for n in sizes], sizes[-1])


class Marginal:
    def __init__(self, n, u, r, covariance_factory=covariance):
        self.values, self.q = eigh(covariance_factory(n, u, r), driver="evd")
        _check_spectrum(self.values)
        self.h = np.log1p(-self.values) - np.log(self.values)
        self.h_site = (self.q * self.h) @ self.q.T
        self.log_norm = math.fsum(np.log1p(-self.values))
        self.entropy = entropy(self.values)

    def increment(self, t):
        """Compute exp(-it h)-I without subtracting identities."""
        return (self.q * np.expm1(-1j * t * self.h)) @ self.q.T


class Patch:
    """Reuse a geometry's eigensystems across modular times. Rightmost acts first."""
    def __init__(self, a, ell, c, u, r, covariance_factory=covariance):
        if min(a, ell, c) < 1:
            raise ValueError("all three intervals must be nonempty")
        self.a, self.ell, self.c = a, ell, c
        self.length = a+ell+c
        sizes = [a+ell, ell+c, ell, self.length]
        regions = {n: Marginal(n, u, r, covariance_factory) for n in set(sizes)}
        self.ab, self.bc, self.b, self.abc = [regions[n] for n in sizes]
        self.eta, self.eta_floor, self.min_occupation = _cmi_stats(
            [(regions[n].entropy, regions[n].values[0]) for n in sizes], self.length)
        self.phase_rate = math.fsum([self.ab.log_norm, self.bc.log_norm,
                                     -self.b.log_norm, -self.abc.log_norm])
        defect = self.abc.h_site.copy()
        defect[:a+ell, :a+ell] -= self.ab.h_site
        defect[a:, a:] -= self.bc.h_site
        defect[a:a+ell, a:a+ell] += self.b.h_site
        d = self.abc.q.T @ defect @ self.abc.q
        g = self.abc.values
        self.defect_mean = math.fsum([self.phase_rate, *list(g * np.diag(d))])
        variance_amplitude = np.sqrt(1-g)[:, None] * d * np.sqrt(g)
        self.slope = np.hypot(np.linalg.norm(variance_amplitude), self.defect_mean)

    def relative_increment(self, t):
        """W-I in the full marginal's occupation eigenbasis."""
        a, end = self.a, self.a+self.ell
        delta = np.zeros((self.length, self.length), complex)
        delta[a:, a:] = self.bc.increment(t)
        # If P=I+delta, (I+D)P-I = delta + D delta + D.
        for block, increment in [(slice(a,end), self.b.increment(-t)),
                                 (slice(0,end), self.ab.increment(t))]:
            delta[block, :] += increment @ delta[block, :]
            delta[block, block] += increment
        q = self.abc.q
        delta = q.T @ delta @ q
        delta *= np.exp(1j*t*self.abc.h)[:, None]
        delta.flat[::self.length+1] += np.expm1(1j*t*self.abc.h)
        return delta

    def evaluate(self, t):
        delta = self.relative_increment(t)
        overlap = gaussian_overlap_error(delta, self.abc.values, t*self.phase_rate)
        eps = np.finfo(float).eps
        floor = 32*eps*abs(t)*(self.length*(1+max(abs(self.abc.h)))
                                + np.sqrt(self.length)/self.min_occupation)
        return dict(**overlap, error_floor=float(floor))


def gaussian_overlap_error(delta, g, phase_offset):
    """Full error from W-I in the occupation basis and its scalar phase."""
    root = np.sqrt(g)
    occupied = root[:,None] * delta * root
    occupied.flat[::len(g)+1] += 1
    sign, direct_log_abs = np.linalg.slogdet(occupied)
    phase = math.remainder(phase_offset + np.angle(sign), 2*math.pi)
    # Rotate the doubled-space purification into its occupied/empty basis.
    leakage = np.sqrt(1-g)[:,None] * delta * root
    squared_norm = np.vdot(leakage, leakage).real
    if squared_norm < 1e-12:
        # Relative truncation <= squared_norm/(2*(1-squared_norm)).
        log_abs = -0.5 * squared_norm
    elif squared_norm < 0.05:
        singular = svdvals(leakage)
        log_abs = 0.5 * np.sum(np.log1p(-singular**2))
    else:
        # Here 1-|det| >= 1-exp(-0.025) so direct evaluation is resolved.
        log_abs = direct_log_abs
    modulus = np.exp(log_abs)
    error = np.sqrt(-2*np.expm1(log_abs) + 4*modulus*np.sin(phase/2)**2)
    return dict(error=float(error), phase=float(phase), log_abs=float(log_abs))
