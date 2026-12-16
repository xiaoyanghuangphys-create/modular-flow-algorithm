"""Balanced interval schedule, actual Gaussian circuit and continuous gate counts."""
from dataclasses import dataclass
from functools import lru_cache
from itertools import accumulate
import math

import numpy as np

from src.gaussian_modular import Marginal, Patch, gaussian_overlap_error


@dataclass(frozen=True)
class Block:
    start: int
    size: int
    sign: int


@dataclass(frozen=True)
class Schedule:
    n: int
    ell: int
    slabs: tuple
    layers: tuple
    patches: tuple

    @property
    def k(self):
        return len(self.slabs)

    @property
    def sizes(self):
        return tuple(block.size for layer in self.layers for block in layer)


@lru_cache(maxsize=2048)
def schedule(n, ell):
    if not isinstance(n, (int, np.integer)) or not isinstance(ell, (int, np.integer)):
        raise TypeError("chain and buffer lengths must be integers")
    if n < 1 or ell < 1:
        raise ValueError("chain and buffer lengths must be positive")
    k = (n + 4*ell - 1) // (4*ell)
    base, extra = divmod(n, k)
    slabs = tuple(base + int(i < extra) for i in range(k))
    ends = tuple(accumulate(slabs, initial=0))
    boundaries = ends[1:-1]
    layers = (tuple(Block(j-ell, 2*ell, 1) for j in boundaries),
              tuple(Block(i, ell, -1) for j in boundaries for i in [j-ell,j]),
              tuple(Block(i, s, 1) for i,s in zip(ends,slabs)))
    patches = []

    def split(lo, hi):
        if hi-lo == 1:
            return
        mid = (lo+hi)//2
        left = ends[mid]-ends[lo]
        right = ends[hi]-ends[mid]
        patches.extend([(left-ell, ell, right, False),
                        (ell, ell, right-ell, True)])
        split(lo, mid)
        split(mid, hi)

    split(0, k)
    return Schedule(n, ell, slabs, layers, tuple(patches))


def patch_errors(plan, tau, u, r):
    """Reflect the real Toeplitz state to evaluate a reversed patch exactly."""
    @lru_cache(maxsize=None)
    def evaluate(a, b, c):
        return Patch(a, b, c, u, r).evaluate(tau)

    return [evaluate(c,b,a) if reverse else evaluate(a,b,c)
            for a,b,c,reverse in plan.patches]


def circuit_error(plan, total_time, steps, u, r):
    """Exact circuit V_step**steps in one-particle arithmetic with all phases."""
    if steps < 1 or not isinstance(steps, (int, np.integer)):
        raise ValueError("steps must be a positive integer")
    if total_time == 0 or plan.k == 1:
        return dict(error=0., phase=0., log_abs=0., floor=0.,
                    unitarity_defect=0., exact_identity=True)
    tau = total_time/steps
    sizes = set(plan.sizes) | {plan.n}
    regions = {size: Marginal(size, u, r) for size in sizes}
    one_step = np.eye(plan.n, dtype=complex)
    phase_rates = [-regions[plan.n].log_norm]
    for layer in plan.layers:
        for block in layer:
            region = regions[block.size]
            sl = slice(block.start, block.start+block.size)
            one_step[sl] += region.increment(tau*block.sign) @ one_step[sl]
            phase_rates.append(block.sign*region.log_norm)
    accumulated = np.linalg.matrix_power(one_step,steps)
    full = regions[plan.n]
    relative = np.exp(1j*total_time*full.h)[:,None]*(full.q.T @ accumulated @ full.q)
    relative.flat[::plan.n+1] -= 1.
    overlap = gaussian_overlap_error(relative, full.values, total_time*math.fsum(phase_rates))
    # Roundoff diagnostic, not a certified error bound. Repeated unitary
    # powering amplifies one-step perturbations by at most steps to first order.
    floor = 64*np.finfo(float).eps*(steps*len(plan.sizes)*plan.n +
        abs(total_time)*(plan.n*(1+max(abs(full.h))) + np.sqrt(plan.n)/full.values[0]))
    unitarity_defect = np.linalg.norm(accumulated.conj().T @ accumulated - np.eye(plan.n))
    return dict(**overlap, floor=float(floor),
                unitarity_defect=float(unitarity_defect), exact_identity=False)


def gate_counts(sizes, steps, tolerance):
    """Worst-case continuous rotations in the real eigensystem compiler.

    One combined scalar-phase rotation on a clean phase-reference qubit.
    tolerance is the remaining absolute Hilbert-space implementation budget.
    """
    if steps < 1 or not sizes or min(sizes) < 1:
        raise ValueError("positive steps and nonempty positive block sizes required")
    givens = steps * sum(s*(s-1) for s in sizes)
    occupations = steps * sum(sizes)
    count = givens + occupations + 1
    return dict(givens=givens, occupation_phases=occupations, scalar_phases=1,
                total_rotations=count, rotation_tolerance=tolerance/count if tolerance>0 else None)


def givens_angles(q):
    """Bottom-up adjacent QR of a real orthogonal matrix.

    The returned chronological eliminations multiply q to a diagonal sign
    matrix. These column signs cancel across any diagonal occupation phases.
    """
    work = np.array(q, dtype=float, copy=True)
    angles = []
    for col in range(len(q)-1):
        for row in range(len(q)-1, col, -1):
            angle = math.atan2(work[row,col], work[row-1,col])
            cosine, sine = math.cos(angle), math.sin(angle)
            above, below = work[row-1,col:].copy(), work[row,col:].copy()
            work[row-1,col:] = cosine*above + sine*below
            work[row,col:] = -sine*above + cosine*below
            angles.append((row-1,angle))
    return angles
