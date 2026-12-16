"""Positive entropy integral for CMI of contiguous scalar Toeplitz marginals."""
import csv
import time
from pathlib import Path

import numpy as np
from scipy.special import ive, roots_legendre
from scipy.linalg import eigvalsh, toeplitz

WIDTHS = [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 40, 48, 64,
          80, 96, 128, 160, 192, 256, 320, 384, 512]


def quadrature(order):
    # s = exp(x). Panels resolve s of order 1/L^2 near the quadratic zero.
    edges = [-56, -30, -20, -14, -10, -7, -4, -1, 2, 6, 12, 24, 48]
    z, w = roots_legendre(order)
    nodes, weights = [], []
    for left, right in zip(edges, edges[1:]):
        half = (right - left) / 2
        s = np.exp((left + right) / 2 + half*z)
        nodes.extend(s)
        weights.extend(s * half * w)
    return np.array(nodes), np.array(weights)


def entropy_curvature(u, r, n, order):
    """Return 2 S(j)-S(j-1)-S(j+1) for indices 1,...,n-1."""
    s, w = quadrature(order)
    g = -(0.5-r) * (-1.)**np.arange(n) * ive(np.arange(n), u)
    g[0] += 0.5
    d2 = np.zeros(n)
    for sign in [1, -1]:
        col = sign*g
        if sign < 0:
            col[0] += 1
        # Levinson recursion on all shifted Toeplitz matrices in parallel.
        innovation = col[0] + s
        coeff = np.zeros((n, len(s)))
        last = np.flatnonzero(col)[-1]  # further Bessels are exactly zero in binary64
        for j in range(1, n):
            start = max(1, j-last)
            cross = col[j] + col[1:j-start+1] @ coeff[start:j][::-1]
            reflection = -cross / innovation
            loss = reflection**2
            if np.any(loss >= 1):
                raise ArithmeticError("nonpositive Toeplitz innovation")
            d2[j] += np.dot(w, -np.log1p(-loss))
            coeff[1:j] += reflection * coeff[1:j][::-1]
            coeff[j] = reflection
            innovation *= 1-loss
    return d2


def cmi(curvature, a, ell, c):
    j = np.arange(ell+1, a+ell+c)
    weights = np.minimum.reduce([j-ell, a+ell+c-j, np.full_like(j, a), np.full_like(j, c)])
    return np.dot(weights, curvature[j])


def main():
    dest = Path(__file__).resolve().parents[1] / "data/newsom_levin/cmi_integral.csv"
    dest.parent.mkdir(parents=True, exist_ok=True)
    fields = 'u r a ell c L eta quad_rel ok min_occupation lam_min_lower precision wall_s spectrum_s'.split()
    with dest.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for u in [1, .25, 2]:
            for r in [0, .01, .0001, .001, .05, .1]:
                start = time.perf_counter()
                curves = [entropy_curvature(u, r, 3*max(WIDTHS), order) for order in [10, 18]]
                elapsed = time.perf_counter()-start
                minima = {}
                for ell in WIDTHS:
                    for a,c in dict.fromkeys([(ell,ell), (1,1), (4,4), (8,8), (2,5)]):
                        if (a,c) != (ell,ell) and (u != 1 or r not in (0,.01)):
                            continue
                        L = a+ell+c
                        low, eta = (cmi(curve,a,ell,c) for curve in curves)
                        quad_rel = abs(low-eta)/eta if eta > 0 else np.nan
                        ok = int(eta > 1e-290 and quad_rel < 1e-6)
                        if L not in minima:
                            when = time.perf_counter()
                            ds = np.arange(L)
                            column = -(.5-r) * (-1.)**ds * ive(ds,u)
                            column[0] += .5
                            smallest = eigvalsh(toeplitz(column),subset_by_index=[0,0])[0]
                            minima[L] = smallest, time.perf_counter()-when
                        smallest, spec_s = minima[L]
                        lower = r + (.5-r)*(-np.expm1(-2*u))*np.sin(np.pi/(2*(L+1)))**2
                        writer.writerow(dict(u=u,r=r,a=a,ell=ell,c=c,L=L,eta=eta,
                                             quad_rel=quad_rel,ok=ok,lam_min_lower=lower,
                                             min_occupation=smallest, precision="float64",
                                             wall_s=elapsed, spectrum_s=spec_s))
                handle.flush()
                print(f"u={u:g} r={r:g} {elapsed:.2f}s", flush=True)


if __name__ == '__main__':
    main()
