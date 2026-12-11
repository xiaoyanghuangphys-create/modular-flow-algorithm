"""Independent two-layer check of Newsom–Levin Eqs. (3)–(16), in two-site cells.

Run from the root with python -m tests.finite_depth_check.
"""
import csv
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.special import zeta

from src.gaussian_modular import Patch


def depth_two(n, angle, r):
    # Pad four sites on either side, then trace them out. Each bond rotates
    # its even orbital through angle epsilon into a fresh half-filled ancilla.
    pad = 4
    total = n + 2*pad
    g = r*np.eye(total)
    amplitude = (np.cos(angle)-1)/2
    noise = np.sin(angle)**2/4
    for start in [0,1]:
        left = np.arange(start,total-1,2)
        right = left+1
        rows = amplitude*(g[left,:]+g[right,:])
        g[left,:] += rows
        g[right,:] += rows
        cols = amplitude*(g[:,left]+g[:,right])
        g[:,left] += cols
        g[:,right] += cols
        for i in (left,right):
            for j in (left,right):
                g[i,j] += noise
    return g[pad:pad+n,pad:pad+n]


def check_symbol(angle):
    g = depth_two(24,angle,0)
    for k in np.linspace(-np.pi,np.pi,13):
        symbol = sum(g[10+2*j:12+2*j,10:12]*np.exp(1j*k*j) for j in range(-4,5))
        a = np.sin(angle)**2/2 - np.sin(angle)**4*np.cos(k/2)**2/4
        b = np.sin(angle)**2/4*(1+np.exp(1j*k))*(
            np.cos(angle/2)**4+np.sin(angle/2)**4*np.exp(1j*k))
        np.testing.assert_allclose(symbol, [[a,b],[b.conjugate(),a]],atol=4e-15)


def main():
    angle = np.pi/4
    check_symbol(angle)
    gamma = np.sin(angle)**2/(8*(1+np.cos(angle)**2))
    prediction = 11*gamma*zeta(3)/36
    fields = ("epsilon r ell_cells ell_sites L t eta E slope eta_floor E_floor "
              "min_occupation E_over_sqrt_eta ell_cells_squared_eta "
              "critical_prefactor precision seconds eta_ok E_ok").split()
    out = Path("data/newsom_levin/finite_depth.csv")
    with out.open("w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for r in (0,0.01):
            for cells in (1,2,4,8,16,32,64,128):
                start = perf_counter()
                n = 2*cells
                p = Patch(n,n,n,angle,r,covariance_factory=depth_two)
                for t in (.2,1.):
                    res = p.evaluate(t)
                    ok = p.eta > p.eta_floor
                    e_ok = res['error'] > res['error_floor']
                    ratio = res['error']/np.sqrt(p.eta) if ok and e_ok else ''
                    vals = [angle,r,cells,n,3*n,t,p.eta,res['error'],p.slope,
                            p.eta_floor,res['error_floor'],p.min_occupation,ratio,
                            cells*cells*p.eta if ok else '',prediction if r==0 else '',
                            'float64',perf_counter()-start,ok,e_ok]
                    writer.writerow(dict(zip(fields,vals)))
                print(r,cells,p.eta,cells*cells*p.eta/prediction,flush=True)


if __name__ == "__main__":
    main()
