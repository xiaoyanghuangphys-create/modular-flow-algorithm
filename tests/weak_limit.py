"""Take u->0 at fixed interval first, using the discrete Dirichlet Laplacian."""
import csv
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.fft import dst
from scipy.special import zeta


def spectrum(n):
    return 4*np.sin(np.pi*np.arange(1,n+1)/(2*(n+1)))**2


def boundary_correction(n):
    # Dirichlet determinant factor 1-exp[-2(n+1)q]. The omitted series
    # is bounded by 2*zeta(3)*x**25/(1-x) where x=[2(n+1)]^-2.
    x = (2*(n+1))**-2
    powers = np.arange(1,25)
    return -2*np.sum(zeta(2*powers+1)*x**powers)


def patch_coefficient(a, b, c, t):
    n = a+b+c
    full = spectrum(n)
    phases = [vals**(1j*sign*t) for vals,sign in
              [(spectrum(b+c),1),(spectrum(b),-1),(spectrum(a+b),1)]]
    blocks = [slice(a,n),slice(a,a+b),slice(0,a+b)]
    # Work on batches of full-system sine waves to keep workspace linear in L.
    norm_sq = 0.
    for first in range(0,n,48):
        stop = min(first+48,n)
        basis = np.zeros((n,stop-first))
        basis[np.arange(first,stop),np.arange(stop-first)] = 1
        basis = dst(basis, type=1, axis=0, norm='ortho')
        out = basis.astype(complex)
        for sl,phase in zip(blocks,phases):
            modes = dst(out[sl], type=1, axis=0, norm='ortho') * phase[:,None]
            out[sl] = dst(modes, type=1, axis=0, norm='ortho')
        diff = out - basis*full[first:stop]**(1j*t)
        norm_sq += np.sum(np.sum(abs(diff)**2,axis=0)*full[first:stop])
    return np.sqrt(norm_sq)


def main():
    target = Path("data/newsom_levin/weak_limit.csv")
    fields = "a ell c L t min_laplacian eta_over_beta E_over_sqrt_beta ratio precision seconds".split()
    with target.open("w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for ell in [2,4,8,16,32,64,128,256,512,1024]:
            eta0 = 2*boundary_correction(2*ell)-boundary_correction(3*ell)-boundary_correction(ell)
            for t in [.05,.2,.5,1,2]:
                start = perf_counter()
                e0 = patch_coefficient(ell,ell,ell,t)
                row = [ell,ell,ell,3*ell,t,spectrum(3*ell)[0],
                       eta0,e0,e0/np.sqrt(eta0),'float64',perf_counter()-start]
                writer.writerow(dict(zip(fields,row)))
            print(ell,eta0,e0,flush=True)
            f.flush()


if __name__ == "__main__":
    main()
