"""Independent direct arbitrary-precision determinant and entropy checks.

Run python -m tests.precision_check from the root (install mpmath first).
"""
import csv
from pathlib import Path
from time import perf_counter

import mpmath as mp

from src.gaussian_modular import Patch
from scripts.cmi_integral import entropy_curvature, cmi


def reference(a, b, c, u, r, t, digits):
    with mp.workdps(digits):
        u, r, t = map(lambda x: mp.mpf(str(x)), [u,r,t])
        n = a+b+c
        col = [-(mp.mpf("0.5")-r)*(-1)**i * mp.exp(-u)*mp.besseli(i,u) for i in range(n)]
        col[0] += mp.mpf("0.5")
        cache = {}
        for size in sorted(set([n, a+b, b+c, b])):
            g = mp.matrix(size)
            for i in range(size):
                for j in range(size):
                    g[i,j] = col[abs(i-j)]
            val, vec = mp.eigsy(g)
            log_norm = mp.fsum(mp.log1p(-x) for x in val)
            entropy = -mp.fsum(x*mp.log(x)+(1-x)*mp.log1p(-x) for x in val)
            h = [mp.log1p(-x)-mp.log(x) for x in val]
            unitary = vec*mp.diag([mp.exp(-mp.j*t*x) for x in h])*vec.T
            cache[size] = entropy,log_norm,unitary,g

        def embedded(start, size):
            out = mp.eye(n)
            out[start:start+size,start:start+size] = cache[size][2]
            return out

        sizes = [a+b, b+c, b, n]
        signs = [1,1,-1,-1]
        eta,phase_rate = [mp.fsum(s*cache[k][col] for s,k in zip(signs,sizes))
                          for col in [0,1]]
        w = cache[n][2].H * embedded(0,a+b) * embedded(a,b).H * embedded(a,b+c)
        g = cache[n][3]
        det = mp.det(mp.eye(n)-g+g*w)
        err = mp.sqrt(2*(1-mp.re(mp.exp(mp.j*t*phase_rate)*det)))
        return mp.nstr(eta,26), mp.nstr(err,26)


def main():
    out = Path("data/newsom_levin/high_precision.csv")
    cases = [
        (3,4,5,1,0,1e-10), (8,8,8,1,0,1.3),
        (4,4,4,1,.01,1e-12), (8,8,8,1,.01,10.),
        (2,24,1,.25,.1,.2), (3,16,3,1,.45,.001),
        (2,48,2,1,.01,.2),
    ]
    fields = ("a ell c u r t L min_occupation digits precision_seconds "
              "eta_mp E_mp eta_double E_double eta_floor E_floor "
              "eta_relative_difference E_relative_difference eta_resolved E_resolved eta_integral eta_integral_relative_difference").split()
    with out.open("w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for a,b,c,u,r,t in cases:
            start = perf_counter()
            eta, err = reference(a,b,c,u,r,t,70)
            seconds = perf_counter()-start
            patch = Patch(a,b,c,u,r)
            res = patch.evaluate(t)
            eta_rel = abs(patch.eta-float(eta))/float(eta)
            err_rel = abs(res["error"]-float(err))/float(err)
            integral = cmi(entropy_curvature(u,r,a+b+c,18),a,b,c)
            integral_rel = abs(integral-float(eta))/float(eta)
            row = [a,b,c,u,r,t,a+b+c,patch.min_occupation,70,seconds,eta,err,
                   patch.eta,res["error"],patch.eta_floor,res["error_floor"],
                   eta_rel,err_rel,patch.eta > patch.eta_floor,
                   res["error"] > res["error_floor"],integral,integral_rel]
            writer.writerow(dict(zip(fields,row)))
            f.flush()
            print(a,b,c,eta,err,eta_rel,err_rel,flush=True)
            assert integral_rel < 1e-9
            assert abs(float(eta)-patch.eta) < patch.eta_floor
            assert abs(float(err)-res["error"]) < res["error_floor"]


if __name__ == "__main__":
    main()
