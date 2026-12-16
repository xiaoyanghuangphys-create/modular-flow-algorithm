"""Generate the direct finite-marginal entropy and modular patching sweeps."""
import argparse
import csv
import json
import os
import platform
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.gaussian_modular import Patch, cmi

DATA = ROOT / "data/newsom_levin"
WIDTHS = [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 40, 48, 64, 80, 96, 128, 160, 192, 256]
R = [0.0, 0.0001, 0.001, 0.01, 0.05, 0.1]
U = [0.25, 1.0, 2.0]
TIME_WIDTHS = [2, 4, 8, 16, 32, 64, 128]
FIXED_TIMES = [0.05, 0.2, 0.5, 1.0, 2.0]
TIME_SCAN = sorted(set(np.geomspace(0.001, 10, 33)) | set(FIXED_TIMES))
ENDPOINTS = [(1, 1), (4, 4), (8, 8), (2, 5)]


def geometries(u, r, ell):
    yield ell, ell, "scaled"
    if u == 1 and r in (0, 0.01):
        for a, c in ENDPOINTS:
            yield a, c, f"fixed_{a}_{c}"


def entropy_rows():
    for u in U:
        for r in R:
            for ell in WIDTHS:
                for a, c, geom in geometries(u, r, ell):
                    start = perf_counter()
                    eta, floor, occupation = cmi(a, ell, c, u, r)
                    yield dict(u=u, r=r, geometry=geom, a=a, ell=ell, c=c,
                               L=a+ell+c, eta_entropy=eta, eta_floor=floor,
                               entropy_ok=int(eta > floor), min_occupation=occupation,
                               precision="float64", wall_s=perf_counter()-start)


def times_for(u, r, ell, geom):
    if geom != "scaled":
        return [0.2, 1] if r == 0 or ell <= 128 else []
    if u != 1:
        return [0.2] if r in (0, 0.01) and ell <= 96 else []
    if r in (0, 0.01) and ell in TIME_WIDTHS:
        return TIME_SCAN + (list(range(11, 101)) if ell in (2, 8, 32) else [])
    if ell <= 128:
        return FIXED_TIMES
    if r in (0, 0.0001) and ell <= 256:
        return FIXED_TIMES
    if r in (0, 0.0001, 0.001):
        return [0.2]
    return []


def flow_rows():
    for u in [1.0, 0.25, 2.0]:
        for r in [0.01, 0.0, 0.001, 0.0001, 0.05, 0.1]:
            for ell in WIDTHS + [320, 384, 512]:
                for a, c, geom in geometries(u, r, ell):
                    times = times_for(u, r, ell, geom)
                    if not times:
                        continue
                    start = perf_counter()
                    patch = Patch(a, ell, c, u, r)
                    setup = perf_counter() - start
                    for t in times:
                        start = perf_counter()
                        value = patch.evaluate(t)
                        err = value["error"]
                        if not (0 <= err <= 2 + 1.e-12):
                            raise ArithmeticError((a, ell, c, u, r, t, err))
                        yield dict(u=u, r=r, geometry=geom, a=a, ell=ell, c=c, L=a+ell+c,
                                   t=t, eta_entropy=patch.eta, eta_floor=patch.eta_floor,
                                   min_occupation=patch.min_occupation,
                                   slope=patch.slope, error=err, error_floor=value["error_floor"],
                                   error_ok=int(err > value["error_floor"]), phase=value["phase"],
                                   log_abs=value["log_abs"], precision="float64/complex128",
                                   setup_s=setup, wall_s=perf_counter()-start)


def save(rows, dest):
    """Write completed sweeps atomically and leave interrupted runs inspectable."""
    with dest.with_suffix(".partial").open("w", newline="") as file:
        writer = None
        for row in rows:
            if writer is None:
                writer = csv.DictWriter(file, fieldnames=row.keys(), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
    dest.with_suffix(".partial").replace(dest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--part", choices=["all", "entropy", "flow"], default="all")
    part = parser.parse_args().part
    DATA.mkdir(parents=True, exist_ok=True)
    config = dict(u=U, r=R, widths=WIDTHS, extra_flow_widths=[320,384,512], late_times=list(range(11,101)), late_widths=[2,8,32], times=TIME_SCAN,
                  fixed_times=FIXED_TIMES, time_scan_widths=TIME_WIDTHS, endpoints=ENDPOINTS,
                  sampling_rule="scripts/run_benchmark.py:times_for",
                  geometry="finite contiguous section of infinite Toeplitz covariance",
                  python=platform.python_version(), platform=platform.platform(),
                  numpy=np.__version__, scipy=scipy.__version__,
                  blas_threads={k: os.environ.get(k) for k in
                                ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS")})
    (DATA / "sweep_config.json").write_text(json.dumps(config, indent=2) + "\n")
    if part in ["all","entropy"]:
        save(entropy_rows(), DATA / "entropy.csv")
    if part in ["all","flow"]:
        save(flow_rows(), DATA / "flow.csv")


if __name__ == "__main__":
    main()
