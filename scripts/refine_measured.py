"""Directly resolve the small-N empirical crossover on an integer size grid."""

import csv
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.optimize_resources import choose, dump
from scripts.resource_scan import DATA, Scan, compressed_writer, steps
from src.modular_schedule import circuit_error, patch_errors, schedule
from src.resource_cost import total

# Stop at each previously sampled first win. No monotonicity is assumed.
LAST = {(.1, 'N'): 56, (.01, 'N'): 192, (.1, '1'): 40, (.01, '1'): 96}
EPS = .001


class Discard:
    """The inherited evaluator caches every geometry. Save grouped sums here."""
    def writerow(self, row):
        pass


def counts(T):
    """All integers through 32 at T=1 and a denser step grid at T=N."""
    if T == 1:
        return list(range(1, 33))
    return sorted(set(steps(T)) | {round(T*x) for x in (1.5, 2, 3, 4, 8, 32)})


def width_scan(scan, n, T, ell):
    """Measure one width, refining the guarded residual proxy where feasible."""
    plan = schedule(n, ell)
    if plan.k == 1:
        raise ValueError("one slab is a fallback")
    grid = {}

    def add(ms):
        todo = sorted(set(ms) - grid.keys())
        if not todo:
            return
        limits = {T/m: EPS/m for m in todo}
        values = scan.evaluate(plan, limits, limits)
        for m in todo:
            observed, guard, checked, unresolved = values[T/m]
            status = 'complete'
            if checked < len(plan.patches):
                if m*observed < EPS:
                    raise ArithmeticError('incomplete sum below rejection threshold')
                status = 'rejected_partial'
            elif unresolved:
                status = 'below_floor'
            grid[m] = (ell, m, m*observed, m*guard, status)

    def cost(m):
        _, _, observed, guard, status = grid[m]
        if status != 'complete' or observed+guard >= EPS:
            return math.inf
        return total(plan.sizes, T, m, EPS-observed-guard)[0]

    add(counts(T))
    winner = min(grid, key=cost)
    if math.isfinite(cost(winner)):
        # A bounded local search, always with direct determinant evaluations.
        for fraction in (.2, .08, .03, .01):
            add([max(1, round(winner*(1+d*fraction))) for d in (-2, -1, 1, 2)])
            winner = min(grid, key=cost)
        for _ in range(16):
            add([max(1, winner-1), winner+1])
            nxt = min(grid, key=cost)
            if nxt == winner:
                break
            winner = nxt
        else:
            raise ArithmeticError("integer refinement did not settle")
    return list(grid.values())


def solve(scan, n, T):
    """Store one compact row per width, plus the selected tree for each size."""
    grid = []
    rows = []
    for ell in range(1, (n-1)//4+1):
        candidates = width_scan(scan, n, T, ell)
        grid.extend(candidates)
        choice = select(scan.r, n, T, candidates)
        # This is a lower diagnostic on partial rejection, never an error
        # estimate of the omitted terms or of the composed circuit.
        _, m, value, guard, flag = min(candidates, key=lambda row: row[2])
        rows.append(dict(N=n, T=T, r=scan.r, ell=ell, status=choice['status'],
                         searched=len(candidates), eligible=choice['eligible'],
                         unknown=choice['unknown'],
                         partial=sum(row[4]=='rejected_partial' for row in candidates),
                         min_resolved_sum=value, sum_guard=guard, sum_m=m, sum_status=flag,
                         best_m=choice.get('m'), spatial=choice.get('spatial'),
                         spatial_floor=choice.get('spatial_floor'),
                         log10_ratio=choice.get('log10_ratio')))
    return select(scan.r, n, T, grid), rows


def select(r, n, T, grid):
    return choose(n, T, r, EPS, 1, 'empirical', 'residual', 1., grid)


def check(row):
    """Recompute the signed circuit and all selected cuts without the scan cache."""
    n, ell, T, m, r = (row[key] for key in ('N', 'ell', 'T', 'm', 'r'))
    plan = schedule(n, ell)
    direct = circuit_error(plan, T, m, 1., r)
    cuts = patch_errors(plan, T/m, 1., r)
    observed = m*math.fsum(x['error'] for x in cuts)
    guard = m*math.fsum(x['error_floor'] for x in cuts)
    discrepancy = abs(observed-row['spatial'])
    if (any(x['error'] <= x['error_floor'] for x in cuts)
            or discrepancy > guard or direct['error'] <= direct['floor']
            or direct['error'] > observed+guard+direct['floor']
            or observed+guard+row['implementation'] > EPS*(1+1e-10)):
        raise ArithmeticError('candidate failed independent check')
    return dict(N=n, T=T, r=r, ell=ell, m=m, **direct, mB=observed,
                guard=guard, mB_abs_difference=discrepancy)


def main():
    DATA.mkdir(exist_ok=True, parents=True)
    choices, checks, compact = [], [], []
    for (r, mode), last in LAST.items():
        scan = Scan(r, last, Discard())
        for n in range(16, last+1):
            row, widths = solve(scan, n, 1 if mode == '1' else n)
            choices.append(row)
            compact.extend(widths)
            if row['eligible']:
                checks.append(check(row))
        wins = [x['N'] for x in choices if x['r']==r and (x['T']==1)==(mode=='1')
                and x['status']=='win']
        print(f'r={r}, T={mode}, winning sizes through {last}: {wins}', flush=True)
    dump(DATA/'refined_measured.csv', choices)
    dump(DATA/'refined_measured_checks.csv', checks, list(checks[0]))
    dest = DATA/'refined_measured_candidates.csv.gz'
    with compressed_writer(dest.with_suffix('.partial')) as f:
        writer = csv.DictWriter(f, fieldnames=list(compact[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(compact)
    dest.with_suffix('.partial').replace(dest)
    print(len(choices), 'cases,', len(compact), 'widths,',
          sum(x['searched'] for x in choices), 'measurements,', len(checks), 'full checks')


if __name__ == '__main__':
    main()
