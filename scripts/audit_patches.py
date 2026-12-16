"""Read-only audit of the finite-section measurement cache and tree sums."""
import csv
import gzip
import math
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.cmi_integral import cmi, entropy_curvature
from scripts.resource_scan import DATA, cmi_scale, jobs, theorem_cost
from src.modular_schedule import schedule


def rows(filename):
    opener = gzip.open if filename.endswith('.gz') else open
    with opener(DATA/filename, 'rt', newline='') as handle:
        yield from csv.DictReader(handle)


def cache():
    """Verify each distinct overlap using its stored phase and log modulus."""
    values = {}
    for row in rows('patches.csv.gz'):
        key = (float(row['r']), int(row['a']), int(row['ell']), int(row['c']),
               float(row['tau']))
        error, floor = float(row['error']), float(row['floor'])
        theta, log_mod = float(row['phase']), float(row['log_abs'])
        overlap_error = math.sqrt(-2*math.expm1(log_mod)
                                  + 4*math.exp(log_mod)*math.sin(theta/2)**2)
        if (key in values or not 0 < float(row['min_occupation']) < 1
                or not 0 < floor < math.inf or not 0 <= error <= 2
                or not math.isclose(error, overlap_error, rel_tol=1.e-13)):
            raise ArithmeticError(('invalid patch', key))
        values[key] = error, floor
    below = sum(e <= f for e, f in values.values())
    print(f'{len(values)} distinct overlaps including {below} at or below the floor')
    return values


def refined_scales():
    """Apply the positive integral with 26 nodes per panel to every width."""
    table = list(rows('cmi_scales.csv'))
    max_n = max(int(x['N']) for x in table)
    factors = {}
    largest = 0.
    minimum = math.inf
    for r in sorted({float(x['r']) for x in table}):
        curve = entropy_curvature(1., r, max_n, 26)
        for row in table:
            if float(row['r']) != r:
                continue
            n, ell = int(row['N']), int(row['ell'])
            plan = schedule(n, ell)
            parts = []
            for (a,b,c,_), count in Counter(plan.patches).items():
                eta = cmi(curve,a,b,c)
                if not eta > 1.e-290:
                    raise ArithmeticError(('unresolved CMI', n, r, a, b, c))
                minimum = min(minimum, eta)
                parts.append((cmi_scale(eta,a,c), count))
            scale = math.fsum(v*k for v,k in parts)
            diff = abs(scale/float(row['scale']) - 1)
            if (n,r,ell) in factors or plan.k != int(row['k']) or not diff < 1.e-6:
                raise ArithmeticError(('invalid scale', n, r, ell, diff))
            largest = max(largest, diff)
            factors[n,r,ell] = parts
    print(f'{len(factors)} CMI scales, minimum CMI {minimum:.6g}, '
          f'maximum relative scale change (18 to 26 nodes) {largest:.6g}')
    return factors


def audit():
    values, factors = cache(), refined_scales()
    used = set()
    statuses = Counter()
    for row in rows('empirical.csv.gz'):
        n, r, T = int(row['N']), float(row['r']), int(row['T'])
        m, ell = int(row['m']), int(row['ell'])
        plan = schedule(n,ell)
        tau = T/m
        counts = Counter(plan.patches)
        checked = unresolved = 0
        spatial = guard = 0.
        # The cache stores forward comparisons, sorted in the scan by length.
        # Expand multiplicities only up to the logged stopping point.
        for a,b,c,reverse in sorted(counts, key=lambda p: sum(p[:3])):
            if checked >= int(row['checked']):
                break
            key = (r,c,b,a,tau) if reverse else (r,a,b,c,tau)
            error, floor = values[key]
            used.add(key)
            count = counts[a,b,c,reverse]
            checked += count
            guard += count*floor
            if error > floor:
                spatial += count*error
            else:
                unresolved += count
        if checked < len(plan.patches):
            status = 'rejected_partial'
            ceiling = max(eps for time,eps in jobs(n,r) if time == T)
            if m*spatial <= ceiling:
                raise ArithmeticError(('premature rejection', n,r,T,m,ell))
        else:
            status = 'below_floor' if unresolved else 'complete'
        refined = theorem_cost(factors[n,r,ell],tau)
        if (status != row['evaluation'] or checked != int(row['checked'])
                or unresolved != int(row['unresolved'])
                or spatial != float(row['B_partial']) or guard != float(row['sum_floor'])
                or not math.isclose(refined,float(row['B_cmi']),rel_tol=1.e-6)):
            raise ArithmeticError(('candidate mismatch', n,r,T,m,ell))
        statuses[status] += 1
    if len(used) != len(values) or not statuses:
        raise ArithmeticError('unused or empty patch table')
    print(f'{sum(statuses.values())} candidates reconstructed exactly from the '
          f'Gaussian cache, counts by status {dict(statuses)}')


if __name__ == '__main__':
    audit()
