"""Finite-section tests beyond the primary dark-mode grid.

Keep a fixed two-slab family at T=1. The largest half-band and m=32 apply
on both sides of the bracket, regardless of whether the result is feasible.
"""
from pathlib import Path
import sys
from math import fsum

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.modular_schedule import schedule, patch_errors, circuit_error, gate_counts
from src.resource_cost import baseline, total
from scripts.validate_schedule import cmi_tree_budget, save


def extend(n, m=32, eps=1.e-3, check=False, T=1):
    plan = schedule(n, (n-1)//4)
    assert plan.k == 2
    first, second = patch_errors(plan, T/m, 1., 0.)
    measured = m * fsum(x['error'] for x in (first, second))
    guard = m * fsum(x['error_floor'] for x in (first, second))
    resolved = all(x['error'] > x['error_floor'] for x in (first, second))
    bound, quad = cmi_tree_budget(plan, T/m, 0.)
    residual = eps - measured - guard
    status = ('infeasible' if resolved and measured >= eps else 'unresolved')
    price, delta, rotations = None, None, None
    global_cost = baseline(n, T, eps)
    if resolved and residual > 0:
        price, errors = total(plan.sizes, T, m, residual)
        delta = min(errors.values())
        rotations = gate_counts(plan.sizes, m, residual)['total_rotations']
        status = 'win' if price < global_cost else 'loss'
    actual = circuit_error(plan, T, m, 1., 0.) if check else {}
    if check:
        assert actual['error'] <= measured + guard + actual['floor']
    return dict(N=n, T=T, r=0., eps=eps, m=m, ell=plan.ell, k=plan.k, M=len(plan.sizes),
                max_block=max(plan.sizes), forward=first['error'], reflected=second['error'],
                forward_floor=first['error_floor'], reflected_floor=second['error_floor'],
                spatial=measured, spatial_floor=guard, cmi=m*bound, quad_rel=quad,
                remaining=residual, status=status, delta=delta, log10_global=global_cost,
                log10_cost=price, log10_ratio=None if price is None else price-global_cost,
                rotations=rotations, global_rotations=n*n+1, full_error=actual.get('error'),
                full_floor=actual.get('floor'), unitarity=actual.get('unitarity_defect'),
                resolved=actual['floor'] < actual['error'] if check else None)


def main():
    rows = []
    for n in (1024, 2048, 3072, 3200):
        row = extend(n, check=n in (1024, 3200))
        print(n, row['status'], row['spatial'], row['spatial_floor'],
              row['full_error'], flush=True)
        rows.append(row)
    rows.append(extend(3200, m=3200, check=True, T=3200))
    save('dark_extended.csv', rows)


if __name__ == '__main__':
    main()
