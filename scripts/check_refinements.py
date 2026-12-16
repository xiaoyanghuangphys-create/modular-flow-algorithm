"""Reprice refined selections, check crossover circuits, and audit dark cases."""
import csv
import gzip
import math
from pathlib import Path
import sys
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.modular_schedule import circuit_error, gate_counts, patch_errors, schedule
from src.resource_cost import baseline, total
from scripts.resource_scan import DATA, Scan
from scripts.validate_schedule import cmi_tree_budget, save


def read(name):
    with (DATA/(name+'.csv')).open() as stream:
        return list(csv.DictReader(stream))


def key(row):
    return (int(row['N']), int(row['T']), float(row['r']))


def reprice(row):
    n, t, _ = key(row)
    eps = float(row['eps'])
    if row['status'] not in ('win', 'loss'):
        assert not row['log10_cost']
        return
    ell, m = int(row['ell']), int(row['m'])
    plan = schedule(n, ell)
    assert plan.k == int(row['k']) >= 2 and len(plan.sizes) == int(row['M'])
    assert int(row['max_block']) == max(plan.sizes)
    residual = eps-float(row['spatial'])-float(row.get('spatial_floor', 0.))
    price, errors = total(plan.sizes, t, m, residual)
    assert math.isclose(price, float(row['log10_cost']), abs_tol=1.e-10, rel_tol=0)
    assert math.isclose(min(errors.values()), float(row.get('delta_min') or row['delta']))
    ratio = price-baseline(n,t,eps)
    assert abs(float(row['log10_ratio']) - ratio) < 1.e-10
    assert (ratio < 0) == (row['status'] == 'win')


def measured_audit():
    groups = defaultdict(list)
    with gzip.open(DATA/'refined_measured_candidates.csv.gz', 'rt') as f:
        for row in csv.DictReader(f):
            groups[key(row)].append(row)
    checked = {key(x): x for x in read('refined_measured_checks')}
    rows = read('refined_measured')
    for row in rows:
        reprice(row)
        widths = groups[key(row)]
        assert len(widths) == (int(row['N'])-1)//4
        assert int(row['searched']) == sum(int(x['searched']) for x in widths)
        options = [float(x['log10_ratio']) for x in widths if x['best_m']]
        if options:
            assert min(options) == float(row['log10_ratio'])
            c = checked[key(row)]
            assert float(c['floor']) < float(c['error']) <= float(row['spatial'])
        else:
            assert not row['log10_ratio']
    return rows


def check_steps(row, scan):
    """Enumerate the chosen width independently of optimizer pruning."""
    n, t, _ = key(row)
    plan = schedule(n, int(row['ell']))
    terms, _ = scan.scales(plan)
    scale = math.fsum(v*k for v,k in terms)
    eps = float(row['eps'])
    high = int(row['excluded_from'])
    best = (math.inf, None)
    first = None
    feasible = 0
    for i in range(1, high):
        x = math.pi*t/i
        # With these inputs even the smallest scales fail at x > 700.
        if x > 700:
            assert scale*math.sinh(700)/math.pi > eps
            continue
        residual = eps - i*scale*math.sinh(x)/math.pi
        if residual > 0:
            first = first or i
            feasible += 1
            best = min(best, (total(plan.sizes,t,i,residual)[0], i))
    assert first == int(row['first_feasible'])
    assert best[1] == int(row['m'])
    assert abs(best[0] - float(row['log10_cost'])) < 1.e-9
    assert total(plan.sizes,t,high,eps-t*scale)[0] > best[0]
    return feasible


def cmi_audit():
    rows = read('refined_cmi')
    scans = {}
    count = 0
    for row in rows:
        reprice(row)
        assert int(row['widths']) == (int(row['N'])-1)//4
        assert (row['status']=='infeasible') == (float(row['min_limit']) >= float(row['eps']))
        if row['log10_cost']:
            _, _, r = key(row)
            if r not in scans:
                scans[r] = Scan(r, max(int(x['N']) for x in rows if float(x['r']) == r), None)
            count += check_steps(row, scans[r])
    print('Enumerated', count, 'feasible step counts across selected CMI widths')
    # Wider search must dominate every finite-grid nominal CMI optimum.
    lookup = {key(x): x for x in rows}
    for coarse in read('selected'):
        if (coarse['budget']=='cmi' and coarse['policy']=='residual' and
                int(coarse['cutoff'])==1 and float(coarse['factor'])==1 and
                float(coarse['eps'])==.001 and coarse['log10_cost'] and key(coarse) in lookup):
            assert float(lookup[key(coarse)]['log10_cost']) <= float(coarse['log10_cost'])+1.e-9
    return rows


def selected_check(row, budget):
    n,t,r = key(row)
    ell,m = int(row['ell']),int(row['m'])
    plan = schedule(n,ell)
    eps = float(row['eps'])
    exact = circuit_error(plan,t,m,1.,r)
    cuts = patch_errors(plan,t/m,1.,r)
    assert all(x['error']>x['error_floor'] for x in cuts)
    empirical = m*math.fsum(x['error'] for x in cuts)
    guard = m*math.fsum(x['error_floor'] for x in cuts)
    bound, quad = cmi_tree_budget(plan,t/m,r)
    assert exact['floor'] < exact['error'] <= empirical+guard <= m*bound+guard
    spatial = float(row['spatial'])
    assert math.isclose(spatial, m*bound if budget=='cmi' else empirical, rel_tol=1.e-9)
    remaining = eps-spatial-float(row.get('spatial_floor',0.))
    costs = gate_counts(plan.sizes, m, remaining)
    return dict(N=n,T=t,r=r,budget=budget,ell=ell,m=m,**exact,
                empirical=empirical,guard=guard,cmi=m*bound,quad_rel=quad,
                log10_cost=row['log10_cost'],log10_global=row['log10_global'],
                log10_ratio=row['log10_ratio'],global_rotations=n*n+1,**costs)


def audit():
    checks = []
    for budget,rows in [('empirical',measured_audit()), ('cmi',cmi_audit())]:
        for r in (.1,.01):
            for unit in (False,True):
                group = [x for x in rows if (int(x['T'])==1)==unit and float(x['r'])==r]
                first = min((x for x in group if x['status']=='win'),key=lambda x:int(x['N']))
                n = int(first['N'])
                assert set(range(16,n+1)) <= {int(x['N']) for x in group}
                checks.append(selected_check(first, budget))
                if budget=='cmi' and r==.01 and not unit:
                    checks.append(selected_check(next(x for x in group if x['N']=='256'), budget))
    for row in read('dark_extended'):
        reprice(row)
        n,t,_ = key(row)
        m = int(row['m'])
        for k in ['forward','reflected']:
            assert float(row[k]) > float(row[k+'_floor'])
        measured = m*(float(row['forward'])+float(row['reflected']))
        assert abs(float(row['spatial'])-measured) < 1.e-12
        guard = float(row['spatial_floor'])
        assert measured <= float(row['cmi'])+guard
        if row['full_error']:
            assert float(row['full_error']) <= measured+guard+float(row['full_floor'])
        if row['status']=='win':
            assert float(row['full_error'])+float(row['full_floor']) < .001
            assert int(row['rotations']) == gate_counts(
                schedule(n,int(row['ell'])).sizes,m,float(row['remaining']))['total_rotations']
    save('refined_checks.csv',checks)
    print('Repriced all refinement tables and powered',len(checks),'selected circuits')


if __name__ == '__main__':
    audit()
