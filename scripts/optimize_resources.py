"""Joint integer grid search for modular simulation costs, including m=1."""
import csv
import gzip
import json
import math
import platform
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from scripts.resource_scan import (Scan, DATA, FILLS, EXTRA, FIXED, EPS, SIZES,
                                    cases, jobs, steps)
from src.modular_schedule import schedule, gate_counts
from src.resource_cost import total, baseline

BASE = 'eefc81aebaf201a4ad8e4b4527fd4f97a1ca4bcb'
ORIGINAL = 'c1c6d86ff16adbb37dad751576f9f2aff3a621b7'
FACTORS = (1., .1, 2/3, 10.)
FIELDS = ('N T r eps cutoff budget policy factor status ell m tau k J M max_block '
          'spatial spatial_floor implementation delta_min delta_max log10_cost '
          'log10_global log10_ratio native_rotations global_rotations angle_tolerance '
          'searched eligible unknown').split()


def dump(dest, rows, fields=FIELDS):
    with dest.with_suffix('.partial').open('w', newline='') as handle:
        out = csv.DictWriter(handle, fieldnames=fields, lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    dest.with_suffix('.partial').replace(dest)


def load_direct():
    """Retain raw sums and a separate diagnostic guard for every measurement."""
    grid = defaultdict(list)
    with gzip.open(DATA/'empirical.csv.gz','rt') as f:
        for row in csv.DictReader(f):
            n, T, m, e = (int(row[x]) for x in ('N','T','m','ell'))
            observed = m*float(row['B_partial'])
            guard = m*float(row['sum_floor'])
            grid[n,float(row['r']),T].append((e,m,observed,guard,row['evaluation']))
    return grid


def bound_candidates(n, T, table, extra_steps):
    """For feasible sums the individual caps cannot be active."""
    candidates = []
    for ell,scale in table:
        for m in sorted(set(steps(T)).union(extra_steps[ell])):
            if T == 0 or scale == 0:
                candidates.append((ell,m,0.,0.,'complete'))
                continue
            x = math.pi*abs(T)/m
            # Compare in log space when the untruncated kappa overflows.
            log_kappa = (math.log(math.sinh(x)/math.pi) if x < 300
                         else x-math.log(2*math.pi))
            log_sum = math.log(m*scale)+log_kappa
            # Clamping the sum at two gives exactly the same feasibility
            # decision for eps<1. It is never used as a reported patch sum.
            s = math.exp(min(log_sum,math.log(2.)))
            candidates.append((ell,m,s,0.,'complete'))
    return candidates


def choose(n,T,r,eps,cutoff,budget,policy,factor,grid,constructive=False,
           allocation='uniform',fixed=None):
    """Reoptimize for each prescription. No unresolved patch enters a winner."""
    g = baseline(n,T,eps,cutoff,factor,constructive)
    row = dict(N=n,T=T,r=r,eps=eps,cutoff=cutoff,budget=budget,policy=policy,
               factor=factor,log10_global=g,global_rotations=n*n+1)
    if T == 0:
        # Both algorithms are the empty circuit. A ratio of zero counts is
        # undefined, and no genuinely decomposed schedule can win.
        row.update(status='identity',ell=None,m=0,tau=0.,k=0,J=0,M=0,max_block=0,
                   spatial=0.,spatial_floor=0.,implementation=0.,delta_min=None,
                   delta_max=None,log10_cost=g,log10_ratio=None,native_rotations=0,
                   global_rotations=0,angle_tolerance=None,searched=0,eligible=0,unknown=0)
        return row
    if budget=='global' or (fixed is not None and 4*fixed>=n):
        row.update(status='global',ell=fixed,m=1,tau=T,k=1,J=0,M=1,max_block=n,
                   spatial=0.,spatial_floor=0.,implementation=eps,delta_min=eps,
                   delta_max=eps,log10_cost=g,log10_ratio=0.,native_rotations=n*n+1,
                   angle_tolerance=eps/(n*n+1),searched=1,eligible=1,unknown=0)
        return row
    allowed = eps/2 if policy=='half' else eps
    best = math.inf
    eligible = unknown = searched = 0
    for e,m,spatial,guard,flag in grid:
        if fixed is not None and fixed!=e:
            continue
        searched += 1
        if spatial >= allowed or flag=='rejected_partial':
            continue
        if flag!='complete' or spatial+guard >= allowed:
            unknown += 1
            continue
        plan = schedule(n,e)
        if plan.k==1:
            continue
        eligible += 1
        remaining = eps/2 if policy=='half' else eps-spatial-guard
        cost, errors = total(plan.sizes,T,m,remaining,cutoff,factor,constructive,allocation)
        if cost >= best:
            continue
        best = cost
        gates = gate_counts(plan.sizes,m,remaining)
        row.update(ell=e,m=m,tau=T/m,k=plan.k,J=len(plan.patches),M=len(plan.sizes),
                   max_block=max(plan.sizes),spatial=spatial,spatial_floor=guard,
                   implementation=remaining,delta_min=min(errors.values()),
                   delta_max=max(errors.values()),log10_cost=cost,log10_ratio=cost-g,
                   status='win' if cost<g else 'loss',native_rotations=gates['total_rotations'],
                   angle_tolerance=gates['rotation_tolerance'])
    if not eligible:
        row.update(status='unresolved' if unknown else 'infeasible',ell=fixed)
    row.update(searched=searched,eligible=eligible,unknown=unknown)
    return row


def bound_grid(n,T,r,eps_list,table,empirical):
    extras = defaultdict(set)
    for e,m,*_ in empirical:
        extras[e].add(m)
    grid = bound_candidates(n,T,table,extras)
    for eps in eps_list:
        for policy in ('half','residual'):
            pick = choose(n,T,r,eps,1,'cmi',policy,1.,grid)
            if pick['eligible']:
                e,m = pick['ell'],pick['m']
                for ell in range(max(1,e-1),min(e+1,(n-1)//4)+1):
                    extras[ell].update(range(max(1,m-4),m+5))
                    extras[ell].update(max(1,round(m*v/100)) for v in range(75,126,5))
    return bound_candidates(n,T,table,extras)


def main():
    direct = load_direct()
    selected, fixed, alternatives, constructive, scalar = [],[],[],[],[]
    scan = None
    for n,r in cases():
        if scan is None or scan.r!=r:
            scan = Scan(r,max(SIZES) if r in FILLS else 256,None)
        table = []
        for ell in range(1,(n-1)//4+1):
            plan = schedule(n,ell)
            scales, mismatch = scan.scales(plan)
            scale = math.fsum(v*count for v,count in scales)
            table.append((ell,scale))
            scalar.append(dict(N=n,r=r,ell=ell,k=plan.k,scale=scale,max_quad_rel=mismatch))
        by_time = defaultdict(list)
        for T,eps in jobs(n,r):
            by_time[T].append(eps)
        for T,eps_list in by_time.items():
            values = direct[n,r,T]
            assert values, (n,r,T)
            bounds = bound_grid(n,T,r,eps_list,table,values)
            for eps in eps_list:
                for cutoff in (1,2):
                    for budget,grid in [('global',[]),('cmi',bounds),('empirical',values)]:
                        def search(policy='residual',factor=1.,**kwargs):
                            return choose(n,T,r,eps,cutoff,budget,policy,factor,grid,**kwargs)
                        selected.append(search())
                        constructive.append(search(constructive=True))
                        if budget!='global':
                            selected.append(search(policy='half'))
                            alternatives.append(search(allocation='size'))
                            if T==n and eps==.001 and cutoff==1 and r in FILLS:
                                fixed.extend(search(fixed=e) for e in FIXED)
                        if eps==.001 and r in FILLS and cutoff==1:
                            selected.extend(search(factor=v) for v in FACTORS[1:])
    dump(DATA/'selected.csv',selected)
    dump(DATA/'fixed.csv',fixed)
    dump(DATA/'size_allocation.csv',alternatives)
    dump(DATA/'constructive.csv',constructive)
    dump(DATA/'cmi_scales.csv',scalar,list(scalar[0]))
    metadata = dict(base=BASE,original_benchmark=ORIGINAL,
                    branch="research/newsom-levin-benchmark",
                    refinements=dict(cmi="all widths and integer m by interval bounds",
                                     measured="scripts/refine_measured.py:LAST and counts",
                                     dark_N=[1024,2048,3072,3200],dark_m_at_T1=32,
                                     extra_dark_T_equals_N=[3200],cutoff=1,
                                     eps=.001,allocation="uniform residual",factor=1.),
                    preparation_time=1,main_sizes=SIZES,fillings=FILLS,
                    main_times=['N',1],epsilon=.001,fixed=FIXED,sensitivity_N=256,
                    extra_fillings=EXTRA,precision=EPS,time_weights=FACTORS,
                    cutoff_exponents=[1,2],policies=['half','residual'],
                    steps='scripts/resource_scan.py:steps plus direct local refinements',
                    widths='scripts/resource_scan.py:widths and two adjacent refinements; CMI all widths',
                    python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                    arithmetic='binary64/complex128; cost logs natural internally, decimal reported')
    (DATA/'config.json').write_text(json.dumps(metadata,indent=2)+'\n')
    print(len(selected),'proxy records,',len(constructive),'constructive records')


if __name__=='__main__':
    main()
