"""Audit published budgets and independently power selected Gaussian circuits."""
import csv
import math
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.optimize_resources import dump, load_direct
from scripts.resource_scan import DATA
from scripts.validate_schedule import cmi_tree_budget
from src.modular_schedule import circuit_error, patch_errors, schedule
from src.resource_cost import baseline, block, total, LN10


def records(name):
    with (DATA/name).open() as f:
        yield from csv.DictReader(f)


def audit():
    scales = {(int(x['N']),float(x['r']),int(x['ell'])): float(x['scale'])
              for x in records('cmi_scales.csv')}
    direct = {(n,r,T,e,m): (s,f,flag) for (n,r,T),values in load_direct().items()
              for e,m,s,f,flag in values}
    verified = 0
    for name in ('selected.csv','constructive.csv','fixed.csv','size_allocation.csv'):
        integer = name=='constructive.csv'
        allocation = 'size' if name=='size_allocation.csv' else 'uniform'
        for row in records(name):
            n,T,gamma = (int(row[k]) for k in ('N','T','cutoff'))
            r,eps,w = (float(row[k]) for k in ('r','eps','factor'))
            global_cost = baseline(n,T,eps,gamma,w,integer)
            status = row['status']
            assert math.isfinite(global_cost) and global_cost == float(row['log10_global'])
            if status in ('infeasible','unresolved'):
                assert not row['log10_cost'] and int(row['eligible'])==0
                assert (status=='unresolved') == (int(row['unknown'])>0)
                continue
            if status=='global':
                assert int(row['k'])==1 and int(row['m'])==1 and float(row['spatial'])==0
                assert not row['ell'] or 4*int(row['ell'])>=n
                assert float(row['log10_cost'])==global_cost
                continue
            ell,m = int(row['ell']), int(row['m'])
            plan = schedule(n,ell)
            assert plan.k == int(row['k']) > 1 and max(plan.sizes)==int(row['max_block'])
            assert 2*(plan.k-1)==int(row['J']) and 4*plan.k-3==int(row['M'])
            amount = float(row['implementation'])
            if row['budget']=='empirical':
                spatial,guard,flag = direct[n,r,T,ell,m]
                assert flag=='complete'
            else:
                spatial = m*scales[n,r,ell]*math.sinh(math.pi*T/m)/math.pi
                guard = 0.
            assert math.isclose(spatial,float(row['spatial']),rel_tol=1e-11)
            assert guard==float(row['spatial_floor'])
            assert spatial+guard+amount <= eps*(1+1e-12) and amount>0
            cost,d = total(plan.sizes,T,m,amount,gamma,w,integer,allocation)
            assert math.isclose(m*math.fsum(d[s] for s in plan.sizes),amount,rel_tol=1e-14)
            assert min(d.values())==float(row['delta_min']) and max(d.values())==float(row['delta_max'])
            assert cost==float(row['log10_cost']) and cost-global_cost==float(row['log10_ratio'])
            assert status==('win' if cost<global_cost else 'loss')
            assert int(row['native_rotations'])==m*sum(s*s for s in plan.sizes)+1
            verified += 1
    print('Verified',verified,'feasible local rows across all four optimization tables')


def selected_checks():
    checks, worked = [],[]
    for row in records('selected.csv'):
        n,T = int(row['N']),int(row['T'])
        if (n not in (56,72,128,192,256,512) or row['status'] not in ('win','loss')
                or float(row['r']) not in (.01,.1) or float(row['eps'])!=.001
                or row['policy']!='residual' or float(row['factor'])!=1 or int(row['cutoff'])!=1):
            continue
        ell,m,r = int(row['ell']),int(row['m']),float(row['r'])
        plan = schedule(n,ell)
        actual = circuit_error(plan,T,m,1,r)
        cuts = patch_errors(plan,T/m,1,r)
        observed = m*math.fsum(x['error'] for x in cuts)
        guard = m*math.fsum(x['error_floor'] for x in cuts)
        resolved = all(x['error']>x['error_floor'] for x in cuts)
        cmi,rel = cmi_tree_budget(plan,T/m,r)
        predicted = observed if row['budget']=='empirical' else m*cmi
        assert math.isclose(predicted,float(row['spatial']),rel_tol=1e-6)
        assert row['budget']!='empirical' or resolved
        assert actual['error']<=observed+guard+actual['floor']
        assert observed<=m*cmi+guard
        checks.append(dict(N=n,T=T,r=r,budget=row['budget'],ell=ell,m=m,**actual,
                           m_sum_measured=observed,m_sum_floors=guard,all_cuts_resolved=resolved,
                           m_sum_cmi=m*cmi,quad_rel=rel))
        if n==T==256 and r==.01 and row['budget']=='empirical':
            for mode,sizes,steps,delta in [('global',(n,),1,.001),
                                            ('tree',plan.sizes,m,float(row['delta_min']))]:
                for s,count in Counter(sizes).items():
                    q = block(s,T/steps,delta)
                    worked.append(dict(mode=mode,sites=s,multiplicity=count,m=steps,tau=T/steps,
                        delta=delta,beta=math.exp(-q['log_inv_beta']),h=q['h'],
                        eta=math.exp(-q['log_inv_eta']),b_sim=math.exp(-q['log_inv_b']),
                        log10_inner=q['log_inner']/LN10,outer=q['outer'],
                        log10_single=q['log_queries']/LN10,
                        log10_contribution=(q['log_queries']+math.log(count*steps))/LN10))
    for name,rows in [('chosen_checks.csv',checks),('worked_blocks.csv',worked)]:
        dump(DATA/name,rows,list(rows[0]))
    print(len(checks),'independently powered chosen circuits,',len(worked),'cost components')


if __name__=='__main__':
    audit()
    selected_checks()
