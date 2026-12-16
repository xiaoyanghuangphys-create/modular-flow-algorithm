"""Validate full coherent circuits, the short-step limit and gate estimates."""
import csv
import math
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from scripts.cmi_integral import cmi, entropy_curvature
from scripts.resource_scan import cmi_scale, product_state, theorem_cost
from src.gaussian_modular import Patch
from src.modular_schedule import circuit_error, gate_counts, patch_errors, schedule
from tests.test_schedule import fock_circuit_error

DATA = ROOT/'data'/'modular_resources'
EPS = 1e-3


def save(name, rows):
    with (DATA/name).open('w',newline='') as f:
        out = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


@lru_cache(maxsize=None)
def curvatures(n, r, u=1.):
    return [entropy_curvature(u,r,n,q) for q in (10,18)]


def cmi_tree_budget(plan, time, r, u=1.):
    if product_state(u,r) or time == 0 or not plan.patches:
        return 0., 0.
    budgets, mismatch = [], 0.
    curves = curvatures(plan.n,r,u)
    for a,b,c,_ in plan.patches:
        check, eta = [cmi(cv,a,b,c) for cv in curves]
        if not (eta > 0 and abs(check-eta)/eta < 1e-6):
            raise ArithmeticError('unresolved validation CMI')
        mismatch = max(mismatch,abs(check-eta)/eta)
        if math.pi*abs(time) > 700:
            budgets.append(theorem_cost([(cmi_scale(eta,a,c),1)], time))
            continue
        log_factor = math.log(4)+min(a,c)*math.log(2)-math.log(eta)
        bound = math.sinh(math.pi*abs(time))/math.pi*math.sqrt(eta)*(2+math.sqrt(2*log_factor))
        budgets.append(min(2.,bound))
    return math.fsum(budgets), mismatch


def validation_rows():
    # Encompasses Fock comparisons, an asymmetric tree, large T and examples
    # on both sides of the chosen spatial budget.
    cases = [(5,1,0.,.2,1),(5,1,.01,.2,1),(6,1,.01,1.,4),(6,2,.01,1.,4),
             (17,2,.1,0.,4),(17,2,0.,1.,16),(65,8,.01,1.,4),(65,8,0.,1.,4),
             (65,8,.1,1.,1),(65,12,.1,1.,1),(65,16,.1,65.,65),
             (128,28,.01,1.,1),(128,20,.1,128.,128),(128,28,.1,128.,128),
             (256,32,.01,1.,1),(256,48,.01,1.,1),(256,16,.1,256.,256),
             (256,24,.1,256.,256),(128,28,0.,128.,128)]
    validations, gates = [], []
    for n,ell,r,T,m in cases:
        tau = T/m
        p = schedule(n,ell)
        direct = circuit_error(p,T,m,1,r)
        single = patch_errors(p,tau,1,r)
        local_sum = m*sum(v['error'] for v in single)
        local_guard = m*sum(v['error_floor'] for v in single)
        floor_ok = T == 0 or all(v['error']>v['error_floor'] for v in single)
        cmi_bound, mismatch = cmi_tree_budget(p,tau,r)
        fock = fock_circuit_error(p,T,m,1,r) if n <= 6 else None
        if direct['error'] > local_sum+direct['floor']+local_guard:
            raise ArithmeticError('local patch budget below direct circuit error')
        if local_sum > m*cmi_bound+local_guard:
            raise ArithmeticError('finite-time CMI bound below measured budget')
        fields = dict(N=n,ell=ell,r=r,u=1,T=T,m=m,tau=tau,k=p.k,J=len(p.patches),M=len(p.sizes))
        validations.append(dict(**fields,actual=direct['error'],actual_floor=direct['floor'],
            phase=direct['phase'],log_abs=direct['log_abs'],
            unitarity_defect=direct['unitarity_defect'],actual_fock=fock,
            fock_abs_difference=abs(direct['error']-fock) if fock is not None else None,
            m_sum_measured=local_sum,m_sum_floors=local_guard,all_cuts_resolved=floor_ok,
            m_sum_cmi=m*cmi_bound,cmi_max_quad_discrepancy=mismatch))
        if T == 0 or p.k == 1:
            continue
        for mode, sizes, repeats, spatial in [('global',(n,),1,0.),('tree',p.sizes,m,m*cmi_bound)]:
            budget = EPS-spatial
            counts = gate_counts(sizes,repeats,budget)
            tol = counts['rotation_tolerance']
            # Round to a b-bit angular grid modulo 2*pi. Worst angle error pi/2^b.
            bits = math.ceil(math.log2(math.pi/tol)) if tol else None
            gates.append(dict(**fields,mode=mode,epsilon=EPS,m_sum_cmi=spatial,
                synthesis_budget=budget if budget>0 else None,**counts,
                bits_per_native_angle=bits,feasible=bool(budget>0)))
    return validations,gates


def small_step_rows():
    rows = []
    for r in (0.,.01,.1):
        for a,b,c,rev in [(8,8,8,False),(14,8,43,False),(8,8,35,True)]:
            cut = Patch(c,b,a,1,r) if rev else Patch(a,b,c,1,r)
            for m in (1,2,4,16,64,256,1024,4096):
                T = 1.
                obs = cut.evaluate(T/m)
                ratio = m*obs['error']/(T*cut.slope)
                rows.append(dict(u=1,r=r,a=a,ell=b,c=c,reverse=rev,T=T,m=m,tau=T/m,
                                 error=obs['error'],error_floor=obs['error_floor'],
                                 m_error=m*obs['error'],T_slope=T*cut.slope,ratio=ratio))
            if abs(ratio-1) > 2e-6:
                raise AssertionError('short-step derivative check')
    return rows


if __name__ == '__main__':
    DATA.mkdir(parents=True,exist_ok=True)
    validation, gates = validation_rows()
    save('schedule_validation.csv',validation)
    save('gaussian_gates.csv',gates)
    save('short_step.csv',small_step_rows())
    print(f'{len(validation)} full circuits, {len(gates)} gate budgets and 9 short-step series')
