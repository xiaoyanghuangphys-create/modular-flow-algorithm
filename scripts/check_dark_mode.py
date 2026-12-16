"""Complete both comparisons and power the circuit even for rejected dark-mode cuts."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.validate_schedule import DATA, save, cmi_tree_budget
from src.modular_schedule import circuit_error, patch_errors, schedule


def main():
    rows = []
    for n in (64,128,256,512,768,1024):
        plan = schedule(n,(n-1)//4)
        assert plan.k==2
        for T,m in ((1,32),(n,n)):
            first,second = patch_errors(plan,T/m,1,0.)
            guard = m*(first['error_floor']+second['error_floor'])
            total = m*(first['error']+second['error'])
            bound,rel = cmi_tree_budget(plan,T/m,0.)
            actual = circuit_error(plan,T,m,1,0.)
            assert first['error']>first['error_floor'] and second['error']>second['error_floor']
            assert actual['error']<=total+guard+actual['floor'] and total<=m*bound+guard
            rows.append(dict(N=n,r=0.,T=T,ell=plan.ell,m=m,tau=T/m,
                m_forward=m*first['error'],m_reflected=m*second['error'],
                m_sum_measured=total,m_sum_floors=guard,m_sum_cmi=m*bound,quad_rel=rel,
                resolved=actual['error']>actual['floor'],**actual))
    DATA.mkdir(parents=True,exist_ok=True)
    save('dark_mode.csv',rows)
    print(len(rows),'full two-slab dark-mode checks')


if __name__=='__main__':
    main()
