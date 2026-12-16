"""Small explicit checks of the log-domain cost model and schedule decisions."""
import math
import unittest

from decimal import Decimal, localcontext
import numpy as np

from scripts.optimize_resources import choose, bound_candidates
from scripts.resource_scan import cmi_scale, theorem_cost, SIZES, steps
from src.modular_schedule import schedule
from src.resource_cost import baseline, block, total


class ResourceTests(unittest.TestCase):
    def test_cost_and_slicing(self):
        for cutoff, expected, integer in [(1,2.44281310e17,1475511113162619152),
                                           (2,2.23802593e22,134941373900246627011314)]:
            value = baseline(16,16,.001,cutoff)
            self.assertAlmostEqual(value,math.log10(expected),places=7)
            self.assertAlmostEqual(baseline(16,16,.001,cutoff,constructive=True),
                                   math.log10(integer),places=11)
            for m in (2,4,16,100):
                self.assertGreater(total((16,),16,m,.001,cutoff)[0],value)
            self.assertTrue(math.isfinite(baseline(100000,100000,1e-6,cutoff,constructive=True)))
        self.assertEqual(baseline(128,0,.001),-math.inf)

    def test_constructive_precision_and_global_optimum(self):
        # Independent high-precision evaluation, without binary64 log envelopes.
        residuals, gaps = [], []
        with localcontext() as context:
            context.prec = 85
            for n in SIZES:
                for T in (1,n):
                    for gamma in (1,2):
                        for eps in (.01,.001,.000001):
                            delta = Decimal(str(eps))
                            beta = delta**2/(64*2**(gamma*n))
                            h = 2*(2/beta).ln()
                            eta = delta/(4*h*T)
                            degree = 2*math.ceil((1/eta).ln()*(1+beta)/(2*beta))
                            outer = 3+math.ceil(12*h*T+9*(384/delta**2).ln())
                            natural_log = Decimal(2*(degree+1)*outer).ln()
                            direct = baseline(n,T,eps,gamma,constructive=True)
                            residuals.append(abs(direct*math.log(10.)-float(natural_log)))
                            for m in steps(T):
                                if m>1:
                                    sliced = total((n,),T,m,eps,gamma,constructive=True)[0]
                                    gaps.append(sliced-direct)
        self.assertLess(max(residuals),1e-12)
        self.assertEqual(len(gaps),2958)
        self.assertGreater(min(gaps),.615)

    def test_bounded_polynomial(self):
        s,delta,tau = 1,.9,3
        spec = block(s,tau,delta,constructive=True)
        beta = delta**2/(64*2**s)
        z = (1-beta)/(1+beta)
        n = math.ceil(spec['log_inv_eta']/(1-z))
        self.assertEqual(n,401)
        k = np.arange(1,n+1)
        coef = np.r_[math.log(2/(1+beta)), z**k/k]/spec['h']
        x = np.r_[np.linspace(0,beta,1025),np.linspace(beta,1,6001)]
        p = np.polynomial.chebyshev.chebval((1+beta**2-2*x**2)/(1-beta**2),coef)
        self.assertLess(max(abs(p)),1)
        retained = x>=beta
        self.assertLess(max(abs(p[retained]+np.log(x[retained])/spec['h'])),
                        math.exp(-spec['log_inv_eta']))

    def test_budget_and_unresolved(self):
        def pick(grid,policy='residual'):
            return choose(65,1,.01,.001,1,'empirical',policy,1.,grid)
        bad = [(8,1,.0001,0.,'below_floor'),(10,2,.0012,0.,'rejected_partial')]
        self.assertEqual(pick(bad)['status'],'unresolved')
        winner = (8,3,.0008,1e-10,'complete')
        row = pick(bad+[winner])
        self.assertEqual(row['ell'],8)
        self.assertEqual(row['M'],9)
        self.assertAlmostEqual(row['spatial']+row['spatial_floor']+
                               row['m']*row['M']*row['delta_max'],.001)
        self.assertEqual(pick([winner],'half')['status'],'infeasible')
        self.assertEqual(pick([(17,1,0.,0.,'complete')])['eligible'],0)
        sizes = schedule(65,8).sizes
        for allocation in ('uniform','size'):
            cost, err = total(sizes,1,3,.0002,allocation=allocation)
            naive = 3*sum(math.exp(block(s,1/3,err[s])['log_queries']) for s in sizes)
            self.assertAlmostEqual(sum(err[s] for s in sizes)*3,.0002)
            self.assertAlmostEqual(math.log10(naive),cost)

    def test_large_and_short_time_bound(self):
        v = cmi_scale(1e-18,1024,2048)
        self.assertEqual(theorem_cost([(v,2)],1024),4)
        self.assertEqual(theorem_cost([(v,2)],0),0.)
        test = bound_candidates(24,24,[(2,2*v)],{2:set()})
        for _,m,s,_,_ in test:
            self.assertAlmostEqual(s,min(2.,m*theorem_cost([(v,2)],24/m)))


if __name__ == '__main__':
    unittest.main()
