"""Direct finite-marginal spatial budgets for candidate HHKL trees."""
import csv
import gzip
import io
import math
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.gaussian_modular import Patch
from src.modular_schedule import schedule
from scripts.cmi_integral import cmi, entropy_curvature

DATA = ROOT / 'data/modular_resources'
SIZES = (16, 24, 32, 40, 48, 56, 64, 72, 80, 96, 112, 128, 144, 160,
         176, 192, 208, 224, 240, 256, 288, 320, 384, 512, 768, 1024)
FILLS = (.1, .01, 0.)
EXTRA = (.05, .02, .005, .003, .001, .0001)
FIXED = (8, 16, 32, 64)
EPS = (.01, .001, .0001, .00001, .000001)


def cases():
    for r in FILLS:
        for n in SIZES:
            yield n, r
    for r in EXTRA:
        yield 256, r


def steps(T):
    if T == 0:
        return [1]  # placeholder, the optimizer returns an empty circuit
    if T <= 1:
        return [1,2,3,4,6,8,16,32]
    return sorted({1, *[max(1, round(T/t)) for t in
                        (.0625,.2,.4,.65,1,1.4,2,3,4,6,8,12)]})


def widths(n, r, T):
    """Integer width grid. Always include the largest genuine two-slab cut."""
    limit = (n-1)//4
    if n <= 128 or r == .5 or T == 0:
        return set(range(1,limit+1))
    candidates = {1, limit, limit-1, *FIXED}
    if r == 0:
        candidates.update(limit//j for j in (2,3,4,6,8))
        candidates.update([limit*3//4, limit*7//8])
    else:
        q = math.acosh(1-math.log1p(-2*r))
        # Locate the search window with the exponential length only.
        # Every estimate within it uses the actual finite sections.
        center = math.log(0.025*T*max(1,n*q/30)/.001)
        for offset in (-4,-2,-1,0,1,2,3,4,6,8,11):
            candidates.add(round((center+offset)/q))
        # Neighboring widths where a change of slab count affects cost.
        for k in range(2, n//4+1):
            edge = limit//(k-1)
            if center-3 <= q*edge <= center+7:
                candidates.add(edge)
        if n == 256:
            candidates.update(range(2,limit+1,2))
        if n <= 320 and r in FILLS:
            candidates.update(range(1,min(limit,round(17/q))+1,3))
    return {e for e in candidates if 1<=e<=limit}


def cmi_scale(eta, a, c):
    # The zero limit is for an exact identity. Scan.eta rejects numerical
    # underflow before invoking this formula on nonproduct inputs.
    if eta == 0:
        return 0.
    if not math.isfinite(eta) or eta < 0:
        raise ArithmeticError('unresolved CMI')
    return math.sqrt(eta)*(2+math.sqrt(2*(math.log(4)+min(a,c)*math.log(2)-math.log(eta))))


def theorem_cost(scales, t):
    if not t:
        return 0.
    if math.pi*abs(t) > 700:
        log_kappa = math.pi*abs(t)-math.log(2*math.pi)
        return math.fsum(count*math.exp(min(math.log(2.), log_kappa+math.log(scale)))
                         for scale,count in scales if scale > 0)
    kappa = math.sinh(math.pi*abs(t))/math.pi
    return math.fsum(count*min(2., kappa*scale) for scale,count in scales)


def compressed_writer(path):
    """Deterministic gzip headers, no build path or timestamp."""
    return io.TextIOWrapper(gzip.GzipFile(filename='',mode='wb',fileobj=path.open('wb'),
                                         mtime=0, compresslevel=6), newline='')


def product_state(u, r):
    """The symbol is exactly constant for these two parameter limits."""
    if not (0 <= r <= .5 and 0 <= u < math.inf):
        raise ValueError("require finite u >= 0 and 0 <= r <= 1/2")
    return u == 0 or r == .5


class Scan:
    def __init__(self, r, max_n, writer, u=1.):
        self.r = r
        self.u = u
        self.product = product_state(u, r)
        self.writer = writer
        self.curves = [] if self.product else [
            entropy_curvature(u, r, max_n, order) for order in (10,18)]
        self.measured = {}
        self.etas = {}

    def eta(self, a, b, c):
        if self.product:
            return 0., 0.
        key = a,b,c
        if key not in self.etas:
            lo,eta = [cmi(curve,a,b,c) for curve in self.curves]
            residual = abs(lo-eta)/eta if eta>0 else math.inf
            if not (eta>1e-290 and residual<1e-6):
                raise ArithmeticError((self.r,key,eta,residual))
            self.etas[key] = eta,residual
        return self.etas[key]

    def scales(self, plan):
        values, worst = [], 0.
        for (a,b,c,reverse),count in Counter(plan.patches).items():
            eta, rel = self.eta(a,b,c)
            values.append((cmi_scale(eta,a,c),count))
            worst = max(worst,rel)
        return values,worst

    def evaluate(self, plan, times, ceiling):
        """Reject a candidate early only if resolved partial sums exceed ceiling."""
        pending = {t: [0.,0.,0,0] for t in sorted(set(times))}
        counts = Counter(plan.patches)
        for a,b,c,reverse in sorted(counts,key=lambda p:sum(p[:3])):
            count = counts[a,b,c,reverse]
            # Reflection converts the reverse orientation into the forward one.
            x,z = (c,a) if reverse else (a,c)
            patch = None
            for tau, data in pending.items():
                if self.product or tau == 0:
                    # Exact cancellation on the input, including the phase.
                    # No numerical measurement has been made or rounded off.
                    data[2] += count
                    continue
                if data[0] > ceiling[tau]:
                    continue
                key = (x,b,z,tau)
                if key not in self.measured:
                    if patch is None:
                        patch = Patch(x,b,z,self.u,self.r)
                    result = patch.evaluate(tau)
                    e,f = result['error'],result['error_floor']
                    self.measured[key] = e,f
                    self.writer.writerow([self.r,x,b,z,tau,e,f,result['phase'],
                                          result['log_abs'],patch.min_occupation])
                e,f = self.measured[key]
                data[2] += count
                data[1] += count*f
                if e > f:
                    data[0] += count*e
                else:
                    data[3] += count
        return pending


def jobs(n,r):
    return [(n,eps) for eps in (EPS if n==256 and r in FILLS else (.001,))] + (
        [(1,.001)] if r in FILLS else [])


def run(n, r, scan, writer):
    per_time = {}
    for T,eps in jobs(n,r):
        per_time[T] = max(eps,per_time.get(T,0.))
    done = set()
    candidates = []
    def sample(ell, schedules):
        plan = schedule(n,ell)
        scales, mismatch = scan.scales(plan)
        limits = {}
        for T,m in schedules:
            tau = T/m
            limits[tau] = max(limits.get(tau,0.),per_time[T]/m)
        result = scan.evaluate(plan, limits, limits)
        for T,m in schedules:
            tau = T/m
            err,guard,checked,unresolved = result[tau]
            status = 'complete'
            if checked < len(plan.patches):
                status = 'rejected_partial'
            elif unresolved:
                status = 'below_floor'
            elif m*err>2*len(plan.patches)*m:
                raise ArithmeticError('invalid error norm')
            candidates.append((T,m,ell,m*err,status))
            done.add((T,m,ell))
            writer.writerow([n,r,T,m,ell,err,guard,checked,unresolved,status,
                             theorem_cost(scales,tau),mismatch])

    grid = {T:widths(n,r,T) for T in per_time}
    for ell in sorted(set.union(*grid.values())):
        sample(ell, [(T,m) for T in per_time if ell in grid[T] for m in steps(T)])
    # Directly measure neighboring integers at the best coarse point for each
    # tolerance. The same measurements feed both cutoffs and all weight sweeps.
    from src.resource_cost import total
    refinements = {}
    for T,eps in jobs(n,r):
        valid = [(total(schedule(n,e).sizes,T,m,eps-spatial)[0],m,e)
                 for time,m,e,spatial,flag in candidates
                 if time==T and spatial<eps and flag=='complete']
        if not valid:
            continue
        _,m0,e0 = min(valid)
        for e in range(max(1,e0-1),min((n-1)//4,e0+1)+1):
            for m in {m0-1,m0,m0+1,round(.86*m0),round(1.16*m0)}:
                if m>=1 and (T,m,e) not in done:
                    refinements.setdefault(e,set()).add((T,m))
    for e, pairs in sorted(refinements.items()):
        sample(e, sorted(pairs))


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    dest = DATA/'empirical.csv.gz'
    raw = DATA/'patches.csv.gz'
    with compressed_writer(dest.with_suffix('.partial')) as f, compressed_writer(raw.with_suffix('.partial')) as g:
        writer,detail = (csv.writer(h,lineterminator='\n') for h in (f,g))
        writer.writerow('N r T m ell B_partial sum_floor checked unresolved evaluation B_cmi quad_rel'.split())
        detail.writerow('r a ell c tau error floor phase log_abs min_occupation'.split())
        for r in FILLS+EXTRA:
            sizes = [n for n,x in cases() if x==r]
            scan = Scan(r,max(sizes),detail)
            for n in sizes:
                run(n,r,scan,writer)
                print(f'r={r} N={n} cumulative distinct patch measurements={len(scan.measured)}',flush=True)
    raw.with_suffix('.partial').replace(raw)
    dest.with_suffix('.partial').replace(dest)


if __name__=='__main__':
    main()
