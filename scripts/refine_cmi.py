"""Bound the integer search for the nominal uniform-residual CMI proxy.

All arguments about optimality are conditional on the supplied numerical CMI
factors. No assumption of unimodality and no time-step grid are needed.
"""
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.modular_schedule import schedule
from src.resource_cost import baseline, total
from scripts.resource_scan import SIZES, Scan
from scripts.validate_schedule import save


def spatial(scale, time, m):
    """m times the uncapped sum. A value >= eps rules out this schedule."""
    if time == 0 or scale == 0:
        return 0.
    x = math.pi*abs(time)/m
    if x < 1.e-4:
        return scale*abs(time)*(1+x*x/6)
    if x < 300:
        return scale*abs(time)*(math.sinh(x)/x)
    # Capping only rejections avoids overflow for the initial direct call.
    return math.exp(min(math.log(2.), math.log(scale*m/math.pi)+x-math.log(2.)))


def best_steps(sizes, time, eps, scale):
    """Find the best feasible integer m, with an explicit finite tail exclusion."""
    if (not math.isfinite(scale) or scale < 0 or time <= 0 or not 0 < eps < 1
            or not math.isfinite(time)):
        raise ValueError("expected a positive clock and a nonnegative finite scale")
    if time*scale >= eps:
        return None
    # Residual is monotone increasing. First find its positive range.
    last = 1
    while spatial(scale, time, last) >= eps:
        last *= 2
    left, right = 1, last
    while left < right:
        mid = (left+right)//2
        if spatial(scale, time, mid) >= eps:
            left = mid+1
        else:
            right = mid
    first = left
    def cost(m, available):
        return total(sizes, time, m, available)[0]

    def value(m):
        return cost(m, eps-spatial(scale, time, m))

    best = value(last), last
    # For any m >= high the price at high with the limiting residual
    # is a lower bound. The full price diverges at least as m^2.
    high = last*2
    while cost(high, eps-time*scale) <= best[0]+1.e-11:
        high *= 2
    stack = [(first, high-1)]
    evaluated = 1
    while stack:
        lo, hi = stack.pop()
        if lo > hi:
            continue
        residual = eps-spatial(scale, time, hi)
        if cost(lo, residual) > best[0]+1.e-11:
            continue
        mid = (lo+hi)//2
        best = min(best, (value(mid), mid))
        evaluated += 1
        stack.extend(((mid+1, hi), (lo, mid-1)))
    price, m = best
    return dict(m=m, log10_cost=price, spatial=spatial(scale, time, m),
                first_feasible=first, excluded_from=high, evaluations=evaluated)


def optimize(n, r, times, scan, eps=.001):
    table = []
    for ell in range(1, (n-1)//4+1):
        terms, rel = scan.scales(schedule(n, ell))
        table.append((math.fsum(v*k for v,k in terms), ell, rel))
    for time in times:
        best = None
        count = 0
        for scale, ell, _ in table:
            if time*scale >= eps:
                continue
            plan = schedule(n, ell)
            opt = best_steps(plan.sizes, time, eps, scale)
            count += 1
            if best is None or opt["log10_cost"] < best["log10_cost"]:
                residual = eps-opt["spatial"]
                best = dict(ell=ell, k=plan.k, J=len(plan.patches), M=len(plan.sizes),
                            max_block=max(plan.sizes), tau=time/opt["m"],
                            delta=residual/(opt["m"]*len(plan.sizes)), **opt)
        g = baseline(n, time, eps)
        ratio = None if best is None else best["log10_cost"]-g
        status = "infeasible" if not count else ("win" if ratio < 0 else "loss")
        scale, ell, _ = min(table)
        yield dict(N=n, T=time, r=r, eps=eps, min_limit=time*scale, limit_ell=ell,
                   widths=len(table), feasible_widths=count,
                   quad_rel=max(v[2] for v in table), status=status, log10_global=g,
                   log10_ratio=ratio, **(best or {}))


def run():
    result = []
    for r in (.1, .01, 0.):
        sizes = sorted(set(SIZES) | (set(range(16, 257)) if r else {2048, 3072, 3200}))
        scan = Scan(r, max(sizes), None)
        rows = [row for n in sizes for row in optimize(n, r, (n, 1), scan)]
        for unit in (True, False):
            wins = [x for x in rows if (x['T'] == 1) == unit and x['status'] == 'win']
            print(r, 'T=1' if unit else 'T=N', wins[:1], flush=True)
        result.extend(rows)
    # Give infeasible rows the same explicit null fields as winning rows.
    fields = max(result, key=len).keys()
    save('refined_cmi.csv', [{f: row.get(f) for f in fields} for row in result])


if __name__ == "__main__":
    run()
