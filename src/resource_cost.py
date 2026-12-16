"""Logarithmic purification-query costs with explicit error budgets."""
from collections import Counter
from math import ceil, exp, fsum, log, log1p
from functools import lru_cache

LN2 = log(2.)
LN10 = log(10.)


def logsumexp(logs):
    largest = max(logs)
    return largest + log(fsum(exp(v - largest) for v in logs))


def block(s, tau, delta, cutoff=1, factor=1., constructive=False):
    """Return the natural log cost and intermediate log-domain diagnostics."""
    if not (s >= 1 and 0 < delta < 1 and cutoff in (1, 2) and factor > 0):
        raise ValueError("invalid dimension, accuracy, cutoff or time coefficient")
    if tau == 0:
        return dict(log_queries=-float('inf'))
    t = abs(tau)
    x = log(64.) + cutoff*s*LN2 - 2*log(delta)  # ln(1/beta)
    h = 2*(LN2 + x)
    y = log(4*h*max(1., t)) - log(delta)          # ln(1/eta_poly)
    w = log(32.) - 2*log(delta)                   # ln(1/b_sim)
    if constructive:
        # log(1-z) = log 2 + log beta - log(1+beta), z=(1-beta)/(1+beta).
        # Use the actual ceil at ordinary sizes and an upward log envelope
        # when the integer is too large to resolve in binary64.
        log_n_real = log(y) + x + log1p(exp(-x)) - LN2
        if log_n_real < 32:
            n = ceil(exp(log_n_real))
            inner = log(2*n + 1)
            log_n = log(n)
        else:
            log_n = log_n_real + log1p(exp(-log_n_real))
            inner = LN2 + log_n + log1p(.5*exp(-log_n))
        log_gap = 2*LN2 - x - 2*log1p(exp(-x))
        if max((LN2 + .5*(1+log_n-log_gap))/h, x/h + exp(-y)) > 1:
            raise ValueError("log polynomial boundedness check failed")
        outer = ceil(12*h*t + 9*(log(12.)+w)) + 3
    else:
        inner = x + log(y)
        outer = 2*factor*h*t + w
    return dict(log_queries=LN2 + inner + log(outer), log_inv_beta=x,
                h=h, log_inv_eta=y, log_inv_b=w, log_inner=inner, outer=outer)


@lru_cache(maxsize=16384)
def multiplicities(sizes):
    return tuple(Counter(sizes).items())


def total(sizes, T, steps, available, cutoff=1, factor=1., constructive=False, allocation="uniform"):
    """Return log10 total and per-size tolerances for a whole simulation."""
    if T == 0:
        return -float('inf'), {}
    if steps < 1 or available <= 0 or not sizes:
        raise ValueError("a schedule needs steps, blocks and residual tolerance")
    groups = multiplicities(sizes)
    if allocation == "uniform":
        weights = {s: 1. for s,count in groups}
    elif allocation == "size":
        # Minimize the leading dimension penalty times delta^-2. Cap the
        # range to keep every tolerance representable in double precision.
        weights = {s: exp(max(-60., (s-max(sizes))*cutoff*LN2/3)) for s,count in groups}
    else:
        raise ValueError("unknown allocation")
    norm = fsum(count*weights[s] for s,count in groups)
    errors = {s: available/steps * weights[s]/norm for s,count in groups}
    costs = [log(count) + block(s,T/steps,errors[s],cutoff,factor,constructive)["log_queries"]
             for s,count in groups]
    return (log(steps) + logsumexp(costs))/LN10, errors


def baseline(n, T, eps, cutoff=1, factor=1., constructive=False):
    return total((n,), T, 1, eps, cutoff, factor, constructive)[0]
