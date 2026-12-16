# Searching all positive integer step counts for the CMI proxy

[Resource benchmark](modular_resource_benchmark.md) · [Optimizer](../scripts/refine_cmi.py) · [Selected schedules and limits](../data/modular_resources/refined_cmi.csv) · [Independent checks](../scripts/check_refinements.py)

The nominal calculation fixes $u=1$, $\epsilon=10^{-3}$, the cutoff $\beta=\delta^2/(64D)$ and a uniform allocation of the actual residual. At each size we test every integer width from 1 through $\lfloor(N-1)/4\rfloor$. This covers every genuine decomposition in the specified family. We can eliminate the grid over time steps for **this** proxy because both the spatial allowance and the implementation price have useful monotonicity properties.

## Which widths can pass?

Fix a tree, take $t=|T|>0$ and let $S$ sum the numerical CMI factors over its actual oriented comparisons, with zero terms for exact product cuts.

$$
S=\sum_{j:I_j>0}\sqrt{I_j}\left[2+\sqrt{2\log(4d_j/I_j)}\right],
\qquad
p(m)=mS\frac{\sinh(\pi t/m)}{\pi}.
$$

The analytical inequality caps each one-step term at two. If any cap is active then the schedule already fails our tolerance. Thus $p(m)<\epsilon$ is equivalent to having a positive residual in the capped CMI test. Since $\sinh(x)/x$ increases with positive $x$, $p(m)$ decreases to $tS$ or is identically zero. A width passes at some finite step count **if and only if** $tS<\epsilon$. At $T=0$ the simulation itself is the identity and needs no calls.

The column `min_limit` is the minimum $tS$ across widths and `limit_ell` is a width attaining it. This is a feasibility test for an uncapped sum. It can exceed two and is never a lower bound on the physical error. The CMI values come from a positive integral with finite precision. No interval certification is claimed.

## Pricing a range without assuming a single minimum

Let $M$ be the number of block occurrences per step and $R$ the total tolerance available for implementation. For **fixed** $0<R<1$ write

$$
F(m,R)=m\sum_j Q(s_j,t/m,R/(mM)).
$$

The [oracle price](resource_model.md) has positive factors. At fixed $R$, each inverse cutoff $1/\beta_j$ grows as $m^2$ and $h_j$ increases. Absorbing the leading $m$ into the outer simulation factor leaves the two remaining factors

$$
\log\left(\frac{4h_j M\max(m,t)}{R}\right),\qquad
2wh_jt + m\log\left(\frac{32m^2M^2}{R^2}\right).
$$

Each is nondecreasing in $m$. Conversely all these factors decrease as $R$ increases for fixed $m$. Actual prices use $R(m)=\epsilon-p(m)$, which increases with $m$. On any feasible integer interval $[a,b]$ we therefore have

$$
F(m,R(m))\ge F(a,\epsilon-p(b)).
$$

For the tail $m\ge H$ we can instead use $F(H,\epsilon-tS)$. This last lower bound on **cost** diverges with $H$. Both bounds work even if the sequence of actual prices has multiple local minima.

1. Discard a width if $tS\ge\epsilon$. Otherwise double $m$ from one until it passes, then bisect for the first feasible integer.
2. Use the first feasible doubling point as an incumbent. Double a larger $H$ until the entire tail costs more than the incumbent even at the limiting residual.
3. Split the remaining integer interval at its midpoint. Skip an interval only when its lower price bound exceeds the current best by more than $10^{-11}$ in decimal log units. Otherwise evaluate the midpoint, update the best and process both remaining halves.
4. Select the lowest price across widths. The output records `first_feasible`, `excluded_from` and `evaluations` for the selected width. Cost sums use log space. For large hyperbolic arguments the implementation may clamp an already failing spatial total to two.

## Coverage and cross-checks

The [1,046 cases](../data/modular_resources/refined_cmi.csv) cover both clocks for every $N=16,\ldots,256$ at each positive filling plus the larger main sizes. Zero filling uses the main sizes and the three additional sizes 2,048, 3,072 and 3,200. All results are conditional on the numerical CMI inputs and floating-point cost evaluation.

| $r$ | $T$ | Last size without a win → first win | $\ell$ | $m$ | CMI $mB$ | Measured $mB$ | Ideal error |
|---:|:---:|---:|---:|---:|---:|---:|---:|
| 0.1 | $N$ | 68 → **69** | 17 | 339 | 0.00090050 | 0.00004608 | 0.00001023 |
| 0.01 | $N$ | 240 → **241** | 60 | 1,433 | 0.00092675 | 0.00003447 | 0.00000726 |
| 0.1 | 1 | 44 → **45** | 11 | 3 | 0.00080185 | 0.00005315 | 0.00003635 |
| 0.01 | 1 | 132 → **133** | 33 | 7 | 0.00093540 | 0.00005591 | 0.00003046 |

For every selected CMI width we enumerated all positive step counts below the excluded tail. We priced 289,013 feasible counts and reproduced each minimizing integer. [Recomputed circuit errors](../data/modular_resources/refined_checks.csv) use separate Gaussian products with scalar phases. On the original main sizes the new search improved 16 prices by at most 0.00363 decades and preserved the win, loss or infeasibility classifications. The earlier crossings come from testing intermediate sizes. The [measured search](refined_measured.md) has no matching monotonicity guarantee.

Run `make resource-refine` to regenerate the two searches and the dark-mode extension, then `make resource-audit` for the independent checks.
