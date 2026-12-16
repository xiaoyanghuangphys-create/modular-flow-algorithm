# Integer-size crossover check with direct Gaussian measurements

The [resource benchmark](modular_resource_benchmark.md) uses a sparse size grid at large $N$. To locate the onset of savings more precisely, we tested **every integer size from 16 through each previously sampled first win**. Each sweep used $u=1$, $\epsilon=10^{-3}$, the cutoff $\beta=\delta^2/(64D)$, time weight one and a uniform split of the actual residual tolerance. The reference cost is a global call at $T$. The sign-sensitive measurements include the normalization phases.

| $r$ | $T$ | Last size without a win → first win | $\ell$ | $m$ | Slabs | Measured $mB$ | Full circuit error | $\log_{10}(Q_{\rm local}/Q_{\rm global})$ |
|---:|:---:|---:|---:|---:|:---|---:|---:|---:|
| 0.1 | $N$ | 52 → **53** | 13 | 97 | 27, 26 | 0.00074278 | 0.00012074 | −0.81176 |
| 0.01 | $N$ | 176 → **177** | 44 | 562 | 89, 88 | 0.00088522 | 0.00017398 | −17.35498 |
| 0.1 | 1 | 32 → **33** | 8 | 2 | 17, 16 | 0.00054719 | 0.00037588 | −1.71560 |
| 0.01 | 1 | 84 → **85** | 21 | 5 | 43, 42 | 0.00094461 | 0.00060165 | −6.80060 |

All numbers to the right of the crossover refer to the first win. The neighboring sizes are consecutive for the tested step grid. A denser time search could still find earlier wins. The same caveat applies to other resource assumptions. In particular, a failed spatial sum does not preclude cancellation in a full circuit.

**Why one site matters.** Each winning size is $4\ell+1$. At $4\ell$ the same buffer gives just one slab, the global fallback. Adding a site admits a new two-slab tree with one extra site of buffer on each side of the cut. At $r=0.1,T=1$ sizes 29 to 32 already have a feasible width-seven tree. Precision is expensive there. At 32 sites the measured sum and guard leave only $3.0622\times10^{-6}$ to implement 90 block occurrences. The optimized 18-step proxy exceeds the global cost by 5.423 decades. At 33 sites the width-eight tree leaves $4.5281\times10^{-4}$ for ten occurrences. The local estimate is now cheaper by a factor of 52. The 18-step choice refines the 19-step choice on the original time grid.

At $r=0.01,N=T=177$ the guard is $5.26\times10^{-9}$. The remaining tolerance is $1.14773\times10^{-4}$, or $4.08445\times10^{-8}$ per block occurrence. For 562 steps the largest marginal has 89 sites and the query-cost proxy is $10^{50.3163}$ versus $10^{67.6713}$ globally. This comparison quantifies the dimension penalty of the [specified oracle construction](resource_model.md). Even the smaller estimate is extremely large.

## Coverage and numerical checks

The [refinement script](../scripts/refine_measured.py) covers 324 combinations of $N,T,r$. For $T=N$ the upper sizes are 56 and 192 in order of decreasing positive filling. For $T=1$ they are 40 and 96. The scan considers every genuine width $1\le\ell\le\lfloor(N-1)/4\rfloor$. It directly measures each distinct reflected triplet and time needed by the candidate, caching the result. No interpolation, extrapolation or assumed monotonicity in size, width or time enters the decision.

* For $T=1$ start with the integers 1 through 32. For $T=N$ use the [original step counts](../scripts/resource_scan.py) plus $m=\mathrm{round}(xT)$ for $x=1.5,2,3,4,8,32$.
* For **every width with a feasible coarse schedule**, rescan around the best current $m$. At each $f=0.20,0.08,0.03,0.01$ try the four counts $\max(1,\mathrm{round}(m(1+jf)))$ with $j=-2,-1,1,2$. Finally test both adjacent positive integers and move to any cheaper measured choice until neither improves the cost. An iteration guard aborts if that search exceeds 16 rounds. This refines local minima within a finite search.
* Stop an evaluation early only when the resolved terms alone exhaust the spatial tolerance. For a winner require every cut to exceed its numerical floor. Subtract both $mB$ and the sum of the time-accumulated floors before pricing the $mM$ occurrences. These guards are numerical diagnostics.
* The 6,076 width cases examined 132,347 schedules. A resolved partial sum rejected 126,865 of them early. Of the 324 size cases, 280 had no feasible measured tree, four had feasible but more expensive trees and 40 gave a win. No unresolved case affected this classification. No win reverted before its scan ended.
* Independently powering the 44 selected feasible ideal circuits confirmed that the signed error stayed below the measured patch sum. The largest ratio was 0.70711 rounded upwards. Every circuit error exceeded its diagnostic floor by a factor of at least 3,900. Re-evaluating all selected cuts outside the scan cache reproduced the stored $mB$ values at the reported precision. These checks exclude synthesis error.

## Files and commands

The [selected rows](../data/modular_resources/refined_measured.csv) use the same fields as the original proxy table. The [compact candidate table](../data/modular_resources/refined_measured_candidates.csv.gz) gives one record per integer width, with search and rejection counts and the best feasible time schedule where one exists. The columns `min_resolved_sum`, `sum_guard`, `sum_m` and `sum_status` describe the smallest time-accumulated sum of resolved terms on that width's grid. For `rejected_partial` this omits unmeasured terms and cannot price a schedule. The separate `best_m`, `spatial` and `spatial_floor` fields refer to the lowest-cost complete feasible choice. The [full-circuit checks](../data/modular_resources/refined_measured_checks.csv) include phase, unitarity and resolution diagnostics.

From the repository root, the focused commands are

~~~sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -m unittest tests.test_refine_measured -v
python3 scripts/refine_measured.py
~~~
