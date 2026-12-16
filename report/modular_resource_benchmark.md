# When do spatial patches reduce the cost of modular flow?

[Figure 3, vector PDF](../figures/modular_resources/fig3_modular_resources.pdf) · [Numerical tables](../data/modular_resources/) · [Oracle model and proofs](resource_model.md) · [Circuit and gate checks](schedule_checks.md) · [Reproduction](#reproduction)

At modular time $T=N$ and coherent tolerance $\epsilon=10^{-3}$, the first measured savings occurred at **53 sites for $r=0.1$ and 177 sites for $r=0.01$**. Using the conditional mutual information (CMI) inequality moved these crossings to **69 and 241 sites**. A longer Markov length requires a wider cut here, delaying the reduction in the largest block size.

At the dark mode $r=0$ the time horizon matters. Neither budget admitted a decomposed schedule through the main grid of 1,024 sites. In a [larger two-slab test](#dark-mode-and-the-limits-of-patch-addition) at **3,200 sites**, the measured budget passed for $T=1$. The same cut at $T=N$ missed the budget by more than three orders of magnitude.

The comparison prices a particular way of implementing Lim–Kim with one global purification oracle. Reducing the largest many-body dimension can outweigh the cost of repeated calls at much tighter precision. Absolute query estimates remain enormous. A compiler that knows the covariance gives a useful counterexample to a broader interpretation of this saving.

![Total purification-query cost proxy versus sites with feasibility strips for three fillings](../figures/modular_resources/fig3_modular_resources.png)

**Figure 3.** All curves have $u=1$, $T=N$ and $\epsilon=10^{-3}$. The ordinate is the decimal logarithm of the total query-cost proxy. The main curves use the original size grid plus each first win. They include the refined schedules wherever available. The fixed widths retain their original grids. Blue uses Gaussian measurements and orange uses the CMI theorem evaluated numerically. Gray lines keep the measured buffer width fixed and optimize the step count. The strips distinguish a genuine win, an exhausted spatial budget, a measurement below numerical resolution and a one-slab fallback. A missing local curve has no cost assigned. Lines guide the eye between sampled sizes. [Fixed widths, including $\ell=8$ and both budgets](../data/modular_resources/fixed.csv)

## Crossover brackets

These pairs bracket the first cheaper decomposed schedule using **consecutive integer sizes** in the positive-filling scans. The nominal proxy uses $\beta=\delta^2/(64D)$, time weight one and a uniform split of the actual residual among all occurrences. A single slab counts as global. At both positive fillings each win persisted at subsequent tested sizes through 1,024.

| Filling | Modular time | Measured patches | CMI inequality |
|---:|:---:|---:|---:|
| 0.1 | $N$ | 52 → **53** | 68 → **69** |
| 0.01 | $N$ | 176 → **177** | 240 → **241** |
| 0.1 | 1 | 32 → **33** | 44 → **45** |
| 0.01 | 1 | 84 → **85** | 132 → **133** |
| 0 | $N$ or 1 | none on main grid | none on main grid |

We scanned every genuine width from 16 sites through each positive-filling crossover. The [direct measurements](refined_measured.md) use a finite search over step counts, so an untested $m$ might give an earlier win. The [CMI optimizer](refined_cmi.md) covers every positive integer $m$ for the nominal proxy, conditional on the numerical integrals. We independently [powered the ideal circuit](../data/modular_resources/refined_checks.csv) for all eight first wins.

Each first win occurs at $N=4\ell+1$. One site earlier the same half-band width gives only a single slab. A tighter cut may already fit but cost too much. For $N=32,T=1,r=0.1$, $\ell=7$ and $m=18$, the spatial sum and its guard leave just $3.06\times10^{-6}$ to implement 90 blocks. This costs **5.42 decades more** than the direct call. At 33 sites, width eight and two steps save a factor of 52.

At $N=T=177,r=0.01$, the two unequal slabs have 89 and 88 sites. Each of 562 steps also uses an 88-site band and two inverse 44-site halves. The measured sum is 0.00088522 with a guard of $5.26\times10^{-9}$. The full ideal circuit gives 0.00017398. The numerical CMI sum for this same schedule is 0.01970, too large to certify it. The local and global proxy values are $10^{50.316}$ and $10^{67.671}$ respectively. With known covariances the separate unfused compiler instead uses **15,331,923 local rotations versus 31,330 global**.

![Local to global log cost ratios for both modular times and each filling](../figures/modular_resources/resource_ratios.png)

**Relative costs.** Negative values favor decomposition. The hollow point marks a feasible loss. Crosses at zero filling indicate that no searched local schedule passed the budget test. [Vector PDF](../figures/modular_resources/resource_ratios.pdf)

## A worked comparison at 256 sites

Fix $N=T=256$, $r=0.01$ and $\epsilon=10^{-3}$. Both trees selected on the original grid below have two 128-site slabs and $\ell=63$. They differ substantially in time slicing. For comparison with the constructive bound we retain the original search grid in this table. The last two columns give $\log_{10}$ costs, each optimized independently. The integer column uses a particular sufficient polynomial degree and a simulation bound with explicit constants.

| Method | Steps | Spatial budget $mB$ | Per occurrence $\delta$ | Proxy | Integer bound |
|---|---:|---:|---:|---:|---:|
| Direct global | 1 | 0 | $10^{-3}$ | 91.771 | 92.549 |
| Measured patches | 99 | 0.000212715 | $1.59045\times10^{-6}$ | **59.014** | **59.799** |
| CMI bound | 608 | 0.000675892 | $1.06614\times10^{-7}$ | 61.473 | 62.289 |

The 99-step schedule has $\tau=256/99$. Each step uses a forward 126-site band, two inverse 63-site halves and two forward slabs. Allowing an extra $9.94\times10^{-9}$ for the summed numerical floor leaves 0.000787275 for 495 occurrences. For one slab, $\beta=1.16151\times10^{-52}$, $h=240.556$, $\eta=6.39206\times10^{-10}$ and $b_{\rm sim}=7.90483\times10^{-14}$. Its proxy is $2\times10^{53.260714}\times1274.255=10^{56.66700}$. The total is

$$
99\left(10^{56.05979}+2\cdot10^{36.89260}+2\cdot10^{56.66700}\right)
\simeq 10^{59.01425}.
$$

The direct call uses $\delta=10^{-3}$ and $\beta=1.34940\times10^{-85}$. Its larger dimension drives the $10^{91.77064}$ estimate. The resulting local/global ratio is about $1.75\times10^{-33}$. The [per-size arithmetic](../data/modular_resources/worked_blocks.csv) includes all prefactors. The [model appendix](resource_model.md#worked-global-call) works out an additional small instance with integer counts.

Directly powering the 99-step ideal circuit gives error $2.3242\times10^{-5}$. The CMI bound for **that same schedule** is 0.10646, far above tolerance. At 608 steps the direct error is $2.2124\times10^{-6}$ and the measured patch sum is $2.1370\times10^{-5}$. These checks exclude synthesis and clean-work leakage. The CMI method needs shorter steps because its finite-time prefactor grows as $\sinh(\pi|\tau|)$.

Searching all positive integer step counts for the nominal CMI proxy improves the grid result slightly. At the same width 63, $m=612$ gives $mB=0.000673584$, $\delta=1.06672\times10^{-7}$ and $\log_{10}Q_{\rm total}=61.473198$. The directly measured sum is $2.13355\times10^{-5}$ and the powered ideal error is $2.23609\times10^{-6}$.

## What is being simulated?

We take the normalized contiguous marginal of the infinite Gaussian chain with occupation symbol

$$
G_r(k)=\tfrac12-(\tfrac12-r)e^{-u(1+\cos k)}.
$$

Every block uses a marginal of this same state. Preparation time $u$ is fixed at one. The supplied input is a purification of the $N$-site marginal $\rho_N$. The untouched reference $R$ and all initially clean work $W$ enter the target

$$
\left\|V(|0\rangle_W|\Psi_\rho\rangle)-
 |0\rangle_W(\rho_N^{iT}\otimes I_R)|\Psi_\rho\rangle\right\|_2\le\epsilon.
$$

HHKL Appendix A, Eqs. (11)–(13) and Figures 2–3, combine a measured overlap error with the number of spacetime blocks and the cost per simulated block. Here we keep that sequence of calculations, replacing their fitted physical-time law and T-gate compiler with finite-marginal modular errors and a purification-query model. The [source audit](resource_model.md#source-audit) covers [HHKL v4, Appendices A and E](https://arxiv.org/pdf/1801.03922v4), [Lim–Kim v2, Eqs. (5)–(14)](https://arxiv.org/pdf/2508.16826v2) and [Newsom–Levin v3, Appendix H](https://arxiv.org/pdf/2610.12929v3).

### Spatial and temporal accounting

For buffer $\ell$, take $k=\max(1,\lceil N/(4\ell)\rceil)$ nearly equal slabs. Recursively split adjacent groups at the middle slab boundary. At each cut put adjacent half-bands $Y,Z$ of length $\ell$ inside the two children $XY,ZW$. Write $U_X=\rho_X^{i\tau}$. The two comparisons approximate $U_{XYZW}$ by $U_{XY}U_Y^\dagger U_{YZW}$ and then $U_{YZW}$ by $U_{ZW}U_Z^\dagger U_{YZ}$. The second comparison is reflected. Only disjoint supports are commuted. In chronological order the three layers apply full bands, inverse half-bands and forward slabs. There are $J=2(k-1)$ comparisons and $M=4k-3$ occurrences per step. At $N=65,\ell=8$ the slab lengths are 22, 22 and 21. Two 16-site bands and four inverse 8-site halves bring the total to nine occurrences.

The two triplets use $I(X:ZW\mid Y)$ and $I(Y:W\mid Z)$ in nats. For each $(A,B,C)$ we either measure the phase-sensitive error on the corresponding purification or use the supplied inequality

$$
b_j=\min\left\{2,\frac{\sinh(\pi|\tau|)}{\pi}\sqrt{I_j}
 \left[2+\sqrt{2\log(4d_j/I_j)}\right]\right\},
\qquad d_j=2^{\min(|A|,|C|)},\qquad b_j(0\ {\rm CMI})=0.
$$

Let $B$ be the sum of the chosen $J$ terms. Since an exact marginal modular unitary preserves its own density, its weighted forward and adjoint comparison errors agree. Peeling off the ideal parent or the ideal right-hand patch puts each child comparison on its original marginal. The exact powers on the right in the time telescoping sum preserve the input density and clean work. The [full weighted proof](resource_model.md#composition-on-a-purification) gives the sufficient test

$$
m\left(B+\sum_{j=1}^M\delta_j\right)\le\epsilon.
$$

This reasoning depends on the patch order and stationarity. A failed test leaves open the possibility of cancellation in the actual circuit.

### Oracle pricing

A common global purification unitary $P$ on fresh registers, a subsystem SWAP and $P^\dagger$ encode the desired marginal at normalization one. Controlling just the SWAP implements the controlled encoding. In either orientation each encoding costs two global queries. The input is supplied, so preparing it instead would add one call to both methods. Classical geometry caching never removes a physical occurrence.

For $s$ sites set $D=2^s$, $\beta=\delta^2/(64D^\gamma)$, $h=2\log(2/\beta)$, $\eta=\delta/[4h\max(1,|\tau|)]$ and $b_{\rm sim}=\delta^2/32$. The retained logarithm approximation contributes at most $\delta/4$ in phase even for long steps. Orthogonal Schmidt vectors bound the spectral tail by $2\sqrt{D\beta}\le\delta/4$ for both $\gamma=1$ and 2. A clean top-block error $b_{\rm sim}$ contributes at most $\sqrt{2b_{\rm sim}}=\delta/4$ in vector norm. The last quarter covers numerical phase and gate synthesis. The physical cutoff is on many-body eigenvalues.

With natural logs and unit inner and outer prefactors, the plotted proxy is

$$
Q=2\beta^{-1}\log(1/\eta)\,[\,2wh|\tau|+\log(1/b_{\rm sim})\,],
\qquad Q_{\rm total}=m\sum_j Q(s_j,T/m,\delta_j).
$$

The factor $2h$ is the normalization when encoding half the bounded log polynomial. The additive precision cost survives at short times. We evaluate totals by log-sum-exp and compare with the cheapest global call using the entire tolerance. A direct global call is optimal for this proxy even allowing unequal slicing. The [explicit polynomial and integer comparison](resource_model.md#finite-integer-upper-bound) also show why direct simulation minimizes the constructive upper bound over equal slices. Known gates, workspace, inverse calls and synthesis precision are treated [separately](resource_model.md#common-access-model).

## Dependence on filling, time and accuracy

At fixed nonzero time for equal intervals and $r>0$ the [exponential rates](modular_length.md) give $\xi_M=1/(2q)$ and $\xi_{\rm mod}=1/q$ with $q=\operatorname{arcosh}[1-\log(1-2r)/u]$. The CMI length grows from 0.762 sites at $r=0.1$ to 2.492 at $r=0.01$. At 256 sites and $T=N$ the measured optimum changes from four slabs of 64 sites to two slabs of 128 sites. At $r=0.005$ the length reaches 3.530 sites and the latter tree needs 742 steps, spending 90.2% of the tolerance on space. The CMI budget is already exhausted for every tested local choice there. No local choice passed either budget at $r=0.003,0.001,0.0001$ or 0 at this size and tolerance.

![Filling and accuracy scans at 256 sites with infeasible cells marked](../figures/modular_resources/resource_sensitivity.png)

**Sensitivity at $N=T=256$.** Entries are decimal log ratios. At $r=0.01$ the measured schedule still wins at $\epsilon=10^{-4}$ with $m=212$, while the CMI search finds no feasible tree. At $10^{-5}$ and $10^{-6}$ both searches fail. At $r=0.1$ both methods retain a win down to $10^{-6}$. [Vector PDF](../figures/modular_resources/resource_sensitivity.pdf)

![Buffer size, largest block, time steps and spatial budget use for each selected schedule](../figures/modular_resources/resource_schedules.png)

**Selected schedules.** Integer changes in slab count explain many jumps. With $r=0.01$, the measured search moves from two slabs at $N=384$ to three at 512. The largest block shrinks from 192 to 171 sites as the system grows. A global calculation always sees all $N$ sites. [Vector PDF](../figures/modular_resources/resource_schedules.pdf)

### Changing the resource assumptions

To isolate the effect of each assumption we use the same [original grid](../data/modular_resources/selected.csv) throughout this section and the sensitivity figure. Its nominal first measured and CMI wins were 56 and 72 sites at $r=0.1,T=N$, and 192 and 256 at $r=0.01,T=N$. At $T=1$ these pairs were 40 and 48, then 96 and 144. The finer scans above apply to the nominal assumptions only.

* **Cutoff and integer degrees.** Reoptimizing both sides with $\gamma=2$ preserves all four positive-filling crossover brackets in the uniform residual comparison. At $N=T=256,r=0.01$ the measured log ratio changes from $-32.76$ to $-71.37$. The conservative cutoff penalizes the larger global dimension more heavily. Using the explicit integer upper bounds preserves the sampled crossings for both cutoffs. Ratios of sufficient upper bounds describe these prescriptions only.
* **Relative simulation constant.** For $\gamma=1$ the four weights $w=0.1,2/3,1,10$ give the same first wins on both main time grids. At the worked point measured log ratios range from $-32.77$ to $-32.67$. The CMI ratio ranges from $-30.36$ to $-29.94$ and the selected step count varies between 576 and 636.
* **Splitting the tolerance.** Reserving half for space and half for implementation moves the $T=N$ first wins for $r=0.1$ to 64 and 80 sites (measured and CMI). For $r=0.01$ they occur at 192 and 288. At $T=1$ the respective pairs are 40 and 56, then 112 and 160. Allowing the full positive residual can make a schedule feasible even when the half split fails.
* **Unequal errors.** Minimizing just the leading $\sum_j D_j^\gamma/\delta_j^2$ penalty at fixed sum gives weights proportional to $D_j^{\gamma/3}$. We normalize the largest weight to one and floor the others at $e^{-60}$ for representability. This heuristic reduces the worked measured proxy from 59.014 to 58.444 decades, selecting $\ell=62$ and $m=99$. It leaves the main $T=N$ crossover brackets unchanged. At $T=1,r=0.1,\gamma=2$ it turns the 32-site measured loss into a modest win. [Alternative allocations](../data/modular_resources/size_allocation.csv)

## Dark mode and the limits of patch addition

On the main grid through 1,024 sites, all 7,641 dark-mode measured candidates reached the rejection threshold using a resolved partial sum. Even the smallest such time-accumulated partial sum, 0.00144078 at $N=1024,T=1$, exceeds $10^{-3}$. The CMI search also fails at every width. For example at 1,024 sites the smallest sum of time-independent CMI factors is 0.05288. Before the cap, $m\sinh(\pi T/m)/\pi\ge T$. If any individual cap is active it alone exhausts the tolerance. Hence no further time slicing will rescue this CMI test at that size.

We also **completed both patch measurements and the full circuit** for the widest genuine two-slab cuts, independently of early stopping. The following examples use $r=0$. All errors keep the scalar phase.

| $N$ | $\ell$ | $T$ | $m$ | Ideal circuit error | Measured $mB$ | CMI $mB$ |
|---:|---:|---:|---:|---:|---:|---:|
| 256 | 63 | 1 | 32 | 0.006858 | 0.012071 | 0.12305 |
| 512 | 127 | 1 | 32 | 0.00344 | 0.00606 | 0.07972 |
| 1,024 | 255 | 1 | 32 | 0.001725 | 0.003035 | 0.05297 |
| 256 | 63 | 256 | 256 | 0.13289 | 4.5695 | 115.62 |
| 512 | 127 | 512 | 512 | 0.09159 | 4.5871 | 149.81 |
| 1,024 | 255 | 1,024 | 1,024 | 0.05401 | 4.5959 | 199.06 |

At $T=N$ the measured sum is nearly constant in these three rows even while the full error falls. A sum can exceed two because the triangle inequality loses cancellation. At $T=1$ both quantities fall with increasing width. These finite-section results leave open other schedules, larger sizes and sharper composition bounds. The equal-interval length relation has no uniform large-time implication. [All twelve dark-mode checks](../data/modular_resources/dark_mode.csv)

### Extending the widest two-slab family

![Dark-mode error versus size for fixed time and time proportional to size](../figures/modular_resources/resource_dark.png)

**Dark-mode extension.** The cut has $\ell=\lfloor(N-1)/4\rfloor$. We use $m=32$ for $T=1$ and $m=N$ for $T=N$. Beyond 1,024 sites we measured the two patches at 2,048 and 3,072 for the short clock and at 3,200 for both clocks. We powered both circuits at 3,200. [Vector PDF](../figures/modular_resources/resource_dark.pdf) · [Measurements and guards](../data/modular_resources/dark_extended.csv)

At $T=1$, $mB=0.00101317$ at 3,072 sites. At 3,200 sites it falls to 0.000972667. With the $2.4830\times10^{-6}$ guard, the remaining $2.4850\times10^{-5}$ funds 160 occurrences at $\delta=1.5531\times10^{-7}$ each. Powering the ideal circuit gives **0.000552713** with a $3.35\times10^{-6}$ floor. This brackets a change for one family between 3,072 and 3,200 sites. We have not located the earliest dark-mode win over all widths or step counts. The local proxy is $10^{502.875}$ versus $10^{976.578}$ globally. The known-covariance rotation counts are 286,412,993 and 10,240,001 respectively.

At $N=T=m=3200$, the same width 799 gives a measured sum of 4.602. The ideal error estimate is about 0.034, with a large numerical floor of 0.011. The sum is well resolved even though the full error has limited precision. At this size **every one of the 799 widths fails the numerical CMI test at both times**, even in the limit of arbitrarily many steps. The smallest limiting uncapped sums are 0.02808 and 89.855. This rules out certification with this inequality and budget. The short-time measured win illustrates why it cannot rule out accurate simulation.

## Numerical method and checks

The Gaussian calculation uses contiguous Toeplitz sections. If $g=G_N$, a marginal has one-particle modular Hamiltonian $h_X=\log(1-G_X)-\log G_X$ and scalar phase rate $d_X=\log\det(1-G_X)$. Denote the product of embedded signed one-particle gates in one step by $A$. We form $W=e^{iTh_N}A^m$ independently of the patch sum. With $\Phi=T(\sum_j{\rm sign}_j d_{X_j}-d_N)$ the overlap is

$$
z=e^{i\Phi}\det(1-g+gW),\qquad E^2=2(1-|z|)+4|z|\sin^2(\arg z/2).
$$

The [determinant implementation](../src/gaussian_modular.py) uses a leakage matrix and log modulus near unit overlap. The CMI values come from the [positive entropy curvature integral](../scripts/cmi_integral.py). It sums positive second differences $2S_j-S_{j-1}-S_{j+1}$ with weights $\min(j-B,A+B+C-j,A,C)$ for lengths $A,B,C$ and $B<j<A+B+C$. Levinson recursion evaluates the integrand for the shifted covariance and complement. Changing the Gauss–Legendre order per panel from 10 to 18 gives a maximum relative discrepancy of $3.27\times10^{-8}$ across 4,548 tree widths. We require $I>10^{-290}$ and discrepancy below $10^{-6}$. These are numerical diagnostics. Only the underlying inequality is analytical.

An [independent cache audit](../scripts/audit_patches.py) increased the order from 18 to 26. The largest relative change in a summed scale was $6.31\times10^{-13}$. The audit also checked stored overlap phases and log moduli and reconstructed the 33,085 original candidate sums exactly.

Of 40,831 distinct measured geometries and times, 2,274 errors are at or below their numerical floor. No such patch establishes feasibility. Each resolved measured budget is charged an extra $m\sum_j f_j$, with the empirical guard $f_j$ in [Patch.evaluate](../src/gaussian_modular.py). A complete sum that fits only without this guard is classified as unresolved. The CMI method uses its own positive integral even when the corresponding determination by direct subtraction or Gaussian measurement would be unresolved.

![Short-time convergence and independent full-circuit errors against summed spatial budgets](../figures/modular_resources/resource_validation.png)

**Validation.** Left, a non-symmetric triplet approaches its Wick slope under time slicing. Right, resolved nontrivial validation circuits are compared with both patch sums. Dotted guides show the tolerance. [Vector PDF](../figures/modular_resources/resource_validation.pdf)

The equal-interval regression $a=\ell=c=8$, $r=0.01$, $\tau=0.2$ reproduces $E=0.00272477113$. At $T=1$, $mE(T/m)=0.01327430149$ for $m=4096$, compared with $Tv=0.01327430097$ from the infinitesimal modular defect. The roughly linear small-time error gives a finite limit for this term. It does not bound the actual accumulated error from below.

The [19 validation circuits](../data/modular_resources/schedule_validation.csv) include explicit Fock-space comparisons with maximum absolute discrepancy $5.4\times10^{-15}$. We also powered [35 optimized circuits](../data/modular_resources/chosen_checks.csv). In 34 cases the full error and every measured cut exceeded their floors and agreed with the ordering of the bounds. The original grid’s $N=T=512,r=0.01$ CMI choice at $\ell=126,m=122$ has a full error estimate below its $4.17\times10^{-8}$ guard and unresolved patches. Its reported cost relies solely on the CMI calculation. We draw no quantitative Gaussian conclusion from that row.

### A different result with a known covariance

With classical access to the covariance one can diagonalize each marginal and use nearest-neighbor fermionic Givens rotations. Adjacent QR, its inverse, occupation phases and one combined scalar give $K=m\sum_j s_j^2+1$ native rotations, with zero added swaps. The global count is $N^2+1$. Allocate at most the remaining coherent budget divided by $K$ per angle. At the worked point this unfused compiler uses **5,601,619** rotations for the measured query optimum versus **65,537** globally. At $T=1$ a checked $\ell=48,m=1$ schedule for the same $N,r$ uses 46,593 rotations with 28-bit angles, while the global compiler also needs 28-bit angles. The [gate appendix](schedule_checks.md#gate-level-model-with-classical-covariance-access) specifies the native operations, routing, precision and classical resources. These counts require stronger access to the state. The oracle savings establish neither a general quantum speedup nor a lower bound on other simulation methods.

## Search grid and reproducibility

The original grid sampled 26 sizes from 16 to 1,024 for each main filling and time, with extra sizes around the crossings. At 256 sites the filling and precision sweeps vary one parameter at a time. See [config.json](../data/modular_resources/config.json). The following four steps describe the original grid. The [measured refinement](refined_measured.md) and [all-integer CMI search](refined_cmi.md) replace it for the nominal comparison where available.

1. For $T=N$, include $m=1$ and positive rounded $T/\tau$ for $\tau$ in 0.0625, 0.2, 0.4, 0.65, 1, 1.4, 2, 3, 4, 6, 8 and 12. This includes $m=N$. For $T=1$ start with 1, 2, 3, 4, 6, 8, 16 and 32 steps.
2. For measured errors try all genuine widths through $N=128$. At larger sizes include the widest two-slab choice, fixed widths where genuine, and a subset of other widths. At positive filling, $q$ helps place the grid near potential transitions in $k$. At zero filling use fractions of the largest width. The exact grids are defined in [widths](../scripts/resource_scan.py). No length formula supplies an error. Every comparison used for a measured win was evaluated at its actual geometry and time, with no interpolation or extrapolation.
3. Around each best complete coarse measured sum priced with the uniform residual, before adding the numerical guard, test neighboring widths and $m-1,m,m+1$ and rounded $0.86m,1.16m$. Pool these evaluations for the final guarded comparison across prescriptions. For CMI, use every integer $\ell$ from 1 through $\lfloor(N-1)/4\rfloor$, the initial steps and applicable measured refinements. Around each coarse half-budget or residual winner add the neighboring widths, $m\pm 4$ and all intervening integers, and steps from 75% to 125% in 5% increments.
4. For each occurrence charge its own size. For the half allocation require the guarded spatial total below $\epsilon/2$ and use $\delta=\epsilon/(2mM)$. For the residual case take $\delta=(\epsilon-mB-\text{guard})/(mM)>0$. The global fallback has no spatial reservation. Reject early only when already resolved positive terms suffice to exhaust the loosest applicable tolerance. Of 33,085 direct candidates, 23,782 stopped early, 8,092 were fully resolved and 1,211 completed with at least one unresolved comparison. Unknown candidates may hide better schedules.

The additional measured search evaluated 132,347 candidates on 6,076 size, time, filling and width combinations. It independently powered all 44 selected feasible circuits. The new CMI search covers 1,046 size, time and filling cases. The [large dark-mode checks](../scripts/extend_dark.py) use a fixed family and are presented separately.

### Files

| Artifact | Interpretation |
|---|---|
| [Refined measured results](../data/modular_resources/refined_measured.csv) · [candidates by width](../data/modular_resources/refined_measured_candidates.csv.gz) · [powered circuits](../data/modular_resources/refined_measured_checks.csv) | Integer sizes around the empirical crossings, with all genuine widths and a finite search in time. |
| [Refined CMI results](../data/modular_resources/refined_cmi.csv) · [comparison checks](../data/modular_resources/refined_checks.csv) | All widths and integer step counts for the nominal CMI proxy. Checks include both budgets, signed circuit errors, prices and native rotation counts at the first wins. |
| [Dark extension](../data/modular_resources/dark_extended.csv) | Direct patch errors, guards, residuals and selected full errors through 3,200 sites. Empty fields denote quantities that were not evaluated or do not apply. |
| [Measured candidates](../data/modular_resources/empirical.csv.gz) · [distinct patches](../data/modular_resources/patches.csv.gz) | One-step sums and diagnostics. `B_partial` is a full measured sum only for `complete`. `checked` and `unresolved` count occurrences. Reflected triplets use exchanged endpoints in the cache. `B_cmi` sums individually capped terms even for early rejections. |
| [CMI factors](../data/modular_resources/cmi_scales.csv) | One row per filling, size and genuine width. Multiply `scale` by $m\sinh(\pi T/m)/\pi$ to reconstruct eligible totals. A term reaching its cap already rules out feasibility. The optimizer clamps large totals to two only to test rejection. |
| [Selected proxy schedules](../data/modular_resources/selected.csv) · [integer schedules](../data/modular_resources/constructive.csv) | `cutoff` is $\gamma$, `factor` is $w$, `spatial` is $mB$, `spatial_floor` is the additional guard, and `implementation` is the total usable leaf tolerance. `log10_ratio` is local minus global in decades. `unknown` counts unresolved candidates that have not already exhausted the budget. |
| [Gate counts](../data/modular_resources/gaussian_gates.csv) · [short-step tests](../data/modular_resources/short_step.csv) | Independent compiler estimates and nine time-slicing series. |
| [Schedule](../src/modular_schedule.py) · [cost model](../src/resource_cost.py) · [optimizer](../scripts/optimize_resources.py) · [auditor](../scripts/check_resources.py) | Geometry, phase-sensitive multiplication, costs, grid selection and independent checks of the four optimization tables. |

## Reproduction

The original single-cut benchmark was [`c1c6d86`](https://github.com/xiaoyanghuangphys-create/modular-flow-algorithm/commit/c1c6d86ff16adbb37dad751576f9f2aff3a621b7). The fetched head of `research/newsom-levin-benchmark` for this refinement was [`eefc81aebaf201a4ad8e4b4527fd4f97a1ca4bcb`](https://github.com/xiaoyanghuangphys-create/modular-flow-algorithm/commit/eefc81aebaf201a4ad8e4b4527fd4f97a1ca4bcb). It already contained the first resource curves, the model derivations and the original grids. This update reproduces them, refines the crossovers, extends the dark-mode tests, audits the overlaps and quadrature, and handles exact identity and product limits. Run from the repository root with single-threaded BLAS as configured in the Makefile.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
make smoke
make resource-test
make resource-audit
make resources
make resource-figures
```

`make resources` rebuilds the measurements, refinements, audits and figures. `make resource-figures` needs only the committed tables. `make resource-dark` repeats the twelve original wide-buffer checks. `make resource-refine` reruns the dense size scans and the larger dark-mode tests. `make resource-audit` checks existing outputs and regenerates the comparison checks. `make validate` also runs the original precision, finite-depth, weak-dissipation and continuum diagnostics.

The recorded environment used Python 3.9.6, NumPy 2.0.2, SciPy 1.13.1 and Matplotlib 3.9.4. The smoke suite covers 25 tests, including the 20 resource tests. The original audit verified 1,652 feasible local rows across four optimization tables. Isolated checkouts regenerated the numerical tables and six plot pairs. The one change to the original schedule checks is a zero numerical guard at exactly zero time. Other BLAS libraries and platforms may change rounding, numerical resolution and plot metadata. These are classical numerical calculations. We ran no physical purification oracle or quantum hardware.
