# How far does finite-time modular flow reach?

**A one-dimensional Newsom–Levin benchmark for spatial factorization**

## Abstract

The error of one modular patch distinguishes two states with equally short-ranged ordinary correlations. For three equal intervals of width $\ell$, fixed positive initial filling $r$, and fixed nonzero modular time $t$, we derive a patch-error decay rate exactly half the conditional mutual information (CMI) decay rate. Both lengths diverge as $r^{-1/2}$. At the dark-mode point $r=0$, the known CMI falls as $\ell^{-2}$. Our direct purification-weighted measurements give $E\propto\ell^{-1}$ over the resolved large-width windows. At $u=1,t=0.2$ the ratio $E/\sqrt\eta$ reaches 0.24952 at $\ell=512$. Fixing the two endpoint lengths changes the observed error exponent to about 2.5. The finite-time theorem accommodates all resolved measurements. Removing its entire logarithmic factor while retaining the proposed coefficient $\kappa(t)$ gives explicit counterexamples.

## What is being patched?

HHKL used a small open Heisenberg chain to measure the spectral-norm error of replacing a single physical time evolution by three overlapping evolutions. Their empirically successful time dependence steepens strongly with overlap width. Here an interval carries the modular Hamiltonian of its **own marginal** of one infinite-chain state. The initial vector is a purification, which weights errors in different occupation sectors by their physical probabilities. This makes the single spatial cut accessible at system sizes up to 1,536 sites. The depth, cost and accuracy of synthesizing the resulting gates are outside this observable. [HHKL v4, §2 Lemma 6 and Appendix A, Eqs. (11)–(12), Fig. 2](https://arxiv.org/pdf/1801.03922v4) · [Detailed comparison](literature.md#physical-reference-benchmark)

For consecutive $A,B,C$ of lengths $a,\ell,c$, let $U_X(t)=\rho_X^{it}=e^{-itK_X}$ and $K_X=-\log\rho_X$. Operators on $X$ extend by identity. We measure

$$
 E=\|(U_{ABC}-U_{AB}U_B^\dagger U_{BC})\sqrt{\rho_{ABC}}\|_2,\qquad
 \eta=S(AB)+S(BC)-S(B)-S(ABC).
$$

All traces on Fock space are unnormalized and all entropies use nats. For a purification, $E$ equals the ordinary vector norm of the difference of the two system-side outputs. The full evolution leaves its system marginal stationary. The supplied research note, *A state-dependent HHKL construction for modular flow* (1 December 2026), defines this norm in §1, Eqs. (1)–(2). Its §2 Theorem 1, Eq. (6), displays the $BC,B^\dagger,AB$ orientation and explicitly gives the same bound for our order. Its §4.1, Eqs. (11)–(12), combines two such applications to localize a correction to a cut. Each plotted datum tests one application. Reflection exchanges endpoints and orientations. In this real model, transposing the many-body overlap and using cyclicity and $[\rho_{ABC},U_{ABC}]=0$ also gives equality of the two errors at fixed asymmetric endpoints.

## State preparation and spatial scales

Mix the normalized bond orbital $(c_j+c_{j+1})/\sqrt2$ with half-filled ancillas. The weak, repeated Gaussian rotations generate the two balanced gain/loss jumps in Appendix H of Newsom–Levin. Their dissipative time is $u$ here. With $G_{ij}=\langle c_j^\dagger c_i\rangle$, Wick factorization survives each rotation and partial trace. The affine covariance equation $\partial_uG=Q-\{Q,G\}$ has $Q(k)=\cos^2(k/2)$. An initially independent occupation $r$ gives

$$
 G_r(k)=\tfrac12-(\tfrac12-r)e^{-u(1+\cos k)},\quad
 G_{ij}=\tfrac12\delta_{ij}-(\tfrac12-r)(-1)^{i-j}e^{-u}I_{|i-j|}(u).
$$

The two-point tail is factorial at fixed $u$. At $r=0$ the symbol has a quadratic zero at $\pi$. A nonzero finite-support vector has a Fourier polynomial nonzero almost everywhere, hence its quadratic form against both $G$ and $1-G$ is positive. Every interval used in the calculation is faithful. There is no finite ring, spectral mass shift or occupation clipping in the benchmark. The bulk modular hopping at the critical point is $(-1)^j/|j|$ to leading order. An assumption of finite-range modular dynamics would change the physical question. [Newsom–Levin v3, Eqs. (3)–(8), Appendices G and H](https://arxiv.org/pdf/2610.12929v3) · [Channel derivation, Fourier coefficients and faithfulness](literature.md#local-gaussian-channel-and-infinite-chain-covariance)

**Literature result and its conversion to sites.** In Appendix H, Eq. (H9), Newsom–Levin give the continuous-time entropy of $2N$ sites with a correction $-u\zeta(3)/(32N^2)$. Thus $S(n)=sn+e-d/n^2+O(n^{-3})$, $d=u\zeta(3)/8$. Equal intervals give $\ell^2\eta\to11u\zeta(3)/144$. For fixed $a,c$ a higher-order expansion of the quantization formula gives $\ell^4\eta\to6dac$. The remainder in the leading published entropy formula alone is insufficient for this second conclusion. [Derivation for both geometries](literature.md#critical-cmi-and-endpoint-geometry)

**Exponential-rate result for this model.** For $0<r<1/2$, set $q=\operatorname{arcosh}(1-\log(1-2r)/u)$. In the equal-interval geometry the CMI and finite-time patch error have rates $2q$ and $q$ respectively. An entropy expansion counts closed walks that visit both outer regions. Two opposite exponential tilts give a uniform CMI upper bound, with polynomial prefactor, also for the two-sided fermionic shield. For the modular lower bound pick the last site of $A$ as input and the first of $C$ as output. The patch cannot connect these sites in the specified order. The exact one-particle modular unitary has a nonzero entry of magnitude asymptotic to a constant times $e^{-q(\ell+1)}/(\ell+1)$, from the closest complex zero of $G$. Boundary excursions are exponentially smaller. Purification leakage converts that entry into a many-body error lower bound. The note's CMI inequality supplies the matching upper exponential rate. This establishes $\xi_{\rm mod}(t)=2\xi_M=1/q$ for fixed nonzero $t$ and fixed positive $r$ in the stated geometry. [Entropy proof](literature.md#exact-exponential-cmi-rate-for-positive-initial-occupation) · [Modular proof including finite-section corrections](modular_length.md)

## Exact weighted-error calculation

Wick factorization characterizes the reduced state using the principal section $G_X$. In its eigenbasis the state is a product of Bernoulli variables of means $g_j$. Multiplying their vacuum weights and occupied-to-empty odds gives
$$
 b_X=\log\det(1-G_X),\quad h_X=\log(1-G_X)-\log G_X,\quad
 \rho_X=e^{b_X}\exp[-d\Gamma(h_X)],\quad
 S(X)=\sum_j[-g_j\log g_j-(1-g_j)\log(1-g_j)] .
$$
Here $d\Gamma(h)=\sum h_{ij}c_i^\dagger c_j$. Write $\Gamma(R)=\bigoplus_n\wedge^n R$. Products lift multiplicatively and $\operatorname{Tr}\Gamma(M)=\det(I+M)$ by summing exterior powers. Thus $U_X=e^{itb_X}\Gamma(R_X)$ with $R_X=e^{-ith_X}$, extended by identity on spectator modes. Applying the trace identity to $\rho_{ABC} \Gamma(W)$ and multiplying the determinant by $\det(1-G)$ yields
$$
 W=R_{ABC}^\dagger R_{AB}R_B^\dagger R_{BC},\quad
 \phi=t(b_{AB}-b_B+b_{BC}-b_{ABC}),\quad
 Z=e^{i\phi}\det[I-G+GW],\qquad E^2=2-2\operatorname{Re} Z ,
$$
where $G=G_{ABC}$. This retains the relative phase fixed by all four density matrix normalizations. [Peschel, Eqs. (4)–(12)](https://arxiv.org/pdf/cond-mat/0212631v1) · [Klich, Eq. (8)](https://arxiv.org/pdf/cond-mat/0209642v1)

**Small time.** Embed the quadratic generators by zero on the complementary modes. With $d=h_{ABC}-h_{AB}-h_{BC}+h_B$ and $b=b_{AB}+b_{BC}-b_B-b_{ABC}$, the defect is $\Delta K=b+d\Gamma(d)$. Differentiating the two unitaries at zero gives
$$
 E(t)=|t|v+O(t^2),\qquad
 \langle\Delta K\rangle=b+\operatorname{tr}(Gd)=-\eta,\qquad
 v^2=(b+\operatorname{tr}Gd)^2+\|\sqrt{1-G}\,d\,\sqrt G\|_F^2 .
$$
The mean follows from $\langle K_X\rangle=S(X)$. Wick's two contractions yield the square of the one-body mean and the connected term $\operatorname{tr}[Gd(1-G)d]$. The norm expression evaluates this term as a sum of nonnegative squares. It also tests the determinant without differencing nearby times.

**Stable overlap.** In the doubled one-particle space use the occupied purification columns $(\sqrt G,\sqrt{1-G})^T$ and the orthogonal columns $(\sqrt{1-G},-\sqrt G)^T$. Acting with $\mathrm{diag}(W,I)$ gives occupied overlap $M=I+\sqrt G(W-I)\sqrt G$ and leakage $B_0=\sqrt{1-G}(W-I)\sqrt G$. Orthonormality gives $M^\dagger M=I-B_0^\dagger B_0$. Hence
$$
 m=\log|\det M|=\tfrac12\sum_j\log(1-\sigma_j(B_0)^2),\quad
 \theta=\phi+\arg\det M,\quad
 E^2=-2\operatorname{expm1}(m)+4e^m\sin^2(\theta/2).
$$
We build the increments $R-I$ with complex expm1 and compute the angle by a complex log-determinant. For $\|B_0\|_F^2<10^{-12}$ the leading term $m=-\|B_0\|_F^2/2$ has relative truncation below $5.1\times10^{-13}$. For squared norms up to 0.05 we use the singular values. Above that threshold the direct log-modulus is resolved since $|\det M|\le e^{-0.025}$. Dense time and storage per geometry are $O(L^3)$ and $O(L^2)$ respectively, with the eigensystems reused across times. [Implementation](../src/gaussian_modular.py)

**Independent positive CMI integral.** The binary entropy equals the integral from $s=0$ to $\infty$ of $\log[(s+x)(s+1-x)/(s(s+1))]$, by differentiation and its value at zero. For each of the two shifted Toeplitz matrices, successive determinant ratios are prediction-error variances $v_j$ for $j$ predecessors. Schur complementation gives $v_j/v_{j-1}=1-k_j^2$, where $k_j$ is the normalized endpoint correlation after conditioning on intermediate sites, up to a sign. Thus $2S(j)-S(j+1)-S(j-1)$ integrates the sum of $-\log(1-k_j^2)$ for the particle and hole matrices. Telescoping gives the CMI by summing these positive curvatures for $\ell<j<L$ with weights $\min(j-\ell,L-j,a,c)$. Levinson recursion evaluates all widths together. Changing variables to $\log s$ gives a finite numerical integration window $[-56,48]$. We double-check with 10 and 18 Gauss nodes on each of 12 panels. The recorded discrepancy measures quadrature sensitivity. Independent dense high-precision calculations test the full procedure. [Integral evaluator and exact grids](../scripts/cmi_integral.py)

## Results

![CMI against buffer width at three dissipative times](../figures/newsom_levin/fig1_cmi.png)

**Figure 1.** Equal intervals at $u=0.25,1,2$ and six initial fillings. Top panels use semilog axes and bottom panels use log-log axes. The vertical display ends at $10^{-17}$ for legibility. The integral data extend much further. At $u=1$, $\ell=512$, the critical CMI is $3.47723\times10^{-7}$ and the $r=0.01$ CMI is $3.14067\times10^{-94}$. A small positive filling first follows the dark-mode curve when $q\ell\ll1$, then crosses over. At $r=10^{-4}$ the crossover scale $1/q$ is about 50 sites. [Integral measurements](../data/newsom_levin/cmi_integral.csv)

![State-weighted patch error versus modular time, FML and critical](../figures/newsom_levin/fig2_time.png)

**Figure 2.** The HHKL-style benchmark at $u=1$. Solid curves give the measured coherent error at seven widths, dashed tangents use the independent Wick calculation. At $r=0.01$ the widest curve is visible only at larger times where it passes the numerical floor. The short-time slope in a log-log plot is one for each resolved width. The coefficient itself is strongly suppressed by the buffer. A width-dependent power of $t$ as in the HHKL fit misses this leading term. [Vector figure](../figures/newsom_levin/fig2_time.pdf) · [Raw errors, phases and floors](../data/newsom_levin/flow.csv)

![Spatial dependence at fixed times and later-time scans](../figures/newsom_levin/fig2b_width_and_late_time.png)

**Figure 2b.** The first two rows fix $t$ and vary the buffer. The bottom row follows selected widths to $t=100$. For $\ell=32$, the range over the sampled times 10–100 is approximately 0.340–1.414 for $r=0.01$ and 0.476–1.414 for $r=0$. Loss of coherent overlap at larger widths leads to errors near $\sqrt2$ on this grid. Smaller systems show oscillations. Finite systems have quasiperiodic phases, so a finite time window cannot establish an infinite-time plateau or a propagation velocity.

### Critical scaling and dependence on geometry

The following fits use $\log O=A-p\log\ell+B/\ell$ at $u=1,r=0$ and equal endpoints. The ratios are measurements at a common width. The last column comes from an independent weak-dissipation calculation, taking $u\downarrow0$ first and then evaluating the resulting discrete Dirichlet problem.

| Modular time | Width window for $E$ | Fitted $p_E$ | $E/\sqrt\eta$, $\ell=256$ | Weak-dissipation ratio, $\ell=1024$ |
|---:|---:|---:|---:|---:|
| 0.05 | 32–256 | 0.99923 | 0.06103 | 0.06106 |
| 0.2 | 32–512 | 0.99951 | 0.24946 | 0.24956 |
| 0.5 | 32–256 | 0.99931 | 0.69538 | 0.69557 |
| 1 | 32–256 | 0.99955 | 1.84172 | 1.84160 |
| 2 | 32–256 | 1.00033 | 5.99049 | 5.98228 |

Over widths 32–512 the corresponding CMI exponent is 1.99929. At $t=0.2$ the corrected $E$ fit has RMS log residual $6.8\times10^{-5}$, versus 0.00584 and exponent 0.98100 for a pure power. Moving the lower width to 96 gives exponents 0.99988 for $E$ and 1.99983 for CMI. Local slopes and pointwise residuals accompany every window. Fit variation is a deterministic finite-size effect. [Fit results](../data/newsom_levin/fits.csv) · [Local slopes](../data/newsom_levin/local_slopes.csv)

For equal critical intervals the empirical description is $E(t)\simeq F(t)\sqrt{\eta}$ at fixed moderate $t$. At $t=0.2$ the ratio changes from 0.24935 at width 128 to 0.24952 at 512. A constant plus $1/\ell$ in the log ratio fits widths 64–512 with RMS $10^{-5}$, versus $1.2\times10^{-4}$ for a power drift and $9.4\times10^{-5}$ for a logarithmic power. Finite grids cannot exclude a slower subsequent drift. [Ratio fits and residuals](../data/newsom_levin/ratio_fits.csv)

A physical explanation is available for the coefficient. On long wavelengths $G\simeq (u/4)(-\partial^2)$ in the staggered basis. Compressing each interval gives Dirichlet endpoints. The common additive logarithm of scale cancels across the four modular generators. The remaining dimensionless defect is weighted by $\sqrt G$ of order $\sqrt u/\ell$. The reflected Dirichlet heat kernel predicts $v/\sqrt{\eta}\to1.2194784$. The lattice value is 1.2191792 at width 512. At fixed width the $u\downarrow0$ reduction to the lattice Dirichlet problem is controlled and yields the separate finite-time column above. The continuum prediction at fixed $u$ needs a uniform bound on the high-mode contribution. [Continuum derivation and quadrature](literature.md#a-continuum-prediction-for-the-critical-short-time-ratio) · [Weak-dissipation derivation](weak_dissipation.md)

An independent preparation implements the original even/odd ancilla circuit at $\epsilon=\pi/4$ on whole two-site cells. At 128 cells per interval the scaled critical CMI is 0.0151155, approaching its finite-depth prediction 0.0153040. The ratios $E/\sqrt\eta$ are 0.24948 and 1.84170 at $t=0.2,1$. For $r=0.01$ and 16 cells they are 0.13424 and 1.18317. This checks the sensitivity to preparation and the conversion between sites and cells. [Depth-two measurements](../data/newsom_levin/finite_depth.csv)

![Fixed and growing endpoint geometries](../figures/newsom_levin/figS1_endpoints.png)

**Figure S1.** Fixing $a,c$ changes both CMI and patch-error scaling. At criticality, $t=0.2$, corrected $E$ exponents on widths 64–512 are 2.4990, 2.4932, 2.4798 and 2.4944 for endpoints $(1,1),(4,4),(8,8),(2,5)$ respectively. For $(1,1)$ the measured ratio falls to 0.02389 at width 512. Since $\eta\propto\ell^{-4}$ here, these data favor an additional $\ell^{-1/2}$ in $E/\sqrt\eta$. The exponent $5/2$ for $E$ remains empirical.

### The finite-time theorem

For $D=2^{\min(a,c)}$ and $\kappa(t)=\sinh(\pi|t|)/\pi$, Eqs. (5)–(6) of the supplied note give the upper bound $\min(2,\kappa(t)\sqrt\eta[2+\sqrt{2\log(4D/\eta)}])$, with value zero at $\eta=0$. The code computes the logarithm as $\log4+\min(a,c)\log2-\log\eta$.

![Measured error and both CMI scales](../figures/newsom_levin/fig3_bounds.png)

**Figure 3.** Top panels show $E/\sqrt\eta$ and the Wick coefficient $v/\sqrt\eta$. Middle panels compare the absolute measured error, the full bound and the candidate $\kappa\sqrt\eta$. Bottom panels use only uncapped theorem values. The largest observed ratio to the uncapped bound is 0.236. In the equal critical geometry the theorem permits an extra factor of order $\sqrt\ell$ compared with the measured behavior.

| $u,r,t,\ell$ (equal intervals) | Actual $E$ | Candidate $\kappa\sqrt\eta$ | Theorem bound | $E/(\kappa\sqrt\eta)$ |
|---|---:|---:|---:|---:|
| $1,0.1,0.05,1$ | 0.00414075 | 0.00307933 | 0.0182132 | 1.34469 |
| $1,0,0.2,512$ | 0.000147137 | 0.000125851 | 0.00368052 | 1.16914 |

The first example was independently verified in an eight-dimensional Fock space. Both violations are far above roundoff. The data support a substantially smaller correction than the one in the theorem for these families. They also show that fixing its multiplier at unity after removing that correction fails. A universal dimension-free inequality with a different multiplier remains open. [All resolved comparisons](../data/newsom_levin/ratios.csv)

### Positive filling and fitted lengths

![Markov and modular decay lengths](../figures/newsom_levin/fig4_lengths.png)

**Figure 4.** At $u=1$ we fit $\log O=A-\ell/\xi-p\log\ell$ to the same resolved widths for CMI and $E$. The shading spans lower cutoffs $q\ell=1,2,3,4$ with upper cutoff 14. The lines in the left panel give the analytical rates in length units. The table uses $t=0.2$ and lower cutoff 2.

| $r$ | Widths (points) | Fitted $\xi_M$ | Fitted $\xi_{\rm mod}$ | $\xi_{\rm mod}/(2\xi_M)$ | Exact $\xi_M$ |
|---:|---:|---:|---:|---:|---:|
| 0.0001 | 128–512 (7) | 25.15 | 49.42 | 0.9824 | 24.999 |
| 0.001 | 32–192 (9) | 7.94 | 15.57 | 0.9808 | 7.903 |
| 0.01 | 10–64 (9) | 2.492 | 4.893 | 0.9816 | 2.492 |
| 0.05 | 5–24 (8) | 1.094 | 2.147 | 0.9808 | 1.099 |
| 0.1 | 4–20 (8) | 0.759 | 1.495 | 0.9849 | 0.762 |

Moving the lower cutoff to $q\ell=4$ gives ratios from 0.9892 to 0.9910. At $r=10^{-4}$ the largest sampled $q\ell$ is only 10.24. The fits indicate crossover and measure the exponential rates to within a few percent, with limited leverage on subleading powers. On the resolved $4\le q\ell\le25$ portions, fitting the ratio $E/\sqrt\eta$ to a power gives exponents 0.410–0.417 at $t=0.2$. A $1/\ell$ correction in its logarithm moves them to 0.481–0.485. The common exponential rate leaves room for this observed algebraic suppression. [Matched windows, alternative fits and residuals](../data/newsom_levin/fits.csv)

## Numerical scope and verification

The raw sweep contains 2,024 finite-time measurements, of which 1,920 pass the error diagnostic. Every resolved measurement has a resolved integral CMI. The registered $u,r$ values, the 33 logarithmically spaced times from $10^{-3}$ to 10, the inserted fixed times, and the width-dependent extensions to $t=100$ or $\ell=512$ are recorded with the sampling rule. Shorter grids at supplementary parameters keep the dense computation concentrated on the main comparison. The smallest measured occupation in the finite-time sweep is $1.04\times10^{-6}$. All finite matrices are exact restrictions of the same infinite-chain kernel, so increasing an external simulation box introduces no thermodynamic extrapolation. [Configuration](../data/newsom_levin/sweep_config.json) · [Sampling code](../scripts/run_benchmark.py)

- **Fock space.** Three tripartitions through six sites, including an asymmetric one, were checked with explicit Jordan–Wigner matrices, partial traces, four signed times, both patch orders, and independently normalized matrix powers. A separate four-site Lindblad integration checks the physical rate convention. Tests cover product states, $E(0)$, unitarity, FFT versus Bessel coefficients, marginal consistency, the defect mean and the small-$t$ derivative. [Smoke tests](../tests/test_gaussian_modular.py)
- **Precision.** Primary kernels use binary64 and complex128. Direct differences of interval entropies are kept, including negative values. Their diagnostic floor is $16\epsilon L(1-\log g_{\min})$. The error guard is $32\epsilon |t|[L(1+\max|h|)+\sqrt L/g_{\min}]$. These are resolution diagnostics rather than certified intervals. Individual files retain floors, occupation minima, times, and wall-clock costs. The integral CSV separately records the time shared by all widths at each $(u,r)$ and the minimum-eigenvalue evaluation time. [Direct entropy differences](../data/newsom_levin/entropy.csv)
- **Independent 70-decimal calculations.** Seven dense comparisons extend through 52 sites. A true CMI of $1.62\times10^{-30}$ became negative under double-precision entropy subtraction. Its positive integral differed from the reference by $1.74\times10^{-14}$ relatively. At $t=10^{-12}$ a resolved $E=4.29\times10^{-14}$ agreed to $9.2\times10^{-15}$ relatively. At $(a,\ell,c)=(2,48,2)$, $r=0.01,u=1,t=0.2$, direct CMI is off by 1%, while $E$ agrees to $2.3\times10^{-10}$ relatively. The integral agreed to within $8.3\times10^{-14}$ relatively across all seven cases. [Reference data](../data/newsom_levin/high_precision.csv)
- **Resolution in the tails.** The integral requires $\eta>10^{-290}$ and relative quadrature disagreement below $10^{-6}$. It retains 638 of 644 rows, down to $6.51\times10^{-284}$. Quadrature self-consistency at the largest sizes does not certify hundreds of digits of absolute accuracy. In contrast, 433 of 572 direct CMI differences pass their entropy floor. Fits use resolved values and retain model, endpoints, widths and log residuals. The shaded regions in Figure 4 show fitting-window sensitivity.

## Open questions

The equal-interval critical amplitudes at fixed positive $u$, the fixed-endpoint error exponent and the algebraic prefactors in the positive-$r$ regime lack matching asymptotic upper and lower estimates. Uniform control of the weighted high-energy tail could justify exchanging the large-width and weak-dissipation limits. The long-time data are too short to determine a joint large-$t$, large-$\ell$ scaling law. The exact length relation above applies at fixed nonzero time. Another open question is how far a bound with a time-dependent, dimension-free coefficient extends beyond these Gaussian states.

[Reproduction commands and data guide](../README.md) · [Source audit and entropy derivations](literature.md) · [Finite-time rate proof](modular_length.md) · [Weak-dissipation benchmark](weak_dissipation.md)
