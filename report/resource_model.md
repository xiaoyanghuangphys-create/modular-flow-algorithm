# Modular simulation resources and error accounting

The common task is coherent evolution of an existing purification of the normalized $N$-site marginal $\rho$. Time $u$ prepares the physical state, $T$ is the requested modular time, and $\tau=T/m$ is one modular step. The comparison charges calls to one global purification oracle or its inverse. The result for any proposed circuit $V$ is judged by

$$
\|V(|0\rangle_W|\Psi_\rho\rangle)-|0\rangle_W(\rho^{iT}\otimes I_R)|\Psi_\rho\rangle\|_2.
$$

The reference $R$ is untouched. All scalar phases from normalized marginals enter this distance. The quarter-budget reserved below permits finite numerical and gate synthesis precision in an implementation. The computed curves estimate oracle calls from polynomial degrees and simulation precisions. The experiment evaluates these formulas classically.

## Source audit

* **HHKL.** Haah, Hastings, Kothari and Low, arXiv:1801.03922v4, 7 October 2020, Appendix A, Eq. (11), tests an open antiferromagnetic Heisenberg chain with longitudinal fields. Figure 2 measures the operator-norm error of the single overlap in Eq. (12). They fit an error law in overlap width and physical time on up to 11 spins. For Figure 3 they fix total time to chain length and error to $10^{-3}$. At each fixed width $\ell=7,8,9$ they solve the fitted local error and spacetime block-count constraints together, reserve error for block simulation and rotation synthesis, then count Clifford+$T$ implementation costs. Their $m$ in this accounting counts blocks. Reversing alternating stacks can merge adjacent blocks as in Eq. (13). Appendix E, Eqs. (65)–(69), specifies the normalized Hamiltonian encoding, qubitization and eigenphase transformation. These ingredients explain how a local calibration generates a resource curve. Here $m$ counts time steps and the fixed nested patch order has its own block count. [HHKL, Appendix A](https://arxiv.org/pdf/1801.03922v4#page=16) · [Appendix E](https://arxiv.org/html/1801.03922v4#A5)
* **Lim–Kim.** Ian T. Lim and Isaac H. Kim, arXiv:2508.16826v2, 5 August 2026. Section II B, Eqs. (5)–(7), gives a bounded even approximation to the scaled log and its degree. Eqs. (8)–(11) compose it with block-Hamiltonian simulation, retaining a separate precision term. Eq. (12) suppresses factors that matter at small time. Section II C, Eqs. (13)–(14), uses a cutoff on the **many-body** spectrum when evolving a purification. Its displayed tail estimate sums square roots of eigenvalues. We derive a tighter tail estimate below using orthogonality. The overall error metric differs from the operator transformation in their Theorem 1. [Lim–Kim, §II](https://arxiv.org/html/2508.16826v2#S2)
* **Newsom–Levin.** David C. Newsom and Michael Levin, arXiv:2610.12929v3, 29 October 2026. Appendix H, Eqs. (H1)–(H3), evolves the covariance under simultaneous bond dissipation. The initial occupation $r$ gives $G_r(k)=1/2-(1/2-r)\exp[-u(1+\cos k)]$. Equation (H9) counts pairs of sites and concerns one vacuum-initialized interval entropy. For three equal intervals, $\ell^2I\to11u\zeta(3)/144$ at $r=0$. This provides a critical calibration for a single geometry. The resource calculation evaluates actual tree geometries at each system size. [Newsom–Levin, Appendix H](https://arxiv.org/pdf/2610.12929v3#page=23) · [Derivation and conventions in this repository](literature.md)
* **Supplied notes.** The original benchmark cites the following sections of the private research note. This refinement uses the supplied finite-time inequality and parameter schedule reproduced here. The note *A state-dependent HHKL construction for modular flow*, 1 December 2026, §2 Eqs. (5)–(6), gives the inequality used below. Sections 3–5, Eqs. (7)–(14) and (21), justify weighted composition, the symmetric cut, and time slicing. Section 6, Lemma 6, Eqs. (22)–(29), supplies the conservative short-step parameter schedule. Section 7 Eq. (30) bounds all leaves by the largest block dimension. Here each actual occurrence is costed separately. The private note *The spatial reach of finite-time modular flow*, 11 December 2026, concerns one-cut Gaussian errors and the equal-interval length relation. Its numerics are available through the [earlier benchmark](newsom_levin_benchmark.md).

## Common access model

Take a unitary $P$ preparing a purification on ancillary registers $A'E'$ of sizes $N$ and $n_{E'}$ qubits respectively, with $A'$ the physical copy. A global query is one use of $P$ or $P^\dagger$. The unknown completion of the state-preparation column to a unitary can be arbitrary. For a target subsystem $X$, define

$$
W_X=(P^\dagger\otimes I)\,\mathrm{SWAP}_{A'_X,X}\,(P\otimes I).
$$

In the computational basis, contracting the clean auxiliary bra and ket with the swapped operator sends the target matrix element $(i,j)$ to $\sum_e \Psi_{ie}\overline{\Psi}_{je}$, where $e$ includes $A'\setminus X$ and $E'$. Thus the clean block is exactly $\rho_X$ at normalization one. This is the ordinary subsystem SWAP in the occupation basis. A controlled application uses unconditional preparation and unpreparation around a controlled known SWAP. The disabled branch contains $P^\dagger P=I$, including on dirty work. The cost is two queries under any number of known controls. The inverse has the same cost. The input purification is supplied. If prepared with the same oracle instead, add one query to both whole algorithms.

Each full or half band still calls the global $P$. Each occurrence adds queries, including inverse operations and repeated widths with cached classical data. A per-block local preparation primitive would be a different access assumption. If $C_P$ is the gate cost of either global call, there is a term of order $Q C_P$ in a gate-level implementation. A numerical value for $C_P$ requires the state-preparation implementation.

## The signed patch tree

Split an internal parent into $X,Y,Z,W$ with $|Y|=|Z|=\ell$. Write $U_H=\rho_H^{i\tau}$, extended by identity. Applying the forward patch to the parent, then the reflected patch to $YZW$, gives

$$
U_{XYZW}\ \simeq\ U_{XY}U_Y^\dagger U_{YZW}
\ \simeq\ (U_{XY}U_{ZW})(U_Y^\dagger U_Z^\dagger U_{YZ}).
$$

The reordering commutes $U_Y^\dagger$ past the disjoint $U_{ZW}$. The comparisons require $I(X:ZW\mid Y)$ and $I(Y:W\mid Z)$, respectively. For a triplet with endpoints $A,C$, the supplied faithful-state theorem at either orientation gives

$$
b(I,\tau)=\min\left\{2,\frac{\sinh(\pi |\tau|)}\pi\sqrt I
  \left(2+\sqrt{2[\log4+\min(|A|,|C|)\log2-\log I]}\right)\right\}.
$$

Set $b(0,\tau)=0$. Faithfulness holds for every finite Toeplitz section even when the bulk symbol has an isolated zero. Numerical evaluations of the bound depend on the precision of the CMI input. The measured alternative plugs the phase-sensitive Gaussian vector errors for the same signed comparisons into the sum $B$.

With $k=\max(1,\lceil N/(4\ell)\rceil)$, balanced adjacent unions have $k-1$ internal cuts, hence $J=2(k-1)$ comparisons. Each tree gives $k$ slab factors, $2(k-1)$ inverse half bands and $k-1$ full bands, totaling $M=4k-3$. For $k\ge2$ each slab contains at least $2\ell$ sites, so corrections at different slab boundaries are disjoint. Ordering full bands first, inverse halves second and slabs last implements the nested ideal product. For $N=65,\ell=8$ the nine leaf sizes are $22,22,21,16,16,8,8,8,8$, and $J=4$. One slab incurs zero spatial error and is a global schedule.

### Composition on a purification

For unitaries $U,V$, denote $e_\sigma(U,V)=\|(U-V)\sqrt\sigma\|_2$. If $U$ commutes with $\sigma$, cyclicity gives $e_\sigma(U^\dagger,V^\dagger)=e_\sigma(U,V)$ by equating the real parts of the overlaps. Extend $\sigma$ to include all the clean work projectors. Every ideal gate acts on work as the identity.

For a forward patch abbreviate $A=U_{AB}$, $B'=U_B$, $C=U_{BC}$, $U=U_{ABC}$ and denote their unitary approximations by tildes. Multiplication on the left by $\tilde A^\dagger$ preserves the error, and the following expansion puts the stationary inputs at the comparison points:

$$
\begin{aligned}
\tilde A^\dagger U-\tilde B'{}^\dagger\tilde C
={}&(\tilde A^\dagger-A^\dagger)U
 +A^\dagger(U-A B'{}^\dagger C)\\
 &+(B'{}^\dagger-\tilde B'{}^\dagger)C
 +\tilde B'{}^\dagger(C-\tilde C).
\end{aligned}
$$

In the first term $U$ preserves the parent state, including the clean work. The induced weight on the support of $A$ is its original marginal. In the third term $C$ preserves $\rho_{BC}$ and therefore leaves the reduced $B$ marginal at its original value. Adjoint symmetry bounds both inverse comparisons by their forward errors. The second term is the ideal measured or theorem-bounded spatial error. The last term uses the original $BC$ marginal. Interchanging endpoints proves the reflected statement. Inducting on the two patches per cut yields one contribution per actual comparison and per leaf.

Using private work per leaf ensures that physically disjoint implemented gates commute. There is also a serial schedule with a single scratch bank. First apply the weighted tree comparison to the *exact system-only* polynomial unitaries defined below, charging at most $\delta_j/2$ per leaf. They commute on disjoint supports and can be reordered into the three layers. Next telescope implementations in that layer order against the exact polynomial predecessors. Those predecessors keep the work clean, and the implementation error relative to each polynomial unitary is at most $\delta_j/2$ on **every** clean-input system-reference state. For an inverse occurrence the top block is the adjoint of the forward top block, giving the same uniform clean-input bound. This proves the serial estimate with the same scratch bank at every gate, without interchanging physical circuits that share work. Across steps the entire allocation can likewise be reused **without resetting** it. Indeed, for $U=\rho^{i\tau}\otimes I_W$,

$$
V^m-U^m=\sum_{j=0}^{m-1}V^{m-1-j}(V-U)U^j.
$$

The exact right factors preserve $\rho\otimes|0\rangle\langle0|_W$ and the approximate left factors are unitaries on the full space. Taking the weighted norm gives the sufficient budget

$$
m\big(B+\sum_{j=1}^M\delta_j\big)\le\epsilon .
$$

This argument includes leakage from prior steps. Only the exact right predecessors require stationarity. A large sum only limits what this error accounting certifies. At fixed width the Wick coefficient $v$ gives $m E(T/m)=|T|v+O(T^2/m)$ as $m\to\infty$. That is a statement about an individual term in the sum.

## Implementing one leaf

Let $D=2^s$ for an $s$-site block and allocate $0<\delta\le1$ to the entire coherent leaf error. Set $\gamma\in\{2,1\}$ to choose the cutoff and use the same choice globally and locally:

$$
\beta=\frac{\delta^2}{64 D^\gamma},\qquad h=2\log(2/\beta),\quad
\eta=\frac{\delta}{4h\max(1,|\tau|)},\quad b_{\rm sim}=\frac{\delta^2}{32}.
$$

The even real polynomial $p$ has $|p(x)|\le1$ on $[-1,1]$ and approximates $-\log(x)/h$ with absolute error at most $\eta$ on $[\beta,1]$. Gilyén–Li Lemma 11 gives degree $O(\beta^{-1}\log(1/\eta))$. Applying real-polynomial QSVT to encode $p(\rho_X)/2$ yields a block encoding of $H_p=h p(\rho_X)$ at normalization $\alpha=2h$. Both $H_p$ and the target $-\log\rho_X$ are functions of the same normalized density matrix. [Gilyén–Li, Lemma 11](https://arxiv.org/pdf/1902.00814#page=9) · [Gilyén, Su, Low and Wiebe, Theorem 56](https://arxiv.org/pdf/1806.01838#page=48)

* For $\lambda\ge\beta$, the difference of the two unit-modulus phases is at most $|\tau|h\eta\le\delta/4$. The factor $\max(1,|\tau|)$ permits a direct long-time call.
* For $\lambda<\beta$, the phase discrepancy is at most two. Orthogonal Schmidt vectors give a tail contribution at most $2\sqrt{\sum_{\lambda<\beta}\lambda}\le2\sqrt{D\beta}\le\delta/4$. This proves the sharper $D^1$ prescription and also validates $D^2$. It concerns eigenvalues of the full many-body marginal. The error of the exact polynomial unitary $U_p=e^{-i\tau H_p}$ on the purification is at most $\delta/2$.
* Take a full simulation circuit $S$ with clean top block $S_{00}$ and $\|S_{00}-U_p\|_\infty\le b_{\rm sim}$. For any state $|\phi\rangle$, including any purifying spectator, the squared vector distance from $|0\rangle U_p|\phi\rangle$ is $2-2\operatorname{Re}\langle\phi|U_p^\dagger S_{00}|\phi\rangle\le 2 b_{\rm sim}$. Hence clean-work simulation contributes at most $\delta/4$, without conditioning on a measurement. Polynomial phase error has already been charged once in comparing two exact Hamiltonians.
* The last $\delta/4$ pays for classical phase approximation and finite gate synthesis. For $g$ known imperfect elementary gates in one leaf, approximating each actual controlled or uncontrolled unitary in phase-sensitive operator norm to $\delta/(4g)$ is sufficient by unitary telescoping. Exact queries to $P$ are primitive. All scalar phases must be preserved under control. For example, a phase on a clean ancilla fixed to an eigenstate can supply a known scalar on the data. Actual circuit inverses have the same weighted guarantee by stationarity. Enumerating the QSP phases and performing their synthesis is classical and gate work outside the query count.

One implementation with private clean work uses $N+n_{E'}$ scratch qubits for preparation, two extra for Theorem 56 and two extra for block-Hamiltonian simulation (Theorem 58). The preparation circuit may have additional declared scratch. Multi-controlled reflections can be decomposed with additional temporary ancillas or additional gates. The global $N$-site state admits a purification with $n_{E'}=N$. Serial execution reuses this scratch within and across steps. To execute physically parallel leaf gates one may allocate a separate bank per concurrent call and provide parallel oracle access. At most $M$ banks suffice. These figures exclude the protected input reference and its physical $N$-site system. Within one marginal block query the known SWAP uses $s$ pairwise swaps, with controls when required. QSVT reflections and phase rotations add known gates on work and controls. Sparse geometry, routing and cost of $P$ affect circuit depth and gate counts. The [schedule and compilation checks](schedule_checks.md) count a separate Gaussian implementation using classical knowledge of the covariance.

## Query models and the global baseline

The continuous proxy fixes unit prefactors $c_{\log}=c_{\rm sim}=1$ for the two stages. Define

$$
Q_{\rm proxy}(s,\tau,\delta)=2c_{\log}c_{\rm sim}\,
 \beta^{-1}\log(1/\eta)\big[ w\,2h|\tau|+\log(1/b_{\rm sim})\big].
$$

Here $w=1$ nominally and the sensitivity cases are $0.1,2/3,1,10$. Common changes in $c_{\log}c_{\rm sim}$ rescale both methods equally. The relative constant $w$ can change the optimum. Precisely, Lim–Kim Eq. (8) divides the log precision term by $\log(e+\log(1/b)/(\alpha|\tau|))$. Replacing this denominator by one gives a conservative asymptotic form in the relevant regime. The proxy omits integer rounding and unknown degree constants. It is a cost model, while the construction below gives a finite sufficient query count. Total proxy cost is $m\sum_jQ_{\rm proxy}(s_j,\tau,\delta_j)$. Actual occurrences enter the sum even if their geometry or phase list is reused. All logarithms in these expressions are natural. Figures convert totals to $\log_{10}$.

**Optimal direct global baseline in the continuous proxy.** For $T\ne0$, an unsplit call receives $\delta=\epsilon$. With $m$ equal steps and errors $\epsilon/m$, the inverse cutoff grows by $m^2$, $h$ increases by $4\log m$, and $\eta^{-1}=4h\max(m,|T|)/\epsilon$. After summing the $m$ steps the outer bracket is $2wh|T|+m\log(32m^2/\epsilon^2)$. All factors grow with $m$. More generally, suppose $\sum_i\delta_i\le\epsilon$ and the steps have arbitrary durations with $S=\sum_i|\tau_i|\ge|T|$. Every $h_i,\beta_i^{-1},\log(1/b_i)$ is at least its direct value. Let $p_i=|\tau_i|/S$ and $q_i=\delta_i/\epsilon$. Then

$$
\sum_i p_i\log[\max(1,|\tau_i|)/q_i]
\ \ge\ \max(0,\log S),
$$

by nonnegativity of relative entropy (normalizing $q$ only decreases the left side). Thus the time-weighted mean of $\log(1/\eta_i)$ is at least the direct value, and at least one slice also meets that value for the precision term. The total proxy over all slices is at least the unsplit cost. At $T=0$ the identity uses zero queries. These comparisons concern the specified Lim–Kim architecture and resource model.

## Finite integer upper bound

For the parameters of this study one can remove the implicit degree constant. The following explicit logarithm polynomial and its boundedness check are an independent construction. Let

$$
z=\frac{1-\beta}{1+\beta},\qquad y(x)=\frac{1+\beta^2-2x^2}{1-\beta^2},\qquad
n=\left\lceil\frac{\log(1/\eta)}{1-z}\right\rceil .
$$

With $T_j$ the Chebyshev polynomial of the first kind, take

$$
p_n(x)=\frac{1}{h}\left[\log\frac{2}{1+\beta}+\sum_{j=1}^n \frac{z^j T_j(y(x))}{j}\right].
$$

This is an even polynomial in $x$ of degree $2n$. On $\beta\le x\le1$, write $y=\cos\theta$ and observe $x^2=((1+\beta)/2)^2(1-2z\cos\theta+z^2)$. Expanding $-\log(1-ze^{i\theta})$ verifies the infinite series exactly. The omitted tail is at most $z^{n+1}/[h(n+1)(1-z)]\le\eta$, using $z^{n+1}\le e^{-(n+1)(1-z)}$ and $h\log(1/\eta)\ge1$ for the present schedule. Hence $|p_n|\le\log(1/\beta)/h+\eta\le1$ there.

On $0\le x<\beta$, $1<y\le y(0)$ and all $T_j(y)$ increase with $y$. At $x=0$, $T_j(y(0))=(z^{-j}+z^j)/2$. It follows that

$$
0\le h p_n(x)\le \log2+\tfrac12\{1+\log n-\log(1-z^2)\}.
$$

For completeness, put $H=\log(1/\beta)$. The sufficient conditions $H\ge1$ and $\max(1,|\tau|)\le\beta^{-1}$ cover the sweeps. Since $\delta\ge8\sqrt\beta$,

$$
\log(1/\eta)\le H/2+\log(H+\log2)+\log\max(1,|\tau|)\le 2.5 H .
$$

Now $n\le(1+2.5H)/\beta$ and $1-z^2\ge\beta$. The preceding bound is at most $\log2+H+\tfrac12[1+\log(1+2.5H)]\le2(H+\log2)=h$ for $H\ge1$. By evenness this also bounds $|p_n|$ on all negative inputs. For different parameters the displayed bound on $hp_n(0)$ can be checked directly. As a numerical check at $s=1$, $\delta=0.9$, $\tau=3$ and $\gamma=1$, this prescription gives $n=401$. Clenshaw evaluation on 1,025 equally spaced points on $[0,\beta]$ and 6,001 on $[\beta,1]$ gives maximum retained error $9.07\times10^{-5}$ against tolerance $0.0065151$, and maximum $|p_n|=0.50536$. The uniform guarantee follows from the inequalities above.

Use Gilyén–Su–Low–Wiebe Theorem 56 on $p_n/2$. Each use of the resulting encoding of $H_p/(2h)$ costs at most $2n$ uses of the marginal encoding or its inverse plus one controlled use. Corollary 62, including its proof with natural logarithms, supplies a simulation with at most $\lceil6\alpha|\tau|+9\log(12/b_{\rm sim})\rceil$ uses of the polynomial encoding or inverse plus three controlled uses. Ideal real phases define the exact polynomial encoding. Equivalently, a circuit description can approximate those phases to any requested precision. Hybrid bounds over the whole circuit charge their finite synthesis to the reserved $\delta/4$. Multiplying by the two global calls per marginal query gives the integer upper bound

$$
Q_{\rm int}=2(2n+1)\big[\lceil12h|\tau|+9\log(12/b_{\rm sim})\rceil+3\big].
$$

This counts queries for a particular sufficient degree and simulation precision. Tighter polynomials, alternative normalizations or direct Gaussian synthesis can change the cost. The count remains a mathematical upper bound when the circuit is too large to generate. Numerically, $1-z=2\beta/(1+\beta)$ avoids catastrophic subtraction. Write $v=\log(1/\eta)/(1-z)$. The implementation evaluates $\lceil v\rceil$ in binary64 for $\ln v<32$. Above that threshold it uses the real upper envelope $v+1$ in place of $\lceil v\rceil$. In exact arithmetic this changes $\ln(2n+1)$ by at most $\log(1+1/v)<1.27\times 10^{-14}$. The CSV reports rounded logarithms with ordinary floating-point arithmetic. Exact integer ceilings for a circuit specification can be computed separately at sufficient precision, as in the worked example. [Theorem 56](https://arxiv.org/pdf/1806.01838#page=48) · [Corollary 62](https://arxiv.org/pdf/1806.01838#page=53)

**Why the direct integer baseline also wins on the grid.** For $m$ equal global slices with $\delta_m=\epsilon/m$, the factor $1/(1-z_m)=(1+\beta_m^{-1})/2$ increases with $m$, and so does $\log(1/\eta_m)$ by the global comparison above. Thus every sliced leaf has $n_m\ge n_1$. Put $A_m=12h_m|T|$ and $C_m=9\log(12/b_m)$. Both are nondecreasing. The $m$-fold outer count satisfies

$$
m\big(\lceil A_m/m+C_m\rceil+3\big)
\ge \lceil A_m+m C_m\rceil+3m
\ge \lceil A_1+C_1\rceil+3 .
$$

Multiplying by the inner count proves optimality against every allowed equal global slicing, including counts beyond the grid. As a numerical cross-check, direct counts at all 26 main system sizes, $T=1,N$, both cutoffs and tolerances $10^{-2},10^{-3},10^{-6}$ agreed with an independent 85-decimal logarithm calculation within $4.6\times10^{-13}$ in natural-log cost. All 2,958 nontrivial sliced grid comparisons cost more than the corresponding direct call, by at least 0.615 in $\log_{10}$ cost.

### Worked global call

Take $N=s=T=16$, $m=1$, $\epsilon=\delta=10^{-3}$, nominal proxy factors, and a supplied purification. The one-call estimate is independent of $r$. The many-body dimension is $65{,}536$. For either cutoff $b_{\rm sim}=3.125\times10^{-8}$. The columns use $D^2$ and $D$ in $\beta$, respectively.

| Quantity | Conservative | Sharper |
|---|---:|---:|
| $\beta$ | $3.6379788071\times10^{-18}$ | $2.3841857910\times10^{-13}$ |
| $h$ | 81.6965012 | 59.5157914 |
| $\eta$ | $1.91256661\times10^{-7}$ | $2.62535365\times10^{-7}$ |
| Proxy inner degree | $4.25226489\times10^{18}$ | $6.35557854\times10^{13}$ |
| Proxy outer queries | 2631.56928 | 1921.78657 |
| $Q_{\rm proxy}$, including the factor of two | $2.23802593\times10^{22}$ | $2.44281310\times10^{17}$ |
| Integer polynomial degree $2n$ | 4,252,264,886,249,657,370 | 63,555,785,370,546 |
| Integer outer queries, including controls | 15,867 | 11,608 |
| $Q_{\rm int}$ | 134,941,373,900,246,627,011,314 | 1,475,511,113,162,619,152 |

These values include repeated preparation and unpreparation, omitting the optional single preparation of the input. The classical work of writing down even one phase per polynomial degree can itself be prohibitive. Physical implementation costs also depend on oracle synthesis, classical compilation and routing.
