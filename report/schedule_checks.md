# Coherent spatial error and an explicit Gaussian compiler

## From the tree to the circuit

Divide $N$ by $k=\lceil N/(4\ell)\rceil$ and give the first $N\bmod k$ slabs an extra site. Split a run of $h$ slabs after its first $\lfloor h/2\rfloor$ slabs. If its two child lengths are $l,r'$, the two patch comparisons use $(l-\ell,\ell,r')$ in forward order and $(\ell,\ell,r'-\ell)$ in reverse order. Reflecting the real Toeplitz state exchanges the two endpoints and implements the reverse comparison exactly. The first replacement uses $U_{XY}U_Y^\dagger U_{YZW}$. The second places $U_{ZW}U_Z^\dagger U_{YZ}$ on its right. Moving the disjoint $U_{ZW}$ past $U_Y^\dagger$ gives

$$
U_P\simeq (U_L U_R)D,\qquad D=(U_Y^\dagger U_Z^\dagger)U_{YZ}.
$$

Every physical slab is at least $2\ell$ sites when $k\ge2$, so bands associated with different slab boundaries are disjoint. The $D$ factors can consequently be collected into two layers, followed by a third layer containing all slab unitaries. There are $k-1$ internal nodes and one boundary per node, giving $2(k-1)$ comparisons and $k+3(k-1)$ block occurrences. The $N=65,\ell=8$ instance has slabs $(22,22,21)$, full bands $(16,16)$, and four inverse half-bands of 8 sites. A single slab gives the exact target.

## Why the weighted errors add

For a stationary exact unitary $U$, an arbitrary unitary $V$, and $\sigma$ commuting with $U$, expanding both squared norms and cycling the trace gives
$\|(U-V)\sqrt\sigma\|_2=\|(U^\dagger-V^\dagger)\sqrt\sigma\|_2$.
Include work qubits in $\sigma=|0\rangle\langle0|_W\otimes\rho$ and extend each ideal unitary by identity. This norm equals the requested vector error on any purification, including errors with nonzero work output.

At one node the two ideal local replacements cost at most $b_1+b_2$. In the second replacement the changed operator acts first, so its error is evaluated on the corresponding marginal of the original state. For the recursive construction, write the realized node as $(V_LV_R)\widetilde D$. First peel off $\widetilde D-D$ on the original state using the unitarity of $V_LV_R$. Changing $U_{YZ}$ costs its clean-input error since it acts first. After the **ideal** $U_{YZ}$ the marginal on $YZ$ is stationary. This allows charging the inverse $Y,Z$ implementations on their own marginals. Actions on the disjoint sibling cannot change the other marginal.

It remains to compare $(V_LV_R)D$ to $U_P$. Take adjoints using stationarity of $U_P$. Insert $D^\dagger U_L^\dagger U_R^\dagger$ and use the ideal two-patch estimate in adjoint form. The common $D^\dagger$ cancels from the remaining difference. Telescoping the disjoint child unitaries now charges each child's adjoint error on its own marginal, which equals its forward error by the same identity. Disjoint work for the children suffices. Iterating proves the sum over the tree. Across steps, inserting the exact $U_N(\tau)$ on successive right-hand inputs preserves $\rho_N$ and the clean work state, giving the factor $m$. This argument allows fresh work for every occurrence. Any physical reuse of dirty work requires an implementation-specific justification.

## Independent accumulation check

For each layer we multiply embedded one-particle rotations on the left in chronological order. Set $A$ equal to the resulting one-step matrix, $R=\exp(-iTh_N)$, $W=R^\dagger A^m$, and $g=G_N$. Write $d_X=\log\det(1-G_X)$. The signed normalization phase relative to the exact target is $\Phi=T(\sum_j\mathrm{sign}_j d_{X_j}-d_N)$. The overlap is $e^{i\Phi}\det[1-g+gW]$. Its modulus is evaluated by the Gaussian purification leakage formula in the [single-cut benchmark](newsom_levin_benchmark.md). All finite-time numbers below use binary64. The CSV gives an empirical roundoff guard that scales with the number of steps and the smallest occupation. The maximum Frobenius defect in unitarity after powering is $3.46\times10^{-12}$ across the 19 rows. Changing the CMI quadrature from 10 to 18 nodes per panel gives a maximum relative discrepancy of $5.57\times10^{-9}$. A separate full Fock-space calculation constructs the density in the occupation basis and traces out left/right spectators before taking each modular power. Across the four small comparison rows its largest absolute disagreement is $5.4\times10^{-15}$.

| $N$ | $r$ | $\ell$ | $T$ | $m$ | Full coherent error | $m\sum E_j$ | $m\sum b_j$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 65 | .01 | 8 | 1 | 4 | .0252751 | .0567866 | .436355 |
| 65 | 0 | 8 | 1 | 4 | .0689708 | .185983 | 1.18649 |
| 128 | 0 | 28 | 128 | 128 | .211221 | 5.11158 | 103.821 |
| 256 | .01 | 48 | 1 | 1 | $2.48601\times10^{-6}$ | $3.51574\times10^{-6}$ | .000165102 |
| 256 | .1 | 24 | 256 | 256 | $4.70543\times10^{-7}$ | $4.51969\times10^{-6}$ | .000240290 |

The two columns on the right sum individual patch estimates and can exceed 2. The actual error always lies in $[0,2]$. At $r=.1,N=65,\ell=8,T=m=1$ the empirical sum is .0016280, while the full error is .0008140. Thus rejecting a schedule on the summed estimate can exclude one whose actual spatial error is already below .001. At $T=1,r=.01,a=\ell=c=8$ the short-step series gives $mE=0.02163136$ at $m=1$, $0.01330853$ at 16, and $0.01327430149$ at 4096. The independent Wick slope gives $T v=0.01327430097$. Slicing approaches a finite triangle budget for this geometry. The direct single-cut regression at $\tau=.2$ gives 0.00272477113. [Full circuits](../data/modular_resources/schedule_validation.csv) · [Short-step measurements](../data/modular_resources/short_step.csv)

## Gate-level model with classical covariance access

Take arbitrary-angle nearest-neighbor **real fermionic Givens rotations** and on-site occupation phases as native gates. The input purification is supplied. For a real orthogonal eigenbasis $Q_X$, eliminate each column from the bottom by adjacent Givens rotations until $Q_X$ is reduced to diagonal signs. The signs commute through the diagonal occupation phases and cancel. Compiling $Q_X\exp(-i\tau h_{\rm diag})Q_X^T$ then takes two basis rotations, using at most $s(s-1)$ native two-mode gates and $s$ local phases. The inverse uses the same circuit with negated eigenphases. Each adjacent two-mode rotation acts on the single-occupation subspace and as identity on the empty and doubly occupied states. In Jordan–Wigner ordering all such gates are neighbors, so the routing count is zero. The tested angle compiler uses this explicit row elimination. [Nearest-neighbor Givens QR in Kivlichan et al., Fig. 2](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.120.110501)

Combine every scalar phase arithmetically and implement it once as $\mathrm{diag}(e^{i\Phi_V},1)$ on a dedicated qubit initialized to zero. Here $\Phi_V=T\sum_j \mathrm{sign}_j d_{X_j}$ for the tree, or $Td_N$ globally. The resulting unfused tree count is $K=m\sum_j s_j^2+1$, including the scalar. The global compiler uses $N^2+1$ rotations for every nonzero $T$. At $T=0$ both methods have the empty circuit. Both models use the same angular precision rule. With remaining error $\epsilon_{\rm syn}$, bounding every angle error by $\epsilon_{\rm syn}/K$ bounds the total operator error by $\epsilon_{\rm syn}$ via telescoping. Each native rotation has a generator of norm at most one. A uniform modulo-$2\pi$ grid with $b=\lceil\log_2(\pi K/\epsilon_{\rm syn})\rceil$ bits per angle achieves that bound by nearest rounding. Counts include inverses and use the numerically evaluated CMI tree budget to subtract spatial error. Entries with exhausted budgets have blank precision fields.

At $N=256,r=.01,T=1,\ell=48,m=1,\epsilon=.001$ the local count is **46,593** rotations, including 46,144 two-mode gates. The global count is **65,537**, including 65,280 two-mode gates. The tree needs 28-bit angles after subtracting its .000165102 spatial allowance. The global circuit also needs 28-bit angles. At $N=T=256,r=.1,\ell=24,m=256$ the tree instead needs **7,362,049** rotations and 35-bit angles. Both examples use the same .001 coherent tolerance. These are representative schedules with directly checked errors. The compiler treats each occurrence separately, while a compiler fusing the full known Gaussian product could produce different counts. Dense classical diagonalization and adjacent QR cost $O(s^3)$ time and $O(s^2)$ workspace per distinct size. Native-gate counts assume access to the covariance and a calibrated gate set at the listed resolution. Conversion to Clifford+T costs would require a further synthesis model. [Gate counts, error budgets and precision](../data/modular_resources/gaussian_gates.csv)

Run `python3 scripts/validate_schedule.py` to regenerate these three tables and `python3 -m unittest tests.test_schedule -v` for the geometry, many-body and compiler checks.
