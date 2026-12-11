# Sources and analytical results for the dissipative chain

All lengths below count sites unless a two-site unit cell is explicitly specified. Logarithms are natural.

## Physical reference benchmark

HHKL, arXiv:1801.03922v4 (7 October 2020), §2 Lemma 6, Eq. (6), bounds the spectral norm of a single spatial decomposition of physical real-time evolution at fixed time. The upper bound is exponentially small in the distance between the two outer regions, times the interaction strength across the cut. In Appendix A, Eq. (11) is the antiferromagnetic Heisenberg chain with a longitudinal field. Figure 2 plots the **operator-norm error of Eq. (12)** versus evolution time on logarithmic axes, for open chains of up to eleven spins. The overlap from site $a$ to $b$ contains $\ell=b-a+1$ spins, with curves for $\ell=3,\ldots,9$. The plotted fit is $0.175[7.9t/(\ell+0.95)]^{\ell+0.95}$. HHKL observed little dependence on overlap position and used the small-system calculation to estimate constants in the decomposition cost. Their Figure 3 separately addresses gate counts. Here the same three factors are formed from modular unitaries of actual marginals and tested on a purification. [HHKL, Appendix A and Figure 2](https://arxiv.org/pdf/1801.03922v4#page=17)

## Local Gaussian channel and infinite-chain covariance

Newsom and Levin, arXiv:2610.12929v3 (29 October 2026), Eqs. (3)–(6), apply even then odd layers of two-site gates. Each mixes the bond mode $s_j=(c_j+c_{j+1})/\sqrt{2}$ with a fresh half-filled fermionic ancilla through a number-conserving rotation of angle $\epsilon$. Appendix G, Proposition 8, identifies **one gate** with evolution under $\mathcal L_j$ for duration $-\log\cos^2\epsilon$. Appendix H, Eqs. (H1)–(H3), treats simultaneous evolution under $\sum_j\mathcal L_j$. Its time variable is denoted $u$ here. The paper's finite-temperature initialization in its finite-depth example gives an affine occupation shift, which we obtain directly for the continuous-time chain below. [Newsom and Levin, PDF equation numbering](https://arxiv.org/pdf/2610.12929v3)

Use $G_{ij}=\langle c_j^\dagger c_i\rangle$ and $d\Gamma(h)=\sum_{ij}h_{ij}c_i^\dagger c_j$. This transposes the source's convention and gives identical entries in this real model. For a step $du$, rotate the bond mode with a half-filled ancilla such that $\cos\epsilon=e^{-du/2}$. The induced one-body contraction is $T_j=1+(e^{-du/2}-1)P_j$, with $P_j=|s_j\rangle\langle s_j|$. Tracing the ancilla gives $G\mapsto T_jGT_j^\dagger+(1-e^{-du})P_j/2$. Rotating fermion operators linearly and tracing preserve Wick factorization. Products of these steps and their Trotter limit therefore preserve gauge-invariant Gaussianity. The two exchange jumps can add or remove a particle. Differentiation gives
$$
\partial_u G=Q-\{Q,G\},\qquad Q=\tfrac12\sum_j P_j,\qquad Q(k)=\cos^2(k/2).
$$
With $G(0)=rI$, each Fourier mode relaxes towards $1/2$. Expanding $e^{-u\cos k}$ in its Fourier series gives
$$
G_r(k)=\tfrac12-\big(\tfrac12-r\big)e^{-u(1+\cos k)},\qquad
(G_r)_j=\tfrac12\delta_{j0}-\big(\tfrac12-r\big)(-1)^je^{-u}I_{|j|}(u).
$$
At fixed $u$, $I_j(u)\sim (u/2)^j/j!$ as $j\to\infty$, directly from its power series. In particular the ordinary covariance decays even faster than exponentially at $r=0$.

A finite restriction has quadratic form $v^\dagger G_Xv=\int G_r(k)|\sum_{j\in X}v_j e^{ikj}|^2 dk/(2\pi)$. For $v\ne0$ the polynomial is nonzero almost everywhere. The symbol is positive except possibly at one momentum, and is strictly below one. Every finite marginal is thus faithful. Wick contractions restricted to $X$ depend only on $G_X$. In its eigenbasis the normalized density matrix is the product of independent Bernoulli occupations. This gives $h_X=\log(1-G_X)-\log G_X$, $\rho_X=\det(1-G_X)\exp[-d\Gamma(h_X)]$ and $S(X)=\operatorname{tr} H(G_X)$ for $H(x)=-x\log x-(1-x)\log(1-x)$. The physical preparation uses local dissipation. The bulk log odds generally have Fourier coefficients extending to arbitrary distance, so the modular generator need not be a finite-range physical Hamiltonian. For the marginal argument see Peschel, arXiv:cond-mat/0212631v1, Eqs. (4)–(12). The trace of a product of second-quantized exponentials used in the patch calculation is Klich, arXiv:cond-mat/0209642v1, Eq. (8). [Peschel](https://arxiv.org/pdf/cond-mat/0212631v1) · [Klich](https://arxiv.org/pdf/cond-mat/0209642v1)

## Critical CMI and endpoint geometry

Newsom and Levin derive an interval entropy correction of order $N^{-2}$ for the depth-two circuit in Eqs. (15)–(16) and Appendix E. For the simultaneous Lindbladian their **separate calculation** in Appendix H, Lemma 9 and Eq. (H9), gives $S(2N)=N\bar s+\Delta-u\zeta(3)/(32N^2)+O(N^{-3})$ for $N$ two-site cells. In site units set $d=u\zeta(3)/8$. Cancellation of the extensive and boundary terms gives
$$
\eta=d\left[\ell^{-2}+(a+\ell+c)^{-2}-(a+\ell)^{-2}-(\ell+c)^{-2}\right]+O(\ell^{-3}).
$$
For equal intervals this establishes $\ell^2\eta\to11u\zeta(3)/144$. The small eigenvalues originate at the quadratic zero $G_0(\pi+p)=up^2/4+O(p^4)$. The function $H(G_0)$ has a $p^2\log |p|$ singularity there. Open interval quantization and a sum over these modes produce the finite-size correction. The ring samples momenta differently and has a different coefficient. [Newsom and Levin, Appendices E and H](https://arxiv.org/pdf/2610.12929v3#page=23)

**Extension for fixed endpoints.** Direct differencing of the $O(n^{-3})$ remainder in (H9) alone cannot resolve a term of order $n^{-4}$. The same quantization argument does permit additional orders. Here are the details for the scalar chain. Write $z=1/(n+1)$, $\lambda(k)=G_0(k-\pi)$ and $g_z(p)=\lambda(\phi_z^{-1}(p))$, with $\phi_z(k)=k+z\theta(k)$ and $\theta$ the odd analytic phase of (H5)–(H6). The simple-loop quantization theorem applies to scalar sections of either parity, giving the entropy up to superpolynomially small error as $\sum_{j=1}^n H(g_z(\pi jz))$. The analytic inverse exists on a common strip about the real axis for sufficiently small $z$. The symbol $g_z$ is even, with only a quadratic zero at $p=0$ modulo $2\pi$. On a possibly narrower strip the positive real ratio $g_z(p)/(4\sin^2(p/2))$ and $1-g_z(p)$ have analytic logarithms. It follows that
$$
H(g_z(p))=A_z(p)-g_z(p)\log(4\sin^2(p/2)),
$$
where $A_z$ has uniformly exponentially decaying Fourier coefficients. The log has coefficient $-1/|m|$ for $m\ne0$. Convolution with the exponentially decaying coefficients of $g_z$ gives the large-$m$ expansion $b_3(z)/|m|^3+b_5(z)/|m|^5+O(|m|^{-7})$, uniformly for $z$ small. Indeed one expands $1/|m-j|$ on $|j|<|m|/2$, and the complement is exponentially small. The $1/|m|$ coefficient vanishes because $g_z(0)=0$, and odd moments vanish by evenness. The two displayed coefficients depend analytically on $z$.

Even reflection of the grid gives one half of a periodic trapezoidal sum with $2(n+1)$ points, minus half the two endpoint values. Its zero Fourier mode contributes exactly an affine function of $n$, by changing variables $p=k+z\theta(k)$. The endpoint values are independent of $z$ as $\theta(0)=\theta(\pi)=0$. Aliases at nonzero multiples of $2(n+1)$ give $z^2 B_2(z)+z^4 B_4(z)+O(z^6)$ with analytic $B_2,B_4$. In particular $S(n)=sn+e-d/n^2+d_3/n^3+d_4/n^4+O(n^{-5})$, with leading coefficient as in (H9). Taking the mixed finite difference now yields, for fixed positive integers $a,c$,
$$
\eta(a,\ell,c)=6dac\,\ell^{-4}+O_{u,a,c}(\ell^{-5}).
$$
This refinement uses the superpolynomial quantization accuracy of Lemma 9 in addition to the leading entropy asymptotic. [Bogoya, Böttcher, Grudsky and Maximenko, Theorem 2.1](https://doi.org/10.1016/j.jmaa.2014.09.057) · [Newsom and Levin, Eq. (H5)](https://arxiv.org/pdf/2610.12929v3#page=24)

## Exact exponential CMI rate for positive initial occupation

**Independent derivation for this scalar family.** Write $b=1-2r\in(0,1)$, $p_j=e^{-u}I_{|j|}(u)$, and let $P$ be convolution by $p$. Conjugation by the staggered sign changes $1-2G$ to $bP$. The probabilities $p_j$ are positive, symmetric and satisfy $M(s)=\sum_j p_je^{sj}=\exp[u(\cosh s-1)]$. Define
$$
q=\operatorname{arcosh}(1-\log b/u),\qquad bM(q)=1.
$$
For adjacent equal intervals,
$$
\lim_{\ell\to\infty}-\ell^{-1}\log\eta(\ell,\ell,\ell)=2q.
$$
The upper estimate below holds for arbitrary finite fermionic mode regions and the rate is sharp for the two-sided Markov geometry as well. Thus the CMI length in sites is $1/(2q)\sim \sqrt{u/r}/4$ as $r\downarrow0$ at fixed $u$.

**Positive closed-walk sum.** The convergent scalar series
$$
H((1-x)/2)=\log 2-\sum_{m\ge2,\ m\ \mathrm{even}} x^m/[m(m-1)]
$$
turns each entropy into a sum over traces of $(bP_X)^m$. The trace sums the weights of rooted closed lattice walks of $m$ steps confined to $X$, with weight $b^m\prod_j p_{\Delta x_j}$. Inclusion-exclusion cancels precisely the walks avoiding either $A$ or $C$. Thus CMI sums with positive coefficients over walks in $A\cup B\cup C$ that visit both $A$ and $C$. For adjacent intervals a fixed increment sequence returning to the origin with span $D=\max x_j-\min x_j$ has $(n-D)_+$ translates inside $n$ sites. Its CMI multiplicity is
$$
(L-D)_+ +(\ell-D)_+ -(\ell+a-D)_+ -(\ell+c-D)_+,\qquad L=a+\ell+c.
$$
This also shows positivity when $\ell<D<L$. The trace series and the walk counting extend to $b=1$ on finite subsets by convergence of the scalar series.

**Upper bound.** Put $d_0=\operatorname{dist}(A,C)$. Every counted walk has span at least $d_0$. Among $m^2$ ordered pairs of times one can select a minimum and a maximum; the cyclic forward segment has displacement $D\ge d_0$ and the remainder has displacement $-D$. Multiplying the original increment weights on the first segment by $e^{s\Delta x}$ and on the second by $e^{-s\Delta x}$ contributes a factor $e^{2sD}$. Summing the tilted weights with all constraints dropped costs $[bM(s)]^m$, independently of the split. Summing over starts and time pairs gives
$$
\eta\ \le\ |ABC|e^{-2s d_0}\!
\sum_{m\ge2,\ m\ \mathrm{even}}\frac{m}{m-1}[bM(s)]^m,\qquad 0<s<q.
$$
Here $|ABC|$ counts sites. Thus the rate can approach $2q$ uniformly up to polynomial factors in subsystem sizes. For $d_0$ large, taking $s=q-1/d_0$ makes the series $O_{r,u}(d_0)$, since $u\sinh q>0$. This yields the rate $2q$ itself with the allowed polynomial prefactor.

**Matching lower rate.** For $0<\varepsilon<1/4$, choose $m$ nearest $(1+\varepsilon)\ell/v$ with $v=u\sinh q$, and $j$ nearest $mv$. Consider a $2m$-step walk whose first leg is drawn from $p_k^+=bp_ke^{qk}$ and second from $p_k^-=bp_ke^{-qk}$. These are normalized and have means $\pm v$. Impose respective total displacements $j,-j$. Each has probability at least $c/\sqrt m$ for large $m$, by the lattice local central limit theorem (span one, finite variance, and the target differs from the mean by at most one). Impose also that both legs stay within $\varepsilon\ell/4$ of their corresponding mean straight lines, measured relative to their own starts. The unconditional failure probability is exponentially small in $m$ by a Chernoff bound for each of the $m$ partial sums and a union bound, since the increments have exponential moments. The joint event therefore has probability at least $c'/m$. The resulting closed walks have span between $j$ and $j+\varepsilon\ell/2+O(1)$, hence between $\ell+1$ and $2\ell$ for sufficiently large $\ell$. Their CMI multiplicity in the equal-interval geometry is at least one. Undoing the tilt multiplies their probability by exactly $e^{-2qj}$. Retaining only this $2m$ term gives $\eta\ge c'e^{-2qj}/[m(2m)(2m-1)]$. Taking the upper limit of $-\log\eta/\ell$ and then $\varepsilon\downarrow0$ proves sharpness. This argument determines the exponential rate without fixing its algebraic prefactor.

**Scope of Markov length.** Newsom and Levin's Eq. (2) permits polynomial factors in region sizes; their footnote 4 distinguishes the two-sided $C$–$B$–$A$–$B$–$C$ shield from the adjacent triplet. The positive walk sum applies to the occupation covariance restricted to any fermionic mode subset. Starting with an equal adjacent triplet and appending a second buffer and exterior interval on the other side of $A$ preserves every previously counted walk. Consequently the two-sided CMI is at least the one-sided CMI, although conditioning is not generally monotone for arbitrary states. Taking all five intervals to have width $\ell$ supplies the two-sided lower example with polynomial sizes. This works also at $r=0$, so the algebraic one-sided lower bound suffices for infinite Markov length. The extension concerns the fermionic subsystem algebra; for disconnected intervals a Jordan–Wigner spin partial trace can define a different observable. [Newsom and Levin, Eq. (2) and footnote 4](https://arxiv.org/pdf/2610.12929v3)

## Bulk modular hopping and the mass scale

The zeros of $G$ or $1-G$ solve $\cos k=-1+\log(b)/u-i\pi n/u$ with even or odd $n$, respectively. The real part requires $\cosh(\operatorname{Im}k)\ge 1-\log b/u$. Equality holds for $n=0$, $k=\pi\pm iq$ modulo $2\pi$. Every zero from $1-G$ is farther from the real axis. For $r>0$, factor the simple pair of nearest zeros by dividing $G_r(k)$ by $2(\cosh q+\cos k)$. The ratio and $1-G_r$ admit analytic periodic logarithms on a strictly wider strip. The Fourier expansion of the removed logarithm then gives, for $j\ne0$ and some $\epsilon>0$,
$$
h_j=\frac{(-1)^j e^{-q|j|}}{|j|}+O(e^{-(q+\epsilon)|j|}),\qquad h(k)=\log[(1-G_r(k))/G_r(k)] .
$$
The same factorization at the double zero $k=\pi$ gives this expression at $q=0$, with the real-axis logarithm interpreted in $L^1$. The exact $1/|j|$ critical tail coexists with factorially decaying ordinary correlations. Compression and taking a logarithm need not commute, so these bulk coefficients cannot be substituted for the patch defect. The coincidence of the hopping length with twice the CMI length establishes a candidate spatial scale for the error. The [finite-time rate proof](modular_length.md) controls the finite-section modular factors and their state weights.

## A continuum prediction for the critical short-time ratio

**Independent continuum calculation.** The quadratic minimum motivates a long-wavelength description in the staggered basis, with position measured in units of $\ell$. On each rescaled interval $X$, approximate $G_X$ at low energy by $(u/4)\ell^{-2} H_X$, with $H_X=-\partial_x^2$ on $X$ with Dirichlet boundary conditions. The wave numbers from (H5) approach the Dirichlet spacing at fixed mode index. The boundaries correspond to compressing a symmetric jump kernel, which kills walks that leave $X$. In the four-term difference of modular generators, the common term $\log(4\ell^2/u)$ on each interval cancels pointwise. The predicted remaining one-body defect is
$$
D=-\log H_{[0,3]}+\log H_{[0,2]}+\log H_{[1,3]}-\log H_{[1,2]},
$$
with each operator extended by zero off its interval. The mean contribution $\eta^2=O(\ell^{-4})$ is subleading. Replacing the occupation weight in the variance by its continuum form and $1-G$ by one at low energy predicts
$$
\ell^2\|\Delta K\sqrt\rho\|_2^2/u\ \longrightarrow\ J/4,\qquad
J=\|D H_{[0,3]}^{1/2}\|_{\mathrm{HS}}^2
=\int_0^3\!\int_0^3 |\partial_y D(x,y)|^2\,dx\,dy .
$$

This continuum integral is computable independently of the lattice data. Off the diagonal, the kernel of $-\log H_{[a,b]}$ follows by integrating the reflected Dirichlet heat kernel with measure $dt/t$. Each image at separation $w$ gives $\int_0^\infty (4\pi t)^{-1/2}e^{-w^2/(4t)}dt/t=1/|w|$. Thus for $x,y\in(a,b)$ and $h=2(b-a)$ the kernel is
$$
\sum_{m\in\mathbb Z}\left[\frac{1}{|x-y+mh|}
                   -\frac{1}{|x+y-2a+mh|}\right].
$$
Form the four signed kernels before differentiating. Where $x$ approaches $y$, the direct singularity cancels. At common boundaries the reflected singularities cancel likewise. Each Dirichlet kernel at an internal interface vanishes there for fixed $x$ in the interior, so its zero extension creates no jump in the resulting kernel. In the script the remaining derivative images are summed using $\psi_1(v)=\sum_{m\ge0}(m+v)^{-2}$. Product Gauss–Legendre rules integrate independently on each of the nine unit squares. Orders 12–64 give $J=0.5462147514$ to ten decimal places. [Continuum evaluator](../scripts/critical_continuum.py) · [Quadrature results](../data/newsom_levin/critical_continuum.csv)

The parameter-free prediction for equal intervals is therefore $\ell\|\Delta K\sqrt\rho\|_2/\sqrt u\to 0.3695317143$, or $\|\Delta K\sqrt\rho\|_2/\sqrt\eta\to 1.219478385$. The lattice value of the latter at $u=1$, $\ell=512$ is $1.219179176$. Agreement supports a contribution from low-occupation, long-wavelength modes. Convergence in this weighted Hilbert–Schmidt norm requires control of the entire mode sum and boundary layers; convergence of individual low eigenvalues alone cannot prove it. Hence the calculated continuum number is a prediction for the lattice limit. It describes the derivative at $t=0$. [Lattice ratios](../data/newsom_levin/ratios.csv)
