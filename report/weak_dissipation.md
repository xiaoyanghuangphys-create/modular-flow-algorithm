# A controlled limit at the dark mode

For the continuous channel at $r=0$, take $u\downarrow0$ at **fixed** $(a,\ell,c,t)$ and put $\beta=u/4$. Staggering the fermions by $(-1)^j$ moves the dark mode to zero momentum. The particle matrix is $G_X=\beta D_X+O(\beta^2)$, where $D_X$ is the Dirichlet lattice Laplacian with diagonal 2 and nearest-neighbor entries $-1$. Every finite $D_X$ is strictly positive. The following first-order coefficients are exact in this order of limits.

## Modular evolution

Functional calculus gives $h_X=-\log\beta-\log D_X+O(\beta)$. The common factor $\beta^{it}$ in each regional rotation cancels exactly in the relative product. To see the cancellation, commute the scalar on $BC$ past the rotation on $BC$ and the inverse rotation on $B$. Combining it with the inverse scalar on $B$ leaves a scalar on $C$, which commutes with the rotation on $AB$. The two remaining scalars on $AB,C$ give a scalar on the whole system. Write $V_X=D_X^{it}$ and $P=V_{AB}V_B^\dagger V_{BC}$ with the usual identity extensions. Then $W=V_{ABC}^\dagger P+O(\beta)$, and the normalization phase is $O(\beta)$. Expanding the exact overlap, its real part has first-order term $\beta\operatorname{Re}\operatorname{tr}[D_{ABC}(V_{ABC}^\dagger P-I)]$. This gives

$$
\lim_{u\downarrow0}\frac{E^2}{\beta}
=\|(P-V_{ABC})\sqrt{D_{ABC}}\|_F^2.
$$

The coefficient keeps the weight of each mode explicit. The script applies the three local sine transforms to batches of global sine waves, weights their squared discrepancies by $4\sin^2[\pi j/(2(L+1))]$, and sums. This costs $O(L^2\log L)$ with $O(L)$ workspace for fixed batch size.

## Entropy and its coefficient

Expanding the binary entropy gives $S_X=\beta\operatorname{tr}[D_X(1-\log\beta)-D_X\log D_X]+O(\beta^2|\log\beta|)$. The terms proportional to $\operatorname{tr}D_X$ cancel in CMI. For the remaining combination, the logdet integral reduces to the particle determinant of $s+D_n$. Indeed the additive constant and affine terms in the regularized integral of $\log(s+x)$ cancel, leaving $-x\log x$. Put $s=2\cosh q-2$. The tridiagonal determinant is $\sinh[(n+1)q]/\sinh q$. Its part surviving the interval combination is $\log(1-e^{-2(n+1)q})$. With $N=n+1$, its integral is

$$
b(n)=\int_0^\infty 2\sinh q\,\log(1-e^{-2Nq})\,dq
=-\sum_{m\ge1}\frac{2}{m[(2mN)^2-1]}
=-2\sum_{j\ge1}\frac{\zeta(2j+1)}{(2N)^{2j}} .
$$

Thus $\eta/\beta\to b(a+\ell)+b(\ell+c)-b(\ell)-b(a+\ell+c)$. Equal widths give $\ell^2\lim_{u\to0}\eta/\beta\to11\zeta(3)/36$. Fixed endpoints give $\ell^4\lim_{u\to0}\eta/\beta\to3ac\zeta(3)$. These two coefficients follow by expanding the convergent series.

## Numerical comparison

The entries are $\lim_{u\to0} E/\sqrt\eta$ for equal widths. The final column uses the continuous channel directly at finite $u=1$. At $\ell=4,t=0.2$, the sine calculation gives $E/\sqrt\beta\to0.028263092$. The full finite-$u$ result is 0.028229631 at $u=10^{-2}$ and 0.028263088 at $u=10^{-6}$.

| $t$ | $\ell=256$ | $\ell=512$ | $\ell=1024$ | $u=1$, $\ell=128$ |
|---:|---:|---:|---:|---:|
| 0.05 | 0.061043 | 0.061053 | 0.061058 | 0.061005 |
| 0.2 | 0.249499 | 0.249538 | 0.249558 | 0.249352 |
| 0.5 | 0.695451 | 0.695533 | 0.695574 | 0.695145 |
| 1.0 | 1.841675 | 1.841626 | 1.841601 | 1.841842 |
| 2.0 | 5.987403 | 5.984004 | 5.982279 | 5.999928 |

At $t=0.2$ and $1$, the finite-depth channel at $\epsilon=\pi/4$ gives 0.249480 and 1.841698 at 128 two-site cells. These agreements suggest a common critical scaling function for equal widths. The finite-volume weak-channel derivation establishes the coefficients before the large-width limit. Interchanging those limits, controlling contributions from higher-energy modes at fixed $u$, and proving convergence of the finite-time ratios remain open.

Reproduce the weak-channel data with `python -m tests.weak_limit` and the two-layer comparison with `python -m tests.finite_depth_check`. [Weak-channel CSV](../data/newsom_levin/weak_limit.csv) · [Depth-two CSV](../data/newsom_levin/finite_depth.csv) · [Full-channel ratios](../data/newsom_levin/ratios.csv)
