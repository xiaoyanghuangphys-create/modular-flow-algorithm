# Exponential rate of the phase-sensitive error

**Model-specific result.** Fix dissipative time $u>0$, initial density $0<r<1/2$, and real modular time $t\ne0$. Measure all lengths in sites. For $a=c=\ell$, the following limits exist.

$$
\lim_{\ell\to\infty}\frac{-\log E(t)}{\ell}=q,\qquad
\lim_{\ell\to\infty}\frac{-\log\eta}{\ell}=2q,\qquad
q=\operatorname{arcosh}\left(1-\frac{\log(1-2r)}{u}\right).
$$

Here is a derivation specific to this benchmark. It uses the supplied finite-time inequality. The first limit makes a statement about the exponential rate only. A prefactor can depend on $t$ and carry powers or logarithms of $\ell$.

## One forbidden matrix element

Stagger the fermions by $(-1)^j$. In this basis $I-2G=bP$, where $b=1-2r$ and $P$ is convolution by the probability law $p_j=e^{-u}I_{|j|}(u)$. Its bilateral generating function is $P(z)=\exp[u((z+z^{-1})/2-1)]$. On an interval $X$, $R_X=f_t(bP_X)$ with

$$
 f_t(x)=\left(\frac{1-x}{1+x}\right)^{it}.
$$

Label $ABC$ by $1,\ldots,3\ell$. For an input at $i=\ell$ in $A$, the rightmost $BC$ and $B$ gates act as identities. The $AB$ gate keeps the vector in $AB$. Thus the patched one-particle matrix element to $j=2\ell+1$ is **exactly zero**. The full matrix element between these sites will give a lower bound that retains the correct exponential rate.

## Bulk kernel and interval boundaries

The coefficient at distance $d=j-i$ of the infinite convolution operator is $[z^d]f_t(bP(z))$. Write $R=e^q$. The first outer singularity is the simple solution $bP(R)=1$. On $|z|=R$, $|bP(z)|<1$ except at the positive real point, by strict triangle inequality for this aperiodic law. There is a gap in radius to all other outer solutions of $bP(z)=\pm1$. The local form is $C(1-z/R)^{it}(1+O(1-z/R))$ with $C\ne0$ and a branch chosen by continuity from the unit circle. After subtracting the negative Laurent part, which is analytic across the outer circle, the power-series function has the same singular term. Binomial coefficient asymptotics, or the transfer theorem on a disk slit at $R$, give

$$
 [z^d]f_t(bP(z))
  = R^{-d}d^{-1-it}\big[C/\Gamma(-it)+O(d^{-1})\big].
$$

The leading constant is nonzero for each real $t\ne0$. This identifies the bulk rate from the analytic singularity. [Flajolet and Odlyzko, SIAM J. Discrete Math. 3, 216–240 (1990)](https://doi.org/10.1137/0403019)

The interval correction is smaller at these two sites. Expand $f_t(x)=\sum_n v_n x^n$ in $|x|<1$. The difference of the bilaterally infinite and compressed $n$th powers counts paths from $i$ to $j$ that visit $x\le0$ or $x\ge3\ell+1$ at a step boundary. For any such visit, the sum of the two distances via $x$ is at least $3\ell+1$. For the left exit, weight the increments before and after the visit with opposite exponential tilts $-s,+s$, where $0<s<q$. For the right exit reverse the signs. Summing the tilted path weights without endpoint constraints gives $P(e^s)^n$ for either choice. A union bound over the possible visit times bounds the omitted entry by $2(n+1)e^{-s(3\ell+1)}P(e^s)^n$ for $P^n$. Since $bP(e^s)<1$, the Taylor series weighted by $(n+1)[bP(e^s)]^n$ converges absolutely. Taking $q/3<s<q$ preserves the leading bulk term. In particular the absolute value of the full interval matrix element is asymptotic to a positive constant times $e^{-q(\ell+1)}/(\ell+1)$.

## Transfer to the many-body weighted error

For the one-particle relative unitary $W=R_{ABC}^\dagger R_{\rm patch}$ write $B_0=\sqrt{I-G}(W-I)\sqrt{G}$. The occupied overlap of the doubled Slater purification has squared Gram matrix $I-B_0^\dagger B_0$. Therefore

$$
 E^2\ \ge\ 2\left(1-e^{-\|B_0\|_F^2/2}\right),\qquad
 \|B_0\|_F^2\ \ge\ r(1-\|G\|)\|R_{\rm patch}-R_{ABC}\|_F^2 .
$$

The exact scalar phase can only increase this lower bound. The forbidden entry implies $\limsup(-\log E)/\ell\le q$. For the reverse inequality the positive entropy expansion gives $\eta\le C_s\,\mathrm{poly}(\ell)e^{-2s\ell}$ for each $s<q$ ([derivation](literature.md)). The supplied theorem bounds $E$ by $\kappa(t)\delta_D(\eta)$. The function $\delta_D$ increases at sufficiently small $\eta$, and $\log D=\ell\log2$. Inserting the exponential upper bound costs at most a polynomial factor. Taking $s\uparrow q$ gives $\liminf(-\log E)/\ell\ge q$.

The same comparison also provides a short converse for the CMI rate. On any subsequence where $\eta\le e^{-2(q+\epsilon)\ell}$, monotonicity of $\delta_D$ would yield $E\le O(\sqrt{\ell})e^{-(q+\epsilon)\ell}$, contradicting the matrix-element lower bound. Together with the entropy upper bound this proves the claimed CMI rate. The closed-walk lower bound in the [source and entropy appendix](literature.md) gives a route independent of the finite-time theorem.

Thus $\xi_{\rm mod}(t)=2\xi_M$ in the equal-interval exponential-rate sense. For fixed $u$, $q\sim2\sqrt{r/u}$ as $r\downarrow0$. The proof uses the limits in the stated order. At $r=0$ the singularity is on the integration contour and the uniform occupation lower bound vanishes. At $t=0$ the error is zero at every width.
