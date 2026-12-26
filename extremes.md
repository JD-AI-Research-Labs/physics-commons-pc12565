# Exact departure tails and identification of the responsible pile

In [the i.i.d. lattice setting](orders.md), assume the count tail satisfies
$$
          \overline F(v)=\Pr(X_0>v)=v^{-\alpha}\ell(v)
$$
with $\ell$ slowly varying and $\alpha\ge1$, still with finite mean $\mu<\rho$. Write $g=\rho-\mu$, use Euclidean norm $|\cdot|$, let $\omega_d$ be the Euclidean unit ball volume, and take $a,\Phi$ from [the single-pile profile (P1)](profile.md). Set
$$
 n=t^{1/2},\qquad V=t^{d/2},\qquad
 \alpha_*=
 \begin{cases}
  +\infty,&d=1,2,\\
  d/(d-2),&d\ge3 .
 \end{cases}
$$
In $d\ge3$ let $G(x)$ be the expected number of visits to zero by the unrestricted simple walk from $x$, including time zero, and $c_d=2/((d-2)\omega_d)$.

The **unconditional** tail of the number of departures from the origin has the following equivalents as $t\to\infty$,
$$
\Pr(u(0)>t)\ \sim\
\begin{cases}
 \displaystyle\frac1g\,\mathbb E[X_0\mathbf1_{\{X_0>V\}}],
                                                 &\alpha=1,\\[4pt]
 \displaystyle V\overline F(V)\,\frac{\alpha}{\alpha-1}
         \int_{\mathbb R^d}\Phi(z)^{d(\alpha-1)/2}\,dz,
                                                 &1<\alpha<\alpha_*,\\[4pt]
 \displaystyle\frac{d\omega_d c_d^\alpha}{d-2}\,
                 t^{-\alpha}\int_t^V\ell(v)\frac{dv}{v},
                                                 &\alpha=\alpha_*,\\[4pt]
 \displaystyle\overline F(t)\sum_{x\in\mathbb Z^d}G(x)^\alpha,
                                                 &\alpha>\alpha_* .
\end{cases}                                                       \tag{X1}
$$
For example at the transition in dimension three a pure cubic tail acquires a logarithmic factor. The boundary integral in (X1) allows the slowly varying factor to vary appreciably between the two scales.

Here are explicit input events on the **same realization**. Call a site $x$ with count $m=X_x>0$ responsible at level $t$ under the corresponding test
$$
 \begin{cases}
     m>V,\quad |x|<a m^{1/d},                          &\alpha=1,\\
     x\ne0,\quad m^{2/d}\Phi(x/m^{1/d})>t,            &1<\alpha<\alpha_*,\\
     |x|\le n,\quad mG(x)>t,                          &\alpha\ge\alpha_* .
 \end{cases}                                                       \tag{X2}
$$
Let $A_t$ denote existence of such a site. Then
$$
 \Pr(A_t\mathbin{\triangle}\{u(0)>t\})
                    =o(\Pr(u(0)>t)).                              \tag{X3}
$$
Conditional on exceedance there is exactly one such site with probability tending to one. In the middle test the origin is excluded because the continuum profile can be singular there. The proof controls exceedances missed by this convention.

## 1. Bounding exceptions by the last bad scale

Recall the dyadic last bad radius of [the moment proof, §4](orders.md) and its $\Psi_p(R)$. Write $J$ for that radius, and $J=0$ if none exist. We use maximum-norm cubes $B_R$ as there. Take the integer $k$ in (O7) sufficiently large, in particular larger than $\alpha+2$. Then, with the exponent $D$ there also large enough,
$$
        q'_R\le C R^d\overline F(R^d),\qquad
        e'_R\le C R^d\overline F(R^d).
$$
For the first bound sum the $k$th moment of the truncation over successive halvings of $R^d$. For the second sum the geometric kernel. More explicitly, on successive doublings the tail ratios eventually lie between $2^{-\alpha-\eta}$ and $2^{-\alpha+\eta}$ for any fixed $\eta>0$. Use monotonicity between dyadic values and choose $k>\alpha+\eta$, $D>d(\alpha-1+\eta)$. Bounded lower sizes contribute smaller powers. We use the same estimates below, as well as uniform tail-ratio convergence on compact positive intervals, obtained from monotonicity and subdivision.

By the estimates proving (O10), for every fixed $p>0$ and all tested dyadic $R$,
$$
 \begin{split}
 \Pr(J=R)&\le C R^d\overline F(R^d),\\
 \mathbb E[u(0)^p\mathbf1_{\{J=R\}}]&\le C_p\Psi_p(R)R^d\overline F(R^d).
 \end{split}                                                       \tag{X4}
$$
Here $k,D$ can be increased for each $p$ and the exponentially small errors absorbed. Fix the large mass cutoff and smallest tested radius for the needed estimates. On $J=0$ every moment is finite.

A further useful bound, for fixed $0<\delta<1$, is
$$
 \limsup_{R\to\infty}
 \frac{\Pr(J=R,\ \max_{B_{16R}}X_x\le\delta R^d)}
                  {R^d\overline F(R^d)}
                    \le C\delta^{k-\alpha}.                       \tag{X5}
$$
Indeed $J=R$ requires a bad radius at $R$, a local event. Replace the counts by $Y_x=X_x\mathbf1_{\{X_x\le\delta R^d\}}$, which does not change this event on the stated restriction. The comparison (O8) is uniform for these reduced laws. Keep the same upper mean $\mu$, tolerance and original tail bound in the smallness condition of the recursion. In the resulting estimate use
$$
      q'_s(Y)\le\mathbb E Y_0^k/s^{d(k-1)},\qquad
      e'_R(Y)\le C\mathbb E Y_0^k/R^{d(k-1)}
$$
by taking $D>d(k-1)$. The truncated moment bound at $\delta R^d$ and regular variation give (X5). The $16R$ window covers both the mass check and the killed comparison with $a=b=2$ in (O8).

## 2. The range $1<\alpha<\alpha_*$

Put $D_t=V\overline F(V)$, and choose
$$
                 d(\alpha-1)/2<p<\alpha_* .
$$
This interval is nonempty in exactly the indicated range above one. The second bound of (X4) at $R\le\epsilon n$ and the first at $R>M n$ give
$$
 \lim_{\epsilon\downarrow0,\ M\to\infty}
 \limsup_{t\to\infty}
 \frac{\Pr(u(0)>t,\ J\notin[\epsilon n,M n])}{D_t}=0 .             \tag{X6}
$$
Indeed the lower part is a geometric sum with positive exponent $2p-d(\alpha-1)$ after Markov's inequality, and the upper part has exponent $-d(\alpha-1)<0$, each allowing an arbitrarily small loss in the exponent. The case $J=0$ is negligible. In the remaining fixed number of scales apply (X5) and then let $\delta$ decrease. Thus up to arbitrarily small error relative to $D_t$, exceedance requires a pile of size at least $\delta\epsilon^d V$ somewhere in $B_{16M n}$. For fixed $M$, counts above $B V$ there have probability at most $C_M V\overline F(BV)$, negligible in the same iterated sense as $B\to\infty$.

On any fixed bounded window of scaled centers $y=x/n$ and scaled counts $s=m/V$ bounded above and away from zero, the expected counting measure of all such piles, divided by $D_t$, converges against continuous compactly supported tests to
$$
                         dy\,\alpha s^{-\alpha-1}ds .
$$
This follows by the lattice Riemann sum and tail differences. Under conditioning on $X_x=m$ the profile (P2) for the forced count gives, along any sequence approaching $(y,s)$ with $y\ne0$,
$$
                   u(0)/t\xrightarrow{\Pr} s^{2/d}\Phi(y/s^{1/d}).
$$
At each fixed $s$ the level one has measure zero in $y$, by strict radial decrease in the positive part. Thus the probability, divided by $D_t$, of **any** pile in the window whose test disagrees with exceedance tends to zero. To justify this, trim small neighborhoods of zero in $y$ and of the level surface, of arbitrarily small limiting measure. The error is uniformly small on the remaining compact set by the sequential convergence. One can use rectangular windows throughout, with null boundaries.

We check that the tests themselves outside such windows cost arbitrarily little. A qualifying center must satisfy $|x|<a m^{1/d}$, giving at most $C m$ possibilities. Hence counts above $B V$ contribute at most $C\mathbb E[X_0\mathbf1_{\{X_0>BV\}}]$, negligible relative to $D_t$ as $B\to\infty$ by dyadic summation. Bounded scaled counts require bounded scaled centers. For $m\le\delta V$, choose $\alpha<q<\alpha_*$. The volume of $\{\Phi>s\}$ is at most $C s^{-d(q-1)/2}$ for $s>0$ since $\Phi^{d(q-1)/2}$ is integrable. This follows directly from (P1) with a power singularity in $d\ge3$, a logarithm in $d=2$, and boundedness on the line. The number of **nonzero** lattice points in a centered ball is at most a constant times its volume, even for small radii. Thus the number of qualifying centers at mass $m$ is at most $C m(m/V)^{q-1}$. By the truncated $q$th moment estimate their contribution has normalized limsup at most $C\delta^{q-\alpha}$.

These truncations and (X6) show that the symmetric difference in (X3) is $o(D_t)$. The expected number of responsible piles divided by $D_t$ tends to
$$
  \int_0^\infty\!\int_{\mathbb R^d}
          \mathbf1_{\{s^{2/d}\Phi(y/s^{1/d})>1\}}\,dy\,
                                \alpha s^{-\alpha-1}\,ds
       =\frac{\alpha}{\alpha-1}\int_{\mathbb R^d}
                                  \Phi(z)^{d(\alpha-1)/2}\,dz ,
$$
by taking $y=s^{1/d}z$. This is finite and positive. The qualifications are independent over sites, so two or more cost at most the square of the mean count, also controlling the difference between the mean and the probability of at least one. This proves (X1)–(X3) in this range.

## 3. Index one

Write $D_t=\mathbb E[X_0\mathbf1_{\{X_0>V\}}]$. Then $V\overline F(V)=o(D_t)$ by integrating the tail over $[V,AV]$ for arbitrarily large fixed $A$, which already contributes asymptotically $\log A$ times $V\overline F(V)$. Thus replacing $V$ by any fixed multiple in this expectation gives the same equivalent. Moreover
$$
                 \sum_{R\ge n} R^d\overline F(R^d)\le C D_t
$$
by summing first at each realized $X_0$.

By (X4) at $0<p<\alpha_*$, the contribution to exceedance from $J\le M n$ is $O_M(V\overline F(V))=o(D_t)$ for each fixed $M$, by the same positive exponent as in (X6). On larger scales (X5) bounds the normalized limsup cost of having no pile over $\delta R^d$ in $B_{16R}$ by $C\delta^{k-1}$. For fixed $\delta$, take $M>\delta^{-1/d}$. The retained possibilities have $m>V$ and $|x|\le C_\delta m^{1/d}$.

For any fixed $C>a$, throughout the possibilities $m>V$, $|x|\le C m^{1/d}$ the probability of any disagreement of the first test in (X2) with actual exceedance is $o(D_t)$. Indeed restricting further to $m>A V$ for any fixed $A>1$ has error at most $C' A V\overline F(V)=o(D_t)$. The regions $|x|<\eta m^{1/d}$ and $\big||x|-a m^{1/d}\big|\le\eta m^{1/d}$ cost at most $O_C(\eta)D_t+o(D_t)$ by counting lattice points. In the remaining interior (P2) gives a positive limit bounded away from zero for $u(0)/m^{2/d}$ along every convergent sequence of scaled centers, after conditioning on $X_x=m$. Choose $A$ so large that $t/m^{2/d}\le A^{-2/d}$ is below this bound. In the remaining exterior (P3) gives tightness uniformly, even if $m/V\to\infty$. Thus the conditional errors tend uniformly to zero on the retained regions. Summing costs $o(D_t)$ since the number of possible centers per mass is at most $C' m$. Let $\eta$ decrease.

This proves that the difference in (X3) has normalized limsup at most $C\delta^{k-1}$, hence zero. For $m>V$ the number of qualifying centers is $m/g+o(m)$ by lattice volume. Summing and using independence as in §2 proves all claims for $\alpha=1$.

## 4. Local Green function regime

Assume now $d\ge3$, $\alpha\ge\alpha_*$. Write
$$
             D_t=\sum_{|x|\le n}\overline F(t/G(x)).
$$
The unrestricted Green function satisfies $G(x)\sim c_d |x|^{2-d}$. For a direct check integrate the continuous-time walk kernel as in §1 of [the moment proof](orders.md), now on the unrestricted lattice. At $R=|x|\to\infty$ the rescaled kernel at time $R^2 v$ multiplied by $R^d$ tends to $(d/(2\pi v))^{d/2}\exp(-d/(2v))$ for each $v>0$. Indeed rescale the Fourier variable by $1/R$ and use the cosine expansion and Gaussian domination, taking subsequences of the unit direction. The heat kernel bound there dominates near $v=0$ and $C v^{-d/2}$ is integrable near infinity. The integral gives $c_d$.

For $\alpha>\alpha_*$ dominated convergence gives
$$
                D_t\sim \overline F(t)\sum_x G(x)^\alpha
$$
using a summable envelope $C G(x)^{\alpha-\eta}$ outside a fixed ball from the doubling argument. For $\alpha=\alpha_*$ put
$$
                    I_t=\int_t^V\ell(v)\frac{dv}{v}.
$$
Both $\ell(t)$ and $\ell(V)$ are $o(I_t)$ by integrating on arbitrarily long fixed-ratio intervals at either end. Then
$$
             D_t\sim t^{-\alpha}\,
                    \frac{d\omega_d c_d^\alpha}{d-2}\,I_t .        \tag{X7}
$$
Indeed omit any bounded set of sites, replace $G(x)$ by $c_d|x|^{2-d}$, and compare the sum with the radial integral over the unit cells. The relative errors beyond a large fixed radius can be made arbitrarily small uniformly for large $t$ by monotonicity of $\overline F$ and the asymptotic for $G$. The omitted sites cost $O(\overline F(t))$ and the outer boundary layer $O(V\overline F(V))$, both negligible. Substitute $v=t r^{d-2}/c_d$ in the radial integral. Fixed factors at the endpoints of $I_t$ cost $o(I_t)$, proving (X7).

Thus in both cases $D_t\to0$, $V\overline F(V)=o(D_t)$, and replacing $n$ by any fixed positive multiple has negligible effect, since the intervening shell costs $O(V\overline F(V))$. Replacing $t$ by $b t$ with $b>0$ fixed in the tail arguments multiplies the sum asymptotically by $b^{-\alpha}$, uniformly in the summands since $t/G(x)\ge t/G(0)$. Independence gives $\Pr(A_t)\sim D_t$ and negligible multiplicity.

### Excluding exceedance without a large summand

Fix $0<\epsilon<1/2$. By (X4) the probability $J>\delta n$ is $O_\delta(V\overline F(V))=o(D_t)$ for fixed $\delta>0$. Otherwise $u(0)$ is bounded by the count in $B_{\lceil 2\delta n\rceil}$ by monotonicity, also when $J=0$ for large $t$. Continue the walks from that box as unrestricted independent walks. The number of their visits to zero dominates the killed count, with conditional mean
$$
               M=\sum_{x\in B_{\lceil 2\delta n\rceil}}Z_x,\qquad
                   Z_x=X_x G(x).
$$
Take $\delta$ so small that the box is inside the Euclidean radius $n$ and $\mathbb E M\le\epsilon t/8$ for large $t$, using $\sum_{|x|\le r}G(x)\le C r^2$.

Except at cost $o(D_t)$, if every $Z_x\le(1-\epsilon)t$ then $M\le(1-\epsilon/2)t$. For the proof let $\eta>0$ be small and fixed. Having two $Z_x>\eta t$ costs $O_\eta(D_t^2)$. Put $Y_x=Z_x\mathbf1_{\{Z_x\le\eta t\}}$ and take $1<p<\min(2,\alpha)$. For $\theta=B\log(t)/t$,
$$
 \log\mathbb E\exp(\theta\sum Y_x)
           \le\theta\mathbb E M+
              C\theta^p e^{\theta\eta t}\sum\mathbb E Z_x^p
           \le\theta\mathbb E M+C'(\log t)^p t^{1-p+B\eta}.
$$
Here $e^r\le1+r+C r^p e^r$ for $r\ge0$, and $\sum G(x)^p\le C t$ on the box. Take $B$ so large that $3B\epsilon/8>\alpha+1$, then $\eta$ small so $B\eta<p-1$. Exponential Markov bounds $\Pr(\sum Y_x>\epsilon t/2)$ by $o(D_t)$, since $D_t\ge\overline F(t/G(0))=t^{-\alpha+o(1)}$. This proves the claim.

The probability of more than $t$ full visits when $M\le(1-\epsilon/2)t$ is exponentially small. Given the counts the visits are sums of independent variables, each zero or geometric with common fixed mean $G(0)$ conditional on a hit. For small $\theta>0$ their total log moment generating function is at most $(\theta+C\theta^2)M$ by the geometric series. Consequently up to probability $o(D_t)$, exceedance requires some $X_xG(x)>(1-\epsilon)t$ with $|x|\le n$.

### A large summand suffices

For fixed $\epsilon>0$ take $b>0$ small and then $\delta'>0$ sufficiently small. Suppose $|x|\le\delta' n$ and $mG(x)>(1+\epsilon)t$. Use just this pile in the killed $B_{\lfloor b n\rfloor}$. Its free visits to zero before exit have mean at least $(1+\epsilon/2)t$. Indeed the reduction in the kernel from $x$ is at most $C(b n)^{2-d}$ by the strong Markov property at exit, an arbitrarily small fraction of $G(x)$ as $\delta'/b$ decreases. The probability of fewer than $(1+\epsilon/4)t$ free visits is at most $C e^{-c_\epsilon t}$ by the corresponding negative exponential bound. The conditional geometric mean now lies between one and $G(0)$, so the quadratic error remains uniform.

The visits still to be made by the final sleepers when continuing their walks through exit have conditional mean at most $C b^2 t$ by summing the killed Green function. Take $b$ small enough that this is below $\epsilon t/16$. The positive exponential bound shows that more than $\epsilon t/8$ such visits cost $C e^{-c_\epsilon t}$. Subtract them from the full visits, as in [the profile proof](profile.md), and use monotonicity in the input and domain. Thus each such pile gives exceedance except with exponentially small conditional probability. The total failure probability over these piles is $o(D_t)$ by summing over centers and counts.

The shell $\delta'n<|x|\le n$ costs $o(D_t)$, and the expected number of summands in $((1-\epsilon)t,(1+\epsilon)t]$ divided by $D_t$ tends to $(1-\epsilon)^{-\alpha}-(1+\epsilon)^{-\alpha}$. Let $\epsilon$ decrease to zero. This proves (X3), and hence (X1), also at and above the transition.
