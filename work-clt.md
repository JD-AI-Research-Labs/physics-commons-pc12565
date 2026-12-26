# A functional central limit theorem at a fixed number of additions

Take the successive independent uniform additions on the closed side-$L$ torus with $N=L^d$. Use common stacks, set $J_0=0$ and let $J_k=\sum_{j=0}^{k-1}U_j$ be the cumulative jumps through the first $k$ stabilizations. Fix $0<t_*<\rho$. Use the following functions on the infinite lattice. Couple all input densities by independent rate-one Poisson processes $X_x(t)$ at the sites, independent of the stacks, and let $u_t(x)$ be the departures from $x$ on stabilizing the counts at parameter $t$. Write
$$
     a(t)=\mathbb E u_t(0),\qquad
     K(s,t)=\sum_{y\in\mathbb Z^d}\operatorname{Cov}(u_s(0),u_t(y)).
$$
The series is absolutely convergent. Use linear interpolation at times $k/N$. Then in $C[0,t_*]$,
$$
       \frac{J_{\lfloor Nt\rfloor}-N a(t)}{\sqrt N}
               \ \Longrightarrow\ G(t),\qquad
       \mathbb E[G(s)G(t)]=K(s,t)-(s\wedge t)a'(s)a'(t).          \tag{F1}
$$
Here $G$ is centered Gaussian with positive definite covariance at any distinct positive times. All joint moments converge, also with the step version of the process. In particular for $k=\lfloor Nt\rfloor$ with $0<t\le t_*$,
$$
           \frac{\operatorname{Var}J_k}{N}\longrightarrow
                               K(t,t)-t a'(t)^2>0.                 \tag{F2}
$$
The derivative is the mean single-addition work of [equation (E2)](expansion.md). The subtraction in (F2) removes the fluctuations of the number of additions. The [infinite-lattice odometer CLT of ARW-Critical](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/results/07-subcritical-behavior/localization.tex) identifies the first term for Poisson input. We use its localization estimate as in (E3).

## 1. Adding a Poisson clock

Fix $t_*<t_1<t_2<s_0<\rho$. On the torus use rate-one Poisson processes at the sites, denote the total count at $t$ by $M(t)$, and accept just the first $\lfloor s_0 N\rfloor$ arrivals. The ordered locations are i.i.d. uniform, independent of the total counting process. Put
$$
       W_N(t)=J_{M(t)\wedge\lfloor s_0 N\rfloor}
                  =\sum_x u^N_t(x),
$$
where $u^N_t$ are the jump counts for the accepted batch, using abelianness. Only $0\le t\le t_2$ will be used. The cap is exceeded there with probability at most $C e^{-cN}$. Work under the cap has moments of every fixed order at most polynomial in $N$ by [(R4)](tail-insertion.md).

For $1\le r\le\lfloor L/16\rfloor$ denote by $u_{t,r}(x)$ the central count in the killed radius-$r$ cube around $x$ using **all** the Poisson points there through $t$. On either lattice the local fields have the same laws in windows that lift without overlap. For every fixed $p\ge1$ we have, uniformly on this time interval,
$$
        \|u^N_t(x)-u_{t,r}(x)\|_p\le C_p e^{-c_p r^\beta},\qquad
        |\mathbb E u^N_t(x)-a(t)|\le C e^{-c L^\beta}.           \tag{F3}
$$
Here $\beta$ is from [the localization input (E3)](expansion.md). The infinite-lattice estimate for ordinary counts there is uniform down to zero, since the intensity comparisons and the annulus integration in §1 there use only a fixed subcritical upper intensity. No size bias is needed. It gives the first bound with $u_t$ in place of $u^N_t$ by Hölder and the jump tail. On the torus first take $r=\lfloor L/16\rfloor$. Use exactly the patch by the common doubled windows in [§3 there](expansion.md) without a mark. A union over sites gives failure probability $C e^{-c L^\beta}$, including the cap exception. Hölder with the polynomial moments and the uniform local moments gives the norm estimate. This also proves the mean estimate. For smaller $r$ lift the nested pair of local windows to the infinite model and use the triangle inequality. These bounds imply uniform moments at every site.

For clarity $a$ is continuously differentiable up to zero. Write $a_r(t)=\mathbb E u_{t,r}(0)$. The functions $a_{r+1}-a_r$ have sup norm $O(e^{-c r^\beta})$ on $[0,t_2]$, and their second derivatives are at most polynomial in $r$. Indeed two differentiations of the Poisson series give the expected second difference on adding two uniform points in a common window times the squared volume. The work bound by labeled exit times applies even with those extra points, and also justifies differentiation at zero from the right. Taylor's estimate with a one-sided step $e^{-c r^\beta/2}$ toward the interior makes the first derivatives summably small as well. This gives uniform derivative convergence. For $t>0$ the usual Poisson score then yields
$$
        \sum_y\operatorname{Cov}(u_s(0),X_y(t))
                               =(s\wedge t)a'(s).                  \tag{F4}
$$
Indeed for $s>0$ start with $u_{s,r}(0)$ and $t=s$, when the sum equals $s a_r'(s)$. Use independent increments or conditional Poisson thinning for the other times. Absolute summability and passage to the limit follow by comparing with a smaller local window omitting $y$, with the stretched-exponential error of (F3) on the infinite lattice. At $s=0$ both sides vanish.

## 2. A joint Poisson limit

Write
$$
           Z_N(t)=\frac{W_N(t)-N a(t)}{\sqrt N},\qquad
           B_N(t)=\frac{M(t)-Nt}{\sqrt N}.
$$
The joint limit $(Z,B)$ on $[0,t_1]$ is centered Gaussian with continuous paths and covariances
$$
      \mathbb E Z(s)Z(t)=K(s,t),\quad
      \mathbb E Z(s)B(t)=(s\wedge t)a'(s),\quad
      \mathbb E B(s)B(t)=s\wedge t.                               \tag{F5}
$$
We justify this and the needed uniform moment bounds.

For any fixed $p\ge2$ consider $p$ site variables chosen from $u^N_t(x),X_x(t)$ at arbitrary indicated sites and times in $[0,t_2]$. Their joint cumulant has absolute value at most
$$
                          C_p e^{-c_p D^\beta},                   \tag{F6}
$$
where $D$ is the maximum pair distance in the torus maximum norm. Indeed split the sites into two nonempty groups separated by at least $D/p$ by taking components of the graph of shorter links. For large $D$ replace the odometers by windows of radius $\lfloor D/(10p)\rfloor$. The groups become independent, so the joint cumulant is zero. By (F3) and Hölder, the error is bounded as asserted in every term of the moment formula for cumulants. Bounded $D$ uses just the uniform moments. This argument also applies in infinite volume.

The bound sums to a constant over all but one site, uniformly in $L$, since the number of tuples in a ball is polynomial. Hence all joint cumulants of the normalized totals of order $p\ge3$ are bounded by $C_p N^{1-p/2}$. At order two use local convergence from (F3) for fixed offsets, (F6) and translation invariance to obtain exactly the sums in (F5), using (F4). The means converge to zero by (F3). The moment formula and Gaussian moment determinacy prove joint finite-dimensional convergence.

For tightness, take an increment of either type of site variable over a time interval of length $h\ge1/N$ within $[0,t_2]$. It is nonnegative by monotonicity, with mean at most $C h$ by (F3) and the bounded derivative of $a$, or directly for Poisson counts. For $p$ such increments over this interval, the absolute cumulant is at most $C_p h^{7/8}$ by Hölder and interpolation of one factor between its first and sufficiently high moments. It also satisfies (F6) by multilinearity. Combining these two bounds gives
$$
                        C_p h^{3/4} e^{-c'_p D^\beta}.
$$
For any even $p\ge4$, the $p$th moment of a centered total increment divided by $\sqrt N$ before taking the power is therefore bounded by
$$
        C_p\sum_{j=1}^{p/2} N^{j-p/2}h^{3j/4}
                       \le C'_p h^{3p/8}.                          \tag{F7}
$$
Indeed each partition into $j$ blocks without singletons contributes at most that order by summing the cumulants. Use $1/N\le h$ for the inequality, adjusting constants for $h>1$. The discrepancy between the deterministic and exact centerings in $Z_N$ is negligible also in (F7) by (F3).

On the $1/N$ grid up to and just beyond $t_1$, linear interpolation preserves the increment estimate by splitting at grid lines. Since $3p/8>1$, dyadic chaining gives tightness in the uniform topology and bounded $p$th moments of the suprema. Explicitly at scale $2^{-j}$ the $L^p$ norm of the largest dyadic increment is at most $C_p 2^{-j(3/8-1/p)}$, summable in $j$. For the step counts the difference from the interpolated process tends to zero in sup norm in $L^p$, by monotonicity, the centering change $O(1/\sqrt N)$ across one cell and the union bound on the grid increments from (F7). This proves the claimed joint convergence and moment control.

## 3. Returning to deterministic addition numbers

Let $\tau_N(t)$ be the time of arrival number $\lfloor Nt\rfloor$, using zero for number zero. With probability at least $1-C e^{-cN}$ the needed times through $t_*$ and the next grid point are below $t_1$. On this event
$$
      \sqrt N(\tau_N(t)-t)
            =-B_N(\tau_N(t))+O(N^{-1/2})
$$
uniformly, since $M(\tau_N(t))=\lfloor Nt\rfloor$. Thus $\tau_N$ converges uniformly in probability to the identity there. Moreover
$$
 \frac{J_{\lfloor Nt\rfloor}-N a(t)}{\sqrt N}
              = Z_N(\tau_N(t))+\sqrt N[a(\tau_N(t))-a(t)] .
$$
Use the joint continuous limit and uniform continuity of $a'$ to obtain $G(t)=Z(t)-a'(t)B(t)$. This gives the covariance in (F1). The uniform convergence in distribution to a continuous process makes the grid interpolation harmless. More explicitly the modulus of continuity on cells of width $1/N$ tends to zero in probability by the same representation. On the high-probability event the sup norm is bounded by the two preceding suprema times a constant, plus $O(N^{-1/2})$. Elsewhere use the polynomial moment bound from (R4) for the deterministic cap and Hölder. This gives bounded supremum moments of all fixed orders and hence convergence of joint moments, proving the limits in (F1)–(F2).

## 4. Why fixing the count leaves positive variance

Take any nonzero linear combination of the limits at distinct positive times. Let $t$ be its last time with nonzero coefficient, and $s<t$ the preceding time or zero. We lower bound the variance of the corresponding combination of $Z_N(v)-a'(v)B_N(v)$ by a positive constant. Its variance converges by (F5).

For each site $x$ use the event $H_x(s)$ that $x$ has received no particle, either initially or by arrival, in the accepted torus history up to $s$. Let $\xi_x$ be the bit of probability $p=\lambda/(1+\lambda)$ for a sleep before the first jump arrow at $x$. Consider
$$
    Y_x=\mathbf1_{H_x(s)}\,
        \mathbf1_{\{X_x(t)-X_x(s)=1\}}\,(p-\xi_x).
$$
Given all the Poisson data and the earlier histories through $s$, the bits at untouched sites are independent and fresh. Thus the $Y_x$ are centered and pairwise orthogonal, of second moment at most one. They are orthogonal to the total Poisson counts at all times and to the earlier work totals.

We have $\mathbb E[W_N(t)Y_x]\ge c_{s,t}>0$ uniformly at large $N$. Fix all data except $\xi_x$. The untouched event does not require this bit, as one may stop checking on the first receipt. Changing the bit from sleep to no sleep increases the final jump counts weakly by the nondecreasing local jump response and least action. Thus the conditional contribution is nonnegative, with factor $p(1-p)$ multiplying the work difference on the indicated events.

For a strict gain use the event that there is exactly one point at $x$ in $(s,t]$, the total through $t$ is below the cap, and after deleting that point the stabilization through $t$ never visits $x$. This event is independent of the bit, implies $H_x(s)$, and has probability bounded below. Indeed its probability is $(t-s)$ times the probability for ordinary Poisson data through $t$ of no visit at $x$ and count at least two below the cap, by inserting the unique point into an empty time interval. The latter probability tends to the infinite-lattice probability of no visit, strictly positive by [the untouched-site argument](infinite.md#2-why-some-site-remains-untouched). To see convergence use (F3) on neighbors, since the incoming arrows are determined by their counts and common arrow prefixes. A fixed large window then suffices up to an arbitrarily small error. On the strict-gain event stabilize the other points first, then add the deleted point by abelianness. Sleep gives zero extra jumps and no sleep gives at least one, proving the lower bound.

Consequently projecting the normalized linear combination on these $N$ orthogonal variables gives a variance lower bound of at least the last coefficient squared times $c_{s,t}^2$. This proves positive definiteness, including the strict inequality in (F2).
