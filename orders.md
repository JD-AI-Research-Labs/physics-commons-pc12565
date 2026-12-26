# The complete moment criterion for departures from one site

Use i.i.d. all-active input $X=(X_x)$ as in [the conditional theorem](conditional-strong.md), with $\mu=\mathbb E X_0<\rho$. Write $u(0)$ for the number of departures from the origin through fixation, and $T$ for the total jumps of a fresh addition there after fixation. On the side-$L$ torus with $N=L^d$, $L\ge3$, use the corresponding variables $u^L(0),T^L$ with the convention that **both are zero** unless
$$
          \mathcal C_L=\left\{\sum_x X_x\le sN\right\},
                  \qquad \mu<s<\rho .
$$
Here the cap is on the initial mass before the further addition. By translation invariance the same statements hold with a uniform test site. Conditioning on $\mathcal C_L$ gives the same limits since its probability tends to one.

For $p>0$ define
$$
 F_p(m)=
 \begin{cases}
  m^{1+2p/d}, &(d-2)p<d,\\
  m^p\log(2+m), &(d-2)p=d,\\
  m^p, &(d-2)p>d.
 \end{cases}
$$
We prove, with limits allowed to be infinite,
$$
 \begin{aligned}
  \lim_{L\to\infty}\mathbb E[u^L(0)^p]
                    &=\mathbb E[u(0)^p]<\infty
                      &&\Longleftrightarrow\quad\mathbb E F_p(X_0)<\infty,\\
  \lim_{L\to\infty}\mathbb E T^L
                    &=\mathbb E T<\infty
                      &&\Longleftrightarrow\quad\mathbb E X_0^{1+2/d}<\infty .
 \end{aligned}                                                      \tag{O1}
$$
In each line the equality of the limit with the infinite-lattice expectation holds unconditionally. Also $u^L(0)\Rightarrow u(0)$ and $T^L\Rightarrow T$ in distribution. For example in dimension three the third departure moment requires precisely the third input moment with a logarithmic weight. The first departure moment case was already treated in [the mean proof](moments.md). Here the same moment determines the **mean of the fresh addition**, even though its conditional mean at almost every background is finite for every such input by [the infinite-volume result](infinite.md).

The case $\mu=0$ follows directly because the single walk has geometric killing. Assume $\mu>0$. We use [the crossing argument (Q2)–(Q8)](conditional-strong.md), quantifying the exceptional inputs, and [the uniform torus work estimate (R4)](tail-insertion.md). Write $B_R(x)$ for closed maximum-norm balls and $B_R=B_R(0)$. Constants may depend on $p$, the input law and the fixed model parameters.

## 1. Killed and periodic walk potentials

For walks killed upon leaving $B_{2R}$ denote the expected number of visits to zero from $x$ by $G_R(x)$, including time zero. We also use the zero-mean Green function on the side-$R$ torus, the column at zero of the inverse of $I-P$ off constants, with $P$ the nearest-neighbor transition. Both satisfy the following bound in their respective domains, with $r=1+\|x\|_\infty$ using periodic distance on the torus,
$$
       |G(x)|\le C\,g_R(r),\qquad
       g_R(r)=
        \begin{cases}
          R,&d=1,\\
          1+\log_+(R/r),&d=2,\\
          r^{2-d},&d\ge3.
        \end{cases}                                                \tag{O2}
$$
For the killed kernel and $\|x\|_\infty\le c_0 R$ we have also $G_R(x)\ge c\,g_R(r)$ with fixed $c_0,c>0$.

Here are details. Use rate-one continuous time so the occupation integral equals the visit count in the killed case. Up to time $R^2$, at distance $a$ the transition kernel is bounded by
$$
          C(1+t)^{-d/2}\exp(-c a/\sqrt{1+t}).
$$
Indeed the on-diagonal bound follows by Fourier inversion or summation using $1-\cos\theta\ge c\theta^2$ for $|\theta|\le\pi$. Use the unrestricted kernel for killing. Split into half times, one displacement being at least $a/2$, and use the on-diagonal supremum for the other. The displacement bound follows by the exponential moment at parameter $(1+t)^{-1/2}$ in each signed coordinate for the unrestricted walk. On the torus subtract $R^{-d}$ under the integral. Beyond $R^2$ the killed kernel and the centered torus kernel both have absolute value at most $C R^{-d}\exp(-ct/R^2)$, by the iterated mean exit bound and the half-time supremum in the first case, and by summing the nonconstant Fourier terms in the second. Integration gives (O2).

For the lower bound the unrestricted transition probability is at least $c t^{-d/2}$ at $t\ge1$ and $\|x\|_\infty\le\sqrt t$. Indeed in each coordinate the displacement is the difference of two independent Poisson variables of mean $t/(2d)$. For large $t$ sum over order $\sqrt t$ pairs within $O(\sqrt t)$ of their means giving the required difference, using Stirling's bound. Bounded times follow by positivity. For $r^2\le t\le \epsilon R^2$ the subtraction for paths exiting before $t$ is at most half the lower bound for sufficiently small $\epsilon$, by the upper kernel bound from exit to zero with any remaining time $v\le t$. Integrate over this interval taking $c_0$ small and $R$ large.

Set
$$
 \Psi_p(R)=
 \begin{cases}
 R^{2p}, &(d-2)p<d,\\
 R^{2p}\log(2+R), &(d-2)p=d,\\
 R^{d(p-1)}, &(d-2)p>d .
 \end{cases}
$$
Summing on shells, for fixed $c_1>0$,
$$
 R^{d(p-1)}\sum_{\|x\|_\infty\le c_1R}
                 g_R(1+\|x\|_\infty)^p\asymp \Psi_p(R).           \tag{O3}
$$
In dimension two the powers of the logarithm are integrable at small relative radius. In higher dimensions each dyadic shell of radius $a$ contributes order $a^{d-(d-2)p}$ before the prefactor, giving the logarithm at equality.

For a deterministic input $b$ in a killed $B_{2R}$ put $M=\sum_x b_x G_R(x)$. If $u_{2R}(0)$ counts the central departures, then
$$
 \mathbb E_b u_{2R}(0)\ge M-C R^2,\qquad
 \mathbb E_b[u_{2R}(0)^p]\le C_p\big(M^p+G_R(0)^p\big).          \tag{O4}
$$
Indeed the occupation balance, with transition probabilities for each departure, gives the mean as $M$ minus the expected potential of the final counts, bounded by $\sum G_R\le CR^2$. For the upper bound continue independent walks assigned to each particle through exit. Given a hit, the free visit count is geometric on the positive integers with mean $G_R(0)$. Thus the full visit count $V$ of all the independent walks satisfies $\mathbb E_b e^{cV/G_R(0)}\le \exp(C M/G_R(0))$ for small $c$, by multiplying the moment bounds with the hitting probabilities $G_R(x)/G_R(0)$. Integrate the resulting tail above a large multiple of $M$ and bound departures by visits.

## 2. Necessity from a remote pile

Fix large $B$ and use a site $x$ with $X_x=m>B(1+\|x\|_\infty)^d$. Take
$$
          R=\lfloor(m/B_0)^{1/d}\rfloor ,
$$
where $B_0$ is large and $B$ sufficiently large after $B_0$ so $R$ is large and $\|x\|_\infty\le c_0 R$. By monotonicity we can use just this pile in the killed $B_{2R}$ to lower bound the original departures. The mean is at least $mG_R(x)/2$ by (O4) and $G_R(x)\ge cR^{2-d}$. The second moment is at most $C(mG_R(x))^2$, since $G_R(0)\le CR$. Thus by the second moment inequality, also for $0<p<1$,
$$
                  \mathbb E_X[u(0)^p]\ge c_p (mG_R(x))^p.          \tag{O5}
$$
Sum on the disjoint events that this is the unique site with $X_x>B(1+\|x\|_\infty)^d$. For each $x$ excluding all other such sites costs a factor of at most two in the lower bound. Indeed the expected number of qualifying sites is at most $C_d\mathbb E X_0/B$ by counting sites at each possible pile size, and the counts are independent. At fixed large $m$ the qualified centers include a ball of radius $c_1 R$ for a fixed sufficiently small $c_1>0$. By (O3) their summed lower bound has order at least $m^p R^{d(1-p)}\Psi_p(R)\asymp F_p(m)$. This proves necessity in the first criterion of (O1).

### Extra work from a filled ball

For the same pile,
$$
                         \mathbb E_X T\ge c R^2.                   \tag{O6}
$$
First consider an addition after stabilization of just the pile in the killed $B_{2R}$. To lower bound the mean extra jumps compute the difference of expected total works for the augmented and original all-active batches, by the abelian rules. In both batches first route the $m$ particles from $x$ one after another until each reaches a vacant site or exits, holding the first active at each visited site. In the augmented case defer the extra particle, ignoring its presence in this routing. All routing jumps have company.

With probability at least $1/2$ this fills $B_{c_2R}$ for a fixed small $c_2>0$. For clarity, write $G(v,y)$ for the killed kernel with pole $y$ in $B_{2R}$. For any $y\in B_{c_2R}$ we have
$$
 G(x,y)\ge cR^{2-d},\qquad \sum_v G(v,y)\le CR^2,\qquad
                  G(y,y)\le C R .
$$
Use the bounds of §1 on centered subcubes and enclosing cubes at $y$, decreasing the upper bound on $\|x\|_\infty/R$ and $c_2$ if necessary. Continue each parked walk to exit independently on fresh paths, which can be assigned in advance one per possible parking site. The number of full walks hitting $y$ is binomial of mean $m G(x,y)/G(y,y)$. This follows also by first generating independent full walks and then stopping them successively at their parking points. The number of hits by distinct continuation paths from **all** possible parking sites, including unused ones, is a sum of independent indicators with mean at most $CR^2/G(y,y)$. If $y$ stays vacant then every hitting full walk must hit on its continuation. The first mean is at least four times the second for large $B_0$, and at least $cR$. The two separate Chernoff bounds around half the first mean give failure probability $C e^{-cR}$ at $y$, sufficient for a union bound.

On filling, in the augmented process run the extra particle freely until it first leaves $B_{c_2R}$. It always has company before that exit. Its expected jumps are at least $cR^2$, by squared displacement at exit. The remaining all-active batch contains the original parked one, and the unused instructions are fresh, so the remaining expected work is at least that of the original batch. On failure of filling the same comparison holds by immediately including the extra particle. This proves (O6) for the finite experiment.

To transfer the bound, terminal laws of all-active batches increase in the input and domain, by [the ARW-Critical comparison, Theorem 1.1](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/results/02-wired-limit/monotonicity.tex). This applies to each fixed deterministic input. Exhaustion gives stochastic domination on the finite test cube by the infinite field at almost every $X$. Extra work increases in the stable starting set and available domain on fresh stacks by legal replay as in [the monotonicity argument](monotone.md). This proves (O6). Summing over the same disjoint events as for (O5) gives necessity for the fresh mean, since $R^d R^2\asymp m^{1+2/d}$.

## 3. Simultaneous comparison of finite windows

Fix $p>0$. In the second criterion of (O1) use $p=1$. Put $h_p=\max(1+2p/d,p)$. Take integers $k>h_p+1$, $D>d(h_p+1)$ and for dyadic sizes define
$$
 q_t'=\frac{\mathbb E[(X_0\wedge t^d)^k]}{t^{d(k-1)}},
       \qquad e_R'=\sum_{t\le R}(t/R)^D q_t'.
$$
All scale sums are dyadic. We have
$$
 \sum_R \Psi_p(R)e_R'\le C\sum_t\Psi_p(t)q_t'
                           \le C'\mathbb E F_p(X_0).              \tag{O7}
$$
Indeed first sum the geometric kernel over $R\ge t$. For a fixed integer pile $m\ge1$ the integrand in $q_t'$ is $t^d$ for $t^d\le m$, and $m^k t^{-d(k-1)}$ above that threshold. Both weighted sums are bounded by a constant times $\Psi_p(m^{1/d})m$, also with the logarithm. Unweighted, $\sum_R e_R'<\infty$ requires only finite mean.

For a fixed $b\ge 2$ and a fixed $a\ge 2$ we claim the following. On inputs of probability at least $1-C_{a,b}e_R'$ we have $X(B_{(a+2b+10)R})\le C_{a,b} R^d$, and simultaneously for all $y\in B_{aR}$,
$$
      \Pr_X\{u_{bR}(y)\ne u_R(y)\}\le C e^{-c R^\xi},              \tag{O8}
$$
where each killed count uses the indicated radius about $y$ on common stacks. Here $\xi$ is any fixed allowed exponent of (Q1). The same statement holds on this event with a single extra initial active at **any** place. We require this for each mark separately.

We supply details of the uniformity in $y$. Use the estimates of [(Q3)–(Q7)](conditional-strong.md) on the input restricted to $B_{(a+2b+10)R}$, extended by zero. Test the defects with half the tolerance $\delta$. Then a further single particle is allowed in the original estimates at sufficiently large $R$, since all tested cube volumes tend to infinity. The probability of a defect of size $t$ anywhere within radius $C_1 t$ about a given point is bounded by $C q_t'$ for fixed $C_1$. This is precisely the [higher moment grid estimate in PC-11499, §3](https://github.com/JD-AI-Research-Labs/physics-commons-pc11499/blob/cb04ef7636875438912a7bffd08800ef845bca41/var/power.md) with $p$ there equal to $k$. It applies to the full input by the identical proof, since one truncates at $t^d$ in that estimate. It bounds also the failure probability of the total mass condition by $C_{a,b} q_R'$.

Take $S=R/2$ or $S=R/8$ for large dyadic $R$, with $r,j,K$ as in (Q6). In (Q4) replace $q_t$ by $q_t'$. For sufficiently large $r$ the resulting quadratic term can be bounded by $K^{-D} p_{j-1}$, since $\sum_{t\ge r}q_t'\to0$. More explicitly the induction for (Q5) with this factor in place of $1/2$ works once $C_K\sum_{t\ge r}q_t'\le K^{-D}/C_K$. Thus the failure probability through any level $l\le j$ is at most
$$
                 C_K\sum_{r\le t\le u_l}(t/u_l)^D q_t'.
$$
For the top step we need the crossing estimate around **all** $y\in B_{aR}$. Exclude defects of any size $t>S/K$ throughout $B_{(a+2)R}$. With the total mass bound this is automatic at $t>C_2 R$ by cube volume. For the other such sizes the grid bound gives total cost $C q_R'$, since only a fixed number of comparable sizes occur. Use the same subpath construction as in (Q4) with a single shared grid $(S/K)\mathbb Z^d$, choosing a center within $S/K$ of each hit. There are only $C_{K,a}$ possible grid centers. The absence of **any** level-$(j-1)$ failure at these centers suffices. For this lower-level estimate we may test the full input, by monotonicity of defects. Its cost after a union bound is at most $C e_R'$. Thus (Q6) holds for all required crossings at both radii, at total exceptional cost $C e_R'$.

Use the outward crossing of $S=R/2$ for the input in $B_{R/4}(y)$, and the inward crossing of $S=R/8$ to control all remaining starts in $B_{bR}(y)$. The proof of §5 of the conditional theorem applies, with expected remaining walk time at most $C_b R^2$ and $O(R^d)$ starts. This gives (O8), after absorbing polynomial factors by reducing $c$.

## 4. Sufficiency on the lattice

For a fixed origin call a large dyadic radius $R$ bad if either
$$
        X(B_{6R})>C_0 R^d
            \qquad\text{or}\qquad u_R(0)\ne u_{2R}(0).
$$
Take $C_0$ large enough for (O8) with $a=b=2$. By (O8) and the union bound for stack errors, the probability of **any** such bad radius $R$ among origins $y\in B_R$ is at most $C(e_R'+e^{-c R^\xi})$. Here and below the definition at $y$ translates both the ball and the counts. Thus almost surely the origin has only finitely many bad radii. If the last is $R$, then $u(0)=u_{2R}(0)$ by fixation, and
$$
                        X(B_{12R})\le C_0 (2R)^d .                \tag{O9}
$$
With no bad radius the same reasoning gives the smallest tested killed count under its mass bound, which has finite moments by (Q8).

By translation invariance the contribution to $\mathbb E[u(0)^p]$ on having last bad radius $R$ equals the average of the corresponding contributions at $y\in B_R$. If any such $y$ exists, the shared input has $X(B_{4R})\le C R^d$ by (O9) at $y$. For **every** fixed input with this latter bound we have
$$
         \frac1{|B_R|}\sum_{y\in B_R}\mathbb E_X[u_{2R}(y)^p]
                             \le C_p\Psi_p(R).                    \tag{O10}
$$
For $p\ge1$ apply (O4) at each site. In its first term use
$$
 \left(\sum_{x\in B_{2R}(y)} X_x G_R(x-y)\right)^p
          \le (C R^d)^{p-1}\sum_{x\in B_{2R}(y)} X_x G_R(x-y)^p .
$$
Sum first over $y$ on the right, and use (O2)–(O3) and the mass bound. The $G_R(0)^p$ term in (O4) is at most $C R^p$. For $0<p<1$ apply concavity to the first moment bound.

On the exceptional inputs of (O8) retain the mass restriction, drop all stack restrictions and apply (O10), at cost $C\Psi_p(R)e_R'$. On the other inputs any bad radius here requires a stack error. Use Cauchy–Schwarz, (O10) at order $2p$, and the exponentially small conditional error after a union over centers. This costs $C e^{-c' R^\xi}$. Summing in $R$ and using (O7) proves finite departure moments under the first condition in (O1).

For the fresh addition work, use the expected exterior calculation of §4 of the conditional theorem. The work in a **time block** of the weighted walk between first reaching $l$ and first reaching $2l$ or exit is at most $C l^2$ in expectation and costs at most $C l^2 e^{-c l^\xi}$ on inputs giving the crossing estimate (Q7) at $S=l/2$. For this estimate on the **full input**, in addition to the exceptional cost in §3 above, exclude defects of all sizes $t\ge l$ anywhere in $B_l$, at total cost $C\sum_{t\ge l}q_t'$. Indeed for the smaller sizes use the full input throughout (Q4) and the grid estimate at sizes comparable to $l$. This suffices uniformly in any killed host containing $B_l$. Including the bounded initial block, then using Fatou under exhaustion as in §4 there, gives
$$
 \mathbb E T\le C+C\sum_l l^2\left(e^{-c l^\xi}+e_l'+
                                             \sum_{t\ge l}q_t'\right).
$$
Here $p=1$. Sum first over $l\le t$ in the last term and apply (O7), obtaining sufficiency in the second criterion of (O1).

## 5. Deterministic bounds under the torus cap

For any deterministic all-active input $b$ with mass $|b|\le sN$ we claim
$$
     \frac1N\sum_y\mathbb E_b[u^L(y)^p]\le C_p\Psi_p(L),\qquad
     \frac1N\sum_y \mathbb E_b T^L_y\le C L^2 .                    \tag{O11}
$$
In the second estimate $T^L_y$ is the total extra work at $y$. For $U=\sum_y u^L(y)$ the estimate [of (R4)](tail-insertion.md) gives $\mathbb E_b U^p\le C_p(NL^2)^p$ for all $p>0$. This proves the first assertion for $p\le1$ by concavity. For the second assertion follow [the monotonicity proof](monotone.md) starting at $b$. Expected costs of successive uniform additions are nondecreasing there also, by terminal stochastic ordering for each fixed input list. Take $\lfloor\epsilon N\rfloor$ additions, with $s+\epsilon<\rho$. The expected total through these additions is at most $C N L^2$ again by (R4) for the combined batch, proving the second bound. Enlarge constants over the finite smaller sizes, where every admissible additional stabilization has geometric tails by finiteness of the absorbing chain.

For $p>1$ write $u_y=u^L(y)$ and $G_y$ for the torus Green column at $y$, so $(I-P)G_y=\delta_y-N^{-1}$. With terminal counts $S$,
$$
        u_y=U/N+\langle G_y,b-S\rangle+M_y,\qquad
        M_y=\sum_{\text{jumps }x\to z}\big(G_y(z)-P G_y(x)\big).
$$
The sum is a martingale with the departure site decided before the direction. By (O2)–(O3) and $\sum(b+S)\le2sN$, the spatial average of $|\langle G_y,b-S\rangle|^p$ is bounded by $C_p\Psi_p(L)$ as for (O10).

Put $k_y(x)=\max_{z\sim x}|G_y(z)-P G_y(x)|^2$. The sum $K=\sum_x k_y(x)$ is at most $C_d G_y(y)\le C_d' L$ by bounding each squared increment by a constant times the sum of squared neighbor differences at $x$, and using the energy identity $\langle G_y,(I-P)G_y\rangle=G_y(y)$. By translation $\sum_y k_y(x)=K$ too. With $V_y=\sum_x k_y(x)u_x$ and any $\theta>0$ the centered bounded-increment exponential inequality gives
$$
             \Pr_b(|M_y|>\theta V_y+t)\le 2 e^{-\theta t}.
$$
Indeed use the exponential supermartingale with compensator $\theta^2 V_y/2$ at a deterministic jump cap and then Fatou at stabilization. Thus
$$
 \frac1N\sum_y\mathbb E_b |M_y|^p
        \le C_p(\theta K)^p\frac1N\sum_x\mathbb E_b u_x^p
                                                  + C_p\theta^{-p},
$$
using Jensen for the normalized kernel. Insert this into the balance identity raised to power $p$, taking $\theta=\epsilon_p/L$ small enough to absorb the first term. All moments at finite size exist by (R4). Since $L^p\le\Psi_p(L)$ this proves (O11).

## 6. Passing to growing tori

Take a dyadic $R$ in $[L/256,L/128]$. Let $\mathcal G_L$ require the conditional error estimate in (O8) for $b=8$ at every site and for every single mark as well as the unmarked input. This event on the initial counts alone is translation invariant and has
$$
                          \Pr(\mathcal G_L^c)\le C e_R'.
$$
Indeed cover the torus by a bounded number of radius-$2R$ cubes. The larger input windows of (O8) with $a=2,b=8$ lift without overlap individually, having radius $28R$. Use its simultaneous assertion for each covering cube. A mark outside a compared host can simply be omitted.

On $\mathcal G_L\cap\mathcal C_L$, except with conditional probability $C e^{-c R^\xi}$, both the ordinary torus jump field and the jump field with an additional active at zero agree at every site $y$ with their respective central counts from $B_R(y)$. For clarity, by a union bound we have agreement at $y$ between its two killed windows of radii $R,8R$ for both inputs. By monotonicity the agreement includes every intermediate containing window between these two sets. In particular at $x$ and all neighbors $y$ the local counts come from a common stabilization on $B_{2R}(x)$. Hence the patched field satisfies the local jump equations on the torus, using the common arrow prefixes. A finite solution bounds legal jumps by the first-exceedance principle, and the legal jumps dominate each killed central count by replay. This is the [window comparison from the expansion proof](expansion.md#3-patching-the-torus).

Consequently even with only finite mean the initial torus jump field and its terminal configuration converge locally in law to their lattice counterparts. Indeed $\Pr(\mathcal G_L\cap\mathcal C_L)\to1$, and the central counts on each fixed finite collection lift to the lattice on common stacks and stabilize there almost surely as $R$ grows. The neighboring counts and arrows determine the terminal states. The infinite fresh addition is finite almost surely by [the conditional mean theorem](infinite.md). Coupling the terminal fields on a fixed neighborhood and using common fresh instructions thus gives $T^L\Rightarrow T$, by taking that neighborhood arbitrarily large. This proves both asserted distributional limits. Truncation now gives both lower bounds on limiting expectations, including divergence for infinite moments.

For the converse let the respective moment condition hold. On $\mathcal C_L\cap\mathcal G_L^c$ translation invariance permits the conditional spatial averages in (O11), giving an upper bound on the contribution to the expectation of $C\Psi_p(L)e_R'$ for initial departures and $C L^2 e_R'$ for fresh work. Both vanish by (O7) with the appropriate exponent. On $\mathcal G_L\cap\mathcal C_L$ the stack failure cost tends to zero by Cauchy–Schwarz and (R4), also for the augmented field since $sN+1$ is below a fixed subcritical ceiling for large $L$. Here we represent the fresh work by the total increment of the two batch odometers on common stacks, valid conditionally on the input by abelianness and freshness after the first stabilization.

On the successful comparison the origin count is that of its killed window. Its $p$th power, integrated after dropping the event restriction, is at most the lattice moment by lifting and domain monotonicity. For the fresh work the batch differences vanish outside $B_R$. Inside $B_R$ the two central counts at each $y$ agree with those of the two common windows $B_{4R}(0)$ since
$$
                B_R(y)\subset B_{4R}(0)\subset B_{8R}(y).
$$
The remaining increments in that common window are nonnegative. Thus the torus work is at most the full killed batch difference in $B_{4R}(0)$ on this event. Drop the event and lift. The expectation of this killed difference is at most $\mathbb E T$ by the terminal-law comparison and fresh replay of §2. This gives both upper bounds and completes (O1).
