# Departure counts caused by a single pile in a random background

Keep the i.i.d. all-active input $X$ on $\mathbb Z^d$ of mean $0<\mu<\rho$, with no further moment assumption. Write $u$ for departures, $S$ for terminal occupation. Use superscript $+$ for the same experiment with an additional $m$ active particles at $x=x_m$, always on common stacks. Put
$$
 n=m^{1/d},\qquad g=\rho-\mu,\qquad
 a=(g\omega_d)^{-1/d},
$$
where $\omega_d$ is the Euclidean unit ball volume. Write $|v|$ for Euclidean norm and $B_R(y)$ for a **maximum-norm** lattice ball. Define
$$
 \Phi(v)=
 \begin{cases}
  \displaystyle\int_{|v|}^a 2\left(\frac1{\omega_d s^{d-1}}-g s\right)\,ds,
                                                   & |v|<a,\\
  0,                                               & |v|\ge a .
 \end{cases}                                                       \tag{P1}
$$
This takes the value $+\infty$ at zero for $d\ge2$.

* If $x/n\to z\ne0$, then
$$
                    n^{-2}u^+(0)\xrightarrow{\Pr}\Phi(z).          \tag{P2}
$$
* If $\liminf |x|/n>a$, then for each fixed finite $W$,
$$
             \Pr\big(u^+|_W=u|_W\big)\longrightarrow1 .            \tag{P3}
$$

Both assertions apply also when the count at $x$ is **set** to $m$. In particular (P3) controls the unscaled counts arbitrarily far outside. This is a local statement, with no bound here on the full outer radius of the avalanche.

The empty-background radial profile in $d\ge2$ appears in [ARW-Critical, point-source theorem](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/results/06-point-source-shape/source.tex), which gives a much stronger uniform and quantitative assertion in that setting. We use [Theorem A of PC-7376](https://github.com/JD-AI-Research-Labs/physics-commons-pc7376/tree/e2555a49a7338e61acbddc24ea86884b544ca346) for local **occupation** laws inside and outside in a random background. The further arguments below transfer this to departures using [the walk estimates](orders.md), [conditional localization](conditional-strong.md) and [the exclusion identity](monotone.md#2-a-direct-derivation-of-the-killed-input-comparison).

## 1. Cutting off the infinite background

Suppose $x/n\to z$ finite. We may run both stabilizations in $B_H=B_H(0)$ with killing, for $H=\lfloor A n\rfloor$ with $A$ sufficiently large and fixed, with probability tending to one of getting exactly the infinite jump counts at zero. Choose $A$ also so the closed Euclidean ball with center $z$ and radius $a$ lies in $(-A,A)^d$.

Indeed (Q6) holds almost surely for the ordinary counts with half the original defect tolerance $\delta$. When counting the good points of an outward crossing between radii $S,2S$, retain just the segment from its final visit to radius $S$ through the first hit of $2S$. This segment itself satisfies the crossing condition, so all counted points may be taken in that annulus. Reverse for inward paths. For dyadic $S\ge H/16$, take $A$ large so $\|x\|_\infty\le S/2$. A defect test from the annulus that includes $x$ must have size $t\ge c S$, by the fixed geometric constants of §1 of the conditional proof. Its tested cube has volume at least $c' S^d$. Thus $m\le(\delta/2)c'S^d$ after taking $A$ sufficiently large. On that annulus all the retained good points stay good for the augmented input at the original tolerance. The testing proof of (Q7) therefore applies, testing good points in the annulus only.

The augmented counts in $B_l$ remain $O(l^d)$ for $l\ge H$ almost surely for all large $m$. Hence the nested-cube comparison of §5 of that proof applies at every successive doubling from $H$ onwards. Summing its bound gives conditional probability tending to zero of a discrepancy for almost every ordinary input. The infinite augmented process fixates for each finite pile by the finite-addition comparison in [PC-7376](https://github.com/JD-AI-Research-Labs/physics-commons-pc7376/blob/e2555a49a7338e61acbddc24ea86884b544ca346/comparison.md). This proves the cutoff statement.

## 2. Green functions and occupation averages

Let $G_H(y)$ denote the expected number of visits to zero from $y$ before exit from $B_H$, and set $K_n(y/n)=n^{d-2}G_H(y)$, extended by zero off the host and as a constant on each rescaled lattice cell. In $D=(-A,A)^d$ these functions converge in $L^1$ and locally uniformly off zero to a continuous function there denoted $K$, with
$$
                     -\Delta K/(2d)=\delta_0 \quad\text{in }D        \tag{P4}
$$
in the distributional sense.

To see the convergence, use the rate-one continuous-time walk kernel killed in the cube, at time $n^2 t$ and multiplied by $n^d$. At fixed $t>0$ the sine expansion on the coordinate intervals converges uniformly on compact sets in $D$. Explicitly the normalized one-dimensional eigenvectors at $j$ are
$$
          (H+1)^{-1/2}\sin(\pi k(j+H+1)/(2H+2)),\quad
                          1\le k\le 2H+1.
$$
Use their products at $0,y$ with exponential factor
$$
                 \exp\left(-\frac{n^2 t}{d}
                       \sum_i (1-\cos(\pi k_i/(2H+2)))\right).
$$
Each rescaled summand has a continuous limit as $y/n$ varies, with bound $C_A e^{-c_A |k|^2t}$. This gives integrable domination for times bounded away from zero. The small-time integral tends uniformly to zero away from the pole as the cutoff decreases, by the heat kernel bound before (O3). Indeed for $|y|\ge\epsilon n$ its integrand is bounded by $C(t+n^{-2})^{-d/2}\exp(-c_\epsilon/\sqrt{t+n^{-2}})$. The spatial contribution near zero is uniformly small by (O2), summing on dyadic shells, and the layer near the cube boundary has uniformly small integral as its width decreases. Finally summing by parts against smooth compactly supported tests and using the second difference approximation gives (P4) from $(I-P)G_H=\delta_0$.

For the augmented stabilization in this cube denote the terminal field by $S^H$. Then
$$
   \frac1{n^d}\sum_{y\in B_H}K_n(y/n) S^H_y
             \ \xrightarrow{\Pr}\
   \int_D K(v)\left(\mu+g\mathbf1_{\{|v-z|<a\}}\right)dv.          \tag{P5}
$$
Inside the ball away from its interface, [Theorem A](https://github.com/JD-AI-Research-Labs/physics-commons-pc7376/tree/e2555a49a7338e61acbddc24ea86884b544ca346) gives uniform convergence for sets of one or two points to the wired law, including in this killed host. Outside away from the interface and the host boundary, the infinite augmented upper comparison converges locally to the ordinary background law, uniformly on such one- or two-point sets by that theorem. The unaugmented killed lower comparison also approaches the ordinary background law there by common-stack fixation as distance to the wall increases. For the latter, sandwich each jump count and its neighboring counts by those in a centered growing subcube and on the whole lattice. The comparisons for terminal laws use [input and domain stochastic order](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/results/02-wired-limit/monotonicity.tex), so agreement of both bounds for increasing tests suffices.

The ordinary field is mixing as a factor of the independent inputs and stacks, and has mean $\mu$ by mass conservation. The wired law has mean $\rho$ and is mixing for pairs, by the independent disjoint-box lower comparison and exhaustion used in [PC-11499, §2](https://github.com/JD-AI-Research-Labs/physics-commons-pc11499/blob/cb04ef7636875438912a7bffd08800ef845bca41/var/power.md). Thus on each of the two regions bounded weighted averages have variance going to zero, by separating pairs at bounded and growing distances. Apply this away from the pole and the excluded layers, then shrink the exclusions by the $L^1$ bounds. This proves (P5).

## 3. Reading the odometer

Assign independent walks to the particles, continuing every terminal sleeper to exit. The count of departures at zero through stabilization equals total visits there by the full walks minus visits by the continuations including their starting times. The expected full visit total given the input, divided by $n^2$, is
$$
      K_n(x/n)+\frac1{n^d}\sum_{y\in B_H}K_n(y/n)X_y
                 \ \xrightarrow{\Pr}\ K(z)+\mu\int_D K .
$$
For the weighted law of large numbers the weights are nonnegative, their sum converges, and their maximum is $O(n^{-1})$ by (O2). First truncate counts to apply the variance bound and then use integrability. The corresponding conditional expectation for the continuations given the stabilization history is the left side of (P5), since the paths have fresh unused steps. In either total the conditional variance before normalization is bounded by $C G_H(0)$ times the respective conditional mean, using the geometric visit count after a hit as in (O4). Since $G_H(0)=O(n)$ this error vanishes after normalization in probability.

Thus $u^+(0)/n^2$ converges in probability to
$$
                    K(z)-g\int_{|v-z|<a} K(v)\,dv .
$$
This equals (P1). Indeed $-\Delta\Phi/(2d)=\delta_0-g\mathbf1_{\{|v|<a\}}$ by radial differentiation and integration at zero, where the flux of $-\nabla\Phi$ tends to $2d$ since the unit sphere area is $d\omega_d$. The radial derivative vanishes at $a$. Test (P4) against a smooth mollification of $\Phi(\cdot-z)$ supported inside $D$ and let the mollification width vanish. Use continuity of $K$ at $z$, of $\Phi$ at $-z$, and local integrability. This proves (P2). For setting the pile to $m$, bound above by the augmented process and below by the process adding $\lfloor(1-\epsilon)m\rfloor$ with probability tending to one, since $X_x\le\epsilon m$ with that probability. Apply (P2) with the corresponding rescalings and let $\epsilon$ decrease.

## 4. Exterior agreement on common stacks

For a fixed $i$ write $H_i$ for no visit to $i$ during stabilization, including the initial time. We first prove
$$
               \Pr(H_i)-\Pr(H_i^+)\longrightarrow0                \tag{P6}
$$
under the distance assumption of (P3). By Theorem A the augmented terminal field tends in law on every fixed window to the ordinary one. The following argument explains how to recover this particular visit probability in the limit.

Work first with a finite killed box containing $i$ and its neighbors. Given a stable terminal field $\sigma$, erase its entry at $i$, and send a new active to a uniform neighbor of $i$. Use independent fresh instructions. Let $b_i(\sigma)$ be the probability of stabilization without visiting $i$ in this experiment, which can be stopped upon such a visit. For either unaugmented or augmented inputs, with terminal field $\sigma$,
$$
            \Pr(H_i)=\Pr(\sigma_i=0)
                          -\lambda^{-1}\mathbb E[\sigma_i b_i(\sigma)].
                                                                    \tag{P7}
$$
In this formula $H_i$ refers to the corresponding experiment. This is the total mass identity for $Q_i$ in [§2 of the monotonicity proof](monotone.md#2-a-direct-derivation-of-the-killed-input-comparison). To see it, defer each solitary decision at $i$ until the exterior is stable. A sleep then has weight $\lambda$ times that of a jump, and that jump leaves $i$ vacant at termination at this stage precisely on no return. Sum over all such stages. Initial vacancy with no visit accounts for the remaining term.

For each $m$ use a common finite box so large that both terminal fields, origin-neighborhood jump counts and no-visit indicators agree on a growing window with the corresponding infinite experiments except with probability $o(1)$. This is possible by fixation for each input law. Both terminal laws now converge locally to the ordinary infinite law. For either one the expression $\mathbb E[\sigma_i b_i(\sigma)]$ has the same limit. Indeed for the ordinary infinite field the fresh experiment, even without erasing $i$, makes only finitely many jumps almost surely by [the infinite-volume theorem (I1)](infinite.md). Erasing a sleeper can only reduce the activity by legal replay. Thus the decision in (P7) for this limiting field is made inside a fixed sufficiently large neighborhood with arbitrarily high probability. Couple the stable fields there by local convergence and use common fresh instructions. This proves the claimed continuity and hence (P6).

In the common finite boxes first stabilize the ordinary input. By the abelian rules we may then deliver the added pile. The no-visit events for the combined batch are contained in the original ones. Indeed the starting counts and all incoming arrow counts are nondecreasing. By (P6) the chance of losing any originally untouched site in a fixed ball tends to zero. On the other hand by [§2 of the infinite-volume proof](infinite.md#2-why-some-site-remains-untouched) and ergodicity, a sufficiently large fixed $B_l$ contains at least one such site with probability arbitrarily close to one, uniformly for large $m$.

Suppose that a chosen $w\in W$ is reached by the additional stabilization and that the original stabilization left some $i\in B_l$ untouched. At the first such arrival to $w$, send an active along a chosen shortest path to one such $i$. Conditional on the original stabilization and on reaching $w$, this can be forced at probability bounded below by a positive constant depending on $l,W,\lambda,d$, using the fresh instructions at each step. If $i$ was visited already during the additional stabilization its loss has already occurred. Hence for fixed $l$ the chance of reaching $w$ while such an $i$ exists is bounded by a constant times the sum over $i\in B_l$ of the no-visit losses. This vanishes. Taking $l$ large and using the finite approximation proves (P3). When setting the count to $m$, it lies between the ordinary and augmented ones with probability tending to one, which proves the same statement.
