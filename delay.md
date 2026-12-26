# A fixed insertion below the threshold

Let $0<t<\rho=\zeta_c(d,\lambda)$ be fixed, $N=L^d$, $k=\lfloor tN\rfloor$. On the nearest-neighbor torus drive from empty by independent uniform additions with stabilization. Write $U_j$ for the number of jumps due to addition $j+1$, starting the index at zero.

The [harmonic argument](harmonic.md) upgrades the probability bound below to tightness of a single insertion in all dimensions using §2. We give the time-label proof as well because it yields an explicit mean bound in §5.

**Claim.** The variables $U_k/\sqrt N$ are tight. On the cycle even $U_k$ is tight. The bounds are uniform for $t$ in compact subintervals of $(0,\rho)$. In particular $U_k/N\to0$ in probability.

The starting input is the cumulative bound of [Titov, PC-12565](https://github.com/DTitovAI/physics-commons-research/blob/219e8789097c680c7486a68595d8ae4db3a7df1e/pc-12565-linear-budget/proof.md). For any fixed $t<s<s'<\rho$, with probability tending to one
$$
                  \sum_{j<\lfloor s'N\rfloor} U_j\le C N . \tag{1}
$$
In fact the exceptional probability decays stretched exponentially. The cumulative law agrees with the all-active batch law by abelianness. For an alternative expectation-scale approach see [the moment argument](moments.md). We will need only a uniform expected work bound for a Poisson batch restricted to have size at most $\lfloor s'N\rfloor$. To pass from (1) to such a mean bound, use [the polynomial moment bound (S2)](https://github.com/JD-AI-Research-Labs/physics-commons-pc12566/blob/fadc216c6fafe13d5a60b861cb5ccc6320a5cd93/subcritical/cap.md) for the batch of size $\lfloor s'N\rfloor$, followed by Cauchy–Schwarz. This gives
$$
              \mathbb E\sum_{j<\lfloor s'N\rfloor} U_j\le C N. \tag{2}
$$
This step does not assert an upper bound of constant order for the mean at one specified insertion.

## 1. Random times and boxes that absorb their imports

Use independent rate-one Poisson clocks at the sites up to time $s$. These times are only labels for the order of the additions. Run each stabilization to completion before the next addition. Equivalently a total of $M\sim\mathrm{Pois}(sN)$ independent uniform sites is chosen in order. Conditional on the counts at all sites, their time labels are independent uniforms on $[0,s]$, sorted within each site, independent of all instruction stacks. Use the same stacks throughout. Experiments on which $M>\lfloor s'N\rfloor$ may be discarded, at exponentially small cost.

Take disjoint cubes $B$ of fixed odd side $R\ge5$ on the torus. Think of one center $z$ in each cube. We use a local event $G_B$ of probability $p_R>0$ with these properties:

* The only initial particle of the batch in $B$ is one at $z$. Its first instruction is sleep.
* Up to $m_R=\lfloor R^d/4\rfloor$ imports into the boundary, in any order, are absorbed without exports and without hitting $z$. This includes arrivals while previous particles are still active.

Here and below the term import counts jumps into $B$ from its complement. To construct the event, work on the induced graph of $B\setminus\{z\}$. In $d\ge2$ it is connected, and in $d=1$ it consists of two intervals. Every component has strictly more than $m_R$ vertices. At each vertex prescribe a sleep before every jump and let the jumps cycle through all neighbors in this induced graph. A lone particle stays as a sleeper until another reaches it. Once a site is occupied it retains at least one particle. With all imports given at the start, there can be no infinite legal sequence. Some vertex would send infinitely many jumps, so would all neighbors by the cycling rule and bounded mass, and then the whole component would have to become occupied. This contradicts the supply bound. There are finitely many possible initial import vectors. Therefore a finite prefix at each site suffices, by stabilizing each vector in a fixed order and using abelianness. Equivalently use ordinary infinite stacks with these deterministic instructions and truncate beyond the largest prefix needed. For interleaved arrivals, advancing all imports only increases the available jumps. The center is never reached. This proves the claimed properties using a positive-probability event on counts and finite instruction prefixes alone. The events in disjoint cubes are independent.

A block is called protected if $G_B$ holds and stabilizing the complementary input with $B$ made absorbing sends at most $m_R$ particles to $B$. In the actual batch it then receives just that number, since we can stabilize the exterior first, and sends nothing back. By abelianness this holds also for the full chronological execution, including the claim that $z$ receives no visits from elsewhere. In that execution the addition at $z$ causes zero jumps and its time is immaterial to every other jump count.

## 2. A positive fraction of protected blocks

For each fixed $B$ let $H_B$ be the number sent to it in this exterior experiment. It is independent of $G_B$. We have
$$
                       \Pr(H_B>m_R)\le C/R+e^{-cN}. \tag{3}
$$
Indeed, discard the Poisson upper tail first. On the complementary event, the exterior experiment uses a subset of the jumps from each exterior site in the full batch, by the least-action comparison. The expected number of departures from any one site on this event, with the event indicator included, is at most $C$ by translation invariance and (2). The number of neighboring exterior sites is at most $C_d R^{d-1}$. Markov's inequality gives (3). Independence is used for the **unconditional** exterior experiment, which is always defined because it has a sink.

In a family of $b$ disjoint cubes of this size the number satisfying $G_B$ is binomial with parameters $b,p_R$. The expected number satisfying $G_B$ but failing the exterior test is at most $b p_R(C/R+e^{-cN})$. Hence with probability at least
$$
             1-\exp(-c b p_R)-C'/R-4e^{-cN}, \tag{4}
$$
at least $b p_R/4$ cubes are protected, by the binomial lower tail and Markov. The constants in the inverse-radius error do not involve $p_R$. Fixing a large $R$ before sending $L$ to infinity is essential. No independence of the exterior tests is assumed.

### Empty centers near a specified site

Here is the form needed for [the harmonic argument](harmonic.md). For any $\epsilon>0$ there is $D_0<\infty$ such that, at each specified point $x$, with probability at least $1-\epsilon$ for large $L$, there is some $z$ within graph distance $D_0$ of $x$ **never visited** by the time the first $k$ additions have stabilized. A start at $z$ counts as a visit.

Use $G_B^0$, the same event as $G_B$ except that **no** clocks ring in the block by time $s$. This event still has positive probability $p_R^0$. Neither $H_B$ nor its estimate changes. A protected center under this convention is completely untouched in any order of the batch. Equations (3) and (4) hold with $p_R^0$ replacing $p_R$. Place the disjoint cubes in the neighborhood of $x$. First choose $R$ large and then take enough such cubes within a sufficiently large fixed distance. Discard $M<k$ as well, at exponentially small cost. This proves the assertion. The conclusion concerns the first $k$ only. Its probability is therefore unchanged if we subsequently take independent fresh stacks and an independent uniform drive site for the next stabilization.

## 3. Randomizing the index

Use a tiling with $b=\lfloor L/R\rfloor^d$ disjoint cubes. Given any desired error tolerance choose $R$ large and then $L$ large. Except for this error we have at least $\kappa N$ protected centers for some fixed $\kappa>0$. The entire set of protected centers is determined by the counts and stacks, before any times are sampled.

Reveal those data and all time labels except the ones at the protected centers. Restrict to $M\le \lfloor s'N\rfloor$. The remaining $h$ time labels are still independent uniform variables on $[0,s]$. The order of the other insertions is fixed and **their individual jump counts are fixed**. To see the last assertion, for each protected cube the exterior absorbing experiment bounds arrivals up to the end of the batch for every order. In the actual concatenated legal order there are no interactions across the center. Deleting its lone addition has no effect on other sites. This argument applies to all protected centers simultaneously. We can choose a deterministic legal rule ignoring the isolated centers, whose sleep instructions may equally be processed immediately.

The time of the $(k+1)$st addition lies in $[\epsilon,s-\epsilon]$ except on an event of probability $O(e^{-c_\epsilon N})$ for some $\epsilon>0$, by comparing counts at the endpoints. This includes the possibility that the batch ends too early. For any one of the revealed insertions in this interval, of label $u$, the number of unrevealed insertions preceding it is binomial with parameters $h,u/s$. For $h\ge\kappa N$ each atom is at most $C_{\epsilon,\kappa}/\sqrt N$ by Stirling's bound. Use the unconditional atom bound given the revealed data, without conditioning further on the time of insertion $k+1$.

For $w>0$ the number of revealed insertions with more than $w$ jumps is at most the batch work divided by $w$. Sum the atom bound over them and average using (2). Together with the probability that too few centers are protected this gives
$$
              \limsup_{L\to\infty}\Pr(U_k>A\sqrt N)
                     \le C'/R+C_{\epsilon,\kappa}/A .
$$
Choose $R$ first, then $A$. This proves tightness. The constants $s,s',\epsilon$ can be chosen for any compact subinterval of densities, so the estimate also applies along arbitrary sequences therein. It only uses the work bound up to the larger density.

## 4. A stronger conclusion on the ring

In dimension one a protected center blocks passage in either direction for the entire batch. Fix a large but finite distance $D_0$. For a deterministic $x$ use disjoint intervals of length $R$ in the $D_0$ sites to its left and similarly on its right. Call $x$ bad if either family contains no protected center. Equation (4) makes $\Pr(x\text{ bad})$ arbitrarily small, uniformly for large $L$, by choosing $R$ and then $D_0$. Badness depends on counts and stacks, not the times.

Let $X$ be the site of addition $k+1$. It need not be independent of badness. Conditional on the counts $b_x$ and stacks, for $M\ge k+1$ it has distribution $b_x/M$. Thus Cauchy–Schwarz gives
$$
 \Pr(M\ge k+1,\ X\text{ bad})
     \le\frac{1}{k+1}\sum_x
        (\mathbb E b_x^2)^{1/2}\Pr(x\text{ bad})^{1/2}.
$$
The same argument shows that the total batch jumps from the window of radius $D_0$ around $X$ are tight on $k+1\le M\le\lfloor s'N\rfloor$ for fixed $D_0$. Indeed for deterministic $x$ their mean including the upper cutoff is at most $C(2D_0+1)$ by (2), and their count for the full batch is independent of the order given counts and stacks. Apply the displayed estimate with badness replaced by exceeding a large threshold and use Markov. At a good $X$ the single stabilization cannot cross either protected center, hence its jumps are bounded by this window total. This proves the assertion.

## 5. A mean bound

In all dimensions $\mathbb E U_k=o(N)$. This follows from convergence in probability of $U_k/N$ to zero together with uniform integrability: by (1) the larger cumulative sum divided by $N$ is bounded by a fixed constant except with stretched exponentially small probability, and (S2) controls every fixed moment on the exceptional event by polynomial moment bounds and Cauchy–Schwarz. This also gives convergence of $U_k/N$ to zero in every fixed finite positive moment.

One can make a logarithmic saving explicit. For the absorber construction with $v=R^d$ sites, a finite rotor prescription of length polynomial in $v$ suffices. Here are details. In each component, after all imports stabilize there is an unoccupied site $y$ which was never occupied. Write $a(x)$ for the mean time to hit $y$ for a uniform walk on the component. It is at most $C_d v^2$ by the Laplacian cut argument of [the window proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc12566/blob/fadc216c6fafe13d5a60b861cb5ccc6320a5cd93/window.md), now summing degrees as the source. Weight the particles by $a$. Every complete rotor cycle of jumps at any vertex except $y$ reduces this potential by the degree of the vertex. At most $2d$ leftover jumps at each site contribute at most $C_d v^3$ absolute change altogether. Including the starting potential, the total jumps are at most $C_d v^3$. Thus prescribing $C_d' v^3$ jump and sleep instructions **at each site** suffices, and $p_R\ge\exp(-C v^4)$.

Take odd $R\asymp(\log N)^{1/(4d)}$ with a sufficiently small prefactor so $p_R\ge N^{-1/4}$. The constants in (2)–(4) are uniform at these radii. Then (4) gives at least $N^{2/3}$ protected centers except with probability $O(1/R)$. In the atom argument weight each revealed insertion by its full jump count. On the good event the resulting expected contribution is at most $C N^{2/3}$ by (2), since each atom costs $O(N^{-1/3})$. On the events of too few centers or an unsuitable addition time use the deterministic-index cumulative bound (1) and the exceptional-set moment estimate just explained. This gives
$$
                     \mathbb E U_k\le C N(\log N)^{-1/(4d)} .
$$
No optimality is intended.
