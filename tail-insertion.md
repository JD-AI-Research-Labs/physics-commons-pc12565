# Large single insertions and sharp tails on the ring

In the setting of [the local estimates](local-insertion.md), let $k=\lfloor t L^d\rfloor$ with $t$ in a fixed compact subinterval of $(0,\rho)$. For all sufficiently large $L$ and all $u\ge1$ we have
$$
 \Pr(U_k\ge u)\ \ge\ c\exp\left(-C\left[u^{d/(d+2)}+u/L^2\right]\right).
 \tag{R1}
$$
In dimension one the matching upper bound holds,
$$
 \Pr(U_k\ge u)\ \le\ C\exp\left(-c\left[u^{1/3}+u/L^2\right]\right).
 \tag{R2}
$$
Thus the stretched-exponential exponent $1/3$ is optimal on the ring. In particular $\sup_{L,t}\mathbb E\exp(c' U_k^{1/3})<\infty$ for some $c'>0$. The linear exponent at fixed system size takes over at work of order $L^3$. In every dimension the upper bound matching (R1) holds at least for $u\ge C_0 L^{d+2}$, by (R4) below.

## 1. Preparing an occupied region

Condition on the next insertion site $x$. Choose an integer $r$ sufficiently large and $r\le c_0 L$, for small fixed $c_0>0$. Take concentric cubes $B=x+[-r,r]^d$ and $B'=x+[-2r,2r]^d$, of volumes $v$ and $v'$. The first $k$ uniform starts have one point at each site of $B$ and none in $B'\setminus B$ with probability
$$
                 \frac{k(k-1)\cdots(k-v+1)}{N^v}
                            (1-v'/N)^{k-v}\ \ge\ e^{-Cr^d}.
$$
Here $k-v\ge cN$ by choice of $c_0$. Given these counts the remaining $k-v$ points are independent uniform on the exterior of $B'$.

Stabilize those exterior particles first, stopping them on entry into $B'$. With probability at least $1/2$ there are at most $m=\lceil C_1 r^{d-1}\rceil$ entries. Indeed take an auxiliary Poisson batch on the full torus with density $s$ strictly between the upper endpoint of the range of $t$ and $\rho$. For sufficiently small $c_0$, the Poisson number of exterior points has mean at least $k-v+cN$. Use the first $k-v$ exterior points of its independent uniform list there, continuing the list if necessary. Except with probability $C e^{-cN}$ there are enough points and the total Poisson count is below a fixed $s'N$ with $s<s'<\rho$. The killed exterior departures are then bounded by the departures on common stacks for the whole auxiliary batch. The latter counts, multiplied by the indicator of the total cutoff, have expected value at most a constant at each site, by translation invariance and [(2) of the fixed-index estimate](delay.md). Summing at the $O(r^{d-1})$ exterior neighbors and taking $C_1$ large proves the claim. The auxiliary batch serves only for this probability estimate. We condition on the actual exterior experiment with the entry bound, leaving interior instructions unexamined.

All entries can be parked in $B'\setminus B$ with conditional probability at least $e^{-Cr^d}$ without any return to the exterior or any arrival in $B$. Here are details valid also in dimension one. Each connected component of the shell has at least $c_d r^d$ sites and intrinsic diameter at most $C_d r$. Indeed in dimension one the two intervals have length $r$. In higher dimensions one may move to the outer cube boundary in a coordinate already beyond $r$, then use the boundary faces. Thus each component has more slots than the total number of entries. Process the entries successively, reserving one particle per visited site. If the current site is already reserved, choose a path of length at most $C_d r$ to a free slot and require the extra particle to follow it until the first free slot. All these moves have company. Postpone processing the other entries at their starting sites, even if they already occupy a slot selected for a reservation. The chance of the prescribed jumps is at least $(2d)^{-C_d r m}$ by fresh directions. On completion put each remaining singleton in the shell to sleep and do the same for each original singleton of $B$. This costs at most another $C r^d$ in the negative logarithm. The full history is legal, and abelianness gives the chronological final placement law. Thus with probability at least $e^{-Cr^d}$ the pre-insertion placement occupies every site of $B$.

## 2. A long legal prefix

Move only the new particle as long as it stays in $B$. There is always company for each of its jumps, as the original occupants, awake or asleep, are left in place. The number of jumps in this legal prefix has the law of the exit time of a simple walk started at $x$. The actual total avalanche work is at least this long by least action.

For $y\in B$ take the product of the cosines of $\pi(y_j-x_j)/(2r+2)$ over coordinates and extend by zero off $B$. Its value is one at $x$, it lies in $[0,1]$, and it is an eigenfunction of the killed kernel with eigenvalue $\cos(\pi/(2r+2))$. Therefore the probability of remaining in $B$ for $\lceil u\rceil$ jumps is at least $e^{-C u/r^2}$. Combined with §1 this gives the lower bound $e^{-C(r^d+u/r^2)}$. Take $r$ comparable to $\min(u^{1/(d+2)},c_0 L)$, imposing the fixed lower cutoff when needed. This proves (R1), including $u>L^{d+2}$.

## 3. Removing the logarithmic loss on the ring

We use [the local peak proof, §§1–3](local-insertion.md). In dimension one its joint bound (L4) extends to **different** levels with pairwise disjoint enlarged intervals,
$$
      \Pr(\text{all specified peaks occur})\le
                        C^m\exp\left(-c\sum_{j=1}^m R_{i_j}\right).
                        \tag{R3}
$$
Indeed use the same common stopped history. The cell and Poisson failures already have independent bounds at the respective scales. For signed martingale failures at scale $R$, divide either test $g$ or $h/n$ from §1 there by $R$, where $n=R^2$. The required fluctuation has size $\epsilon R$. The per-test predictable squared range budget becomes at most $C R$, since before division it was $C H n/b_1(R)$ with $H\asymp n$ and $b_1(R)=R$. Summing the scaled tests and using disjointness of departure supports gives a total budget $C\sum_j R_{i_j}$ and required fluctuation $\epsilon\sum_j R_{i_j}$ on the specified martingale failures. Thus the same conditional Hoeffding argument works. For a mixture of failures use the geometric mean of the martingale and independent-input bounds and sum over at most a constant to the power $m$ choices. This proves (R3).

Fix a deterministic interval $Q$ of length $r$ and the large constant $A$ used there. The cap and relevant peaks with radius above $r$ cost at most $C e^{-cr}$ by (L4). For smaller radii the relevant centers lie within distance $C r$ of $Q$. The sites with $u_y\ge\sqrt A$ in $Q$ are covered by intervals of radii $C R_i$ around these peaks. Greedily select a family in decreasing order of radius, discarding any peak whose enlarged **test interval** of radius $R_i+1$ intersects one already selected. Enlarging the selected intervals by a further constant factor covers all the original high sites by the triangle inequality. If there are more than $r A^{-2}$ high sites, the selected radii therefore have sum at least $c r A^{-2}$.

Sum (R3) over all such families. Pay half of the exponential cost using this lower bound on the sum, then drop the disjointness restriction on the remaining weights. The resulting bound is
$$
   e^{-c' r A^{-2}}\prod_{i:R_i\le r}
     (1+C e^{-c R_i/2})^{C' r}
     \le \exp\left(-c' r A^{-2}+C''r e^{-c'' A^{1/4}}\right).
$$
Here the geometric sequence starts at radii of order $A^{1/4}$, and the peak parameters are independent of large $A$. This is exponentially small in $r$ for fixed sufficiently large $A$.

Thus in dimension one (L6) holds with $C_A e^{-c_A r}$ in place of its original right side. The flag failures and the joint traversal failures in §3 there already have this exponential bound, since $b$ is proportional to $r$ at fixed $A$. The untouched-window estimate and (L7) now hold with error $C e^{-cr}$ by the same arguments, including the second-moment change of measure for the extra prescribed start. Finally combine this improvement with the block tail $\Pr(U_k\ge j C_0 L^3)\le e^{-cj L}$ in [§5 there](local-insertion.md). Up to constant multiples of $L^3$ the exponent $u^{1/3}$ dominates $u/L^2$ up to a constant factor. Thereafter the block bound has the required exponent. This proves (R2) and the uniform integrability assertion.

## 4. Work beyond the volume times the diffusive scale

For every fixed $\delta>0$, any initial state of mass at most $(\rho-\delta)N$, and total jump count $U$ through stabilization,
$$
                     \Pr(U\ge u)\le e^{-c u/L^2}
                      \qquad(u\ge C_0 NL^2). \tag{R4}
$$
This includes any state just after insertion in (R1). Since $u^{d/(d+2)}\le u/L^2$ for $u\ge NL^2$, the two bounds match there up to constants in the exponent once $u\ge C_0 NL^2$.

We adapt [PC-12566, §3](https://github.com/JD-AI-Research-Labs/physics-commons-pc12566/blob/fadc216c6fafe13d5a60b861cb5ccc6320a5cd93/window.md) to a **fixed jump prefix**. Wake all initial sleepers for the one-block upper bound. Stop at stabilization or after $J=\lceil K NL^2\rceil$ jumps for a sufficiently large fixed $K$. Write $u_x$ for the prefix jump counts. We first claim that, except with probability $e^{-cN}$, some $A$ of $\lfloor\delta N/2\rfloor$ sites has
$$
                         \sum_{x\in A}u_x\le C NL^2 ,
$$
with $C$ independent of $K$.

In $B=[1,L-1]^d$ replay all imports of the prefix as initial additions, killing exits, then complete the stabilization there. By [Titov, §§2–3, in particular (2)](https://github.com/DTitovAI/physics-commons-research/blob/219e8789097c680c7486a68595d8ae4db3a7df1e/pc-12565-linear-budget/proof.md) the completed counts dominate the prefix in $B$, and the retained mass is at most the initial mass of the torus. There are at most $(1+J)^{C_d L^{d-1}}=e^{o(N)}$ guesses for the import vector. For a fixed guess first route surplus particles to holes or exits with company, leaving at most one active per site. Then stabilize on fresh stacks. If there are fewer than $\delta N/2$ holes after routing, fill them in a comparison run of this second stage. The resulting isolated stationary count exceeds $(\rho-\delta/2)N$ except at cost $e^{-cN}$ by Titov's (2) with gap $\delta/4$, since $|B|/N\to1$. Filling increases the retained count by at most the number added. Thus such a guess cannot be correct outside this exception. With enough holes, use any required number of them for $A$. None made a first-stage jump, and all second-stage jumps together are bounded in law by exit times of at most $N$ independent walks. Their sum exceeds $C NL^2$ with probability at most $e^{-cN}$ by the uniform exponential moment at parameter $c/L^2$ in Titov's §3. Summing over guesses proves the claim.

On reaching $J$, apply the balance identity after (5) of the cited PC-12566 proof to the prefix, using its current configuration for $\sigma$. Only its mass is used. For each fixed $A$, $f$ there satisfies $0\le f\le C_dL^2$, neighboring differences at most $C_d L$, and $K_{t_0}\mathbf1_A\ge\delta/6$. Hence
$$
            \sum_{x\in A}u_x\ge \delta J/6-C_d NL^2 + M_J ,
$$
where $M$ is the centered sum of jump increments of $f$, padded by zeros after stabilization. Its increments are bounded by $C_dL$. For $K$ large enough the claimed small sum on reaching $J$ requires $M_J\le-\delta J/12$. The bounded-increment bound costs $e^{-c_\delta K N}$, absorbing all $2^N$ choices. This proves $\Pr(U\ge J)\le e^{-cN}$. The mixed-state version follows by the initial waking comparison. Restart after each block of $J$ jumps with fresh instructions. At least $\lfloor u/J\rfloor$ successful blocks are necessary, proving (R4).
