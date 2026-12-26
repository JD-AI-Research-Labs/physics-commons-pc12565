# Local control and mean bounds at a specified index

Write $k=\lfloor tN\rfloor$ with $t$ in a fixed compact subinterval of $(0,\rho)$. In the notation of [the harmonic identity](harmonic.md), write $S$ for the stable configuration just before addition $k+1$, $Y$ for the independent uniform insertion site and $D_Y$ for the distance to the nearest site unvisited by the first $k$ additions. We prove
$$
 \Pr(D_Y>r)\le C\exp\left(-\frac{c r^{d\wedge 2}}{\log^3(2+r)}\right)
 \qquad(1\le r\le L). \tag{L1}
$$
This strengthens (H4). In dimension at least two,
$$
 \mathbb E U_k\le C\exp\left(C\sqrt{\log(2N)}\,
                 [\log\log(10N)]^{3/2}\right)=N^{o(1)}
                 \quad\text{as an upper bound}. \tag{L2}
$$
Also $\sup_{L,t}\mathbb E U_k^\alpha<\infty$ for every $0<\alpha<1$. On the cycle we obtain the stronger conclusion
$$
                 \sup_{L,t}\mathbb E\exp(c U_k^{1/4})<\infty . \tag{L3}
$$

## 1. A local form of the peak estimate

Use a Poisson batch of mean $qN$ with $0<q<\rho$ fixed, and the same experiment at any other fixed subcritical pair of density and sleep rate used below. Write $u_x$ for the number of departures from $x$. Charge an unstabilizable batch to every exceptional event.

We first record a refinement of [Titov, PC-12565, §§3–5](https://github.com/DTitovAI/physics-commons-research/blob/219e8789097c680c7486a68595d8ae4db3a7df1e/pc-12565-linear-budget/proof.md). Use his geometric levels $H_i=H_0(1+\delta)^i$, radii $R_i=\lfloor a\sqrt{H_i}\rfloor$, ending with the last $R_i\le L/10$. Stop the history at stabilization or when a vertex first reaches the ceiling of the last level. A peak at level $H$ satisfies his (5), meaning $u_x\ge H$ and $u_y\le (1+\delta)H$ throughout the cube of radius $R+1$ about $x$. For $m$ specified centers at the same level with those enlarged cubes disjoint, the joint peak probability is at most
$$
        \left(C\exp(-c\,b_d(R))\right)^m,\qquad
 b_1(R)=R,\quad b_2(R)=R^2/\log(2+R),\quad b_d(R)=R^2\ \ (d\ge3).
 \tag{L4}
$$
Here $u$ initially refers to the stopped history.

We detail the two changes to the estimates leading to his (6). In his cell test (3) take side $\ell=\lfloor\kappa R\rfloor$ with $\kappa$ a sufficiently small fixed constant. The same proof gives error $C e^{-c\ell^d}$. In fact his (2) has a volume exponent. In the case with many holes the necessary second-stage work is at least $\epsilon H\ell^d/2$, while the sum of exit times of at most $\ell^d$ walks has exponential moment at parameter $c/\ell^2$ bounded by $C^{\ell^d}$. It suffices that $H/\ell^2$ is a large enough constant. The $\exp(O(\ell^{d-1}\log H))$ possible import vectors are absorbed. In the approximation by cell minima after his (10) the additional error is at most $C_\beta n\ell/R$, where $n=R^2$. Choose $\kappa$ small after fixing his early cutoff $\beta$ so this error is below the available fixed tolerance. Equivalently first take all his tolerances with strict slack and finally decrease $\kappa$. This proves the claimed cell cost, including in dimension one.

For the other change sum the heat kernel bound $C(1+j)^{-d/2}$ in his §4, giving $\|g\|_\infty\le C n/b_d(R)$ for his first test $g$. Therefore the Poisson estimate there costs at most $C e^{-c b_d(R)}$. For each of his two tests $g,h/n$, the energy is bounded by $C n/b_d(R)$ by $0\le h\le ng$ and his energy identities. The predictable squared range budget, with truncation at each site as in his (9), is at most $C H n/b_d(R)$. The required fluctuation has size $\epsilon n$, with $H\asymp n$. For any $j$ disjoint cubes the sum of any signed choices of those martingales has budget at most $C j H n/b_d(R)$ and required size $j\epsilon n$. This gives the joint cost $e^{-cj b_d(R)}$. As in that proof the cell and initial-input exceptions on disjoint cubes are independent, and for intersections with martingale exceptions one uses the geometric mean bound and sums over choices. This proves (L4).

Consequently hitting the global cap costs at most $C e^{-c b_d(L)}$ by the union bound at the last level. Outside that event, every site reaching height $H_0$ lies within $C R_i$ of a peak at some level $i$ with $(1+\delta)H_i$ at least its count. Indeed start at its highest level, move to a site exceeding the next level in the enlarged cube if necessary, and sum the geometric distances as in Titov §5. In particular for $1\ll r\le L$,
$$
 \Pr\big(\text{some }x\in Q\text{ has }u_x>C r^2\big)
           \le C e^{-c b_d(r)} \tag{L5}
$$
for any fixed cube $Q$ of side $r$, since the relevant peaks have radii at least $c r$ and at most $C(r+R_i)^d$ possible centers per level.

## 2. Few sites with large work on a fixed window

Fix a sufficiently large integer $A$, independent of $L$, take $H_0=\sqrt A$ and set $v=d\wedge2$. For any fixed cube $Q$ of side $r$ with $A\ll r\le L$, except with probability
$$
                    C_A\exp(-c_A r^v/\log^3(2+r)), \tag{L6}
$$
at most $A^{-2d} r^d$ sites of $Q$ have $u_x\ge H_0$. Here and below constants with subscript $A$ may depend on this fixed choice.

Exclude first peaks with $R_i>r$ within distance $C R_i$ of $Q$ using (L4) as for (L5). For $R_i\le r$, if the conclusion fails there must be some $i$ at which at least
$$
             c A^{-2d} r^d/((i+1)^2 R_i^d)
$$
peaks have centers within $C R_i$ of $Q$ and pairwise disjoint enlarged cubes. Indeed a maximal disjoint family there covers, after a further constant enlargement, all the sites assigned to this level. Sum with weights $(i+1)^{-2}$. Round the displayed lower bound up to $j$. For any one level there are at most $(C r^d/j)^j$ choices. Their cost by (L4) is at most $e^{-c' j b_d(R_i)}$ including this counting factor. To check absorption, $r^d/j\le C A^{2d}(i+1)^2 R_i^d$ while $R_i$ grows geometrically from order $A^{1/4}$. Hence the log of the per-peak counting factor is $O(\log R_i)$ uniformly for large $A$. Finally,
$$
 j b_d(R_i)\ge c_A\,r^d R_i^{v-d}/\log^3(2+r)
                   \ge c_A\,r^v/\log^3(2+r).
$$
A union over the $O(\log(2+r))$ levels suffices, proving (L6).

## 3. Untouched centers in a window

Couple the lower Poisson batch of density above all the $t$ considered, still strictly below $\rho$, to the higher-density, lower-sleep-rate batch of [the mean proof, §1](mean.md). Apply (L6) to the upper batch. In $Q$ place $b\ge c_d r^d/A^d$ disjoint cubes of radius $A$ separated by at least one layer. Apart from the exceptional event (L6), at least half the cubes have every exterior neighbor below $\sqrt A$ departures, taking the cubes with their exterior neighbors in $Q$. Indeed each bad site spoils at most $2d$ cubes. Thus at least half have at most
$$
                          m=\lceil C_d A^{d-1/2}\rceil
$$
imports in the upper batch and therefore also in the lower one.

Use the independent flags from [the mean proof](mean.md) to force all starting counts in a marked cube to zero, **including** the center, and force sleep bits there up to rank $m n_0+2$, with $n_0=\lceil A(m+1)^{1/d}\rceil$. With probability at least $1-C e^{-c_A b}$ conditional on the upper data there are at most $2\alpha_A b$ marked cubes in total and at least $\alpha_A b/4$ among the light cubes if at least half are light. Here $\alpha_A>0$ is the fixed flag probability for a cube.

As in §3 there, now ignore lightness and condition only on the flags, counts and sleep bits, leaving all jump directions fresh. For any specified $j$ marked cubes the probability that all experience a failure in their first $m$ imports is at most
$$
                  (m C\exp(-c A/(m+1)^{1/d}))^j .
$$
A failure means a visit to the center or a traversal taking more than $n_0$ jumps. The empty center version uses the same occupied-set walk estimate. A lone incoming particle sleeps on reaching an empty site. With company it moves and the resident sleeps. Thus at most $m$ occupied sites can be used before stopping each trial. The trial order and the union over ranks are as in that proof. If the total count exceeds the stabilizable range, discard the experiment, at exponentially small unconditional cost.

For $j=\lceil\alpha_A b/4\rceil$ the number of subsets among at most $2\alpha_A b$ marked cubes is at most $(8e)^j$. Since $A/(m+1)^{1/d}\ge c A^{1/(2d)}$, a sufficiently large fixed $A$ absorbs this factor. With error (L6) we therefore have an unvisited site in the window. No estimate on traversals was conditioned on upper jump counts.

By Poisson domination the same window conclusion holds for the first $k$ additions. Indeed the longer batch has enough starts except at exponentially small cost, and its incoming arrows and starts include all of those for the shorter one. Take a cube of side a small dimensional multiple of $r$ within distance $r$ of any prescribed point, enlarging constants for bounded $r$. This proves (L1), also for a deterministic center.

## 4. Higher dimensions

From (H2)–(H3),
$$
               \mathbb E[U_k\mathbf1_{\{D_Y\le r\}}]\le C e^{Cr}
$$
for $r\ge1$. On the complementary event use Cauchy–Schwarz. The second moment is at most polynomial by [PC-12566, (S2)](https://github.com/JD-AI-Research-Labs/physics-commons-pc12566/blob/fadc216c6fafe13d5a60b861cb5ccc6320a5cd93/subcritical/cap.md) for the batch of $k+1$ particles. Take $r$ a sufficiently large constant times $\sqrt{\log(2N)}[\log\log(10N)]^{3/2}$. The complementary contribution is bounded by (L1), proving (L2).

For $0<\alpha<1$ split into the events $j-1<D_Y\le j$ with integers $1\le j\le L$ and include distance zero in the first. On each use Hölder, giving at most $(C e^{Cj})^\alpha\Pr(D_Y>j-1)^{1-\alpha}$ for $j\ge2$. The sum converges uniformly by (L1). The contribution for $D_Y>L$ is negligible by the polynomial moment bound. This proves the fractional moment assertion.

## 5. All moments on the cycle

Fix $Y=x$. Use an independent Poisson batch with density $q$ above the $t$ considered and below $\rho$, **plus one extra active at $x$**. With exponentially high probability the Poisson list contains the first $k$ starts. The law of this augmented batch relative to the Poisson one has density $b_x/q$, where $b_x$ is the start count at $x$. Its second moment is bounded uniformly. Thus Cauchy–Schwarz transfers (L5) and the untouched-window estimate of §3 with a change of constants. These are batch events on counts and stacks, independent of start order.

For $1\ll r\le L/4$, with error at most $C e^{-c r/\log^3(2+r)}$, there is an unvisited site on each side of $x$ within distance $r$, and all departure counts between them are at most $C r^2$. These bounds apply to the first $k$ starts plus the extra at $x$ by monotonicity. The final insertion cannot pass either untouched site. We obtain
$$
                   \Pr(U_k>C r^3)\le C e^{-c r/\log^3(2+r)}. \tag{L7}
$$

For the larger tail use the proof of [PC-12566, (S1)](https://github.com/JD-AI-Research-Labs/physics-commons-pc12566/blob/fadc216c6fafe13d5a60b861cb5ccc6320a5cd93/subcritical/cap.md) with $M=C_0 L^2$ in place of $N^5$. Indeed the number of full excursions reaching each specified point has mean at least $c C_0 L$, while at most $L$ walks can park. For large $C_0$ the binomial tail remains exponentially small in $L$. The punctured lower tail is at most $C e^{-cL}$ by [Forien, Theorem 2](https://arxiv.org/pdf/2502.02579) for the interval of length $L-1$ and the fixed subcritical gap. Hence the iteration (S2) yields
$$
                    \Pr(U_k\ge j C_0 L^3)\le e^{-cjL}
$$
for every integer $j\ge1$ and large $L$, taking $C_0$ integral. This is valid for the mixed state just after insertion. Combining with (L7), using $r=\lfloor L/4\rfloor$ to cover any fixed-factor gap between ranges, gives a uniform tail at most $C\exp(-c u^{1/3}/\log^3(2+u))$ at threshold $u\ge1$. This implies (L3). Any bounded set of smaller rings is covered by the fixed-volume geometric tail.
