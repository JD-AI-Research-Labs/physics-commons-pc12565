# Conditional stretched-exponential localization for integrable inputs

Let $X=(X_i)$ have i.i.d. nonnegative integer entries of mean $\mu<\rho$ on $\mathbb Z^d$, all active, and condition on the **entire input**. Write $\mathbb E_X,\Pr_X$ for expectation and probability over the instructions given $X$. The sleep rate is positive and finite. Take any fixed $o\in\mathbb Z^d$, and let $u(o)$ be its total departures at fixation, $u_R(o)$ the counterpart using the same stacks in the closed maximum-norm ball $B_R(o)$ with killing. After fixation add one active at $o$ and stabilize with fresh instructions. Write $T$ for the total jumps of this addition and $D$ for its range, measured as the greatest maximum-norm distance reached from $o$.

Fix any exponent
$$
      0<\xi<\frac{d}{d+1+(d+2)(d+5)}.
$$
Almost surely in $X$, for every $p>0$ and integer $R\ge1$,
$$
 \begin{split}
 \mathbb E_X|u(o)-u_R(o)|^p+\Pr_X(D>R)
                  &\le C_{X,p}\exp(-c_p R^\xi),\\
 \mathbb E_X\exp\!\left(c\,(u(o)+T)^{\xi/(d+2)}\right)&<\infty .
 \end{split}                                                       \tag{Q1}
$$
This holds simultaneously at all lattice centers by countability. The expectation for $T$ includes the randomness of the frozen configuration. The constants $c,c_p>0$ are deterministic. Neither the random prefactors nor the conditional moments need be integrable over $X$. For example, $u(o)\ge(X_o-1)_+$ already precludes some unconditional moments. At $\mu=0$ the conclusions are immediate by geometric killing of the one walker, so take $\mu>0$.

We use the finite cone representation in [ARW-Critical, §5](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/results/07-subcritical-behavior/localization.tex) and the [weighted walk estimate (B5) from PC-11499](https://github.com/JD-AI-Research-Labs/physics-commons-pc11499/blob/cb04ef7636875438912a7bffd08800ef845bca41/var/transport.md). The [simultaneous input estimate (I4)](https://github.com/JD-AI-Research-Labs/physics-commons-pc11499/blob/cb04ef7636875438912a7bffd08800ef845bca41/var/alpha.md) there controls the volume fraction of bad points in large balls. Here we strengthen this to an estimate along **every crossing path**, with no regular variation assumption.

## 1. Good sites and the weighted walk

Translate $o$ to zero and abbreviate $B_s=B_s(o)$. Fix any deterministic subinput $b\le X$ in a finite killed cube $B_H$, and add one active at $i$ to its terminal law. In the cited finite representation let $Z_n$ be simple walk from $i$, $\tau$ its exit time and $w_0=1$, $w_n$ the decreasing masses. The sitewise expected gains in occupation and expected jump counts in this additional stabilization are respectively
$$
 \mathbb E_i\sum_{n<\tau}\mathbf1_{\{Z_n=y\}}(w_n-w_{n+1}),
 \qquad
 \mathbb E_i\sum_{n<\tau}\mathbf1_{\{Z_n=y\}}w_{n+1}.              \tag{Q2}
$$
The second identity follows also by balancing the first one with the input and solving the killed walk equation. The expected number lost to the sink is $\mathbb E_i w_\tau$. The walk expectation here uses the actual terminal **law** for this deterministic start. The chain of measures along the walk is dominated entrywise by that law.

For fixed large $A$ and small $\delta>0$, say there is a defect at place $z$ and dyadic size $t$ if some lattice cube $Q$ of side at least $t/A$ inside $B_{At}(z)$ has
$$
                     X(Q)>(\mu+\delta)|Q|.
$$
Call $z$ good at base scale $r$ if there is no defect there at any dyadic size $t\ge r$. Use the full input, so all restrictions $b$ inherit goodness. Take $A,\delta$ as in §3 of the cited transport proof, so absence of the defects implies its §1 condition. Indeed one takes $A$ large enough to include the offsets of the fixed finite number of test cubes in that condition, and $\delta$ from [(A1)](https://github.com/JD-AI-Research-Labs/physics-commons-pc11499/blob/cb04ef7636875438912a7bffd08800ef845bca41/var/averages.md).

Write $\widetilde w_n=w_n\mathbf1_{\{n<\tau\}}$, with value zero also after exit. For any large dyadic $r$ set
$$
     L=r^{d+2},\qquad h=2d L^2+2,\qquad a=\exp(-c_0 r^d).
$$
By (B5), conditionally at a walk stopping time $n$ at a good site,
$$
 \mathbb E_i[(\widetilde w_{n+h}-a)_+\mid\mathcal F_n]
            \le (1-c L^{-d-3})(\widetilde w_n-a)_+.                \tag{Q3}
$$
This local estimate uses no comparison of the host size with $r$. In (B4)–(B5) only the marked cubes and the radius $L$ matter. If that neighborhood reaches outside the host, a point outside it can be used as the killing target. We keep running the unrestricted walk after departure from the host, with the displayed excess set to zero.

## 2. Simultaneous crossing estimates

Set $q_t=\mathbb E[(X_o\wedge t^d)^3]/t^{2d}$. Then $\sum_t q_t<\infty$ over dyadic sizes, by summing geometrically before expectation, splitting at $t^d=X_o$. For any fixed $A'<\infty$ the probability of a defect of size $t$ anywhere in $B_{A't}(x)$ is at most $C_{A'}q_t$. This is the grid estimate of §3 of the transport proof with enlarged enclosing cube. In particular almost surely $X(B_s)\le C s^d$ for all sufficiently large $s$, with deterministic $C$, by applying this estimate at dyadic sizes and interpolating.

Take a large fixed dyadic $K$, let $m=\lfloor K/(100(A+3))\rfloor\ge3$, and set $\beta=\log_K(m-1)$. Fix a dyadic $r$ for the moment. For $u_j=rK^j$, $j\ge0$, call a point good to level $j$ if there are no defects of sizes $r\le t\le u_j$ there. Let $E_j(x)$ be the event that some finite nearest-neighbor path inside $B_{2u_j}(x)$ from $B_{u_j}(x)$ to distance $2u_j$ from $x$ has **fewer** than $(m-1)^j$ visits to points good to level $j$. Count visits in time order, allowing repetitions. The event uses only $X$ in $B_{(A+2)u_j}(x)$. Its probability $p_j$ satisfies
$$
      p_0\le C q_r,\qquad
      p_j\le C_K q_{u_j}+C_K p_{j-1}^2\quad (j\ge1).              \tag{Q4}
$$
For the first bound a single defect of size $r$ somewhere in $B_{2r}(x)$ is necessary. For the recursion, any defect anywhere in $B_{2u_j}(x)$ at any size $u_{j-1}<t\le u_j$ costs at most $C_K q_{u_j}$ in all, since $q_t\le K^{2d}q_{u_j}$. Otherwise both levels of goodness agree throughout that ball.

Put $v=u_{j-1}$. On a crossing path take the first hits of the $m$ radii
$$
                u_j+\lfloor l u_j/(m+1)\rfloor,\quad 1\le l\le m.
$$
Consecutive radii and both endpoint gaps exceed $10(A+3)v$. At each hit choose a center $y$ on the grid $x+v\mathbb Z^d$ at distance at most $v$ from the hit. Follow the path from that hit to its first distance $2v$ from $y$, which it must reach before the next radial target or the final endpoint. These $m$ subpaths have disjoint time intervals. The balls $B_{(A+2)v}(y)$ of their centers are pairwise disjoint by radial separation. If $E_j(x)$ occurs, on a witnessing path at least two of the subpaths must violate the lower-level visit bound, since $m-1$ successful ones suffice. Sum over the at most $C_K$ possible pairs of deterministic centers with disjoint balls, using independence of their $E_{j-1}$ events. This proves (Q4).

For all large enough $r$ the recursion implies
$$
                  p_j\le C_K\sum_{l=0}^j 2^{-l} q_{u_j/K^l}.       \tag{Q5}
$$
Indeed, after increasing $C_K$ to cover the base case, the right side is at most $1/(2C_K)$ by tail summability. Induct using $C_K p_{j-1}^2\le p_{j-1}/2$.

Now put $b_*=(d+2)(d+5)$. Choose $K$ so large, and then $0<\gamma<1$, that
$$
              \min\{\gamma d,\ \beta(1-\gamma)-b_*\gamma\}>\xi .
$$
This is possible since $\beta\to1$ and one can use $\gamma=\beta/(d+b_*+\beta)$. For every dyadic $S$ take
$$
         j=\lfloor (1-\gamma)\log_K S\rfloor,\qquad
         r=S/K^j\in[S^\gamma,K S^\gamma).
$$
Thus $u_j=S$. The bound (Q5) is summable over these $S$, because at fixed $l$ all included $S/K^l$ are distinct dyadic sizes. Moreover, by the grid estimate, almost surely for all large dyadic $t$ there is no defect of size $t$ anywhere in $B_{2t}$. This covers all sizes $t>S$ for every point of $B_{2S}$. Hence almost surely in $X$, for every sufficiently large dyadic $S$ every crossing from $B_S$ to radius $2S$ in $B_{2S}$ visits sites good at base scale $r$ at least
$$
                    (m-1)^j\ge c_K S^{\beta(1-\gamma)}             \tag{Q6}
$$
times. Reversal gives the same conclusion for crossings inwards.

## 3. Crossing with weight

Fix such an $X$ and a large dyadic $S$ with $2S\le H$. Let $\sigma$ be the first hit of radius $2S$ from a start in $B_S$, or the first hit of $B_S$ from a start at distance at least $2S$. In either direction,
$$
                     \mathbb E_i[w_\sigma\,;\,\sigma<\tau]
                                      \le C e^{-c S^\xi}.           \tag{Q7}
$$
In the inward case, a successful path includes a crossing after its last visit to radius $2S$ before $\sigma$. We use this only to count visits and never condition on a last visit.

On the unrestricted walk test (Q3) at the first good point in $B_{2S}$ and thereafter at the first such point at least $h$ steps after the previous test start. Use $r$ from (Q6). On $\sigma<\tau$ at least $M=\lfloor(m-1)^j/h\rfloor-1$ tests have completed by $\sigma$, since one test accounts for at most $h$ good visits before the next start. At the end of test $M$ the expected excess, set to zero if fewer tests occur, is at most $(1-c L^{-d-3})^M$. Indeed at each stopping time use (Q3) on finite starts, and between tests the excess can only decrease. The excess at $\sigma$ on successful paths, set to zero on all others, is bounded by the excess at that test end with the stated convention. Thus the left side of (Q7) is at most
$$
          a+\exp(-cM L^{-d-3})
             \le \exp(-c S^{\gamma d})
                   +\exp(-c S^{\beta(1-\gamma)-b_*\gamma}).
$$
This proves (Q7) uniformly over all deterministic subinputs, host sizes and starting points in the indicated ranges.

## 4. A single addition

First add at zero in $B_H$. By (Q2), expected work from departure sites at distance at least $R$ is at most $C_X e^{-cR^\xi}$ uniformly in $H$. To see this partition the **time axis** by the successive first hits of $s,2s,4s,\ldots$, stopping also at exit, starting at the largest dyadic $s\le R$. Every relevant visit occurs in one of these time blocks, including returns to smaller radii. Each block at radius $l\le H$ costs at most $C l^2$ times the expected weight at entrance by decrease of the weights and the walk exit-time bound. Apply (Q7) with $S=l/2$ for large $l$ and sum the dyadic series, decreasing $c$.

For the conditional infinite law take killed cubes increasing to the lattice. For almost every input the finite terminal configurations tend locally almost surely to the infinite one by fixation. Couple the fresh additions using common independent instructions. By [the conditional finiteness argument (I1)](infinite.md) the infinite addition has finite work almost surely, also under $\Pr_X$ for almost every $X$. Thus its realized finite legal history agrees eventually with the coupled additions in the large cubes. Fatou transfers the preceding expected exterior bound. To reach distance greater than $R$ requires a departure from distance at least $R$, proving the range estimate in (Q1).

We record also a uniform killed-work bound. For at most $C_0 R^d$ particles, active or sleeping, the total jumps $U$ in $B_R$ with killing are bounded in distribution by the sum of that many independent walk exit times, by assigning each particle a walk and continuing unused steps to exit. Individual exit times divided by $R^2$ have a uniformly bounded exponential moment of some positive order, by iterating the uniform mean bound and Markov's inequality. Thus for constants depending on $C_0$,
$$
           \Pr(U>C_1 R^{d+2})\le C e^{-c R^d},\qquad
           \mathbb E U^p\le C_p R^{(d+2)p}\quad(p>0).              \tag{Q8}
$$
On $D\le R$ the fresh work equals that in $B_R$ with killing and the given stable background restricted there. Apply (Q8) to that finite experiment before restricting the event, using at most $|B_R|+1$ particles. Together with the range estimate this gives $\Pr_X(T>C_1 R^{d+2})\le C_X e^{-cR^\xi}$.

## 5. The initial jump count

Compare the nested hosts $B_R,B_{2R}$ on common stacks. Temporarily retain only starts in $B_{R/4}$. In $B_R$ the probability of any exit of this smaller batch is at most $C_X e^{-cR^\xi}$. Indeed add its particles successively. Every intermediate batch is a deterministic subinput, and by (Q7) each expected loss in (Q2) is exponentially small in $R^\xi$, since exit requires a hit of distance $2S$ with $R/4\le S\le R/2$ dyadic. Sum over the $O_X(R^d)$ starts, reducing $c$. With no exit the two small-batch stabilizations agree.

Now restore the other starts in $B_{2R}$. For each, the expected additional jumps from zero are at most $C R^2$ times the expected weight at its walk's first hit of zero, by (Q2) and the mean remaining lifetime bound. By (Q7) with a dyadic $R/16\le S\le R/8$ and summation, the expected cumulative increase at zero is at most $C_X e^{-cR^\xi}$. Abelianness identifies the increase with the nonnegative jump difference on the original stacks. Restoring starts in $B_R$ can only reduce the comparison gap. Therefore
$$
                 \Pr_X(u_{2R}(o)>u_R(o))\le C_X e^{-c R^\xi}.
$$
Sum over successive doublings and use fixation to obtain the same bound for $\Pr_X(u(o)>u_R(o))$ with adjusted constants.

Almost surely in $X$, eventually $X(B_R)\le C_0 R^d$ with deterministic $C_0$. Apply (Q8) at those radii and absorb the exceptional finite set into the prefactor. This gives $\Pr_X(u(o)>C_1 R^{d+2})\le C_X e^{-c R^\xi}$. Together with the corresponding bound for $T$ this proves the second line of (Q1) by tail integration. The first line now follows by Cauchy–Schwarz on the discrepancy event, since the nonnegative difference is bounded by $u(o)$.
