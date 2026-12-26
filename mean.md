# A square-root bound on the mean

In the setting of [the fixed-index estimate](delay.md), for $k=\lfloor tN\rfloor$ with $0<t<\rho$,
$$
                            \mathbb E U_k\le C\sqrt N .             \tag{A1}
$$
This strengthens the mean bound there. The ingredients are the independent time labels in §3 of that note, slack in the density and sleep rate, and the fact that a walk confined to a small occupied set rarely crosses a large cube. The constants are uniform on compact subintervals of subcritical densities.

## 1. Independent marks below a dominating process

Use the Poisson batch of mean $sN$ with $t<s<\zeta_c(d,\lambda)$. By [Taggi, Theorem 1.1](https://arxiv.org/abs/2003.00932) choose $0<\lambda'<\lambda$ and $s'>s$ with $s'<\zeta_c(d,\lambda')$. Use an upper batch with independent Poisson counts of mean $s'$ and sleep rate $\lambda'$. Except with stretched exponentially small probability it stabilizes in at most $C N$ jumps, by [the cumulative estimate](delay.md) used at an intermediate density between $s'$ and $\zeta_c(d,\lambda')$, and the Poisson upper tail.

Use identical jump directions in the two systems. Before jump number $j$ at a site use a bit indicating **absence** of sleep instructions between jumps $j-1$ and $j$, including the initial gap when $j=1$. These bits are independent Bernoulli variables of parameter $1/(1+\lambda)$, respectively $1/(1+\lambda')$ in the upper system. We couple each count and bit to be at most its upper counterpart. Thus every edge receives at most the upper number of jumps in the lower batch. Indeed with $n\ge1$ particles supplied at a site (starts plus arrivals) its response in jumps is $n-1$ plus bit $n$. The first $n-1$ departures can all occur with company by advancing arrivals. With zero supply the response is zero. This response increases with supply and bits, so induction on available jumps gives the comparison. Equivalently see [the jump response rule](https://github.com/JD-AI-Research-Labs/physics-commons-pc12566/blob/fadc216c6fafe13d5a60b861cb5ccc6320a5cd93/subcritical/cap.md).

For any selected coordinates of this coupling, we can generate an additional independent flag of fixed probability $\epsilon>0$ per coordinate, independent of **all** upper data including directions. A flag forces the lower value to zero. To see this, for an upper variable $X'$ and the prescribed lower law $X$, choose $\epsilon$ so
$$
             \Pr(X\ge i)\le(1-\epsilon)\Pr(X'\ge i)
                    \quad\text{for all integers }i\ge1.
$$
This holds for the two Bernoulli laws. For Poisson variables the ratio of upper-tail probabilities is largest at $i=1$, since the lower to upper point-mass ratio decreases. On an unflagged coordinate take the residual distribution with tails $\Pr(X\ge i)/(1-\epsilon)$ and use the same uniform quantile as for $X'$. On unselected coordinates use ordinary quantile coupling. Use independent randomness across coordinates. This gives the correct lower product law.

## 2. Many marked cubes with few imports

Use $b\ge c_d N/R^d$ disjoint cubes of radius $2R$ in maximum norm separated by at least one lattice layer. Here $R$ will be large and fixed. Call the cube a candidate if its center has exactly one lower start. With exponentially high probability there are at least $c b$ candidates, by independence and the binomial bound. Fix $A$ large, independently of $R$, and let $m=\lceil A R^{d-1}\rceil$ and $n_0=\lceil R(m+1)^{1/d}\rceil$. Call a cube marked if the following coordinates are all flagged:

* all start counts except at the center,
* all absence-of-sleep bits through rank $m n_0+2$ at every site of the cube.

The probability of this flag event is a constant $\alpha_R>0$. These marks are independent across cubes and independent of the upper data and candidate statuses. The lower center counts use no count flags.

For each cube consider integer radii $r=R,\ldots,2R$. Call a radius light if in the upper batch there are at most $m$ jumps from outside into the radius-$r$ cube. A jump is counted for at most one radius and one cube. Hence on the upper work bound at most $CN/(m R)$ cubes lack a light radius. Choose $A$ large enough to leave at least $c b/2$ candidates having a light radius. Conditional on the upper data and candidate statuses, the marks are still independent. Except with probability $\exp(-c'\alpha_R b)$, there are at least $c_1\alpha_R b$ marked candidates having a light radius and at most $2\alpha_R b$ marked candidates altogether, for a fixed $c_1>0$. All light radii have at most $m$ imports also in the lower system.

## 3. Preventing contact with the center

A bad marked candidate is one for which **some** radius $r\in[R,2R]$ has at most $m$ imports in the lower batch but the center receives a jump. Restrict to lower batches of total size at most $N$, which stabilize almost surely. This size restriction involves only the start counts. We show that the probability of at least $c_1\alpha_R b/2$ bad marked candidates among at most $2\alpha_R b$ marked candidates is exponentially small. Crucially, for this estimate we condition on starts, flags and sleep bits, **without** conditioning on upper work or light radii. All jump directions remain independent.

Fix any subset of $j$ marked candidates and one radius for each. Use a legal order that puts the lone central particles to sleep first. Each time a particle enters a specified inner cube, process it immediately until it parks, exits or hits the center. Stop this special rule in a cube upon a hit, when a traversal needs more than $n_0$ steps, or after $m$ imports. Call a hit or an overlong traversal a failure. Up to those events there is one sleeper on each occupied site in that cube between imports. An incoming particle at a previously empty site must sleep. At an occupied site it has company and jumps in a fresh uniform direction, leaving the resident there to sleep. To implement this at a departure, let the lone resident sleep before continuing the walk. The prescribed bits suffice even with repeated visits because at most $m n_0$ departures occur in the cube before the rule is released.

A walk on a fixed set of at most $m+1$ sites, killed on leaving, has tail at most
$$
                   C\exp(-c n/(m+1)^{2/d})
$$
for survival for $n$ steps. Indeed $\sup_z\Pr(X_l=z)\le C_d l^{-d/2}$ on the full lattice by the Fourier bound for simple random walk, obtained by integrating the absolute multiplier to power $l$ near its two maxima in modulus and bounding the remainder geometrically. At $l=\lceil C'_d (m+1)^{2/d}\rceil$ the chance to remain in the set is at most $1/2$. Iterate. The cubes embed in the full lattice for large $L$. Starting at the boundary, a path reaching the center must move distance at least $R$. By the preceding bound and the maximal bounded-increment inequality for the coordinates up to time $n_0$, the probability to hit the center before parking or exiting, **or** to take more than $n_0$ steps before one of these stops, is at most
$$
                e_R=C\exp(-c R/(m+1)^{1/d}).
$$
This is conditional on the entire history up to that arrival, with constants independent of the occupied set.

Every candidate that is bad at the specified radius must experience a failure among its first $m$ import trials. The special order does not change import counts or visits by abelianness.

The probability all $j$ cubes fail at the specified radii is at most $(m e_R)^j$. Indeed guess the rank of the failing import in each cube. Each of these prescribed trials, when reached, has conditional failure probability at most $e_R$. They occur successively since the cubes are separated and each trial is processed to its stopping point. Iteration over the successive prescribed trials costs $e_R^j$, even though their order is adaptive. If a prescribed trial never occurs, the joint event fails.

Take $j=\lceil c_1\alpha_R b/2\rceil$. Among at most $2\alpha_R b$ marked candidates there are at most $(4e/c_1)^j$ choices of the subset, and at most $(R+1)^j$ choices of radii. Since $A$ is fixed, $R/(m+1)^{1/d}\ge c_A R^{1/d}$. We can choose $R$ large enough that
$$
                  (4e/c_1)(R+1)m e_R<1/2 .
$$
This proves the claim. It does not condition on which of the radii will actually be light.

## 4. Mean work

It follows that, except with stretched exponentially small probability, at least $\kappa N$ centers each have just one lower start, an initial sleep instruction and no incoming jumps throughout the lower batch, for some $\kappa>0$. All these properties are determined before revealing times. The center times are immaterial to every other jump count and their own additions cost zero jumps. Indeed the full-batch absence of arrivals is valid in every order, so these centers can be ignored simultaneously.

Apply [the index randomization in §3](delay.md), using these centers as the unrevealed labels. For a revealed addition with label in the central interval its probability to have index $k+1$ is at most $C/\sqrt N$, conditionally on the revealed data. Weight by its work and sum. On the good data the batch work is at most $CN$, so this costs $O(\sqrt N)$. The event that there are too few centers or the specified time misses the interval has stretched exponentially small probability. Use the fixed-index cumulative second moment bound from [the mean estimate](delay.md) and Cauchy–Schwarz on these exceptions, continuing the independent uniform insertion list if the Poisson batch is short. This proves (A1).
