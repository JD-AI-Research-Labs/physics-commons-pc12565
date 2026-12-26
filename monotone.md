# A uniform mean bound by terminal-state monotonicity

For the uniform torus drive of [the fixed-index estimate](delay.md), the single-insertion jump counts $U_j$ are stochastically nondecreasing in $j$, for $0\le j<N$. Consequently
$$
              \sup_{0\le j\le \lfloor tN\rfloor}\mathbb E U_j
                     \le C_{t,d,\lambda}\qquad (0<t<\rho).            \tag{T1}
$$
This strengthens both the tightness and mean bounds. It uses a different input, stochastic order of the **entire terminal configuration** for all-active starts.

## 1. Passing from killing to the closed torus

On a fixed torus kill the departing particle independently with probability $\epsilon>0$ on each jump. The resulting substochastic transition matrix has spectral radius $1-\epsilon$ and zero diagonal. The [ARW-Critical input monotonicity theorem](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/results/02-wired-limit/monotonicity.tex), Theorem 1.1, says that increasing the deterministic all-active count vector increases the terminal sleeper law in stochastic order for inclusion. We give a short derivation below.

Let $\epsilon\downarrow0$ with the volume fixed. For any starting mass at most $N$, the closed process stabilizes after a finite number of jumps almost surely. Under common randomness the two outcomes coincide unless a killing occurs before that stabilization. This has probability tending to zero by bounded convergence, so the order passes to the closed torus.

For any fixed list of starting sites, the terminal laws for successive prefixes are therefore ordered, since sequential additions with stabilization give the all-active batch law. Average over the list of independent uniform sites. Given the terminal sleeper set, add a fresh independent uniform active particle. On common fresh stacks the resulting jump count is increasing in the sleeper set. Indeed order local states as $0<\text{sleeping}<1<2<\cdots$. Each legal instruction of the smaller system remains legal and preserves that order. Replay its complete stabilization in the larger system. This proves the asserted stochastic monotonicity of $U_j$. Only the laws at successive indices are compared.

Now fix $t<s<\rho$. The cumulative mean bound in [equation (2)](delay.md), used through $\lfloor sN\rfloor$ additions, gives
$$
   (\lfloor sN\rfloor-\lfloor tN\rfloor)\,\mathbb E U_{\lfloor tN\rfloor}
               \le \mathbb E\sum_{j<\lfloor sN\rfloor} U_j\le C_s N .
$$
This proves (T1), increasing the constant for finitely many small sizes.

## 2. A direct derivation of the killed input comparison

For completeness we derive the needed part of the cited theorem, following its site-exclusion recursion in §§2–3. One can identify the exclusion operator directly by looking at the last solitary decision. Work on the finite killed graph of §1, write $P$ for the substochastic matrix and put $p=\lambda/(1+\lambda)$. Operators act on measures on stable configurations. Let $A_i$ add an active at $i$ and stabilize, and $B_i$ first jump from $i$ and then add at the destination, doing nothing on killing. Put $B_i=\sum_j P_{ij}A_j+(1-\sum_jP_{ij})I$. Write $R_i$ for putting a sleeper at an empty $i$.

Let $B_i^{\bar i}$ on the graph without $i$ use the same first jump from $i$, but discard outcomes that subsequently hit $i$, retaining the usual killings elsewhere. For the two unnormalized slices of a measure $\mu$ at $i$, set
$$
        q_i\mu=\mu_i^0-\frac{1-p}{p}B_i^{\bar i}\mu_i^1,
       \qquad Q_i\mu=q_i\mu\text{ embedded with }i\text{ empty}.
$$
For an all-active input, $Q_i$ applied to its output law retains precisely the unnormalized outcomes never visiting $i$. To see this, defer trials at $i$ until all other sites are stable. If at least one particle visits $i$, repeat this schedule after every departure there. Termination on trajectories visiting $i$ must be decided at a stage with exactly one active there. Sleep, of probability $p$, leaves a sleeper at $i$. A jump, of probability $1-p$, ends the process with $i$ empty precisely if there is no return, in which case the exterior output kernel is $B_i^{\bar i}$. The two terminal contributions cancel in $q_i$, summed over all solitary stages. The same cancellation holds if trajectories hitting a second designated site are discarded, by using the corresponding discard rule in the kernel.

The all-active output laws span the vector space of signed measures. Indeed their span contains the empty configuration and is preserved by $A_i$ and $B_i$. On a point mass with $i$ vacant, $p R_i=A_i-(1-p)B_i$ by the first trial. Induction gives every stable point mass. Consequently discarding visits to two sites successively in either order gives the same linear map, by testing on all-active outputs. Here each subsequent exclusion is computed in the reduced graph, discarding hits of earlier excluded sites.

Consider the cone of measures $\mu\ge0$ with $Q_i\mu\ge0$ for every $i$. It contains the all-active output laws. On this cone $0\le Q_i\mu\le\mu$ and $Q_iQ_j\mu\le Q_i\mu$. For the latter, equality holds for $i=j$. For $i\ne j$, applying $Q_i$ to $Q_j\mu$ subtracts a nonnegative term. Dropping outcomes visiting $j$ in this subtraction only increases the result, giving the two-site exclusion with both sites embedded empty. Computing that exclusion in the other order gives at most $Q_i\mu$ by the same subtraction formula. Thus $M_i=I-pQ_i$ preserves the cone and does not increase mass there.

Finally,
$$
 (A_i-I)\mu=p(R_i-I)Q_i\mu+\sum_jP_{ij}(A_j-I)M_i\mu .
$$
Indeed on an all-active input, defer the added particle until the first visit to $i$ by the original batch or until that batch stabilizes. In the first case it has company and must jump. In the second it sleeps with probability $p$ instead of jumping. The always-jump comparison is $B_i\mu$ by delaying insertion at the destination. The correction is $p(R_i-B_i)Q_i\mu$, giving the display by linearity and the spanning property. Against a bounded increasing test the first term is nonnegative. Iterate the identity along the killed walk. All intermediate measures remain in the cone, and the remainder is bounded in absolute value by twice the test supremum times the initial mass times $(1-\epsilon)^n$ after $n$ iterations. This proves input monotonicity.
