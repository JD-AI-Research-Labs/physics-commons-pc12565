# A one-step identity and tightness in every dimension

Use the notation of [the fixed-index estimate](delay.md). We improve the probabilistic bound to
$$
                         U_{\lfloor tN\rfloor}=O_{\mathbb P}(1)
                  \qquad(0<t<\rho)
$$
in every fixed dimension, uniformly on compact subintervals of subcritical densities. The argument combines a mean identity at unvisited sites with the existence of such a site near a uniformly chosen point. The identity itself holds for arbitrary deterministic all-active inputs of mass below $N$.

## 1. Comparing with a forced first jump

Write $P$ for the simple random walk matrix, $q=1/(1+\lambda)$ and $p=1-q$. For a stable placement $S$ let $T_x(S)$ be the expected total number of jumps on adding one active particle at $x$, including any jumps of other particles. For all-active input $\eta$ write $F(\eta)$ for its expected total jumps. These means are finite at fixed volume whenever the resulting mass is at most $N$. Indeed there is a bounded length sequence of positive probability from each state that moves excess particles to holes, then puts the remaining active particles to sleep. Finiteness of the state space gives a geometric tail on that scale.

Fix an all-active input $\eta$ of mass at most $N-1$. Write $S$ for its random stabilization and $H_x$ for the event that $x$ is unvisited, including no initial particle there. Let $f(x)=F(\eta+\delta_x)$. We claim
$$
         f(x)=1+Pf(x)-\lambda\,\mathbb E_\eta[\mathbf 1_{H_x} T_x(S)].
                                                                    \tag{H1}
$$
This uses the idea of deferring a marked particle in [Kuang's PC-12566 argument](https://github.com/fykuang02/PC-12566/blob/v1/README.md). Here the cost of the jump itself is essential.

Run $\eta$ until the first visit to $x$ or stabilization, whichever comes first. If initially occupied at $x$, use the empty prefix. With an extra active mark at $x$ the same prefix can be used, leaving the mark untouched. At a visit, the mark now has company, and its first jump can be made legally in a uniform direction. Sleep attempts before this jump are ineffective. The remaining process uses fresh instructions.

Compare with a rule making that jump even in the case of no visit. The expected work under this rule is **unconditionally** $1+Pf(x)$. Indeed one can sample the uniform destination $y$ independently before running the prefix. Apart from the one counted jump, the experiment runs the same prefix from $\eta$ and inserts an active particle at $y$ at its end. This has exactly the work law from $\eta+\delta_y$ by abelianness. In detail the prefix remains legal if this addition is advanced to the start, and performing the addition at the end gives the same state after the prefix, waking a sleeper if necessary. The extra jump can be sampled separately because the instructions after it are fresh. This comparison uses both outcomes of the prefix together.

Only on $H_x$ does the comparison change the conditional expected work. There the unmarked process has completed with $x$ vacant. The comparison costs an additional $1+P T_\cdot(S)(x)$ beyond the prefix. The ordinary addition costs
$$
                    T_x(S)=q\big(1+P T_\cdot(S)(x)\big).
$$
Their difference is $\lambda T_x(S)$, proving (H1). Summing over $x$ and using double stochasticity gives
$$
                  \sum_x\mathbb E_\eta[\mathbf 1_{H_x} T_x(S)]
                         =N/\lambda.                              \tag{H2}
$$

## 2. Passing from an unvisited site to a nearby site

For any two vertices with graph distance at most $r$,
$$
                     T_x(S)\ \ge\ (q/(2d))^r T_y(S).                \tag{H3}
$$
To verify this choose a shortest path from $x$ to $y$ and move the added particle along it, prescribing a jump in the required direction at every step. A marked particle can be selected to move with company. This event has probability at least $(q/(2d))^r$. Each prior sleeper on the route has been awakened and left in place, and the added active particle is now at $y$. Relative to adding directly at $y$, only some sleepers have been changed to active particles.

This change can only increase the work on common fresh stacks. In fact order local states as $0<\text{sleeping}<1<2<\cdots$. Any legal instruction in the smaller system is legal in the larger. If it is a sleep at one active particle, the larger system either does the same or keeps its larger pile. A jump leaves ordered counts behind and arrival preserves the order, including waking a sleeper. Thus replaying a legal stabilization of the smaller system gives a legal prefix of the larger one. The unused stacks after the prescribed path are independent and fresh, proving (H3).

## 3. A fixed insertion

Now take $k=\lfloor tN\rfloor$ independent uniform starts for the batch. The joint law of its terminal state and its unvisited set agrees with the sequential experiment through insertion $k$, by abelianness. In particular visits are determined by the starts and the incoming jumps. The next site $Y$ is independent and uniform, with fresh instructions. Conditional on $Y$ and the batch history, $U_k$ has mean $T_Y(S)$.

Let $D_Y$ be the distance to the nearest unvisited site, set to infinity if none exists. The empty-center construction $G_B^0$ of [§2 of the fixed-index estimate](delay.md) gives
$$
               \lim_{r\to\infty}\limsup_{L\to\infty}
                              \Pr(D_Y>r)=0 .                       \tag{H4}
$$
Indeed, for each fixed point pack disjoint test cubes of a fixed large side $R$ within distance $r$ of it. The protected empty centers for the longer Poisson batch remain unvisited by the first $k$ insertions, except for the exponentially unlikely shortage of starts. First choose $R$ large and then take enough test cubes. This argument bounds the probability for a deterministic point. Average the resulting bound over $Y$ independent of the first $k$ starts. There is no need to identify $Y$ with an extra point of the longer batch.

On $D_Y\le r$ bound $T_Y(S)$ using (H3) and sum over all unvisited sites within distance $r$. Equations (H2) and (H3) give, for $a>0$,
$$
 \Pr(U_k>a)
 \le \Pr(D_Y>r)
   + \frac{(2d/q)^r (2r+1)^d}{a\lambda}.
$$
For each fixed $r$ the second term vanishes as $a\to\infty$, uniformly in $L$. Now use (H4). This proves tightness in every dimension. It leaves open a uniform bound on the unconditioned mean.
