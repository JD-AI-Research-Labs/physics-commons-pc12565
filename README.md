# A prescribed ARW insertion, its limiting law and sharp tails on the ring

**Quantitative strengthening for [Physics Commons PC-12565](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12565).** For symmetric nearest-neighbor activated random walk on the torus of side $L$ in dimension $d\ge1$, let $N=L^d$, $0<\lambda<\infty$ and $\rho=\zeta_c(d,\lambda)$. Active particles jump at rate one, sleep at rate $\lambda$ when alone and wake on active arrival. Add one active at a uniform site independently each time, starting from empty and stabilizing between additions. Let $U_k$ count jumps during the stabilization of addition $k+1$.

For $k/N$ in any compact subinterval of $(0,\rho)$ we obtain the following.

* **Uniform mean.** $\mathbb E U_k\le C$. In fact $U_k$ increases in stochastic order with $k$ at fixed volume.
* **Sharp tail on the ring.** For $d=1$, $u\ge1$ and all large $L$, the probability $\Pr(U_k\ge u)$ lies between $c\exp(-C[u^{1/3}+u/L^2])$ and $C\exp(-c[u^{1/3}+u/L^2])$. The analogous lower bound with exponent $u^{d/(d+2)}$ holds in every dimension and matches an upper bound for $u\ge C_0 L^{d+2}$.
* **Limit in all dimensions.** Using the localization theorem of the ARW-Critical collaboration we obtain a uniform stretched exponential tail and an expansion to any fixed order in $1/N$ for the entire law, including all polynomial moments. At density $s=k/N$ the leading term $P(s)$ is the law of a single insertion after stabilization of an infinite Poisson input of intensity $s$. The next term is $-sP''(s)/(2N)$.
* **Fluctuations of cumulative work.** For the full history from zero to any fixed subcritical density the centered total number of jumps, divided by $\sqrt N$, has a continuous Gaussian process limit. The [functional limit proof](work-clt.md) gives the covariance after fixing the addition numbers, convergence of joint moments and strict positivity of the covariance matrices at distinct positive densities.

[Titov, #7500](https://github.com/OpenRSI-Foundation/physics-commons/issues/7500) already proved the cumulative work bound of order $N$ up to any fixed subcritical density with high probability. We use that estimate. Averaging the cumulative work over all insertion indices would leave open the possibility of unusually expensive steps at a particular index.

## A guide to the proofs

For the uniform bound start with [monotonicity](monotone.md). For the large-deviation results see [sharp tails](tail-insertion.md), which uses the local estimates below. See [the expansion](expansion.md) for the limit, the rate in weighted total variation and the relation between the mean and the derivative of the Poisson odometer. The sections below also give a route to tightness and subpolynomial mean growth without invoking stochastic order of the terminal configuration or the localization theorem.

1. [Protection and time labels](delay.md). Section 1 states the cumulative input and constructs finite regions that absorb their imports. Section 2 gives the local supply of unvisited sites. Section 3 describes the random-index argument for means. The simpler estimates in Sections 3–5 precede the sharper results below.
2. [Tightness](harmonic.md). For any background of fewer than $N$ active particles the sum of expected next-insertion costs **restricted to sites left unvisited** is exactly $N/\lambda$, averaging over stabilization. A short forced path compares nearby insertion sites.
3. [The mean](mean.md). A small change of density and sleep rate allows independent flags to force quiet centers. A joint estimate controls adaptive arrivals even when the lightest surrounding shell is unknown. A positive fraction of the insertion times can then be hidden until the other work counts have been determined.
4. [Local estimates](local-insertion.md). We improve the joint tail for local peaks in Titov's argument and deduce the subpolynomial bound from the distance to the nearest unvisited site. In dimension one two unvisited sites confine the insertion.
5. [Infinite volume](infinite.md). For a translation-ergodic all-active input of mean below one which fixates almost surely, **given almost every final configuration**, the mean total number of jumps on adding one active particle is finite at every site. This assertion concerns a fresh addition to that configuration. It does not bound the average over the backgrounds.
6. [A sharp moment criterion](moments.md). Let $X$ be the initial pile size at a site, with i.i.d. all-active piles of mean below $\rho$. The expected number of jumps from the origin in infinite volume is finite exactly when
$$
                          \mathbb E X^{1+2/d}<\infty .
$$
The same condition characterizes bounded expected work per vertex on tori restricted to total mass below a fixed subcritical ceiling above the mean. The one-dimensional infinite-volume result is due to [Shmalo](https://doi.org/10.5281/zenodo.24363818). Our argument in arbitrary dimension uses the [power window and energy estimates on PC-12566](https://github.com/JD-AI-Research-Labs/physics-commons-pc12566/tree/fadc216c6fafe13d5a60b861cb5ccc6320a5cd93). The exponent is two in the plane and strictly below two in higher dimensions.
7. [Conditional localization](conditional-strong.md). For almost every i.i.d. initial configuration of finite subcritical mean, the jump count at a site during fixation and the entire jump count of a subsequent fresh addition there have a stretched exponential moment over the dynamics. The random prefactor depends on that initial configuration.
8. [All departure moments and the fresh mean](orders.md). The unconditional mean work of a fresh addition is finite exactly under the same condition as in item 6. For the $p$th moment of initial departures from one site, $p>0$, the required input moment is of order $\max(p,1+2p/d)$, with an extra logarithmic factor at equality of those two powers. We prove convergence from the mass-capped tori, including convergence to infinite expectations.
9. [Profile in a random background](profile.md) and [exact departure tails](extremes.md). For regularly varying input tails of index $-\alpha$, we obtain equivalents for the probability of more than $t$ initial departures at a site. In dimension at least three, $\alpha=d/(d-2)$ marks the transition between a macroscopic ball profile and the contribution of the unrestricted walk Green function. There is a slowly varying integral at equality. All cases, including finite-mean index one, have an explicit test identifying the responsible initial pile with conditional probability tending to one.

## Verification

These are proposed analytical results. See the [research record](log.md) for prior work, dependencies and checks. The optional [finite diagnostics](verify.py) use the Python standard library. Run the following in this directory and compare with [check.txt](check.txt).

~~~sh
python3 -IB -W error verify.py
~~~

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents performed the research, derivation, writing and checks. See [licensing](LICENSE.md).
