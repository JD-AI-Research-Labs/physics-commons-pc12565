# Tightness at a prescribed insertion and a moment criterion for piles

**Quantitative strengthening for [Physics Commons PC-12565](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12565).** For symmetric nearest-neighbor activated random walk on the torus of side $L$ in dimension $d\ge1$, let $N=L^d$, $0<\lambda<\infty$ and $\rho=\zeta_c(d,\lambda)$. Active particles jump at rate one, sleep at rate $\lambda$ when alone and wake on active arrival. Add one active at a uniform site independently each time, starting from empty and stabilizing between additions. Let $U_k$ count jumps during the stabilization of addition $k+1$.

For any compact subinterval $I\subset(0,\rho)$,
$$
  \lim_{A\to\infty}\limsup_{L\to\infty}
     \sup_{t\in I}\Pr(U_{\lfloor tN\rfloor}>A)=0,\qquad
  \sup_{t\in I}\mathbb E U_{\lfloor tN\rfloor}\le C_{I,\epsilon}N^\epsilon\quad (\epsilon>0).
$$
Thus the single-insertion cost is tight **without normalization**, even at a prescribed index. All positive moments of order below one are bounded uniformly. On the cycle even $\mathbb E\exp(c U_k^{1/4})$ is uniformly bounded. A uniform mean in higher dimensions is left open. [Titov, #7500](https://github.com/OpenRSI-Foundation/physics-commons/issues/7500) already proved the cumulative work bound of order $N$ up to any fixed subcritical density with high probability. We use that estimate. Averaging the cumulative work over all insertion indices would leave open the possibility of unusually expensive steps at a particular index.

## A guide to the proofs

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

## Verification

These are proposed analytical results. See the [research record](log.md) for prior work, dependencies and checks. The optional [finite diagnostics](verify.py) use the Python standard library. Run the following in this directory and compare with [check.txt](check.txt).

~~~sh
python3 -IB -W error verify.py
~~~

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents performed the research, derivation, writing and checks. See [licensing](LICENSE.md).
