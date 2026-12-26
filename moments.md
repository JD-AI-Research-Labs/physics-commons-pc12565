# Exactly which i.i.d. piles give finite mean work?

For symmetric nearest-neighbor activated random walk on $\mathbb Z^d$ take i.i.d. nonnegative integer counts $X_x$, all active, of mean $\mu<\rho=\zeta_c(d,\lambda)$, $0<\lambda<\infty$. Write $u(0)$ for the number of jumps made from the origin. Put $p=1+2/d$. We obtain
$$
                  \mathbb E u(0)<\infty
                  \quad\Longleftrightarrow\quad
                  \mathbb E X_0^p<\infty . \tag{M1}
$$
This criterion also holds counting all instructions, including sleep attempts. In dimension one the required moment is the **third**, as already proved by [Yitzchak Shmalo](https://github.com/yspennstate/activated-random-walk-odometer-third-moment/tree/17468cf3563823d9128aaf31e4a45083626c2362), [DOI](https://doi.org/10.5281/zenodo.24363818). His lower bound also uses squared displacement, and his upper bound routes particles to a Bernoulli configuration. The line result refutes the tentative finite-variance criterion of [Johnson and Richey, p. 3](https://arxiv.org/pdf/2510.05514#page=3). For example take $\Pr(X_0=m)=c m^{-7/2}$ for $m\ge1$ and put the rest at zero. Choose $c>0$ small enough to have subcritical mean. The variance is finite and the expected odometer infinite. We include the line case for a unified proof. The extension to higher dimensions has a different moment and the upper bound here uses spreading and fractional storage on tori.

Here is the finite version on tori, also of interest for [PC-12565](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12565). Fix $\mu<s<\rho$ and let $E$ denote the event that the total input is at most $sN$, $N=L^d$. Count the total jumps $U$ on $E$ and take $U=0$ off $E$. Then
$$
     \sup_L N^{-1}\mathbb E U<\infty
       \quad\Longleftrightarrow\quad \mathbb E X_0^p<\infty . \tag{M2}
$$
Take $L\ge3$. The law of large numbers gives $\Pr(E)\to1$. Conditioning on $E$ thus has the same large-size criterion. Uniform loading up to a fixed subcritical density is covered by the Poisson example, as explained at the end. Constants can depend on the law, $s,d,\lambda$.

## 1. Necessity by displacement

First use a killed cube of side $L$. Label particles by their starts. The expected total number of jumps equals the expected sum of squared displacements at stabilization, with exiting particles counted at their exits. Indeed the conditional expected increase at each jump is one and the mean work is finite by the mean exit bound and finite mean input. One can stop at a deterministic jump cap and use dominated convergence since displacements are bounded by $C_dL$ and the particle count is integrable. The derivation is valid with a label chosen for the jump before observing its direction.

From a site in the middle half cube with $m$ particles, for $m_0\le m\le c L^d$ at least $m/2$ labels travel distance at least $c_d m^{1/d}$. Indeed a ball of that radius contains fewer than $m/2$ final slots for suitable constants, and exits are farther away. The killed counts are bounded by the infinite odometer. Divide by the cube volume and use translation invariance to obtain
$$
       \mathbb E u(0)\ge c'\mathbb E[X_0^p\mathbf1_{\{m_0\le X_0\le cL^d\}}].
$$
Let $L$ tend to infinity. For the finite implication from bounded mean work in (M2) to finite mean in (M1), restrict the torus to a fixed centered box embedded without wrapping and kill on exit from that box. Counts there are no larger on $E$. For any fixed cap the error from $E^c$ in the capped origin count tends to zero. Translation invariance of $E$ and the full experiment bounds the capped mean by $\liminf_L \mathbb E U/N$. Remove the cap and exhaust the lattice by monotone convergence, using [Rolla, §2](https://arxiv.org/pdf/1906.05037). This also shows that sufficiency for (M2) implies sufficiency for (M1).

The mean instruction count and mean jumps differ by the fixed factor $1+\lambda$. In a killed box use any adapted legal algorithm. Conditional on the decision to use an instruction at a specified site it is a jump with probability $1/(1+\lambda)$. Sum over steps and exhaust the lattice.

## 2. A deterministic sufficient bound

We use the torus estimates of [our PC-12566 analysis](https://github.com/JD-AI-Research-Labs/physics-commons-pc12566/blob/fadc216c6fafe13d5a60b861cb5ccc6320a5cd93/window.md) and its [energy proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc12566/blob/fadc216c6fafe13d5a60b861cb5ccc6320a5cd93/subcritical/energy.md). We give the changes for unbounded piles. Write $A=I-P$ for the torus walk Laplacian and $G$ for its inverse off constants, zero on constants. For mean-zero $b$ write $\|b\|_{-1}^2=\langle b,Gb\rangle$, with counting inner product. Choose $s<c_0<\rho$. For any deterministic active input $\eta$ of total at most $sN$ and any real $f$ of the same total with $0\le f\le c_0$,
$$
              \mathbb E_\eta U\le C\big(N+\|\eta-f\|_{-1}^2\big). \tag{M3}
$$

To verify this let $\tau$ be the final state, $u$ the vector of jump counts and $D=\langle u,Au\rangle$. Write $\tau=\eta-Au+M$ as in (S5) there. The martingale estimate $\mathbb E\|M\|_{-1}^2\le2\mathbb E U$ still holds. In bounding $D$, split off $f$ to obtain
$$
 D\le U+\sqrt D\,(\|\eta-f\|_{-1}+\|M\|_{-1}),\qquad
 \mathbb E D\le C(\mathbb E U+\|\eta-f\|_{-1}^2).
$$
The local proof of (S6) uses only the bound on total mass and that all particles are active initially, up to the estimate on $D$. In detail, at jump level $2^j$ use cubes of side $j^{12}$, advancing each possible import vector. If local variation is at most $2^j/4$, imports fill the cube before a fresh stationary stabilization, simultaneously over the possible vectors except with the stated $e^{-j^2}$ error. Piles present at the start can stay put during filling. Otherwise the variation error and the error of averaging against $\tau$ are bounded by $C j^{12(1+d/2)}2^{-j/2}\sqrt{DU}$ per level, using only $\tau\le1$. The upper truncation uses [the uniform polynomial tail (S2)](https://github.com/JD-AI-Research-Labs/physics-commons-pc12566/blob/fadc216c6fafe13d5a60b861cb5ccc6320a5cd93/subcritical/cap.md), valid also for piles and uniformly below $s$. Thus the right side of (S6) becomes
$$
        \epsilon\,\mathbb E U+C_\epsilon(N+\|\eta-f\|_{-1}^2).
$$
Indeed use the preceding bound on $\mathbb E D$ in Cauchy–Schwarz and choose the lower cutoff of the level sum sufficiently large. The last smoothing error $C_m\sqrt{ND}$ of (S3) is absorbed in precisely the same way, at cost $\epsilon\mathbb E U+C_{\epsilon,m}(N+\|\eta-f\|_{-1}^2)$. The initial smoothed energy is at most $\|\eta-f\|_{-1}^2$ by diagonalization. Taking $\epsilon$ small compared with $\rho-c_0$ gives (M3).

## 3. Spreading each pile once

Assume $\mathbb E X_0^p<\infty$. Fix a small constant $\beta>0$ to be chosen. On $E$ with any $X_x>\beta N$ use the uniform $O(N L^2)$ conditional mean bound [(6)](https://github.com/JD-AI-Research-Labs/physics-commons-pc12566/blob/fadc216c6fafe13d5a60b861cb5ccc6320a5cd93/window.md) for arbitrary placements at the fixed gap $\rho-s$. The probability of this event is at most
$$
                  N\Pr(X_0>\beta N)\le C_\beta N^{1-p}=C_\beta L^{-2}.
$$
Its contribution is therefore $O(N)$.

For the other case use independent truncated counts $Y_x=X_x\mathbf1_{\{X_x\le\beta N\}}$ and eventually restrict to $\sum_xY_x\le sN$. Nonnegative upper bounds for this truncated experiment, restricted to that event, include the required case. From each pile of size $m=Y_x>0$ send every particle on an independent walk of exactly
$$
                        \lceil (B m)^{2/d}\rceil
$$
jumps for a large fixed $B$. Force these jumps by acceptable topplings through any intervening sleeps. The resulting input $Z$ is all active with fresh unused stacks. Walks can be run one label at a time with all other particles held in place. A sleep instruction on the moving singleton can be ignored by immediately waking it for the next instruction. Least action bounds legal jumps by the work so far plus the legal stabilization of $Z$ on the same unused stacks. Indeed on a stabilizable finite history the jump-response comparison is local and does not require a sink. The expected preliminary cost is at most $C_B N\mathbb E Y_0^p$.

For every set $Q$ of $v$ vertices, let $z_x$ be the conditional mean number contributed to $Z(Q)$ by site $x$ given $Y_x$. These variables are independent across $x$. We claim that for any fixed $K>0$, by choosing $B$ large and $\beta$ small,
$$
            \mathbb E\left[(1+(Z(Q)/v)^2)
                    \mathbf1_{\{Z(Q)>c_0 v\}}\right]\le C_K v^{-K}. \tag{M4}
$$
Expectations here are unconditional for the truncated experiment.

The discrete walk at time $n\ge1$ has every atom bounded by $C_d(n^{-d/2}+1/N)$. In the Fourier sum use absolute values. The absolute multiplier is at most a Gaussian in the distance from the zero or all-$\pi$ point, by $1-\cos t\ge c t^2$ on $[-\pi,\pi]$ and the same bound after shifting by $\pi$. Summation gives the estimate also for even side lengths. Thus $z_x\le C_d(B^{-1}+\beta)v$. For $q=\min(p-1,1)>0$ we have
$$
       \sum_x\mathbb E z_x\le\mu v,\qquad
       \sum_x\mathbb E z_x^{1+q}\le v\mathbb E X_0^{1+q}.
$$
Indeed for a common fixed value $m$ of the pile size, summing its probability to land in $Q$ over starting sites gives $v$, and $z_x\le m$.

Take $\theta=A_0\log(v)/v$ with $A_0$ large. For $r\ge0$, $e^r\le1+r+C r^{1+q} e^r$. Conditional independence of the walk endpoints and then independence of the piles give
$$
 \log\mathbb E e^{\theta Z(Q)}
 \le (e^\theta-1)\mu v+
 C(e^\theta-1)^{1+q}v\mathbb E X_0^{1+q}
              \exp\big((e^\theta-1)C_d(B^{-1}+\beta)v\big).
$$
Choose $B,\beta$ so the exponential is at most $v^{q/2}$ for all sufficiently large $v$. The last term is $o(1)$. Choose $A_0$ first so $A_0(c_0-\mu)>K+2$. Exponential Markov then bounds $\Pr(Z(Q)/v>c_0+y)$ by $C v^{-K-2-A_0 y}$ for $y\ge0$, giving (M4) by integration. For bounded $v$ the same moment calculation at $\theta=1$ gives the needed uniform bound.

## 4. A bounded reference field

We now build a real comparison profile of low inverse-Laplacian cost. Recursively bisect the coordinate intervals of $[1,L]^d$ at integer midpoints, retaining singletons unchanged, until every block is a single site. At each depth the side lengths differ by at most one. A parent at scale $r=L/2^i\ge1$ has at most $2^d$ children, all with volumes comparable to $r^d$.

Starting at the leaves, store at most $c_0$ per site and leave the excess uniformly over the corresponding block as a separate residual. At a joining step collect the children's residuals, fill as much remaining storage as possible within the parent, and again leave any excess uniformly over the parent. Storage can be fractional. Fix an order for filling the vacant slots. By induction the residual total on $Q$ after its step is $(Z(Q)-c_0 |Q|)_+$. The current **profile** is storage plus residual. Initially at the leaves it equals $Z$. At the root on $\{\sum Y_x\le sN\}$ there is no residual, so the resulting profile $f$ meets (M3).

Let $b_r$ be the change of profile at a joining level. Its sum on each parent $Q$ is zero. On $Q$ it is zero unless at least one child $J$ exceeds its capacity. Also
$$
 \sum_{x\in Q} b_r(x)^2\le C_d\sum_{J\text{ child of }Q}
             |J|\big(1+(Z(J)/|J|)^2\big)\mathbf1_{\{Z(J)>c_0|J|\}} .
$$
Indeed the change of storage at a site is at most $c_0$, the old residual is constant on each child and the new one is bounded by the parent average of the old one. Child and parent volumes are comparable. By (M4),
$$
                  \mathbb E\sum_x b_r(x)^2\le C N r^{-d K}.
$$

For any test function $h$ subtract its parent averages when pairing with $b_r$. The interval Poincaré inequality in each coordinate and Cauchy–Schwarz give
$$
          |\langle b_r,h\rangle|\le C_d r\|b_r\|_2
                                      \langle h,Ah\rangle^{1/2}.
$$
Indeed in one interval length at most $2r$, write each pair difference as a telescoping sum, square, and average over one endpoint. Apply this bound coordinate by coordinate using that averaging is a contraction. By duality $\|b_r\|_{-1}\le C_d r\|b_r\|_2$. Taking $K>2/d$ and using the triangle inequality in mean square over the geometric scales gives
$$
 \left(\mathbb E\left\|\sum_r b_r\right\|_{-1}^2\right)^{1/2}
        \le C\sqrt N\sum_r r^{1-dK/2}\le C'\sqrt N .
$$
On the retained event the difference is exactly $f-Z$. Use (M3) conditionally on the spreading stage, and add its expected work and the exceptional large-pile cost. This proves (M2) and hence (M1).

Finally, for independent Poisson starts of mean $\mu$ and any $t<\mu<s<\rho$, the total lies in $[\lfloor tN\rfloor,sN]$ with probability tending to one. Given the total, the batch has the law of that many independent uniform additions. The cumulative jump count is nondecreasing in the number of additions. Therefore (M2) bounds the expected cumulative work through $\lfloor tN\rfloor$ by $C N$. This is an alternative derivation of the input (2) to [the fixed-index estimate](delay.md), using the linked estimates on PC-12566. None of those estimates requires (M1) or (M2).
