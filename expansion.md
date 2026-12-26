# A limiting law and its finite-size corrections

Fix a compact interval $I\subset(0,\rho)$. For integer $k$ use the **actual** density $s=k/N\in I$. The insertion site may be fixed at the origin by translation invariance. Write $P_{N,k}$ for the law of the total additional jumps. Start independently on $\mathbb Z^d$ with Poisson counts of mean $s$ and stabilize. Let $P(s)$ denote the law of the total jumps after a subsequent active addition at zero using fresh stacks.

For any $b\ge0$ use the weighted total variation norm $\|\nu\|_b=\sum_{m\ge0}(1+m)^b|\nu(m)|$. Then $P(s)$ is smooth as a function taking values in each such norm and for every fixed integer $h\ge0$,
$$
 P_{N,k}=\sum_{a=0}^h N^{-a}D_a(s,\partial_s)P(s)
                    +O_{I,b,h}(N^{-h-1}) .                       \tag{E1}
$$
The operators have polynomial symbols
$$
 \sum_{a\ge0}y^aD_a(s,z)=
      \exp\left(s\sum_{j\ge2}\frac{(-1)^{j-1}}{j}y^{j-1}z^j\right).
$$
Differentiate just $P$, keeping the coefficients outside. In particular
$$
 P_{N,k}=P(s)-\frac{s}{2N}P''(s)
     +\frac1{N^2}\left(\frac{s}{3}P'''(s)
                        +\frac{s^2}{8}P^{(4)}(s)\right)+O(N^{-3}).
$$
For $k=\lfloor tN\rfloor$ the first correction around $t$ is $-N^{-1}(\{tN\}P'(t)+tP''(t)/2)$. This identifies all limiting moments and gives total variation convergence at rate $O(1/N)$. We also obtain a stretched exponential tail uniform in $N,k$ and
$$
               \sum_m mP(s)(m)=\frac{d}{ds}\mathbb E_s u(0),       \tag{E2}
$$
where $u$ counts departures in the initial stabilization.

## 1. Localization input

This extension relies on the [ARW-Critical manuscript on subcritical odometers](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/results/07-subcritical-behavior/localization.tex), specifically the main theorem, the first assertion of the spread theorem in §4 and the argument in §6. The earlier [tightness](harmonic.md) and [ring estimates](tail-insertion.md) do not use that manuscript.

Let $B_r(x)$ have maximum-norm radius $r$, let $B_r=B_r(0)$ and let $u_{r,x}$ denote the killed count at $x$ from $B_r(x)$ on the same stacks. The quoted input is
$$
   \Pr_s(u_{r,x}\ne u(x))\le C e^{-c r^\beta},\qquad
   \Pr_s(u(x)>m)\le C e^{-c\sqrt m} .                            \tag{E3}
$$
One may decrease $\beta$ to be at most one. These bounds are uniform on $I$. Indeed use a fixed larger subcritical density in the tail bound and the exit-confinement bound of §4 by domination. For the first estimate the response proposition in §6 allows arbitrary site intensities below that fixed density. Its proof of localization integrates this bound over intensities between zero and $s$ in an annulus and uses only the aforementioned tail and confinement bounds to remove the empty exterior. The dyadic sum is uniform. Integer counts turn the mean approximation into the claimed probability.

Both (E3) estimates hold with an extra active particle at the origin, writing a superscript $+$ for that input. Its density relative to the original experiment is $X_0/s$, with $X_0$ the original number of starts at zero. Use Cauchy–Schwarz and $\inf I>0$.

## 2. A local observable

On the infinite lattice set
$$
          T=\sum_x(u^+(x)-u(x)),\qquad
          T_r=\sum_{x\in B_r}(u^+_{r,x}-u_{r,x}).
$$
The differences are nonnegative by common stacks. For $x\ne0$, a radius strictly less than $\|x\|_\infty$ makes the two local counts identical. By (E3) the probability of a positive difference at $x$ is at most $C e^{-c\|x\|_\infty^\beta}$. In particular $T$ is finite almost surely, and
$$
   \Pr_s(T\ne T_r)\le C e^{-c r^\beta},\qquad
   \Pr_s(T>C r^{d+2})\le C e^{-c r^\beta}.                         \tag{E4}
$$
Use (E3) inside $B_r$, sum over the exterior, and for the second bound cap every interior count by $r^2$. The same type of tail applies uniformly to $T_r$ at thresholds $C l^{d+2}$, $l\ge1$. For $l\le r$ use (E4) and for $l>r$ use domination of each killed count by the corresponding full count. All polynomial factors in the radius are absorbed by changing the constants.

The law of $T$ is $P(s)$. Indeed stabilize in growing killed boxes with and without the extra particle. The local jump differences converge almost surely since both base and augmented counts stabilize locally. By abelianness the difference field has the law of departures from a fresh addition to the killed terminal placement. These placements eventually agree with the infinite placement on every fixed finite set. For the fresh addition, couple the killed placements with their limit and use common independent new stacks. The infinite addition has finite work almost surely by [I1](infinite.md). Once the box includes the finite legal history and all states at its visited sites agree, this same addition stops identically in the box. Therefore every finite-dimensional marginal of the difference field agrees with the fresh-addition law, which identifies the full law.

## 3. Patching the torus

A finite-volume issue is that the torus has no boundary at which to kill. For $L$ large take $l=\lfloor L/16\rfloor$. On the torus compute at each $x$ its own killed central value from $B_l(x)$, for both inputs. Except with probability $C e^{-c L^\beta}$, these two vectors are the true torus odometers. We detail the assertion.

Every event on a window of at most a fixed fraction $\kappa<1$ of the sites has probability under $k$ uniform starts at most $C_{I,\kappa}$ times its probability under i.i.d. Poisson starts of intensity $s$. Indeed conditioning on the total $k$ costs a factor at most
$$
 \frac{\max_j\Pr(\operatorname{Pois}(s(N-v))=j)}
          {\Pr(\operatorname{Pois}(sN)=k)}
$$
on a window of size $v$, bounded by Stirling's estimates. The stacks are unaffected. A deterministic extra at the origin may be added after this comparison.

At each $x$ compare the local count there and at all neighbors with the counts in the common larger window $B_{2l}(x)$. Under the Poisson law one can extend this latter window to an independent infinite input. Each comparison fails with probability at most $C e^{-c l^\beta}$ by (E3), using domain monotonicity for the noncentered window. The same holds for the augmented law, since the mark has a unique lift in the window if present and can be omitted otherwise. Apply the preceding fraction bound and a union over sites.

On agreement the patched field satisfies the jump-response equation at every vertex because the common larger stabilization satisfies it there. A finite solution bounds legal torus jumps by the first-exceedance principle. Conversely every killed central count is at most the true count by replay. This proves equality, for each input. Notice that equality of edge counts from a neighbor follows from equality of its departure count by using its common arrow prefix.

For $1\le r\le l$ use the torus version of $T_r$, involving only $B_{2r}$. On the patch event compare at $x\in B_r$ with the smaller window of radius $r$. Outside $B_r$ and within distance $l$ use a window of radius $\lfloor\|x\|_\infty/2\rfloor$ omitting the mark. Beyond $l$ the central values already agree. Exactly the same estimates as in (E4), using the window fraction comparison, give
$$
 \Pr(U_k\ne T_r)\le C e^{-c r^\beta},\qquad
 \Pr(U_k>C r^{d+2})\le C e^{-c r^\beta}.                         \tag{E5}
$$
Here we use the batch representation of $U_k$ as the total increment of counts. The small radii involving a zero-radius window are covered by increasing constants. For larger thresholds take $r=l$ until reaching the fixed multiple of $L^{d+2}$ required by [(R4)](tail-insertion.md), then use (R4). We obtain a uniform bound $C\exp(-c m^{\beta/(d+2)})$ on the tail at $m$. Finitely many small tori are covered by the fixed-volume geometric tail. Local $T_r$ has the same moment bounds under the torus law as under Poisson up to the window fraction constant.

## 4. Smoothness

Write $P_r(s)$ for the Poisson law of $T_r$. In a finite window of $v$ vertices, differentiation of a Poisson expectation $j$ times multiplies the integrand by
$$
              H_j(s,n,v)=e^{vs}s^{-n}\partial_s^j(e^{-vs}s^n),
$$
where $n$ counts all points in the window. This has polynomial growth in $n,v$ uniformly on compact density intervals. Finite killed counts have all moments at fixed intensity, also at nearby larger intensities, which justifies these differentiations. Take $B_{2r+2}$ as common window for $T_r,T_{r+1}$. In the norm of order $b$ the derivative of their law difference is bounded by the expectation of
$$
     |H_j|\big((1+T_r)^b+(1+T_{r+1})^b\big)\mathbf1_{\{T_r\ne T_{r+1}\}} .
$$
Hölder, Poisson moments and (E4) bound this by $C_{j,b}e^{-c_{j,b}r^\beta}$. Summing the consecutive differences gives smooth convergence, with stretched-exponential error for each fixed derivative. The argument works on any compact interval in $(0,\rho)$.

The same applies to the mean of $u_{r,0}$. Its derivative is the sum over $x\in B_r$ of the expected extra jumps at zero after adding at $x$, by differentiating the finite product of Poisson laws. Replacing the two counts by the corresponding infinite ones costs at most $C e^{-c r^\beta}$ per site by (E3), the size bias and Hölder. By translation invariance the sum in the limit is $\mathbb E_s T$, since the missing tail is summable as in (E4). This proves (E2).

## 5. From a Poisson count to a fixed number of starts

Set $r=\lceil(\log N)^{2/\beta}\rceil$, $v=|B_{2r}|$. All localization errors in §§2–4 are smaller than any inverse power of $N$, including in each weighted law norm by the moment bounds and Cauchy–Schwarz. This leaves a window of polylogarithmic volume. Given the number $n$ of starts there, the local data have identical laws under the two experiments. Only the mixing probabilities change from $\operatorname{Pois}(vs)$ to $\operatorname{Bin}(k,v/N)$.

For clarity fix $v,n,s$ temporarily and put $y=1/N$. The probability ratio at count $n$ is
$$
 R_n(y)=e^{vs}(1-vy)^{s/y-n}
                   \prod_{j=0}^{n-1}(1-jy/s)
$$
when $n\le k$. The singularity at zero is removable, with value one. For each fixed $a$, the coefficient of $y^a$ times the Poisson probability is precisely $D_a(s,\partial_s)$ applied to that probability. Indeed the generating function over counts, with variable $z$, is
$$
         (1+vy(z-1))^{s/y}
           =e^{sv(z-1)}\sum_{a\ge0} y^a D_a(s,v(z-1)).
$$
The equality holds as an analytic germ near $y=z=0$ by the logarithmic expansion. For fixed $n$, extraction of $z^n$ on the left gives the Poisson mass times $R_n(y)$ by the generalized binomial formula.

Use this expansion through degree $h+1$. Restrict first to $n\le m=\lceil(\log N)^A\rceil$ with $A$ large enough that $v=o(m)$ and $A>2$. Uniformly for these $n$, $R_n$ is analytic and bounded by a constant on $|y|\le c/(1+m)^2$. Indeed, expand the logarithms. The constant term cancels, and the remaining absolute value is at most $C |y|(v^2+nv+n^2)$ there. Thus the remainder at $1/N$ is at most $C_h((1+m)^2/N)^{h+2}$. Multiplying by the Poisson probabilities and averaging the weighted conditional laws costs only the bounded moment of $(1+T_r)^b$. Counts above $m$ contribute less than any inverse power for both laws and each retained derivative by their count tails, the polynomial scores in §4 and the uniform moment bounds. This gives
$$
        P_{N,k}=\sum_{a=0}^{h+1} N^{-a}D_a(s,\partial_s)P_r(s)
                     + o(N^{-h-1})
$$
in the desired norm. Replace $P_r$ and its derivatives by their smooth limits. The last retained term is uniformly $O(N^{-h-1})$. This completes (E1). The expansion is asserted at every fixed order, without a claim that the resulting infinite series converges.
