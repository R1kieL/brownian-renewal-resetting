# Cross-checks of the Brownian search bounds

These are internal checks from the same AI-assisted research project as the [manuscript](output/pdf/robust_resetting.pdf). The two arguments below recover its radial identity and minimax lower bound by different routes. The remaining checks concern attainment, boundary conditions, and comparisons with published results.

## Recovering the radial identity from first-passage transforms

Fix an exterior starting radius $r$. Write $F_t(r)=\mathbb P(H_r\le t)$, $A_t(r)=\mathbb E[\min(H_r,t)]$, $m(dy)=y^{d-1}dy$ and $s(r)=\int_a^r z^{1-d}dz$. Define $K(r,y)=s(\min(r,y))$ and $(Kf)(r)=\int K(r,y)f(y)m(dy)$. On the line use $a=0$ and $s(r)=r$.

Take the Laplace transform $U_q(r)=\mathbb E[e^{-qH_r};H_r<\infty]$ for $q>0$. The line exponential and the exterior-ball Bessel solution both have $U_q(a)=1$ and $r^{d-1}U'_q(r)\to0$ at infinity. Their differential equation is $D(r^{d-1}U'_q)'=qr^{d-1}U_q$. Integrating from $r$ to infinity gives the derivative, and a second integration from $a$ to $r$ gives $K U_q=D(1-U_q)/q$. These transforms and the radial equation are also available in the fixed-rate resetting literature. [Evans and Majumdar (2014)](https://arxiv.org/abs/1404.4574)

For each fixed radius, Tonelli's theorem gives

$$
\int_0^\infty e^{-qt}F_t(r)\,dt=\frac{U_q(r)}{q},\qquad
\int_0^\infty e^{-qt}A_t(r)\,dt=\frac{1-U_q(r)}{q^2}.
$$

It follows that $K F_t(r)$ and $D A_t(r)$ have identical Laplace transforms in time. Uniqueness first gives equality for almost every $t$. The left-hand side is nondecreasing and has finite Laplace transform, so it is finite at every finite $t$. For $t_n\downarrow t$, the integrable function $K(r,y)F_{t_1}(y)$ dominates the integrand and gives right continuity. The right-hand side is continuous. Thus equality holds at **every** $t$, including an atom of a reset law. A final application of Tonelli to averaging over that law gives $Kf=DA$ in the extended nonnegative reals, including $\mathbb E\tau=\infty$. Exponentials served as test functions to identify all deterministic horizons.

For independent fresh attempts, the expected time spent in attempt $n$ equals $(1-f)^{n-1}A$. The event that this attempt starts involves only the preceding attempts. This accounts for the dependence between the length and the outcome of the current attempt and gives $M=A/f$ by a nonnegative series.

## A differential proof of the lower bound 4

Let $g:(0,\infty)\to(0,\infty)$ be measurable, and let $h(u)=\int_0^\infty\min(u,v)g(v)\,dv$. All values of $h$ are finite if any one is finite, by comparison of the two kernels at different $u$. If all are infinite, the lower bound follows at once. In the finite case, $h>0$, $h'(u)=\int_u^\infty g(v)\,dv$, and $h''=-g$ almost everywhere. These relations hold locally away from zero, with $h'$ absolutely continuous there.

Suppose some $0<c<4$ bounds $h(u)/(u^2g(u))$ for all sufficiently large $u$. Then $h''+h/(cu^2)\le0$ almost everywhere on that tail. Put $u=e^s$ and $w(s)=e^{-s/2}h(e^s)$. Differentiating twice gives

$$
w''+\left(\frac{1}{c}-\frac14\right)w\le0 .
$$

The coefficient is strictly positive. A positive $w$ on the whole half-line would have nonincreasing derivative. If that derivative ever became negative, the affine tangent would force $w$ below zero at a finite $s$. Thus $w'\ge0$. But then $w(s)\ge w(s_0)>0$ for $s\ge s_0$, and integrating $w''\le-(1/c-1/4)w(s_0)$ forces $w'$ to become negative. This contradiction proves $\limsup_{u\to\infty}h(u)/(u^2g(u))\ge4$. It recovers the constant without the manuscript's finite-window integral inequality.

On the line, set $u=x$ and $g=f$. In the plane, $u=\log(r/a)$ and $r\,dr=r^2du$, so $g(u)=r^2 f(r)$. Both normalized costs therefore have the form treated above.

## Checking that a single clock attains the bound

For an exponential clock of rate $D\lambda^2$ with success probability $F_\lambda$, the conditional mean duration is $(1-F_\lambda)/(D\lambda^2)$. On the line $F_\lambda=e^{-\lambda x}$. Averaging the success probability over $\lambda\sim\mathrm{Gamma}(3/2,\mathrm{rate}=\ell)$ gives $f=(1+x/\ell)^{-3/2}$. Differentiating the conditional duration in $x$ and averaging gives $D A'(x)=\mathbb E[e^{-\lambda x}/\lambda]=2\ell(1+x/\ell)^{-1/2}$. This directly yields the duration in the manuscript.

For a disk let $\rho=r/a$, $u=\log\rho$ and fix $k=2+V>2$. The conditional dimensionless inverse length $z=a\lambda$ has density proportional to $z^{k-1}K_0(z)$. Averaging $F_\lambda=K_0(\rho z)/K_0(z)$ gives $\rho^{-k}$. Averaging the conditional duration using the same Mellin integral, this time at exponents $k-2$ and $k$, gives

$$
D A(r\mid V)=a^2\frac{1-e^{-uV}}{V^2}.
$$

If $V$ has shape $3/2$ and rate $b$, the average of the positive quotient is finite. Indeed $(1-e^{-uV})/V^2=\int_0^u e^{-vV}\,dv/V$, and $\mathbb E[e^{-vV}/V]=2b(1+v/b)^{-1/2}$. Hence $D A=4a^2 b^2(\sqrt{1+u/b}-1)$ and $f=\rho^{-2}(1+u/b)^{-3/2}$. Keeping the quotient intact avoids splitting it into two infinite expectations.

For both constructions the normalized cost equals $B(z)=4[(1+z)^2-(1+z)^{3/2}]/z^2$, where now $z=x/\ell$ or $z=u/b$ respectively. Squaring the positive sides of $(1+z)^{3/2}\ge 1+2z$ reduces the comparison with 4 to $z(z^2-z-1)\ge0$. Also $B(z)\to4$. Thus choosing $\ell$ from the lower distance $L$, or $b$ from $\log(r_0/a)$, gives one law for the entire specified range. Both rates and intervals are drawn anew each attempt.

A change of sampling order provides a failure case. If a single $\lambda$ were drawn for the whole one-dimensional search, the unconditional time would be $\mathbb E[(e^{\lambda x}-1)/(D\lambda^2)]$. Its integrand against the gamma density grows as $\lambda^{-3/2}e^{(x-\ell)\lambda}$ at large $\lambda$. For any $x>\ell$ this gives infinite mean time. Redrawing the rate each attempt is therefore essential to this construction.

## Boundary and numerical checks

| Case | Test | Result |
| --- | --- | --- |
| Infinite-mean interval | A Pareto clock has $\mathbb P(\tau>t)=(t_0/t)^{3/4}$ for $t\ge t_0$. Integrate $\mathbb P(\tau>t)\mathbb P(H_x>t)$ in time and compare with the spatial integral of $f$ at $x=1.7,D=0.8,t_0=1.2$. | Both give $A=5.58169159$ to the digits shown. With exponent $1/2$, the time integrand decays as $1/t$ and $A=\infty$. |
| Absorbing sphere | For $d=3$, $F_t(r)=(a/r)\operatorname{erfc}((r-a)/\sqrt{4Dt})$. Integrate $1-F_v(r)$ for $0<v<t$ and compare with the radial kernel. Also evaluate the minimal killed Green kernel. | At $a=D=t=1,r=2$ the two correct routes give $0.8600705531$. The minimal kernel gives $0.3600705531$. |
| Different planar units | Average the fixed-rate disk response with $a=1.3,D=0.8$, $b=1.7$ and $\log(r/a)=3.4$. | $D M/[r^2\log^2(r/a)]=3.803847577$, equal to $B(2)$. |
| Gaussian target | Evaluate the prior lower bound and the mean for deterministic period $1.41\sigma^2/D$. Pinsky uses generator $(D_{\rm P}/2)\Delta$, so $D_{\rm P}=2D$. | In units $\sigma^2/D$, the lower bound is $4(\sqrt2-1)\simeq1.656854249$ and the chosen period gives $1.674861381300$. The latter rounds to $3.35$ in Pinsky's units, as in his Theorem 3. [Published comparison](https://arxiv.org/abs/2205.02063) |

The sphere discrepancy is analytic. In $d=3$, $s(y)=1/a-1/y$, $s(\infty)=1/a$, and the minimal kernel subtracts $s(r)s(y)/s(\infty)$ from $K(r,y)$. Direct integration gives $\int_a^\infty s(y)F_t(y)y^2dy=Dt$. The lost contribution to $A_t(r)$ is exactly $t(1-a/r)$. The usual occupation kernel for Brownian motion killed upon hitting the ball selects the minimal solution. The duration of a finite attempt has the boundary value $A_t(r)\to t$ at large distance.

In $d\ge3$, escape also gives $A(r)\ge[1-(a/r)^{d-2}]\mathbb E\tau$. For a clock with finite mean, the kernel implies $\int_{2a}^\infty r^{d-1}f(r)\,dr<\infty$. The necessity of $\beta>1$ follows by comparison with $\int^\infty dr/[r(1+\log(r/a))^\beta]$. For the proposed clock the inverse gamma moments require averaging $1/[V(d-2+V)]$ against $V^{\beta-1}e^{-V}/\Gamma(\beta)$, which is finite exactly for $\beta>1$.

The [verification script](verify_resetting.py) reproduces the table with quadrature and comparisons. The proofs supply the quantifiers over all clocks and all unbounded distance ranges. The infimum over renewal clocks for a half-normal target, and minimax performance when intervals may depend on the history, remain separate questions.
