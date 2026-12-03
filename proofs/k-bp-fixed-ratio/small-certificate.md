# A certified ratio interval at $(\alpha,\beta)=(0.9,0.2)$

[Main results](fixed-ratio.md) · [简体中文](small-certificate.zh-CN.md) · [An explicit scalar equation for positive supermodular curvature](small-scalar.md)

For these curvatures the scalar formula (S14) gives the exact limiting worst ratio for all real $\rho$ with $1<\rho\le1.103$. Along this scalar branch, the first zero of the construction's remaining coverage budget lies between $\rho=1.103$ and $\rho=1.104$. Write $\delta=\rho-1$ and $n(R)=2\kappa_R-\alpha R/Q_R$. The two powers obey

$$
\frac{d}{dR}\bigl(v_R^{1+\alpha}\bigr)
=\frac{d}{dR}\bigl(\kappa_R^{1+\alpha}\bigr)
=\frac{\alpha(1+\alpha)(\alpha-\beta)}{Q_R^2},
\qquad
v_R^{1+\alpha}-\kappa_R^{1+\alpha}=1-\alpha^2 .
$$

Thus both roots strictly increase on their positive domains, and $\kappa_R/v_R$ increases where both roots are positive. Also $\alpha R/Q_R$ strictly decreases, so $n(R)$ increases. The identity $n(M)=0$ was established in the local scalar analysis. The following bounds hold at $R_-=12/5$ and $R_+=1227/500$.

```math
n(R_-)\lt 0\lt n(R_+),\qquad
\frac{n(R_+)}{1-v_{R_+}}\gt \frac{104}{1000},\qquad
\frac{78}{100}\lt \frac{\kappa_{R_-}}{v_{R_-}}
\le\frac{\kappa_{R_+}}{v_{R_+}}\lt \frac{80}{100},
\qquad
\frac{727}{1000}\lt v_{R_-}^{\alpha}\le v_{R_+}^{\alpha}\lt \frac{739}{1000}.
```

All comparisons here are rational tests on positive powers. For example, a positive rational $A$ has $A^{10/19}$ between adjacent rational grid points $i/10^{30}$ and $(i+1)/10^{30}$ when $(i/10^{30})^{19}\le A^{10}<((i+1)/10^{30})^{19}$. The same test with exponents $9$ and $10$ encloses $A^{9/10}$. The verification program implements these comparisons using integers and performs the endpoint arithmetic on fractions.

The signs and strict increase of $n$ put $M$ in $(R_-,R_+)$. On $[M,R_+]$ the numerator is nonnegative and increasing, while $1-v_R$ is positive and decreasing. Therefore (S14) has a unique root there for every $0<\delta\le0.104$. On the full coefficient interval, $Q_R<2.009$, $0.89<1-\beta/Q_R<0.91$, and the bounds on $\kappa_R/v_R$ imply $0<u<1$ and $0.40<x_c<0.44<t<1$. Also $p/u=v_R^\alpha>0.727>q$. For the remaining feasibility condition, normalize the matching budget by $p>0$. Along $\delta=\delta(R)$ it is

$$
\frac{Y-F-\delta u}{p}
=\frac{\beta}{Q_R}-\frac{\delta}{\alpha}\left(1-\frac{q}{v_R^\alpha}\right).
$$

This expression is strictly decreasing because $Q_R$, $\delta(R)$, and $v_R^\alpha$ increase and $v_R^\alpha>q$. The program encloses the two scalar roots as follows and certifies the signs of the unnormalized budget throughout each bracket.

| $\delta$ | Rational bracket for $R$ | Certified interval for $Y-F-\delta u$ |
|---:|---|---|
| $0.103$ | $[2.452679160648430129952335,\ 2.452679160648430129952337]$ | $(0.0004072759009744,\ 0.0004072759009745)$ |
| $0.104$ | $[2.453164012330048360316824,\ 2.453164012330048360316827]$ | $(-0.0001811610450995,\ -0.0001811610450994)$ |

The positive sign at $0.103$ verifies (S15) for every $0<\delta\le0.103$. Continuity and strict decrease of the normalized budget give a unique first zero $\delta_{\rm crit}\in(0.103,0.104)$. The same proof yields the exact worst ratio through $\delta_{\rm crit}$, since (S15) allows equality. The negative sign at $0.104$ concerns the coverage budget of this stationary construction. At $\delta=0.05,0.10,0.103$, the exact worst ratios are approximately $0.3296366521308910$, $0.3263675194131235$, and $0.3261739296502601$, respectively.
