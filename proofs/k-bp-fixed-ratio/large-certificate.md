# An explicit threshold for $(\alpha,\beta)=(0.9,0.2)$

[Main results](fixed-ratio.md) · [简体中文](large-certificate.zh-CN.md) · [An explicit threshold for the large-ratio formula](threshold.md) · [An exact two-label formula for sufficiently unequal capacities](large-ratio.md)

For this curvature pair the sufficient conditions for the exact full-horizon formula hold for every real $K\ge85$. Set $\alpha=9/10$, $\beta=1/5$, $q=1/10$, $r=4/5$, $v=2^{-\alpha}$ and $c=(1-e^{-\alpha})/\alpha$. The certificate below verifies

```math
Z=\frac{2-2v+2c\alpha}{2c-r},\qquad
\frac{(27/10)ZK}{(K-1)^2}\le\frac v4,\qquad
\frac Z{K-1}\lt v,\qquad
h=\frac K{K-1}\lt -\frac{\log q}{\alpha},
\qquad R_h\gt \max\{R_{\rm cap},M\}.
```

Here $R_h$ is the maximum of the full-horizon quotient, and $R_{\rm cap}=\max_\theta(2-\beta I+rQ)/(J+qQ)$. The coefficient $27/10=2+\alpha-\beta$ is the general exchange upper bound on $R_*$. Also $J'= -\alpha Q/(2-\theta)\le0$, so $J\ge J(1)\ge v$ since $w(x)\ge v$. Hence $M\le 2/v<8=r/q$, as required for the positive-tail regime. At each angle, replacing the zero-tail ratio by the quotient at $z=Q(\theta)$ increases it weakly because $r-q(2-\beta I)/J>0$. Thus $M\le R_{\rm cap}$.

For $S_j=\sum_{i=0}^j(-9/10)^i/i!$, the alternating-series remainder gives $S_9< e^{-9/10}<S_8$. Put

$$
c_-=\frac{1-S_8}{\alpha},\quad
c_+=\frac{1-S_9}{\alpha},\quad
v_-=\frac{53588}{100000},\quad
v_+=\frac{53589}{100000},\quad
Z_+=\frac{2-2v_-+2\alpha c_+}{2c_--r}.
$$

The integer-power inequalities $v_-^{10}<1/512<v_+^{10}$ give $v_-<v<v_+$. Rational comparison gives $2c_->r$, $Z<Z_+<4.077446$, $(27/10)Z_+(85/84^2)<0.132621<v_-/4$, and $Z_+/84<v_-$. Also $\alpha(85/84)=51/56<1$ and $e<3$, hence $e^{-\alpha h}>1/3>q$ at $K=85$. These inequalities continue to hold as $K$ increases since $K/(K-1)^2$, $1/(K-1)$ and $K/(K-1)$ are decreasing on $(1,\infty)$. At $K=84$ the test that uses the upper bound $27/10$ for $R_*$ fails, by the rational comparisons

```math
Z_-=\frac{2-2v_++2\alpha c_-}{2c_+-r}\lt Z,\qquad
\frac{(27/10) Z_-\,84}{83^2}\gt \frac{v_+}{4}.
```

It remains to verify the separation of the variational coefficients. Use trial $R=257/100$ and let $u=1-\theta/2$. The surplus at $z=Q$ is

$$
(2-\beta I+rQ)-R(J+qQ)
=-\frac{87}{95}+
\left(\frac{2027}{1000}-\frac{10813}{9500}u\right)u^{9/10}.
$$

Differentiating shows this has its maximum on $`u\in[1/2,1]`$ at $`u_*=18243/21626`$. At this point the coefficient of $`u^{9/10}`$ is $`2027/1900`$. The rational power comparison $`u_*^9\lt (85805/100000)^{10}`$ bounds the surplus above by $`-14653/38000000\lt 0`$. Hence $`R_{\rm cap}\lt R`$.

For a lower bound on $R_h$, take $\theta=3/10$ and $z=78/125$. Set $u=17/20$. Let $w_-=86392/100000$ and $w_+=86393/100000$. The power comparisons $w_-^{10}<u^9<w_+^{10}$ give $w_-<w(\theta)<w_+$. Define

$$
I_+=\frac{2(1-u w_-)}{1+\alpha},\qquad
Q_-=(1-\theta)w_-,\qquad Q_+=(1-\theta)w_+,\qquad
B=qz,\quad A_+=z-\alpha Q_->B.
$$

The tail integral is at most $Bh$ plus the entire area of the exponential branch above the floor $B$ over $[0,\infty)$. Since the initial exponential coefficient is at most $A_+$, that extra area is at most $(A_+-B-B\log(A_+/B))/\alpha$. Applying $\log(1+x)\ge x-x^2/2$ with $x=(A_+-B)/B$ bounds the tail by $Bh+(A_+-B)^2/(2\alpha B)$. At $h=85/84$, the trial surplus at the test parameters therefore satisfies

$$
2-\beta I+rz-R\bigl(J+\Phi_h(z,\alpha Q,0)\bigr)
\ge
2-\beta I_++rz-
R\left(I_++Q_++B\frac{85}{84}
+\frac{(A_+-B)^2}{2\alpha B}\right)
=\frac{104489539093}{86450000000000}>0.
$$

At larger $K$, the smaller horizon only lowers the tail cost at these same test parameters. Thus $R_h>2.57>R_{\rm cap}\ge M$ for every $K\ge85$.

## Scalar evaluation on the certified range

For each $K\ge85$, let $\widetilde R$ be the maximum of the same variational quotient with denominator

$$
J+\Phi_1(z,\alpha Q,0)+\frac{qz}{K-1}.
$$

This denominator is at most the full-horizon denominator and at least its horizon-one counterpart. The horizon-one quotient tends uniformly to $r/c<M$ as $z\to\infty$, so the shortened quotient attains its maximum and $2.57<R_h\le\widetilde R\le R_*\le2.7$. A trial coefficient $R\in[2.57,2.7]$ gives the weight $\lambda_R=r/R-q/(K-1)$. The same rational bounds above give

```math
q\lt \frac{r}{27/10}-\frac{q}{84}\le\lambda_R\le\frac{r}{257/100}\lt c_-\lt c.
```

For fixed $\theta$, the $z$-dependent trial surplus divided by $R$ is $\lambda_R z-\Phi_1(z,\alpha Q,0)$. If $Q=0$, the tail integral is $cz$, so the maximum is at $z=0$. If $Q>0$, the surplus increases up to $z=Q$. For $z\ge Q$, set $s=1-\alpha Q/z$. Differentiating the integral, with the branch change at $\log(s/q)/\alpha$ when $q<s<qe^\alpha$, gives

```math
\frac{\partial}{\partial z}\Phi_1(z,\alpha Q,0)
=q+\frac{1-q/s-q\log(s/q)}{\alpha}
\qquad(q\lt s\lt qe^\alpha).
```

The derivative increases from $q$ to $c$ and stays at $c$ for $s\ge qe^\alpha$. Thus the maximizing $z$ satisfies the first equation of (10) in the large-ratio proof with $q<s<qe^\alpha$. At $R=\widetilde R$, each maximizing angle has such a $z$ or has $Q=z=0$. In the first case the constant branch is active from time $1$ through $h$. In the second case the tail integral is zero. The two denominators agree at the resulting maximum, so $\widetilde R=R_h=R_K$. Substitution in the trial surplus gives the second equation of (10), whose residual is strictly decreasing in $R$. This justifies the scalar evaluation throughout the certified range $K\ge85$. The lower bound and matching instances for the greedy ratio follow from the threshold proof. [Scalar equation (10)](large-ratio.md#a-scalar-equation) · [Threshold proof](threshold.md)

The accompanying program verifies the rational comparisons exactly. Independent numerical evaluations of the resulting formula give the following references.

| $K$ | $R_K$ | $r/R_K$ |
|---:|---:|---:|
| 100 | 2.57272366159347618392 | 0.31095450006647873323 |
| 128 | 2.57309777486994239571 | 0.31090928911181236294 |
| 1000 | 2.57425656427868936769 | 0.31076933476681692967 |
