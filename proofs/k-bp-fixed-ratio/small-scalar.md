# An explicit scalar equation for positive supermodular curvature

[Main results](fixed-ratio.md) · [简体中文](small-scalar.zh-CN.md) · [Exact ratio for proportions close to equality](near-equality.md) · [The right derivative at equal capacities](derivative.md) · [A certified ratio interval](small-certificate.md) at $`(\alpha,\beta)=(0.9,0.2)`$

Suppose $0<\beta<\alpha<1$ and $r>qM$. Keep $q=1-\alpha$, $r=1-\beta$, the equal-capacity coefficient $M$, and its optimizing angle $\theta_*$. Write $\rho=1+\delta>1$. The following formula gives the exact coefficient $R_\delta=r/\gamma_{1+\delta}$ for all sufficiently small $\delta>0$. It also certifies the coefficient at any particular positive $\delta$ for which the stated realization conditions hold.

For a trial coefficient $R$, define

$$
Q_R=\alpha R-\beta,\qquad
v_R=\left(1-\frac{\alpha(1+\alpha)(r-qR)}{Q_R}\right)^{1/(1+\alpha)},\qquad
\kappa_R=\left(\frac{\alpha(R+\beta-1-\alpha)}{Q_R}\right)^{1/(1+\alpha)} .
$$

Near $M$ these quantities are positive and $v_R<1$. The scalar equation is

**(S14)**

$$
\boxed{\displaystyle
\delta=\frac{2\kappa_R-\alpha R/Q_R}{1-v_R}.}
$$

Its root near $M$ is unique. To certify a root at a specified $\delta>0$, require $R\ge2$, $Q_R>0$, $0<v_R<1$, and $\kappa_R>0$. Define

$$
u=(\kappa_R/v_R)^\alpha,\qquad
x_c=2(1-u^{1/\alpha}),\qquad
t=1-\frac{\beta}{Q_R},\qquad
p=\kappa_R^\alpha .
$$

The realization conditions are

**(S15)**

```math
0\lt u\lt 1,\qquad 0\lt x_c\lt t\lt 1,\qquad
p\gt qu,\qquad
(1-t)p+\frac{\delta(u-p)}{\alpha}\ge\delta u .
```

Here $x_c$ is the point where the extra comparison actions first reach the common comparison price. The main comparison prices stop decreasing at time $t$ at price $p$. The last inequality guarantees enough early coverage to reduce the extra actions to their curvature floor.

## A global bound from the first $a$ steps

Let $Y_\delta(C,F,U)$ be the terminal height of the flow starting at zero with derivative

**(S16)**

```math
\max\left\{
\frac{C-y-\alpha F}{2-x},\ \frac{C-(1+\alpha)y}{2-x},\ \frac{C+U-(1+\alpha)y}{2+\delta-x}
\right\}.
```

Write $Y_\delta(F,U)=Y_\delta(2,F,U)$ as in (S1). The extraction in (E2) uses just the first $a$ steps, where $a$ is the smaller capacity. It yields $H\ge Y_\delta(C,F,W)-o(1)$ along a sequence with both capacities growing and ratio tending to $1+\delta$, after normalizing $h(S)=1$. Indeed, the candidate inequality for $D$ in (E2) has $W+G$, so replacing it by $W$ gives a valid lower bound. The three discrete inequalities then compare with (S16) by an increasing Euler update. Under this normalization $qW+G\le T\le1$, and $F\le C\le 2^{1+\alpha}$ by the ordinary $2a$-comparison flow applied to the first inequality of (E2) with $L_t$ omitted. Thus the flow parameters are bounded. The Euler error is $O(1/a)$ and the difference caused by a vanishing capacity ratio error is $o(1)$.

For any $R\ge2$, we now have

**(S17)**

$$
r h(O)-R h(S)\le
C-\beta F+rW-R\bigl(Y_\delta(C,F,W)+qW\bigr)+(1-R)G+o(1).
$$

This follows from the comparison numerator bound and $T\ge qW+G$ in (E2). It uses arbitrary label choices and arbitrary common actions in the first $a$ steps. If $2-\beta F+rU-R(Y_\delta(F,U)+qU)\le0$ for all $F,U\ge0$, positive homogeneity in $(C,F,U)$ gives the same inequality for every $C>0$. Continuity gives it also for $C=0$. Equation (S17) then establishes the upper bound $R$ on the limiting coefficient.

For fixed $\delta$, the terminal height $Y_\delta(F,U)$ is convex in $(F,U)$. Each field in (S16) is affine in $(y,F,U)$, so the weighted average of two solution paths is an upper solution for the weighted average of their parameter pairs. Scalar comparison proves the claim. The trial surplus

**(S18)**

$$
2-\beta F+rU-R\bigl(Y_\delta(F,U)+qU\bigr)
$$

is therefore concave. An interior differentiable point with zero gradient and zero value certifies the global upper bound, regardless of the phases of the flow at other parameter pairs.

## Solving the stationary equations

For $0<u<1$, take $U=\delta u$ and let $x_c=2(1-u^{1/\alpha})$. Suppose the first field in (S16) begins to dominate at $t\in(x_c,1)$. With $s=1+\delta$, $D=2+\delta-t$, and $L=\delta+2u^{1/\alpha}$, write $p=u(D/L)^\alpha$ and let $A$ be the height at $t$. The second field gives price $w(x)=(1-x/2)^\alpha$ to time $x_c$. The third field gives price $u[(2+\delta-x)/L]^\alpha$ from $x_c$ to $t$. The first field freezes the price at $p$ thereafter. Matching the first and third fields at $t$ yields

**(S19)**

$$
A=\frac{2+\delta u-Dp}{1+\alpha},\qquad
F=A-\frac{\delta(u-p)}{\alpha},\qquad
Y=A+(D-s)p .
$$

Conversely, for any $0<x_c<t<1$, (S19) defines a solution with these three intervals. Before $t$, the quantity $\alpha y-\delta(u-y')_+$ strictly increases to $\alpha F$, so the first field stays below the active one. After $t$, it is at least $\alpha F$ along the constant-price path. The second field is active before $x_c$ and the third after $x_c$ while the price decreases. In particular, $\partial_t F=(2-t)p/D>0$. For fixed $\delta>0$ the map $(t,u)\mapsto(F,U)$ is a smooth change of coordinates locally, and the terminal height is differentiable there.

Set

$$
Z_R=r+\beta/\alpha-qR-\frac{R+\beta}{1+\alpha},
\qquad V_R(D)=-\frac{Q_R D}{1+\alpha}+Rs-\frac{\beta\delta}{\alpha}.
$$

Substituting (S19) in (S18) gives $2-2(R+\beta)/(1+\alpha)+\delta u Z_R+V_R(D)p$. Its derivative with respect to $D$ vanishes exactly when

$$
D=s+\frac{\beta}{Q_R},\qquad V_R(D)=\frac{Q_R D}{\alpha(1+\alpha)}.
$$

At fixed $D$, $\partial_u p=\delta p/(uL)$, so the surplus derivative with respect to $u$ vanishes when $Z_R+V_R(D)p/(uL)=0$. Equivalently,

$$
(D/L)^{1+\alpha}=-\frac{\alpha(1+\alpha)Z_R}{Q_R}=v_R^{1+\alpha}.
$$

At such a point the surplus is $2-2(R+\beta)/(1+\alpha)-2Z_R u^{1+1/\alpha}$. Setting it equal to zero gives $u^{1/\alpha}=\kappa_R/v_R$. Substitution in $D/L=v_R$ gives (S14). The same identities in reverse show that a root with the stated conditions sets the surplus and both its derivatives to zero.

The construction with two groups of comparison actions used for (S2) now realizes this stationary point. Each extra action has singleton $u$ and receives a fraction $\alpha$ in shared coverage. The last inequality in (S15) is precisely $F+\delta u\le Y$. If it is an equality, moving $t$ slightly earlier gives strict slack for rounding, since $\partial_t F>0$ and $Y_\delta(F,U)$ is nonincreasing in $F$. Each main comparison action keeps its nonnegative complementarity weight because its total coverage loss is less than $\alpha$ times its prescribed unit price. The first same-element comparison action has unit complementarity weight, and it can be paired with a positive-weight comparison action to witness actual curvature $\beta$. An extra action witnesses actual curvature $\alpha$. The constructed tail gains exactly $q\delta u$ in the limit. With (S17) and concavity, this gives $\gamma_{1+\delta}=r/R$.

## Local uniqueness and sample substitutions

At $`R=M`$, put $`D_*=2-\theta_*`$ and recall $`\beta=M\alpha(1-\theta_*)/D_*`$ and $`M J(\theta_*)=2-\beta I(\theta_*)`$. These give $`Q_M=\alpha M/D_*`$ and

```math
2(M+\beta-1-\alpha)=D_*w(\theta_*)Q_M/\alpha,\qquad
\kappa_M=D_*/2,\qquad v_M=z_* .
```

Here $z_*$ is the strictly positive quantity below one in the right derivative formula (E1). Thus the right side of (S14) is zero at $M$. Its numerator has positive derivative there, because

$$
\frac{d}{dR}\kappa_R^{1+\alpha}=
\frac{\alpha(1+\alpha)(\alpha-\beta)}{Q_R^2}>0,
\qquad
\frac{d}{dR}\frac{\alpha R}{Q_R}=-\frac{\alpha\beta}{Q_R^2}.
$$

The analytic inverse function theorem gives a unique root near $`M`$ for small $`\delta`$. The limiting $`x_c`$ and $`u`$ are precisely $`x_*`$ and $`u_*`$ from (E7), and $`t\to\theta_*\lt 1`$. At $`\delta=0`$ the last expression on the left of (S15) is $`(1-\theta_*)w(\theta_*)\gt 0`$, while the right side is zero. Also $`w(\theta_*)\gt q\ge qu_*`$. All the conditions therefore hold for sufficiently small positive $`\delta`$.

For $`(\alpha,\beta)=(0.9,0.2)`$, the following are rounded substitutions in (S14) and (S19). In both positive-$`\delta`$ rows, the scalar residual and the trial surplus residual were below $`3\times10^{-84}`$ in 85-digit arithmetic. The decimal rows do not determine the largest interval on which the realization conditions hold.

| $\delta$ | $R$ | $r/R$ | $Y-F-\delta u$ |
|---:|---:|---:|---:|
| $0$ | $2.4024922631243793$ | $0.3329875447588833$ | $0.059605555867$ |
| $0.05$ | $2.4269145886190435$ | $0.3296366521308910$ | $0.031224796952$ |
| $0.10$ | $2.4512243174154279$ | $0.3263675194131235$ | $0.002171066344$ |
