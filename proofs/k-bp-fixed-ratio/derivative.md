# The right derivative at equal capacities

[Main results](fixed-ratio.md) · [简体中文](derivative.zh-CN.md) · [Exact ratio for proportions close to equality](near-equality.md) · [An explicit scalar equation for positive supermodular curvature](small-scalar.md)

Suppose $`0\le\beta\lt \alpha\lt 1`$. Put $`q=1-\alpha`$, $`r=1-\beta`$, $`w(x)=(1-x/2)^\alpha`$, $`I(\theta)=\int_0^\theta w(x)\,dx`$, $`Q(\theta)=(1-\theta)w(\theta)`$, and $`J=I+Q`$. Write $`\gamma_\rho`$ for the limiting worst greedy ratio when the two positive capacities grow in proportion $`(1,\rho)`$ with $`\rho\ge1`$. Set $`R(\rho)=r/\gamma_\rho`$ and

$$
M=R(1)=\max_{0\le\theta\le1}\frac{2-\beta I(\theta)}{J(\theta)},\qquad
\theta_*=\mathop{\rm argmax}_{0\le\theta\le1}\frac{2-\beta I(\theta)}{J(\theta)},\qquad
D_0=r-qM .
$$

Assume $`D_0\gt 0`$. The maximum defining $`\theta_*`$ is unique, with $`\theta_*\in(0,1)`$ if $`\beta\gt 0`$ and $`\theta_*=1`$ if $`\beta=0`$. Define

```math
z_*=\left[1-\frac{(1+\alpha)(2-\theta_*)D_0}{M}\right]^{1/(1+\alpha)},\qquad
\mathcal S=\frac{M w(\theta_*)}{2-\theta_*}(1-z_*).
```

Then as $d\downarrow0$,

**(E1)**

```math
R(1+d)=M+\frac{\mathcal S}{J(\theta_*)}d+o(d),\qquad
\gamma_{1+d}=\frac rM-\frac{r\mathcal S}{M^2J(\theta_*)}d+o(d).
```

At $(\alpha,\beta)=(0.9,0.2)$ the two slope magnitudes in (E1) are approximately $0.489520108685$ and $0.067847918432$, respectively. The capacity limit in $\gamma_{1+d}$ is taken for fixed positive $d$ before taking $d\downarrow0$.

## Selecting the additional comparison actions

Let the finite capacities be $(a,b)$ with $a\le b$, and in the finite proof write $d=(b-a)/a$. Pad with zero-valued elements so that the greedy and optimal assignments can both fill their capacities. Label choices in the first $a$ greedy steps are unrestricted. Use the feasible hybrid that starts at an optimal assignment $O$ and contains the greedy prefix. To accommodate a new greedy action, remove a conflicting action on the same element and, if required, one prefix-external action of the chosen label. Retain a greedy action already present. Charge each original optimal action at its deletion or retention. Any step with two charges uses one original comparison action of each label, so there are at most $a$ such steps. If there are $j$ double charges among the first $a$ steps, at most $a+j$ actions have been charged. At least $b-j$ actions are charged later, with at most $a-j$ double charges among these later steps. Thus at least $b-a$ distinct later steps carry a charge.

Choose a set $`D`$ of exactly $`\ell=b-a`$ optimal actions by taking one from each of $`\ell`$ distinct later charge steps, and set $`P=O\setminus D`$. Then $`|P|=2a`$, and the elements of $`D`$ are all unused by greedy at step $`a`$, since uncharged actions still belong to the hybrid. Write $`W=f(D)`$, $`G=\sum_{o\in D}g(\{o\})`$, and let $`T`$ be the greedy gain after step $`a`$. Each action selected for $`D`$ was feasible before its charge step. Its marginal is at least $`q f(\{o\})+g(\{o\})`$, so the distinct charge steps imply $`T\ge qW+G`$.

For the first $`a`$ steps let $`b_i`$ be the running minimum of the actual greedy gains, $`S_t`$ the greedy prefix, and $`H_t=\sum_{i=1}^t b_i`$, with $`H=H_a`$. The greedy $`f`$-gain at step $`i`$ is at most $`b_i`$ because its action was feasible at all earlier prefixes. Put $`F=f(O)-W`$, $`C=F+\sum_{o\in P}g(\{o\})`$, and $`L_t=W-f(D\mid S_t)`$. For $`t\lt a`$, record each $`P`$ action's $`f`$-marginal before its element is assigned if this occurs by step $`t`$, and otherwise at $`S_t`$. A recorded $`f`$-marginal at step $`i`$ plus the $`g`$-singleton is at most $`b_i`$, since the action was feasible through step $`i`$ and the $`f`$-marginals decrease. With the same convention for records at $`S_t`$, summing bounds the recorded price total by $`H_t+(2a-t)b_{t+1}`$. Each unmatched early greedy step contributes $`b_i\ge b_{t+1}`$, which covers the extra comparisons when it assigns no $`P`$ element.

Write $X_t$ for the sum of the recorded $f$-marginals. The singleton curvature inequality gives $X_t\ge qF$. For the conditional exchange, start with $O$ and put in the first $t$ greedy actions, keeping $D$ in place. At every insertion, remove only the action on the same element, if it conflicts. Every deletion costs at most its recorded $f$-marginal and each insertion gains at least $q$ times its greedy $f$-gain. A retained action is counted once, in both the $f$-gain of the prescribed prefix and $X_t$. The surviving $P$ actions add at most their recorded $f$-marginals above $S_t\cup D$. Since $f(S_t\cup D)=f(S_t)+W-L_t$, summing gives $F\le X_t+\alpha H_t-L_t$. Also $W-L_t+G\le \ell b_{t+1}$ by summing the candidate prices of $D$ at $S_t$. Consequently

**(E2)**

```math
C\le H_t+(2a-t)b_{t+1}+\min\{\alpha F,\alpha H_t-L_t\},
\qquad W+G-L_t\le\ell b_{t+1}.
```

Curvature for $g$ gives $r h(O)\le C-\beta F+rW+G$, and $h(S)\ge H+T$.

## An upper comparison for the three inequalities

Normalize the greedy value to one. The first $a$ steps with all optimal actions in the comparison give

**(E3)**

```math
r h(O)\le M_{2+d} H,\qquad
M_\sigma=\max_{0\le\theta\le1}
\frac{\sigma-\beta I_\sigma(\theta)}{J_\sigma(\theta)},\qquad
I_\sigma(\theta)=\int_0^\theta(1-x/\sigma)^\alpha\,dx,\quad
J_\sigma(\theta)=I_\sigma(\theta)+(1-\theta)(1-\theta/\sigma)^\alpha .
```

Indeed, the same recorded-price argument with all $a+b=\sigma a$ actions gives the step divisor $\sigma a-t$ and the two loss bounds $\alpha f(O)$ and $\alpha H_t$. The scalar flow $y'=V-y-\alpha\min(y,F_0)$, with clock $-\log(1-x/\sigma)$, compares to the discrete recurrence because its nonnegative derivative decreases at least exponentially at rate one. For $F_0=\min(f(O),H)$, choose $\theta,\lambda$ with $F_0=\lambda I_\sigma(\theta)$ and $H=\lambda J_\sigma(\theta)$. The flow reaches $H$ for $V=\sigma\lambda$. The usual curvature conversion gives (E3). Smooth dependence of the displayed quotient on $\sigma$ near two gives $M_{2+d}=M+O(d)$ uniformly in $\theta$.

The equal-capacity construction with the additional places valued at zero gives $R(1+d)\ge M$. For an upper bound to first order, we can therefore restrict attention to finite examples with $r h(O)\ge M-o(d)$ and $a^{-1}=o(d)$. For any sequence of positive direction differences tending to zero, such instances can be chosen to approach the corresponding limiting coefficients with value error $o(d)$, and finite direction error $o(d)$. Equation (E3) gives $H=1-O(d)$, whence $T,G=O(d)$ by $T\ge qW+G$. For $q>0$ this also gives $W=O(d)$.

Choose $`\theta`$ and $`\lambda`$ so that $`\min\{F,H\}=\lambda I(\theta)`$ and $`H=\lambda J(\theta)`$. Ignoring $`L_t`$ in the first inequality of (E2) gives the equal-capacity comparison $`C\le2\lambda`$. Put $`c=C/\lambda-2`$ and $`B=(W+G)/\lambda`$. The inequality $`r h(O)\le C-\beta F+rW+G`$ and $`r h(O)\ge M-o(d)`$ show $`c=O(d)`$ and $`\theta\to\theta_*`$. To see uniqueness of $`\theta_*`$, the sign of the derivative of the equal-capacity quotient is the sign of $`\alpha(1-\theta)(2-\beta I)/(2-\theta)-\beta J`$. This last expression has derivative $`-\alpha(2-\beta I)/(2-\theta)^2\lt 0`$, is positive at zero, and at one is negative if $`\beta\gt 0`$ and zero if $`\beta=0`$.

For $x=t/a$, the constraints (E2) give a lower bound for the step increment of $H_t/\lambda$. After division by the mesh length $1/a$, this is the maximum of the three terms in

**(E4)**

```math
y'=\max\left\{
\frac{2+c-y-\alpha I(\theta)}{2-x},
\frac{2+c-(1+\alpha)y}{2-x},
\frac{2+c+B-(1+\alpha)y}{2+d-x}
\right\},
\qquad y(0)=0 .
```

For the first term we may truncate $F$ at $H$ because for $F>H$ the bound using $\alpha H_t$ already implies the truncated one. The third term uses $L_t\ge W+G-\ell b_{t+1}$. The explicit Euler map for (E4) is nondecreasing in its input for all sufficiently large $a$, by the bounded slopes of the three terms. Its solution approximates that Euler scheme with error $O(1/a)$ on $[0,1]$, uniformly for the bounded parameters used here. Indeed, the vector field is Lipschitz in $x$ and $y$ on the bounded solution range, so the local error is $O(a^{-2})$, and iterating the Lipschitz bound gives the error at time one. Hence the solution of (E4) satisfies $y(1)\le J(\theta)+O(1/a)$.

At $c=B=d=0$, the solution is $y_0(x)=I(x)$ on $[0,\theta]$ and $y_0(x)=I(\theta)+(x-\theta)w(\theta)$ thereafter. For each $\theta$, set

$$
K_\theta(x)=
\begin{cases}
(2-\theta)^\alpha/(2-x)^{2+\alpha}, &0\le x\le\theta,\\
(2-x)^{-2}, &\theta\le x\le1 .
\end{cases}
$$

Uniformly for $c,B=O(d)$, the terminal value has expansion

**(E5)**

```math
y(1)-J(\theta)
=c\int_0^1 K_\theta(x)\,dx
+\int_0^\theta K_\theta(x)(B-dw(x))_+\,dx+O(d^2).
```

For this expansion write $v=y-y_0$. The bounded perturbation of the vector field and its Lipschitz bound give $v=O(d)$ on $[0,1]$. At zero perturbation, the difference between the first and second branches has magnitude at least a fixed positive constant times $|x-\theta|$, since $w(x)\ge2^{-\alpha}$. The third branch at zero perturbation coincides with the second. Thus, outside an interval of width $O(d)$ about $\theta$, the maximum is between the second and third branches for $x<\theta$ and equals the first branch for $x>\theta$. For $x<\theta$ this gives
$v'= [-(1+\alpha)v+c+(B-dw(x))_+]/(2-x)+O(d^2)$.
For $x>\theta$ it gives $v'=(-v+c)/(2-x)$. On the excluded interval the error in using the respective equations is $O(d)$, since all branch differences there are $O(d)$. Integrating the two linear equations, with this total error $O(d^2)$, yields (E5).

Write $`K=K_{\theta_*}`$ and $`K_{\rm tot}=\int_0^1 K(x)\,dx`$. The first-order condition for $`\theta_*`$, valid also at $`\theta_*=1`$ when $`\beta=0`$, is $`\beta=M\alpha(1-\theta_*)/(2-\theta_*)`$. Using $`MJ(\theta_*)=2-\beta I(\theta_*)`$ and $`2-(1+\alpha)I(\theta_*)=(2-\theta_*)w(\theta_*)`$, integration gives $`K_{\rm tot}=1/M`$ and $`\int_0^{\theta_*}K/K_{\rm tot}=1-\beta/\alpha`$. Replacing $`\theta`$ by $`\theta_*`$ in the linear terms of (E5) gives an error $`o(d)`$. Using $`T\ge qW+G`$, $`F\ge\lambda I(\theta)`$ and $`H+T\le1`$, we obtain

**(E6)**

```math
r h(O)-M\le
\lambda\left[D_0 B-\frac{1}{K_{\rm tot}}\int_0^{\theta_*}K(x)(B-dw(x))_+\,dx\right]+o(d).
```

In particular, the contribution from $G$ before bounding it by the term $D_0 B$ is $(1-M)G$ since the bound on the remaining gain includes $G$ itself.

For $`B=du`$ the bracket in (E6) is $`d`$ times a concave function of $`u\ge0`$. Its unique maximum is at $`u_*=w(x_*)`$, where

**(E7)**

```math
\frac{1}{K_{\rm tot}}\int_{x_*}^{\theta_*}K(x)\,dx=D_0,\qquad
0\lt x_*\lt \theta_* .
```

This follows from $`0\lt D_0\lt 1-\beta/\alpha`$, the strict inequality being equivalent to $`q(M-\beta/\alpha)\gt 0`$. The function increases for $`u\le w(\theta_*)`$, its derivative strictly decreases between $`w(\theta_*)`$ and $`1`$, and it decreases for $`u\ge1`$. Its maximal value is $`\int_{x_*}^{\theta_*}Kw/K_{\rm tot}=\mathcal S`$, using $`K(x)w(x)=w(\theta_*)/(2-x)^2`$ on this interval. Integrating (E7) gives $`(2-\theta_*)/(2-x_*)=z_*`$. Since $`\lambda\to1/J(\theta_*)`$, (E6) proves the upper slope in (E1).

## Matching construction

Fix a sufficiently small $`d\gt 0`$ and let $`a\to\infty`$ with $`(b-a)/a\to d`$. Start with the $`a`$ pairs of greedy and comparison elements in the equal-capacity construction. Greedy uses label 1, the main comparison contains $`a`$ good same-element actions on label 2 and $`a`$ independent actions on label 1. Give each of $`\ell=b-a`$ additional independent label-2 comparison actions coverage singleton $`u_*`$. Choose the fraction of coverage-sharing steps to tend to $`\theta_d=\theta_*`$ if $`\beta\gt 0`$, and to $`\theta_d=1-2d/\alpha`$ if $`\beta=0`$. In either case $`\theta_d\gt x_*`$ for sufficiently small $`d`$. With $`p/a\to\theta_d`$, start at $`P_1=1`$. At step $`i\le p`$, choose the unique nonnegative $`\Delta_i`$ satisfying

**(E8)**

```math
(2a-i)\Delta_i+\ell[\min(u_*,P_i)-\min(u_*,P_i-\Delta_i)]=\alpha P_i,
\qquad P_{i+1}=P_i-\Delta_i .
```

Give each of the $2a-i$ still surviving main comparison actions a separate shared resource of weight $\Delta_i$ with the greedy action, and give each extra action the indicated decrease in its price as shared coverage. The main comparison actions each start with price one. For an action with total incoming shared coverage $v$, assign coverage singleton $v/\alpha$ and $g$-singleton $1-v/\alpha$. These are nonnegative because $\Delta_i\le\alpha P_i/(2a-i)$ and $\sum_{i=1}^{a-1}(2a-i)^{-1}<1$. Use the complementarity function $g(X)=(\sum_{o\in X}v_o-\beta\max_{o\in X}v_o)/r$ for the stated $g$-singletons $v_o$, with zero weights on the remaining actions and $\max\varnothing=0$.

After step $`p`$, keep the greedy price at $`P_{p+1}`$ and share only with the extra actions, bringing each to residual coverage $`q u_*`$. This is possible for large $`a`$. The limiting freeze-phase price is $`w(\theta_*)+O(d)`$, and $`w(\theta_*)\ge2^{-\alpha}\gt q\ge q u_*`$. The required decrease is at most $`\ell P_{p+1}`$ and the available total is $`\alpha(a-p)P_{p+1}`$. For $`\beta\gt 0`$ the frozen fraction stays positive as $`d\downarrow0`$. For $`\beta=0`$ its limiting budget per $`a`$ is $`2d P_{p+1}`$, larger than the required $`dP_{p+1}`$. Use private coverage to complete the greedy singletons and add vanishing private bonuses that force the prescribed early greedy steps. The extra actions have current price at most the prescribed greedy price, and after label 1 fills greedy can take every extra action. The remaining actions have zero available gain. The extra actions' shared fractions equal $`\alpha`$, and the main comparison still contains compatible positive $`g`$-weights witnessing $`\beta`$.

In the limit for fixed $`d`$, the early price $`P(x)`$ solves $`P'=-\alpha P/(2-x+d\,\mathbf 1_{\{P\lt u_*\}})`$ up to $`\theta_d`$, and stays constant thereafter. This follows from (E8) by Euler convergence on either side of the one crossing of $`u_*`$. The price is strictly decreasing before the freeze, with derivative bounded away from zero near the crossing, so the crossing mesh point converges as well. Let $`Y(x)=\int_0^x P(t)\,dt`$ and $`H=Y(1)`$ in units per $`a`$. Before the freeze the identity

$$
2=(1+\alpha)Y(x)+(2-x)P(x)-d(u_*-P(x))_+
$$

follows by differentiating and using the price equation. Let $`F=Y(\theta_d)-d(u_*-P(\theta_d))_+/\alpha`$, which is the total main comparison coverage per $`a`$. After the freeze, $`2=Y(x)+(2-x)P(x)+\alpha F`$. These identities give equality with the maximum in (E4) before and after the freeze, in unscaled units. Before the freeze, $`\alpha Y-d(u_*-P)_+`$ increases to $`\alpha F`$, so the first branch does not exceed the chosen price. After the freeze, $`\alpha(Y-F)\ge d(u_*-P)_+`$, so the other branches do not exceed it.

The comparison value multiplied by $`r`$ tends to $`2-\beta F+r d u_*`$ per $`a`$, since all comparison coverages are disjoint and the maximum $`g`$-weight term divided by $`a`$ vanishes. The greedy value tends to $`H+q d u_*`$ per $`a`$. Choose the canonical angle $`\theta`$ from $`F/H=I(\theta)/J(\theta)`$ and set $`\lambda=H/J(\theta)`$. For this construction $`\theta=\theta_*+O(d)`$ and $`\lambda=1+O(d)`$, by the bounded change of the price equation and the strictly positive derivative of $`I/J`$ near $`\theta_*`$, including at $`\theta_*=1`$. The first derivative of $`2-\beta I-MJ`$ vanishes at $`\theta_*`$, so the resulting change in this baseline term is $`O(d^2)`$. The terminal comparison (E5) is now an equality up to its $`O(d^2)`$ error, and the tail gain equals $`q d u_*`$. Thus the constructed comparison quotient has the upper slope in (E1). The actual optimum can only improve the comparison value. This proves the matching lower slope and completes the expansion.
