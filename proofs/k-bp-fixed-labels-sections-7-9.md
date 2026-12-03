# The sharp greedy approximation ratio for every fixed number of labels (Sections 7–9)

**English** · [简体中文](k-bp-fixed-labels-sections-7-9.zh-CN.md)

[Sections 1–3](k-bp-fixed-labels.md) · [Sections 4–6](k-bp-fixed-labels-sections-4-6.md) · **Sections 7–9**

## 7. A scalar recursion for the exact coefficient

Assume $`0\le\beta\lt \alpha\lt 1`$ and write $`b=\alpha-\beta`$, $`B=2+b`$, and $`\mu=b/\alpha`$. Keep $`q=1-\alpha`$, $`r=1-\beta`$ and the functions $`I,Q,J`$ from Section 6. A trial coefficient $`R`$ lies in $`[2,B]`$. Subtract $`R`$ times the denominator of (F2) from its numerator and call the result the trial surplus. A feasible point with positive trial surplus exists exactly when $`R\lt R_N`$.

### 7.1. Tail price

Let $`c_\alpha=(1-e^{-\alpha})/\alpha\gt 1/2`$. Given up to $`u\ge0`$ units of available incoming coverage, the tail has maximum surplus $`p_0(R)u`$, where

**(7.1)**

```math
p_0(R)=
\begin{cases}
0,&r/R\le q,\\[2pt]
R(1-q/s)/\alpha,&r/R\gt q.
\end{cases}
```

In the second case $`s`$ is the unique solution in $`(q,qe^\alpha)`$ of

**(7.2)**

```math
q+\frac{1-q/s-q\log(s/q)}{\alpha}=\frac rR.
```

Indeed, the tail uses some actual amount $`L\in[0,u]`$ and chooses $`W\ge L/\alpha`$. If $`r/R\le q`$, the cost $`\mathcal T_\alpha(W,L,0)`$ is at least $`qW`$ and the empty tail attains zero surplus. If $`L=0`$, its cost is $`c_\alpha W`$ and $`r-Rc_\alpha\lt 0`$. Now suppose $`r/R\gt q`$ and $`L\gt 0`$. Set $`s=1-L/W\in[q,1)`$ and let

```math
\Phi(s)=\int_0^1\max\{q,se^{-\alpha x}\}\,dx.
```

The tail surplus is $`W[r-R\Phi(s)]`$. Its derivative in $`W`$ at fixed $`L`$ is $`r-R\Psi(s)`$, where $`\Psi(s)=\Phi(s)+(1-s)\Phi'(s)`$. On $`[q,qe^\alpha]`$, the two integrand branches meet at $`x=\log(s/q)/\alpha`$, so

```math
\Phi(s)=q+\frac{s-q-q\log(s/q)}{\alpha},\qquad
\Psi(s)=q+\frac{1-q/s-q\log(s/q)}{\alpha}.
```

The interval has upper endpoint less than 1 because $`\log q+\alpha\lt 0`$. Here $`\Psi'(s)=q(1-s)/(\alpha s^2)\gt 0`$, and the endpoint values are $`q`$ and $`c_\alpha`$. For $`s\ge qe^\alpha`$, $`\Phi(s)=c_\alpha s`$ and $`\Psi(s)=c_\alpha`$. Since $`r/R\lt c_\alpha`$, the unique maximizer for $`L\gt 0`$ has $`W=L/(1-s)`$ with $`s`$ from (7.2). Its surplus is $`RL\Phi'(s)=p_0(R)L`$. This price is positive, so the optimum uses $`L=u`$. Formula (7.1) is continuous at $`r/R=q`$ since $`s\downarrow q`$ there.

### 7.2. Backward elimination and the sign test

For an ordinary stage define its surplus per unit scale, maximum outgoing coverage per unit scale, and maximum incoming coverage per unit scale, respectively, by

```math
U_R(\theta)=2-\beta I(\theta)-RJ(\theta),\qquad
A(\theta)=\alpha Q(\theta),\qquad
C(\theta)=\frac{\alpha}{q}\bigl(2-I(\theta)\bigr).
```

The function $`C`$ is strictly positive because $`0\le I\le1`$. Each unit actually sent into an ordinary stage contributes $`\mu`$ to the numerator of (F2). Starting from (7.1), make $`N-2`$ updates using

**(7.3)**

```math
\begin{aligned}
p_{j+1}(R)
 &=\max\left\{\,p_j(R),\ \mu+\max_{0\le\theta\le1}\frac{U_R(\theta)+p_j(R)A(\theta)}{C(\theta)}\right\},\\ \Delta_N(R)&=\max_{0\le\theta\le1}
\bigl\{U_R(\theta)+p_{N-2}(R)A(\theta)\bigr\}.
\end{aligned}
```

Then $`R_N`$ is the unique zero of $`\Delta_N`$ on $`[2,B]`$, and $`\Gamma_N=r/R_N`$.

To justify the updates, consider a suffix consisting of $`j`$ ordinary stages and the tail. Give it a coverage budget $`u`$ from earlier stages. The flows in (F1) can send this budget to any stage in the suffix, with unused coverage allowed. At the start, the suffix is just the tail, whose optimum is $`p_0u`$. Inductively, assume the suffix has maximum surplus $`p_j u`$ for every $`u\ge0`$, attained also when $`u=0`$. Add one ordinary stage immediately before it. Allocate $`z\in[0,u]`$ to this stage, with $`z\le\lambda C(\theta)`$, and leave the rest available to the suffix. The stage produces at most $`\lambda A(\theta)`$ for later stages. Because $`p_j\ge0`$, providing the entire available budget $`u-z+\lambda A(\theta)`$ to the suffix gives the best possible surplus for fixed $`\theta,\lambda,z`$. The suffix can use any part of that budget. Its chosen incoming amounts can be split between the two sources in any proportions consistent with their budgets, since (F1) allows an edge from every earlier stage to every later stage. The full surplus for these choices is

**(7.4)**

```math
p_j u+(\mu-p_j)z+\lambda\bigl[U_R(\theta)+p_jA(\theta)\bigr].
```

If any bracket is positive, set $`u=z=0`$ and take a positive stage scale. This gives positive surplus with no external input and, by zeroing any earlier stages, proves $`R\lt R_N`$. Increasing the scale makes the unnormalized surplus arbitrarily large, so the price interpretation applies only up to this first failed sign test. If all brackets are nonpositive, the smallest allowed scale $`\lambda=z/C(\theta)`$ maximizes (7.4) for fixed $`z,\theta`$. Optimizing $`\theta`$ and then the affine expression in $`z`$ gives an optimum at $`z=0`$ or $`z=u`$. These choices correspond to sending the budget directly into the suffix or passing it through the new stage with its incoming budget saturated. They realize (7.3) and give zero maximum surplus at $`u=0`$, as required for the next induction.

For the full instance the first stage receives no external input. If no failed test occurs before it, positivity of the last test is exactly the condition for positive trial surplus. One may also run all the formal updates after a failed test to evaluate (7.3). The sequence of formal prices is nondecreasing in $`j`$, and $`A(\theta)\ge0`$, so every later maximum bracket is at least the first positive one. Thus $`\Delta_N(R)\gt 0`$ exactly for $`R\lt R_N`$.

The function $`\Delta_N`$ is continuous since the tail price is continuous and all $`\theta`$-maxima use the compact interval $`[0,1]`$. The tail price is nonincreasing in $`R`$ because it maximizes the surplus at unit input over a feasible set independent of $`R`$. For trial values $`R'\gt R`$, (7.3) and $`J(\theta)\gt 0`$ give $`p_j(R')\le p_j(R)`$ by induction. Consequently

```math
\Delta_N(R')\le
\Delta_N(R)-(R'-R)\min_{0\le\theta\le1}J(\theta).
```

This is strict decrease. A single nonzero stage with no coverage flows and a small positive angle gives a coefficient greater than 2, since $`\bigl[(2-\beta I)/J\bigr]'_{\theta=0}=\alpha-\beta\gt 0`$. The universal exchange bound gives $`R_N\le B`$. The sign characterization and continuity now give $`\Delta_N(R_N)=0`$, with negative sign above the root, so bisection on $`[2,B]`$ determines $`R_N`$.

### 7.3. Evaluating the angle optimizations

Set $`k_j=R-\alpha p_j`$ and $`M_R=\beta+R`$. For a trial angle write

**(7.5)**

```math
\begin{aligned}
h_R(k)&=2-\min_{0\le\theta\le1}
\{M_R I(\theta)+kQ(\theta)\},\\ d_R(k)&=\min_{0\le\theta\le1}
\frac{M_R I(\theta)+kQ(\theta)-2}{2-I(\theta)}.
\end{aligned}
```

The current maximum bracket is $`h_R(k_j)`$ and its maximum after division by $`C(\theta)`$ is $`-q\,d_R(k_j)/\alpha`$. Hence the update in (7.3) becomes

**(7.6)**

```math
k_{j+1}=\min\{k_j,\ R-b+q\,d_R(k_j)\}.
```

For each accepted test, $`h_R(k_j)\le0`$ gives $`k_j\ge2`$ by taking $`\theta=0`$. The same angle gives $`d_R(k)\le(k-2)/2`$, so whenever $`k\ge2`$,

```math
R-b+q\,d_R(k)-k\le R-B-(1-q/2)(k-2)\le0.
```

Thus a version that checks $`h_R(k_j)`$ at every step can simply use $`k_{j+1}=R-b+q\,d_R(k_j)`$ after each accepted test. This simplified update can also run through every stage to compute the final sign. While $`k_j\ge2`$, the sequence is nonincreasing. If $`k_j\lt 2`$, the bound $`k_{j+1}\le 2+q(k_j-2)/2\lt 2`$ keeps all remaining tests positive. Since $`h_R(k)`$ is nonincreasing in $`k`$ and $`h_R(k)\ge2-k`$, a positive test remains positive up to the final stage in either case. All $`k`$ values used are positive. The initial value is $`R`$ or $`Rq/s\gt 0`$, and for $`k\ge0`$ the fraction in $`d_R(k)`$ is at least $`-1`$, giving $`R-b+q\,d_R(k)\ge R-r\gt 0`$.

The angle optimizations in (7.5) therefore use $`k\gt 0`$. Put $`w(\theta)=(1-\theta/2)^\alpha`$ and $`\eta(\theta)=\alpha(1-\theta)/(2-\theta)`$. Then $`I'=w`$ and $`Q'=-(1+\eta)w`$. Dividing the derivative of $`M_R I+kQ`$ by $`w\gt 0`$ gives $`M_R-k(1+\eta)`$, a strictly increasing function of $`\theta`$. Write $`g=M_R/k-1`$. The minimum is at $`\theta=0`$ if $`g\ge\alpha/2`$, at $`\theta=1`$ if $`g\le0`$, and at $`\theta=(\alpha-2g)/(\alpha-g)`$ otherwise.

For the quotient in $`d_R(k)`$, the derivative has the sign of $`-E_{R,k}(\theta)`$, where

```math
E_{R,k}(\theta)=k\bigl[(2-I(\theta))(1+\eta(\theta))-Q(\theta)\bigr]-2(M_R-1).
```

In fact, the derivative is $`-w(\theta)E_{R,k}(\theta)/(2-I(\theta))^2`$. The identity $`Q'=-(1+\eta)w`$ gives

```math
E'_{R,k}(\theta)=k(2-I(\theta))\eta'(\theta)\lt 0.
```

Use $`\theta=0`$ if $`E_{R,k}(0)\le0`$ and $`\theta=1`$ if $`E_{R,k}(1)\ge0`$. Otherwise solve the unique monotone equation $`E_{R,k}(\theta)=0`$ on $`(0,1)`$. Each trial requires at most $`N-2`$ such angle solves, one direct angle evaluation for the final test, and the tail calculation (7.1)–(7.2).

### 7.4. Maximizers and the two-label case

At the root choose a first-stage angle attaining $`\Delta_N(R_N)=0`$ and any positive first-stage scale. The optimizing decisions in (7.4) then recover maximizing parameters for (F1)–(F2). Whenever coverage enters an ordinary stage, take its scale equal to the input divided by $`C(\theta)`$ and choose the angle giving the second term of the update. For an accepted trial (7.6) shows that the second term of the price update is at least the first. Thus a maximizing choice can send the outgoing coverage to the immediately following stage and saturate its incoming bound. If no outgoing coverage is available, zero later scales are allowed. When $`p_0\gt 0`$ the tail uses all the coverage sent to it and $`W=L/(1-s)`$. When $`p_0=0`$ one may leave the last outgoing budget unused and take $`L=W=0`$. By the matching construction in Section 6, these maximizing parameters give instances using exactly $`N`$ labels that approach $`r/R_N`$.

For $`N=2`$ no ordinary stage is eliminated. The condition $`\Delta_2(R)=0`$ is

```math
\min_{0\le\theta\le1}
\bigl\{(\beta+R)I(\theta)+(R-\alpha p_0(R))Q(\theta)\bigr\}=2.
```

This is the two-label scalar equation. In (F2) itself, with only one ordinary scale $`\lambda\gt 0`$, the best tail loss at fixed $`W`$ is $`L=\alpha\min\{W,\lambda Q(\theta)\}`$ because increasing $`L`$ can only lower the tail cost. Writing $`z=W/\lambda`$ then gives the two-label denominator
$`J(\theta)+\int_0^1\max\{qz,(z-\alpha Q(\theta))e^{-\alpha x}\}\,dx`$
and numerator $`2-\beta I(\theta)+rz`$. The same expression holds for $`z\le Q(\theta)`$ because the integral then equals $`qz`$. Setting $`\lambda=0`$ permits only a tail with $`L=0`$, whose coefficient is $`r/c_\alpha\lt 2`$ when $`W\gt 0`$.

### 7.5 When a positive tail is necessary

Let $`R_N^0`$ be the maximum in (F2) subject to $`W=L=0`$. It is the root of the same recursion (7.3) with $`p_0`$ fixed at zero. The two roots satisfy

**(7.7)**

```math
R_N^0=R_N \quad\Longleftrightarrow\quad r/q\le R_N,\qquad
R_N^0\lt R_N \quad\Longleftrightarrow\quad r/q\gt R_N.
```

When $`r/q\le R_N`$, including equality, (7.1) already gives $`p_0(R_N)=0`$, so the restricted root is $`R_N`$. The matching family can have tail gain exactly zero in every finite instance. In the construction of Section 6, set $`W=L=0`$, give the final label capacity $`\sum_j m_j`$, and omit the final-label comparison and competing elements introduced for the positive tail. Keep the early comparison actions on the final label. Use strictly decreasing private bonuses only along the early greedy path, and put both small exact-curvature witness actions on the first label. They are too small to be selected before that label fills and are then infeasible. After the early stages, every remaining feasible action has zero marginal, so every tail tie rule gives zero further gain. The comparison assignment still fits its capacities.

Now take $`r/q\gt R_N`$ and work at $`R=R_N`$, where (7.1) gives $`p_0(R)\gt 0`$. Write $`V_p(\theta)=U_R(\theta)+pA(\theta)`$, $`M_R=\beta+R`$, and $`k=R-\alpha p`$. Suppose first that $`N\gt 2`$. The strict hierarchy gives $`R_N\gt R_2`$, and in the two-label formula the choice $`\theta=1,W=0`$ gives $`R_2\ge 2/I(1)-\beta`$. Hence $`2-M_R I(1)\lt 0`$. For every $`p\ge0`$, the derivative of the intermediate quotient $`V_p/C`$ at $`\theta=1`$ has the sign of

```math
k(2-I(1))-2(M_R-1)\le 2-M_R I(1)\lt 0.
```

The inequality uses $`k\le M_R`$. Every maximizing angle is therefore less than $`1`$ and has $`Q\gt 0`$. For $`p'\lt p`$ the maximum of $`V_{p'}/C`$ is strictly smaller than that of $`V_p/C`$, by comparing at any maximizing angle for $`p'`$. Both branches of the update in (7.3) are thus strictly increasing in $`p`$. Replacing $`p_0(R_N)`$ with zero strictly decreases the price in every subsequent update. The final test also strictly decreases. At a maximizing angle less than $`1`$ for the smaller price, the positive $`Q`$ gives a strict comparison with the larger price. At angle $`1`$ the value is already $`2-M_R I(1)\lt 0`$, while the unrestricted final test is zero.

For $`N=2`$ the final test follows $`p_0`$ directly. Choose a maximizing angle for the zero price. An angle less than $`1`$ gives a strict increase at positive price. If the angle is $`1`$, its value does not depend on $`p`$, while the derivative of $`V_p`$ there is $`-w(1)(\beta+\alpha p)\lt 0`$ for $`p\gt 0`$. Angles slightly below $`1`$ then have strictly larger value. In both cases the restricted final test at $`R_N`$ is negative, proving $`R_N^0\lt R_N`$. Since $`R_N^0\le R_N`$, (7.7) also gives $`r/q\gt R_N`$ if and only if $`r/q\gt R_N^0`$.

For an original greedy trajectory, let $`H`$ be the gain through the step at which just one label is still open, and let $`T`$ be the remaining gain. Use zero elements to complete the trajectory if needed. In the extraction of (C3), discard the transfers to the tail and set $`W=L=G=0`$. The early comparison contribution is then bounded by $`R_N^0\sum_i b_i\le R_N^0 H`$. For the recorded tail comparison actions, (C2) gives $`T\ge qW+G`$, so $`rW+G\le (r/q)T`$. Thus for the actual optimum $`O`$,

```math
r h(O)\le R_N^0 H+(r/q)T.
```

In particular, if $`r/q\gt R_N`$, every sequence approaching the worst ratio satisfies

**(7.8)**

```math
\liminf\frac{T}{H+T}\ge
\frac{R_N-R_N^0}{r/q-R_N^0}\gt 0.
```

If $`r/q\lt R_N`$, the same inequality with $`R_N^0=R_N`$ implies $`T/(H+T)\to0`$ in every such sequence. At $`r/q=R_N`$, the family with identically zero tail still attains the infimum in the limit.

Since $`R_N`$ strictly increases to $`B`$ from below, every finite $`N\ge2`$ requires a positive tail fraction exactly when

```math
r/q\ge B \quad\Longleftrightarrow\quad \alpha(1+\alpha-\beta)\ge1.
```

When $`r/q\lt B`$, zero-tail families suffice for all sufficiently large $`N`$. For $`\beta=0`$, the cutoff for requiring a positive tail at every finite $`N`$ is $`\alpha=(\sqrt5-1)/2`$. For example, $`(\alpha,\beta)=(3/5,0)`$ has $`r/q=5/2`$. The two-label zero-tail optimum is at $`\theta=1`$, with $`R_2^0=(8/5)/(1-2^{-8/5})\lt 5/2`$ because $`25^5\lt 2^8\cdot9^5`$. For three labels, the choice $`\theta_1=\theta_2=0`$, $`(\lambda_1,\lambda_2)=(1,1/5)`$, $`F_{12}=3/5`$, and $`W=L=0`$ gives $`R_3^0\ge5/2`$. Thus the two-label infimum needs positive tail gain, while three labels already admit a matching family with zero tail gain.

## 8. A product for the leading asymptotic constant

Fix $`0\le\beta\lt \alpha\lt 1`$ and put $`\rho=q/2`$. Use the scalar recursion in Section 7, so $`k_0(R)=R-\alpha p_0(R)`$ and
$`h_{R_N}(k_{N-2}(R_N))=0`$ at the exact coefficient. Define

```math
u_0=k_0(B)-2,\qquad
\phi(x)=q\,d_B(2+x),\qquad
u_{j+1}=\phi(u_j)\quad(j\ge0).
```

Then $`u_j\gt 0`$ for all $`j`$. The leading constant in Section 5 is given by the convergent product

**(8.1)**

```math
\mathcal L_{\alpha,\beta}
=u_0\prod_{j=0}^{\infty}\frac{\phi(u_j)}{\rho u_j},
\qquad
K_{\alpha,\beta}
=\frac{r(1-\rho)}{B^2\rho^2}\,\mathcal L_{\alpha,\beta}.
```

Both quantities are strictly positive. Truncating the product at the first $`m`$ factors incurs relative error $`O_{\alpha,\beta}(\rho^m)`$. The approximation of the finite-label ratio has the expansion

**(8.2)**

```math
\Gamma_N-\frac rB
=K_{\alpha,\beta}\rho^N
\bigl[1+O_{\alpha,\beta}(N\rho^N)\bigr].
```

### 8.1. The recursion at the universal coefficient

The strict two-label gap in Section 4 gives $`R_2\lt B`$. By the sign test in Section 7, $`h_B(k_0(B))\lt 0`$. Since $`h_B(k)\ge2-k`$ by taking $`\theta=0`$, this implies $`u_0\gt 0`$. At $`R=B`$, we have $`M_B=2+\alpha`$. The function

```math
(2+\alpha)I(\theta)+2Q(\theta)-2
```

is zero at $`\theta=0`$. Its derivative is $`\alpha w(\theta)\theta/(2-\theta)`$, which is positive for $`\theta\gt 0`$. For $`x\gt 0`$, adding $`xQ(\theta)`$ makes the expression positive at $`\theta=0`$ as well. Thus $`d_B(2+x)\gt 0`$. Evaluating the quotient defining $`d_B(2+x)`$ at $`\theta=0`$ yields $`\phi(x)\le \rho x`$. It follows that $`0\lt u_j\le u_0\rho^j`$. The simplified update in Section 7 gives $`k_j(B)=2+u_j`$ at each step, and all its sign tests are strictly negative.

We will use the following estimates for both angle optimizations. For $`\varepsilon,x\ge0`$, let

```math
F_{\varepsilon,x}(\theta)
=(2+\alpha-\varepsilon)I(\theta)+(2+x)Q(\theta)-2.
```

At $`\theta=0`$, the derivative of $`F_{\varepsilon,x}`$ divided by $`w`$ is $`-\varepsilon-(1+\alpha/2)x`$. This normalized derivative grows with slope $`(2+x)\alpha/(2-\theta)^2\ge\alpha/2`$. For the quotient $`F_{\varepsilon,x}/(2-I)`$, use the function $`E_{B-\varepsilon,2+x}`$ from Section 7. Its initial value is $`(1+\alpha)x+2\varepsilon`$ and its derivative is at most $`-\alpha/2`$, since $`2-I\ge1`$. These bounds put both minimizing angles at $`O_\alpha(x+\varepsilon)`$ as $`x+\varepsilon\downarrow0`$. Up to either minimizing angle, the corresponding derivative has magnitude $`O_\alpha(x+\varepsilon)`$, by monotonicity of the normalized derivative or of $`E`$. Integrating from $`\theta=0`$ gives

**(8.3)**

```math
\min_\theta F_{\varepsilon,x}(\theta)
=x+O_\alpha((x+\varepsilon)^2),\qquad
d_{B-\varepsilon}(2+x)
=x/2+O_\alpha((x+\varepsilon)^2).
```

In particular, $`\phi(x)=\rho x+O_\alpha(x^2)`$. Each product factor in (8.1) is positive and at most one, and its distance from one is $`O_\alpha(u_j)`$. Since $`\sum_j u_j\lt \infty`$, the product converges to a positive limit. The product through the first $`m`$ factors equals $`u_m/\rho^m`$ after multiplication by $`u_0`$. The sum of the omitted factor deviations is $`O_{\alpha,\beta}(\rho^m)`$, so

**(8.4)**

```math
u_m=\mathcal L_{\alpha,\beta}\rho^m
\bigl[1+O_{\alpha,\beta}(\rho^m)\bigr].
```

### 8.2. Comparing the finite-label root with $`B`$

The starting value $`k_0(R)`$ is locally Lipschitz near $`B`$. In fact, the unit-input tail price has the representation

```math
p_0(R)=
\max\left\{0,\ \sup_{W\ge1/\alpha}
\bigl[rW-R\mathcal T_\alpha(W,1,0)\bigr]\right\}.
```

This follows by homogeneity in the amount of coverage the tail uses. The tail cost satisfies $`\mathcal T_\alpha(W,1,0)\ge c_\alpha(W-1)`$. Since $`r-Bc_\alpha\lt 0`$, the supremum may be restricted to a common bounded $`W`$ interval for all $`R`$ sufficiently close to $`B`$. The objective on this interval is affine in $`R`$, with uniformly bounded slopes. Taking its maximum together with zero proves the Lipschitz claim.

Write $`m=N-2`$, $`\varepsilon=B-R_N\gt 0`$, and $`x_j=k_j(R_N)-2`$ for $`j\le m`$. Every sign test along the root recursion is nonpositive because the formal prices $`p_j(R_N)`$ are nondecreasing in $`j`$ and the last sign test is zero. It follows that $`x_j\ge0`$ and that we can use the simplified update

```math
x_{j+1}=-\varepsilon+q\,d_{B-\varepsilon}(2+x_j).
```

The tail price is nonincreasing in $`R`$, so $`x_0\le u_0`$. The function $`d_R(k)`$ is nondecreasing in both $`R`$ and $`k`$, by its definition as a minimum of functions with those monotonicities. Induction gives $`x_j\le u_j`$. At $`\theta=0`$ the quotient defining $`d_{B-\varepsilon}(2+x_j)`$ is $`x_j/2`$. For $`m\ge1`$ we therefore have $`0\le x_m\le-\varepsilon+\rho u_{m-1}`$ and $`\varepsilon\le u_0\rho^m`$. At the root, $`\min_\theta F_{\varepsilon,x_m}(\theta)=0`$. Applying (8.3) and absorbing the term $`O(x_m^2)`$ as $`x_m\to0`$ yields $`x_m=O_{\alpha,\beta}(\varepsilon^2)`$.

Set $`v_j=(u_j-x_j)/\varepsilon`$. The Lipschitz estimate for $`k_0`$ bounds $`v_0`$ uniformly as $`N\to\infty`$. To compare $`d_B(2+u_j)`$ and $`d_{B-\varepsilon}(2+x_j)`$, evaluate both objectives at a minimizing angle for the first objective for a lower bound on their difference, and at a minimizing angle for the second objective for an upper bound. At any common angle their objective difference, divided by $`\varepsilon`$, is

**(8.5)**

```math
\frac{I(\theta)}{2-I(\theta)}
+v_j\frac{Q(\theta)}{2-I(\theta)}.
```

Here $`0\le I/(2-I)\le1`$ and $`0\le Q/(2-I)\le1/2`$. The latter upper bound follows because $`2Q+I`$ starts at 2 and has derivative $`-w(1+2\eta)\lt 0`$. It follows from the recurrence and (8.5) that $`0\le v_{j+1}\le1+q+\rho v_j`$, so the $`v_j`$ are bounded independently of $`j\le m`$ and large $`N`$. Both minimizing angles in (8.5) are $`O_\alpha(u_j+\varepsilon)`$ by the preceding angle estimates. Since the two coefficient functions in (8.5) have bounded derivatives and begin at 0 and $`1/2`$, respectively,

```math
v_{j+1}=1+\rho v_j+O_{\alpha,\beta}(u_j+\varepsilon),
```

uniformly for $`j\lt m`$. Iterating and using $`u_j\le u_0\rho^j`$ gives

```math
v_m=\frac{1}{1-\rho}
+O_{\alpha,\beta}\!\left(
\rho^m+\sum_{j\lt m}\rho^{m-1-j}(\rho^j+\varepsilon)\right)
=\frac{1}{1-\rho}+O_{\alpha,\beta}((m+1)\rho^m).
```

Now $`u_m/\varepsilon=v_m+x_m/\varepsilon`$ with $`x_m/\varepsilon=O_{\alpha,\beta}(\varepsilon)`$. Combining this estimate with (8.4) gives

```math
B-R_N=(1-\rho)\mathcal L_{\alpha,\beta}\rho^{N-2}
\bigl[1+O_{\alpha,\beta}(N\rho^N)\bigr].
```

Using $`\Gamma_N-r/B=r(B-R_N)/(BR_N)`$ proves (8.2). All estimates in this section hold with the curvature pair fixed.

## 9. The curvature boundary

For $`\beta\lt 1`$ the general exchange used in Section 4 gives

```math
r h(O)\le [2+(\alpha-\beta)_+]h(S),\qquad t_+=\max(t,0).
```

Indeed, maintain a feasible hybrid assignment containing the greedy prefix. When inserting a greedy action, remove the same-element conflict and then, if needed, one action from the chosen label to free capacity. If the greedy action is already present, retain it. Write $`X,Y`$ for the sums of the $`f,g`$ marginals of the comparison actions at the greedy prefixes where they are removed or retained. Each is individually feasible there, so $`X+Y\le2h(S)`$. The singleton bounds give $`qf(O)\le X`$ and $`rg(O)\le Y`$. Telescoping over hybrid assignments also gives $`f(O)\le X+\alpha F_{\rm ins}`$, where $`F_{\rm ins}`$ is the sum of the greedy $`f`$ marginals over insertion steps. Each deletion loses at most its charged marginal, each insertion gains at least $`q`$ times its greedy $`f`$ marginal, and every retained action's greedy marginal is already included in $`X`$. If $`r\le q`$, use $`rf(O)\le X`$. If $`r\gt q`$, average the two $`f`$ inequalities with weights $`\beta/\alpha`$ and $`(\alpha-\beta)/\alpha`$, respectively. This yields $`rf(O)\le X+(\alpha-\beta)F_{\rm ins}`$. The displayed bound follows from $`F_{\rm ins}\le h(S)`$.

The following two-label constructions extend to any $`N\ge2`$ by giving other labels positive capacities and defining their actions to leave both components unchanged. Equivalently, evaluate each component on the projection to the first two labels. This preserves the full-domain curvatures. For $`\beta\lt 1`$ use nonnegative complementarity weights $`v_a`$ and set

```math
g_v(X)=\frac{\sum_{a\in X}v_a-\beta\max_{a\in X}v_a}{r},\qquad
\max\varnothing=0.
```

The marginal of an action of weight $`v`$ lies in $`[v,v/r]`$ and grows with the maximum weight in the background. A pair of compatible unit-weight actions witnesses actual curvature $`\beta`$ in the examples below. All resources and weights not specified have value zero.

**$`0\le\alpha\le\beta\lt 1`$.** Take $`n\ge2`$ pairs of elements $`(u_i,v_i)`$ and capacities $`(n,n)`$ on the first two labels. The actions $`(u_i,2),(v_i,1)`$ have unit complementarity weight. Add modular gain $`1+\varepsilon`$ to $`(u_i,1)`$ in the $`g`$ component. On an assignment having $`t`$ elements on these two labels, set $`f(0)=0`$ and $`f(t)=\eta[1+q(t-1)]`$ for $`t\ge1`$, with $`\eta,\varepsilon\gt 0`$. This monotone concave count function has actual curvature $`\alpha`$. Greedy first selects all $`(u_i,1)`$ and then all $`(v_i,2)`$ because their remaining $`f`$ marginals are positive. Its value is $`f(2n)+n(1+\varepsilon)`$. The $`2n`$ unit-weight actions form a feasible comparison with value $`f(2n)+(2n-\beta)/r`$. Taking $`n\to\infty`$ and $`\eta,\varepsilon\to0`$ gives $`r/2`$.

**$`\alpha=1,\ \beta\lt 1`$.** Take $`n\ge2`$ triples $`(u_i,v_i,w_i)`$ and capacities $`(n,2n)`$. The action $`(u_i,1)`$ covers a unit resource and private weight $`\varepsilon\gt 0`$. The action $`(v_i,2)`$ covers just that same unit resource, so its marginal can drop to zero. Give unit complementarity weight to $`(u_i,2)`$ and $`(w_i,1)`$. Greedy selects all $`(u_i,1)`$, after which every remaining gain is zero. The comparison using $`(u_i,2),(v_i,2),(w_i,1)`$ for all $`i`$ has value $`n+(2n-\beta)/r`$. The greedy value $`n(1+\varepsilon)`$ gives the limiting ratio $`r/(3-\beta)`$.

**$`\beta=1`$.** Use two elements $`u,v`$ and actions $`a=(u,1)`$, $`b=(u,2)`$, $`c=(v,1)`$. Let $`g(X)=\varepsilon\mathbf1_{a\in X}+\mathbf1_{\{b,c\}\subseteq X}`$ with $`\varepsilon\gt 0`$. The marginal of $`b`$ increases from zero to one in the presence of $`c`$. Give $`f`$ the values $`0,\varepsilon,(2-\alpha)\varepsilon`$ on projected sizes $`0,1,2`$. Its actual curvature is $`\alpha`$. The first greedy choice is uniquely $`a`$. It blocks $`b`$ on the same element, so the final greedy value is at most $`(3-\alpha)\varepsilon`$. The pair $`\{b,c\}`$ is feasible for **any** positive capacity vector and gives value at least one. Letting $`\varepsilon`$ decrease to zero proves $`\Gamma_N=0`$, including with a prescribed positive capacity vector.
