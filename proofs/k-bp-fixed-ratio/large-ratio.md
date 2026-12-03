# An exact two-label formula for sufficiently unequal capacities

[Main results](fixed-ratio.md) · [简体中文](large-ratio.zh-CN.md) · [The exact conditional value of a single-label tail](conditional-tail.md) · [An explicit threshold for the large-ratio formula](threshold.md) · [An explicit threshold](large-certificate.md) for $`(\alpha,\beta)=(0.9,0.2)`$

An action assigns an element to a label. A legal assignment contains at most one action per element. The total objective is $h=f+g$, where both components are normalized, nonnegative and monotone, $f$ has diminishing marginals and $g$ has increasing marginals under compatible extensions. The two curvatures are measured on the entire legal domain. Greedy selects a maximum-marginal action that still fits the individual capacities at each step and stops when no feasible action remains.

Fix actual submodular and supermodular curvatures $0\le\beta<\alpha<1$. Write $q=1-\alpha$, $r=1-\beta$, and $c_\alpha=(1-e^{-\alpha})/\alpha$. We work in the positive-tail region $r/q>M$, where

```math
w(\theta)=(1-\theta/2)^\alpha,\qquad
I(\theta)=\int_0^\theta w(x)\,dx,\qquad
Q(\theta)=(1-\theta)w(\theta),\qquad
J(\theta)=I(\theta)+Q(\theta),\qquad
M=\max_{0\le\theta\le1}\frac{2-\beta I(\theta)}{J(\theta)}.
```

For a horizon $t\ge0$, define

```math
\Phi_t(W,L,G)=\int_0^t\max\{qW+G,(W-L+G)e^{-\alpha x}\}\,dx.
```

Let $\Gamma_{\le K}$ be the worst greedy ratio over all finite instances with two positive integer capacities of ratio at most $K$. The ratio of the capacities here and below is the larger divided by the smaller. Let $\gamma(1,K)$ be the limiting worst ratio for positive integer capacity pairs whose smaller capacity tends to infinity and whose ratio tends to $K$. The fixed-proportions theorem establishes this limit and lets us use the pair $(n,\lfloor Kn\rfloor)$ to compute it.

**Theorem.** There exists a finite $K_0=K_0(\alpha,\beta)>1$ such that for every real $K\ge K_0$,

**(1)**

```math
\Gamma_{\le K}=\gamma(1,K)=\frac r{R_K},\qquad
R_K=\max_{\substack{0\le\theta\le1\\ z\ge0}}
\frac{2-\beta I(\theta)+rz}
{J(\theta)+\Phi_{K/(K-1)}(z,\alpha Q(\theta),0)} .
```

The lower bound applies to every finite pair of capacities with ratio at most $K$ and every greedy tie rule. The matching construction uses capacities $(n,\lfloor Kn\rfloor)$ and approaches the coefficient as $n\to\infty$ at fixed $K$, with the given actual curvatures and the same value under every tie rule.

## Prefix comparison with the total number of actions

Pad by zero elements to fill both capacities. Let $`m`$ be the step when the first label fills, and let $`d`$ be the number of further steps. Write $`s_i`$ for the greedy action at step $`i`$, $`S_t=\{s_1,\ldots,s_t\}`$ for the prefix, $`a_i`$ for the increase at step $`i`$, $`H=\sum_{i=1}^m a_i`$ and $`T`$ for the remaining greedy gain. Fix a positive optimum $`O`$. Let $`D`$ contain as many actions of $`O`$ of the second label on elements unused at step $`m`$ as possible, up to $`d`$. Write $`\ell=|D|`$, $`P=O\setminus D`$, and set

```math
W=f(D),\quad L_t=W-f(D\mid S_t),\quad L=L_m,\quad
F=f(P\mid D),\quad G_P=\sum_{o\in P}g(\{o\}),\quad G_D=\sum_{o\in D}g(\{o\}),\quad
C=F+G_P .
```

All the conditional values are on compatible assignments. The conditional exchange estimate from the two-label proof gives, for $0\le t<m$,

**(2)**

```math
qF\le X_t,\qquad F\le X_t+\alpha f(S_t)-L_t,\qquad
0\le L_{t+1}-L_t\le\alpha\,\Delta_{s_{t+1}}f(S_t),
```

where $X_t$ sums the $f$-marginals of actions in $P$, each at $S_t$ if its element is unused, or immediately before greedy assigns its element otherwise. The same argument gives $L\le\alpha W$.

For the revised prefix estimate, let $b_i=\min_{1\le j\le i}a_j$, $H^b_t=\sum_{i=1}^t b_i$, and $H^b=H^b_m$. A future selected action is feasible at all earlier prefixes. Diminishing $f$-marginals imply that its $f$-marginal at its own step is at most $b_i$. Thus $f(S_t)\le H^b_t$ and $H^b_t-L_t/\alpha$ is nonnegative and nondecreasing. For a comparison action until the end of its eligibility in the prefix, its $f$-marginal plus its $g$-singleton is also nonincreasing, and at each earlier eligible step it is bounded by that step's actual greedy gain. Its recorded value is therefore at most $b_i$ if recorded at step $i$, or $b_{t+1}$ if recorded at $S_t$.

At step $`m`$, at most $`m`$ actions in $`P`$ are on unassigned elements. At most the first capacity of them use the first label, and at most $`m`$ minus that capacity use the second label, by the choice of $`D`$. Also $`|O|\le m+d`$, so $`|P|\le \min\{2m,m+d-\ell\}`$. Put $`p=(m-d+\ell)_+`$ and $`\delta=p/m`$. If $`j_t`$ of the first $`t`$ greedy steps assign comparison elements in $`P`$, then $`X_t+G_P`$ is at most the sum of $`b_i`$ at those $`j_t`$ steps plus $`(|P|-j_t)b_{t+1}`$. For each of the other $`t-j_t`$ steps we have $`b_i\ge b_{t+1}`$. It follows from (2) that

**(3)**

```math
C\le H^b_t+(2m-p-t)b_{t+1}+\alpha\min\{H^b_t,k_b\},
\qquad k_b=\min\{F,H^b-L/\alpha\}.
```

Indeed, (2) bounds $F-X_t$ by both $\alpha F$ and $\alpha(H^b_t-L_t/\alpha)$, and the latter expression increases weakly to $\alpha(H^b-L/\alpha)$. It is also bounded by $\alpha H^b_t$.

Choose $`\theta_b`$ by $`k_b/H^b=I(\theta_b)/J(\theta_b)`$ and put $`\lambda_b=H^b/J(\theta_b)`$. The first gain is positive because all singletons are initially feasible and a positive optimum with $`r\gt 0`$ forces a positive singleton. It follows that $`H^b\gt 0`$. The ratio $`I/J`$ increases continuously from zero to one, so the angle is well defined. For readability write $`I_b=I(\theta_b)`$, $`Q_b=Q(\theta_b)`$, and $`J_b=J(\theta_b)`$. The scalar comparison behind (3) uses $`y'=C-y-\alpha\min\{y,k_b\}`$ with $`y(0)=0`$. With a denominator $`u\ge2`$, the step of length $`-\log(1-1/u)`$ increases the flow by at most its initial derivative divided by $`u`$, since the derivative decays at least exponentially with rate one. The corresponding discrete update is increasing in its input because its slopes are at least $`1-(1+\alpha)/u\gt 0`$. Consequently $`H^b`$ is at least the flow endpoint at the sum of the step lengths.

Taking $p=0$ in (3) preserves the inequality. Its time horizon is $\log2$. At $C=2\lambda_b$ the flow reaches $H^b$ at time $\log2$ with derivative $\lambda_b w(\theta_b)$. To see this, in the coordinate $x=2(1-e^{-s})$ the flow follows $\lambda_b I(x)$ until $x=\theta_b$ and then has constant $x$-derivative $\lambda_b w(\theta_b)$. At all later times the right-hand side as a function of $y$ has slope $-1$, since $H^b\ge k_b$. Comparing flows with $C'\ge C$ gives an ordered difference $e(s)\ge0$ satisfying $(C'-C)-(1+\alpha)e\le e'\le(C'-C)-e$. Thus at each positive time the endpoint is strictly increasing in $C$ and is Lipschitz with constant at most one. The horizon $\log2$ gives $C\le2\lambda_b$.

When $p<m$, use the full denominator in (3). The horizon is exactly $\log((2m-p)/(m-p))$. At $C=2\lambda_b$ the additional growth over $H^b$ is $\lambda_b w(\theta_b)\delta/(2-\delta)$, which is at least $2^{-\alpha}H^b\delta/(2-\delta)$ because $w\ge2^{-\alpha}$ and $J\le1$. The Lipschitz bound on the flow thus yields

**(4)**

$$
C\le 2\lambda_b-c_bH^b,\qquad
c_b=2^{-\alpha}\frac{\delta}{2-\delta}.
$$

In particular the loss in the prefix coefficient is at least a constant times $\delta H^b$.

## Lower bound at large capacity ratios

Write $`R_*`$ for the unrestricted sharp coefficient, given by the quotient in (1) with horizon $`1`$. Its unique maximizing parameters are $`(\theta_*,z_*)`$, where $`z_*\gt Q(\theta_*)\gt 0`$ and $`s_*=(z_*-\alpha Q(\theta_*))/z_*\in(q,qe^\alpha)`$. For a sequence whose greedy ratios tend to $`r/R_*`$, the two-label stability theorem gives, in the original normalization $`\lambda=H/J(\theta)`$,

**(5)**

```math
\frac{H}{H+T}\ \longrightarrow\ \frac{J(\theta_*)}{J(\theta_*)+\Phi_1(z_*,\alpha Q(\theta_*),0)}\gt 0,\qquad
\liminf\frac{d-\ell}{m}\ge1,\qquad
\frac{W-L+G_D}{H}=O(1).
```

Section 7.1 of the fixed-proportions proof establishes the following additional consequence for every such sequence. For all sufficiently late instances $\ell>0$ and the full tail horizon is valid:

**(6)**

$$
T\ge \Phi_{d/\ell}(W,L,G_D).
$$

In this lemma the initial coefficients are $A_0=W-L+G_D$ and $B_0=qW+G_D$. For the full horizon $t=u/v$, $u$ is the number of steps left and $v$ the number of actions in $D$ still available. The proof first truncates to horizon $1$ while $u>v$. Near equality forces the total gain of unmatched steps during this part to be small, so the exponential branch dominates on a fixed interval near zero. The resulting strict potential decrease bound also forces the total matched gain in this part to be small. Consequently $t=1+o(1)$ there. The strict decrease bound for matched steps then remains valid at the full horizon, and unmatched steps satisfy the usual potential bound. The lemma is used only along sequences approaching the unrestricted bound.

The new normalization agrees asymptotically with the original one on these sequences. In fact $`C\le2\lambda_b`$, $`F\ge\lambda_b I_b`$, and $`L\le\alpha\lambda_b Q_b`$. Combining them with the ordinary tail bound $`T\ge\Phi_1(W,L,G_D)`$ and $`R_*c_\alpha\gt 1`$ gives $`rh(O)\le R_*(H^b+T)`$ by the same variational comparison as for $`H`$. Thus $`0\le H-H^b\le (H+T)-rh(O)/R_*=o(H)`$ by (5). The original cutoff $`\min\{F,H-L/\alpha\}`$ differs from $`k_b`$ by at most $`H-H^b`$. The strict continuity of $`I/J`$ and its inverse therefore gives $`\theta_b-\theta\to0`$ and $`\lambda_b/\lambda\to1`$. In particular (5) gives $`A_0=O(H^b)`$ and $`\delta\to0`$.

For each $`K\gt 1`$, let $`t_K=K/(K-1)`$. The maximization in (1) has a solution because its quotient is bounded above by the unrestricted one, which tends uniformly in $`\theta`$ to $`r/c_\alpha\lt 2`$ as $`z\to\infty`$. The value at $`z=0`$ can be $`M\gt 2`$, so all maximizers lie in a common bounded $`z`$ interval. Also $`R_K\le R_*`$ and $`R_K\to R_*`$ by testing $`(\theta_*,z_*)`$.

Suppose there were arbitrarily large real $K$ with a finite counterexample to the bound $rh(O)\le R_K(H+T)$. Choose such instances along a sequence $K\to\infty$. Because $R_K\to R_*$ and the unrestricted guarantee applies to every instance, the counterexamples approach the unrestricted bound. Thus (4) applies eventually, since $\delta\to0$, and so does (6).

If the capacities have ratio at most $K$, then $d\le Km$. By the definition of $\delta$, $d-\ell\ge(1-\delta)m$. Thus

**(7)**

$$
\frac d\ell\ge\frac{K}{K-1+\delta},
\qquad
\left(t_K-\frac d\ell\right)_+
\le\frac{K\delta}{(K-1)(K-1+\delta)}\le \frac{4\delta}{K}\qquad(K\ge2).
$$

Since $A_0\ge B_0\ge0$, $A_0$ bounds the integrand of $\Phi_t(W,L,G_D)$ at every nonnegative time. Equations (6) and (7) give $\Phi_{t_K}(W,L,G_D)\le T+4A_0\delta/K$. Put $z_b=W/\lambda_b$. From $L\le\alpha\lambda_b Q_b$, and because adding $G_D$ to the two branches raises their maximum at least by $G_De^{-\alpha x}$, we have

**(8)**

$$
\lambda_b\bigl[J_b+\Phi_{t_K}(z_b,\alpha Q_b,0)\bigr]+c_\alpha G_D
\le H^b+\Phi_{t_K}(W,L,G_D).
$$

Equation (4), $F\ge\lambda_b I_b$, and $r g(O)\le G_P+G_D$ show that

**(9)**

$$
\begin{aligned}
rh(O)
&\le \lambda_b(2-\beta I_b+rz_b)+G_D-c_b H^b\\
&\le R_K\bigl[H^b+\Phi_{t_K}(W,L,G_D)\bigr]-c_bH^b\\
&\le R_K(H+T)+4R_K A_0\delta/K-c_bH^b .
\end{aligned}
$$

The second line uses (8), (1), and $R_Kc_\alpha>1$ since $R_K\ge M>2$. Along the putative counterexamples $R_K\le R_*$ and $A_0=O(H^b)$. Also $c_b\ge 2^{-\alpha-1}\delta$. Thus the last two terms in (9) sum to a nonpositive number for sufficiently large $K$, including the case $\delta=0$. This contradicts the choice of the sequence. It proves the finite lower bound for every $K$ above some finite threshold depending only on the curvatures.

## Matching the lower bound

By compactness and uniqueness at horizon $`1`$, every maximizing pair $`(\theta_K,z_K)`$ in (1) converges to $`(\theta_*,z_*)`$ as $`K\to\infty`$. Therefore, for sufficiently large $`K`$, $`z_K\gt Q(\theta_K)\gt 0`$ and $`z_K/(K-1)\lt w(\theta_K)`$. Fix such a $`K`$. In the positive-tail construction from the two-label proof, take $`n`$ main greedy elements, $`2n`$ main comparison actions, $`\ell=\lfloor Kn\rfloor-n`$ new tail comparison elements and $`d=\lfloor Kn\rfloor`$ tail competitors. Label 1 has capacity $`n`$ and label 2 has capacity $`d`$. The comparison assignment uses $`n`$ main comparison actions and the $`\ell`$ new comparison actions on label 2. It fits both capacities. Let $`p_n/n\to\theta_K`$ with $`1\le p_n\lt n`$ and write $`l_n`$ for the frozen prefix price. Put $`Q_n=(n-p_n)l_n/n`$, $`z_n=\max\{z_K,Q_n\}`$ and $`B_n=nz_n/\ell`$. The initial marginal of each tail comparison action after the prefix is $`y_0=B_n-\alpha nQ_n/\ell`$, and the competitors use

```math
y_{j+1}=\max\{qB_n,(1-\alpha/\ell)y_j\},\qquad 0\le j\lt d.
```

Give competitor $`j+1`$ singleton $`y_j+\eta_n`$ for $`\eta_n=\min\{d^{-2},(B_n-y_0)/2\}\gt 0`$. It shares $`y_j-y_{j+1}`$ with each tail comparison action. The resulting shared fraction is at most $`\alpha`$ for each competitor and each tail comparison action. As in the original proof, main comparison actions certify the actual values of both curvatures. The new singletons are at most $`B_n\to z_K/(K-1)\lt w(\theta_K)`$; the minimum original prefix price tends to $`w(\theta_K)`$. Hence after sufficiently large $`n`$ the tail actions never interfere with the prefix. The bonuses give strict comparisons against the tail comparison actions. Ties among prescribed tail competitors occur only at the floor, where they have identical gains and zero shared weight.

The constructed comparison assignment has $r$ times its value divided by $n$ tending to $2-\beta I(\theta_K)+rz_K$. The greedy prefix gain divided by $n$ tends to $J(\theta_K)$. Since $d/\ell\to t_K$ with $K$ fixed, the tail gain divided by $n$ tends by Riemann summation to $\Phi_{t_K}(z_K,\alpha Q(\theta_K),0)$. The normalized bonuses vanish. The actual optimum is at least the constructed comparison value, so the limiting worst ratio along these capacity pairs is at most $r/R_K$. The lower bound for all finite instances and $\Gamma_{\le K}\le\gamma(1,K)$ give both equalities in (1).

## A scalar equation

For sufficiently large $K$ one can replace the denominator in (1) by

$$
J(\theta)+\Phi_1(z,\alpha Q(\theta),0)+\frac{qz}{K-1}.
$$

This denominator is no larger than the one in (1). The quotient with this replacement is still bounded above by the unrestricted quotient, and its maximizers converge to $`(\theta_*,z_*)`$. Since $`s_*\lt qe^\alpha`$, for sufficiently large $`K`$ the constant branch already dominates for $`x\ge1`$ at each of those maximizers. The two denominators are then equal there, proving the replacement.

The original scalar elimination applies with the effective trial weight $`r/R-q/(K-1)`$ in place of $`r/R`$. For completeness, at a trial $`R`$ near $`R_*`$ and sufficiently large $`K`$, this weight lies in $`(q,c_\alpha)`$. For $`Q\gt 0`$ the maximum of the trial tail surplus over $`z`$ is attained at $`z=\alpha Q/(1-s)`$, where $`s\in(q,qe^\alpha)`$ solves the first equation below. Its value is $`R(1-q/s)Q`$. This follows by differentiating the tail integral after the substitution $`s=1-\alpha Q/z`$. For $`0\le z\le Q`$ the surplus increases in $`z`$, and for $`Q=0`$ its maximum is zero. Consequently the following equations determine $`R_K`$ near $`R_*`$:

**(10)**

```math
q+\frac{1-q/s-q\log(s/q)}{\alpha}=\frac rR-\frac q{K-1},
\qquad
\max_{0\le\theta\le1}
\left\{2-(\beta+R)I(\theta)-\frac{Rq}{s}\,Q(\theta)\right\}=0 .
```

The first left-hand side is strictly increasing in $s$ on this interval. The final residual after optimizing the angles is the maximum of the trial numerator minus $R$ times the positive denominator, so it is strictly decreasing in $R$. This gives a unique root and the same angle optimization as in the unrestricted formula.
