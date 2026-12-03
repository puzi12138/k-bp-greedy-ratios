# A free-boundary formula for the sharp odd-label equal-capacity limit

**English** · [简体中文](odd-equal-free-boundaries.zh-CN.md) · [Theorems and certificates](README.md)

Let $`N=2k+1`$ with $`k\ge1`$. Each label has capacity $`n`$, and an element can receive at most one label. Greedy repeatedly selects a feasible assignment of largest marginal gain for a normalized monotone objective $`f+g`$. The marginals of $`f`$ decrease and those of $`g`$ increase along compatible extensions. Their actual curvatures satisfy $`0\le\beta\lt \alpha\lt 1`$. Write $`\Gamma_{N,n}`$ for the infimum of the greedy-to-optimum ratio over finite instances with positive optimum and all tie choices at these parameters, and write $`\gamma_N^{=}`$ for its limit as $`n\to\infty`$. Set $`D=k+1`$, $`q=1-\alpha`$, $`r=1-\beta`$, and $`\mu=1-\beta/\alpha`$.

## The finite-parameter formula

**Theorem.** For every odd $`N\ge3`$ and $`0\le\beta\lt \alpha\lt 1`$, including the positive-tail region $`\gamma_{2k}^{=}\gt q`$, the sharp limit is

**(1)**

```math
\frac{r}{\gamma_N^{=}}
=1+\mu\alpha+
\sup\frac{\sum_{j=1}^{D-1}a_j-\mu K}{H}.
```
The supremum runs over the scalar trials below. Each of the $`D`$ stages needs at most two free endpoints, so the number of real parameters is $`O(N)`$, independent of the capacities. In exact real arithmetic, each trial requires finitely many scalar operations, powers, logarithms, and univariate polynomial sign tests. Trials yield asymptotically matching families with each prescribed equal capacity $`n`$, strict greedy choices, and the given actual curvatures. The supremum can also be taken as a maximum by admitting $`K=0`$ and allowing the initial piece at that boundary to be affine or of the form $`H-my+A y^2`$. [Attainment and the zero-deficit initial segment](attainment.md)

Choose ordered prices $`1=a_0\ge a_1\ge\cdots\ge a_D=0`$, cumulative costs $`H_0=0,H_1,\ldots,H_D=H\gt 0`$ with $`a_j\le H_j-H_{j-1}\le a_{j-1}`$, and a positive deficit bound $`K`$. Define the obstacle $`G`$ and the height contribution $`g(y)`$ of the extra comparison columns by

**(2)**

```math
G(y)=\max_{0\le j\le D}(H_j-jy),\qquad
g(y)=\sum_{j=1}^{D-1}\{\min(y,a_j/q)-\min(y,a_j)\},\qquad 0\le y\le1 .
```
The trial reconstructs a continuous convex function $`J`$ on $`[0,1]`$, above $`G`$ and with $`J(a_j)=H_j-ja_j`$. Extend $`J`$ by zero from 1. It must satisfy the following height inequality, using the right derivative at each price.

**(3)**

```math
\mathcal L J(y):=(1+\alpha)J(y)-\alpha yJ'_+(y)
\ \ge\ F_J(y):=\frac{J(qy)}q-\frac{\alpha^2H}{q}-K-g(y).
```

For each stage of positive price width, write $`m_j=H_j-H_{j-1}`$. On $`[a_j,a_{j-1}]`$ either set $`J=G`$ throughout, or choose an open interval with endpoints $`a_j\le u_j\lt m_j\lt v_j\le a_{j-1}`$. Set $`J=G`$ outside this interval. On the open interval use

**(4)**

```math
\alpha yJ'(y)=(1+\alpha)J(y)-J(qy)/q+\alpha^2H/q+K+g(y).
```
Require a contact interval of positive length starting at zero. Compute from left to right, with the incoming value of each arc determined by continuity. Retain the trial if $`J`$ is continuous and convex, has the prescribed contacts and supporting slopes $`-j`$ at $`a_j`$, and satisfies (3). Section 4 gives the finite tests for these conditions. When $`\gamma_{2k}^{=}\le q`$, the previously established even-label recursion gives the same value as (1). [Equal-capacity theorem and the positive-tail threshold](https://github.com/puzi12138/k-bp-greedy-ratios/blob/cdf882df616f94eb1475fa1c04013dfad5fa475c/proofs/k-bp-fixed-n-directions/equal.md)

## 1. The cut formula and the equal-capacity limit

The finite standard deadline table has $`Dn`$ greedy rows, with one comparison action due at each row and $`n`$ extra comparison actions due at each row $`jn`$, $`1\le j\lt D`$. An action can still compete at its deadline. The table theorem gives the exact sharp coefficient for every tie rule. Coverage shared between pairs of actions and a complementarity term realize a feasible table. Vanishing private perturbations give strict greedy choices, and an independent pair of actions calibrates the actual curvatures. At fixed nonincreasing row prices $`b_i\ge0`$, the numerator of the inverse coefficient $`r/\Gamma_{N,n}`$ is the sum of all comparison deadline prices, plus $`\mu W`$ for the maximum allowed shared weight $`W`$, minus $`\beta b_1`$. The denominator is the sum of the row prices. [Finite deadline theorem, (E1)–(E2)](https://github.com/puzi12138/k-bp-greedy-ratios/blob/cdf882df616f94eb1475fa1c04013dfad5fa475c/proofs/k-bp-fixed-n-directions/equal.md) · [Fixed-price cut formula, §1](https://github.com/puzi12138/k-bp-greedy-ratios/blob/cdf882df616f94eb1475fa1c04013dfad5fa475c/proofs/k-bp-three-two-level.md#1-eliminating-shared-weights-at-fixed-prices)

Divide counts by $`n`$ and scale prices into $`[0,1]`$. For the corresponding continuous problem, let the row prices of stage $`j`$ form a unit-mass measure $`\nu_j`$ supported on $`[a_j,a_{j-1}]`$, and write $`\nu=\sum_j\nu_j`$. The total row cost is $`H=\int p\,d\nu(p)`$. The extra comparison group at stage $`j\lt D`$ has unit mass and price $`a_j`$. The call function $`J(y)=\int(p-y)_+\,d\nu(p)`$ records the integrated upper tail of the prices. For a cut at height $`y`$, the deficit from the full row supply $`\alpha H`$ is

**(5)**

```math
K_\nu(y)=\alpha\int_{p\le y}p\,d\nu(p)
-\int \min\{(y-p)_+,\,\alpha p/q\}\,d\nu(p)-g(y).
```
At a plateau the cut at its beginning leaves all rows of that price below the cut, giving the weak inequality $`p\le y`$ in (5). Both subtracted terms are nondecreasing in $`y`$. Between consecutive row prices the first term is constant. For a discrete profile, maximizing (5) over heights gives exactly the largest deficit from the finite cuts after division by $`n`$.

Set $`A(y)=H-J(y)=\int\min(p,y)\,d\nu(p)`$. The two integrals in (5), before their prefactors, are $`A(y)+yJ'_+(y)`$ and $`A(qy)/q-A(y)`$. Substitution gives (3) from $`K_\nu(y)\le K`$. The maximum deficit $`K_J=\sup_y K_\nu(y)`$ is nonnegative since the cut at zero has deficit zero. The continuous numerator is $`H+\sum_{j\lt D}a_j+\mu(\alpha H-K_J)`$, giving the expression in (1) with $`K=K_J`$. Increasing a zero deficit bound to any positive $`K`$ preserves feasibility and lowers the candidate coefficient by $`\mu K/H`$. The supremum over positive $`K`$ includes the value approached at $`K_J=0`$.

To pass from finite to continuous prices, assign mass $`1/n`$ to each row, set $`a_j=b_{jn}`$ for $`j\lt D`$, and use $`a_D=0`$. The normalized finite numerator includes the singleton correction $`-\beta b_1/n\le0`$. This gives the bound for every capacity and every tie choice.

Conversely, let $`b(t)`$ be the nonincreasing quantile function of $`\nu`$ on $`[0,D]`$, with $`b(j)=a_j`$ at integer boundaries. Choose finite prices $`b_i=b(i/n)`$ for $`1\le i\le Dn`$. The step function with these right-end samples differs from $`b`$ in $`L^1`$ by at most $`1/n`$ by monotonicity. For each height $`y`$, the function $`p\mapsto p\mathbf1_{\{p\gt y\}}`$ is nondecreasing and lies in $`[0,1]`$, so its right-end sum differs from the integral by at most $`1/n`$, uniformly in $`y`$. This controls the prefix supply term in the shared-weight cuts. The comparison kernel in (5) is Lipschitz in $`p`$ with constant at most $`\max(1,\alpha/q)`$, and the extra prices are exact. The minimum shared-weight cut thus differs by at most $`[\alpha+\max(1,\alpha/q)]/n`$. The costs converge to $`H`$, and the singleton correction has magnitude at most $`\beta/n`$. The finite deadline theorem gives strict matching families along every integer $`n\to\infty`$. Taking trials arbitrarily close to the supremum yields the sharp ratio.

## 2. Prescribed costs and a minimal solution

For the price measures the top $`j`$ units of row mass cost $`H_j`$, so $`J(a_j)=H_j-ja_j`$ and $`-j`$ supports $`J`$ at $`a_j`$. These conditions give $`J\ge G`$. For the chosen stage costs the obstacle itself passes all of these contacts. Placing the unit mass of stage $`j`$ at the single price $`H_j-H_{j-1}`$ gives the call function $`G`$.

Conversely, let $`J`$ be convex with the specified contacts and $`J\ge G`$. Extend it to the right by zero from 1 and to the left by $`H-D y`$ from zero. The extensions preserve convexity because $`J\ge0`$, $`J(1)=0`$, $`J(0)=H`$, and $`J\ge H-D y`$. Its right derivative is minus the mass strictly above each price for a measure of total mass $`D`$ on $`[0,1]`$. At each $`a_j`$, the supporting slope $`-j`$ places $`j`$ between the masses strictly above and at or above that price. Distributing boundary atoms in descending stage order assigns the top $`j`$ units to the first $`j`$ stages. This includes repeated prices, zero, and 1. The differences of adjacent contact costs give the total costs of the resulting unit-mass measures.

Fix feasible prices, costs, and $`K\gt 0`$. For a fixed continuous source $`F`$ on $`[0,1]`$, let

**(6)**

```math
S_F(y)=\max_{y\le s\le1}
\left\{(y/s)^cG(s)+y^c\int_y^s\frac{F(u)}{\alpha u^{c+1}}\,du\right\}.
```
Here $`c=(1+\alpha)/\alpha`$ and $`0\lt y\le1`$. The integrating factor $`y^{-c}`$ shows that any continuous, locally Lipschitz supersolution of $`\mathcal L X\ge F`$ above $`G`$ dominates $`S_F`$. The choice $`s=y`$ gives $`S_F\ge G`$. Write $`y^{-c}S_F(y)+\int_1^yF(u)/(\alpha u^{c+1})\,du`$ as the running future maximum of the same expression with $`G`$ in place of $`S_F`$. This maximum is nonincreasing, so the upper right derivative of $`S_F`$ is at most $`[(1+\alpha)S_F-F]/(\alpha y)`$. Where $`S_F(y)\gt G(y)`$, a maximizer $`s`$ is separated from $`y`$, and the future maximum is constant on a neighborhood of $`y`$. Equality in the differential bound holds there.

Let $`X`$ be a convex input between $`G`$ and a feasible reference $`J_{\rm ref}`$, and use $`F=F_X`$ from (3). Positivity of the delayed term gives $`S_F\le S_{F_{J_{\rm ref}}}\le J_{\rm ref}`$. The bounds $`G\le S_F\le J_{\rm ref}`$ fix all prescribed contacts and give the continuous extension $`S_F(0)=H`$. They also give $`F(1)\le F_{J_{\rm ref}}(1)\le0`$.

On each closed interval between successive distinct boundary prices take the lower convex envelope $`E`$ of $`S_F`$. It lies between $`G`$ and $`S_F`$ and agrees with both at the boundary prices. The prescribed supporting lines of $`G`$ make the joined envelopes globally convex. The source $`F`$ is convex on each interval because $`X`$ is convex and the downward slope changes of $`-g`$ occur only at the boundary prices.

To verify $`\mathcal L E\ge F`$, first consider an interior contact with $`S_F`$. The right derivative of $`E`$ is bounded above by the upper right derivative of $`S_F`$. On an open gap between contact points, the convex envelope is an affine segment. Its slope is bounded by the upper right derivative of $`S_F`$ at each endpoint interior to the interval because the affine line supports the envelope and the envelope lies below $`S_F`$. The same bound holds at a left boundary price. At a right boundary price $`a_j\lt 1`$, the segment slope is at most $`-j`$, because the envelope is above the prescribed supporting line to the left. The right slope of $`G`$ is at least $`-j`$ and at most the upper right derivative of $`S_F`$ there. At a right endpoint of 1 the segment has slope at most zero and $`F(1)\le0`$. At zero the inequality uses $`F(0)=(1+\alpha)H-K`$. Thus $`\mathcal L E`$ computed with the segment slope dominates $`F`$ at both endpoints. It is affine along the segment, so convexity of $`F`$ proves the inequality throughout. At joining prices, contact with $`S_F`$ gives the bound with the actual right slopes. By the minimality in (6), $`E=S_F`$.

Iterate $`J_0=G`$ and $`J_{h+1}=S_{F_{J_h}}`$ with these endpoint values. The iterates are convex, increase with $`h`$, and are bounded above by $`J_{\rm ref}`$. Their slopes lie in $`[-D,0]`$, giving uniform convergence to a continuous convex $`J_*`$. For two frozen sources the uniform difference between their operators in (6) is at most the uniform difference between the sources divided by $`1+\alpha`$, by direct integration of the kernel. Thus $`J_*=S_{F_{J_*}}`$. The inequality at 1 passes to the limit, and $`J_*`$ is feasible. Every feasible reference bounds the iteration above, so $`J_*`$ is the minimal feasible function. The expression in (1) depends only on the scalar data.

## 3. Contact intervals and the low-price endpoint

On the price interval $`[a_j,a_{j-1}]`$ the stage means $`m_i=H_i-H_{i-1}`$ for $`i\lt j`$ are at least $`y`$, and the means for $`i\gt j`$ are at most $`y`$. Hence $`G(y)=\sum_i(m_i-y)_+=H_{j-1}-(j-1)y+(m_j-y)_+`$. Its only possible interior corner is $`m_j`$. On each side the nonnegative difference $`J_*-G`$ is convex and vanishes at the exterior price endpoint. If it also vanishes at $`m_j`$, the entire stage is a contact interval. Otherwise its positive set is one open arc containing $`m_j`$. Equation (6) gives equality in (3) along this arc, yielding (4). A zero-width interval has no arc, and a stage mean at a price endpoint gives full contact by convexity. This proves the bound of $`D`$ open arcs in total and at most two free endpoints per stage.

The initial affine piece of $`G`$ has the form $`H-j_*y`$, with $`j_*=\min\{j:H_j=H\}`$. Choose $`\eta\gt 0`$ within that piece with $`D\eta\le K/2`$. Since $`J_*(qy)\le H`$ and $`g(y)\ge0`$, we have $`\mathcal L G-F_{J_*}\ge K/2`$ there. For $`0\lt y\le\eta/2`$ and a choice of $`s\ge\eta`$ in (6), the gain over choosing $`s=y`$ is bounded by

**(7)**

```math
(y/\eta)^c [J_*(\eta)-G(\eta)]
-\frac{K}{2(1+\alpha)}[1-(y/\eta)^c]\le0 .
```
The first term follows from (6) at $`\eta`$, and the second from integrating the bound on $`\mathcal L G-F_{J_*}`$ between $`y`$ and $`\eta`$. For the sign use $`J_*(\eta)-G(\eta)\le D\eta`$ and $`2^c-1\gt 1+\alpha`$. A choice of $`s`$ between $`y`$ and $`\eta`$ also gives no gain by the same bound. Thus $`J_*=G`$ on the initial interval $`[0,\eta/2]`$.

## 4. Finite evaluation of a trial

Starting with the initial contact interval, integrate each arc in (4) with left endpoint $`a\gt 0`$ on successive intervals ending at $`a/q,a/q^2,\ldots`$, stopping at the arc endpoint. The delayed price $`qy`$ lies in the part of the curve already determined at the start of each step. Subdivide at the breaks of $`g`$ and at $`q^{-1}`$ times the breaks of the known delayed expression. Each resulting interval uses multiplication by $`y^{-c}`$ to solve an ordinary linear equation. Its solution has the form $`A_0+A_1y+y^cP(\log y)`$ with a polynomial $`P`$. This class contains the affine obstacle and is preserved under $`y\mapsto qy`$. The integrating factor requires only powers and integrals of $`P(\log y)\,dy/y`$. The finite step count depends on the positive arc endpoints and $`q`$.

Check continuity, the values and supporting slopes $`-j`$ at $`a_j`$, and that derivatives have no downward jumps. On each computed piece the sign of $`J''`$ is the sign of $`c(c-1)P+(2c-1)P'+P''`$ at $`\log y`$, so checking convexity uses polynomial nonnegativity on finitely many closed intervals. Convexity and the supporting lines give $`J\ge G`$. On each affine contact piece $`\mathcal L G`$ is affine using that piece's slope, and $`F_J`$ is convex between the specified boundary prices. The inequality at both endpoints with that slope suffices. On computed arcs (3) holds with equality. At joints use the actual right slope, including slope zero at 1. At zero the inequality follows from $`J(0)=H`$ and $`K\gt 0`$.

Every retained trial produces a feasible call function and the construction of §1. Sections 2 and 3 give a retained representative for every feasible set of continuous scalar data with positive $`K`$. Taking the supremum proves (1). For three labels one can reduce the optimization to two scalar parameters. An explicit formula follows on an open part of the positive-tail region. [Two-parameter formula for three labels](three-label-two-parameters.md) · [Explicit three-label branch](three-label-branch.md)

## 5. A finite-capacity error bound

For every odd $`N\ge3`$ and integer $`n\ge1`$,

**(8)**

```math
0\le \frac{r}{\gamma_N^{=}}-\frac r{\Gamma_{N,n}}
\le \frac{(\alpha-\beta)(1+\alpha)+\beta}{q n}.
```
To prove the upper bound, take a near-optimal continuous profile with $`T=\sum_{j\lt D}a_j-\mu K\gt 0`$. Such profiles exist since putting all first-stage mass at price one and all later mass at zero gives inverse coefficient 2, while $`1+\mu\alpha\lt 2`$. The condition $`T\gt 0`$ gives $`a_1\gt 0`$, so rescale to $`a_1=1`$. Cap all prices at $`B=1/q`$. For $`y\lt B`$ this leaves (5) unchanged. At $`y=B`$ the first stage has mass one and contributes at most $`\alpha B`$ to the deficit before counting the extra comparisons. The first extra group contributes exactly $`\alpha B`$ with a minus sign. All other row prices are at most one and contribute nonpositively, since $`B\ge p/q`$ implies their column kernels equal $`\alpha p/q`$. At larger heights the deficit cannot increase. Thus capping preserves the bound $`K`$, and lowering the cost can only improve $`T/H`$.

In stage $`j`$ take the ascending quantiles at $`i/n`$ for $`0\le i\lt n`$, setting the quantile at zero to $`a_j`$. Reverse the order within each stage. The extra deadline prices are exact and $`1\le H_n\le H`$. Write $`F_n,F`$ for the cumulative row masses of the resulting finite profile, divided by $`n`$, and of the continuous profile. At any height $`y`$ only a stage with $`a_j\le y\lt a_{j-1}`$ can contribute a nonzero discrepancy. The lower quantile rule gives $`0\le E(y):=F_n(y)-F(y)\le1/n`$, including at the price boundaries. Using $`A_n(y)-A(y)=-\int_0^y E`$ in the height formula, the discrete deficit minus the continuous deficit equals $`\alpha yE(y)+(\alpha^2/q)\int_0^{qy}E-(1+\alpha)\int_{qy}^y E`$. Its supremum for $`y\le B`$ is at most $`\alpha(1+\alpha)B/n`$. Above $`B`$ the discrete deficit is nonincreasing.

The singleton correction costs at most $`\beta B/n`$. Compared with the capped profile, the discrete coefficient is at least $`1+\mu\alpha+(T-[(\alpha-\beta)(1+\alpha)+\beta]B/n)/H_n`$. The inequalities $`1\le H_n\le H`$ and $`T\gt 0`$ give (8) on passing to the supremum. The lower bound in (8) is the finite-to-continuous bound of §1.
