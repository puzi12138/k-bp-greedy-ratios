# Equal capacities admit one linear program and, for even label counts, a scalar recursion

[Main theorem](capacity-directions.md) · [简体中文](equal.zh-CN.md)

Fix $`N\ge2`$ and actual curvatures $`0\le\beta<\alpha<1`$. Write $`q=1-\alpha`$, $`r=1-\beta`$, and $`U=2+\alpha-\beta`$. Let $`\Gamma(C)`$ be the infimum of the greedy-to-optimum ratio over finite instances with capacity vector $`C`$ and positive optimal value. Let $`\Gamma_N=r/R_N`$ be the sharp ratio when the positive capacities of $`N`$ labels vary freely, and write $`\gamma_N^{=}=\lim_{n\to\infty}\Gamma(n,\ldots,n)`$ for the equal-capacity direction on $`N`$ labels.

Every finite equal-capacity problem is solved by one linear program. For $`N=2m`$, the limiting ratio is also given by a scalar recursion with $`m`$ ordinary stages. For $`N=2m+1`$, it equals the even-label value when $`\gamma_{2m}^{=}\le q`$, and is strictly below the capacity-unrestricted $`(m+1)`$-label ratio when $`\gamma_{2m}^{=}>q`$.

## One exact finite linear program

Let $`n`$ be the capacity of each label, put $`m=\lfloor N/2\rfloor`$ and $`L=\lceil N/2\rceil n`$. Use $`L`$ greedy rows and $`Nn`$ comparison columns. There is one comparison column with deadline $`i`$ for every row $`i=1,\ldots,L`$. There are an additional $`n`$ comparison columns with deadline $`jn`$ for each $`j=1,\ldots,m`$. Write $`d_o`$ for the deadline of a comparison column $`o`$, which is the last step at which its action competes.

Take nonnegative row prices $`b_i`$, comparison weights $`x_o,y_o`$, and shared weights $`w_{io}`$ for $`i<d_o`$. Take $`u\ge0`$. Impose

**(E1)**

```math
\begin{aligned}
b_1\ge\cdots\ge b_L,\qquad &\sum_{i=1}^L b_i=1,\qquad u\ge y_o,\\
\sum_{o:d_o>i}w_{io}&\le\alpha b_i &&(1\le i\le L),\\
\sum_{i\lt d_o}w_{io}&\le\alpha x_o &&(\forall o),\\
x_o+y_o-\sum_{i\lt t}w_{io}&\le b_t &&(1\le t\le d_o).
\end{aligned}
```

Let $`P_{N,n}`$ be the maximum of $`r\sum_o x_o+\sum_o y_o-\beta u`$ in (E1). Then

**(E2)**

```math
\Gamma(\underbrace{n,\ldots,n}_{N})=\frac r{P_{N,n}}.
```

The program has $`O(N^2n^2)`$ variables and constraints. All variables relevant to the maximum are bounded since $`x_o+y_o\le b_1\le1`$ and one can take $`u=\max_o y_o`$. The maximum is positive, for example by choosing all row prices equal and comparison weights entirely in $`y`$.

**Extraction.** Pad with zero-value actions to fill the comparison $`O`$ and the chosen greedy path $`S`$ to capacity. In the actual trajectory an action of $`O`$ expires at the first step after which its element is occupied or its label is full. Before step $`t`$, at most $`t-1`$ comparison elements have been occupied, and at most $`\lfloor(t-1)/n\rfloor`$ labels have filled. Thus the number of expired comparison actions is at most

**(E3)**

```math
(t-1)+n\lfloor(t-1)/n\rfloor.
```

For $`1\le t\le L`$, this is exactly the number of canonical deadlines strictly before $`t`$. For $`t>L`$ all canonical deadlines have passed. Ordering both sequences of deadlines increasingly therefore pairs each actual comparison action with a canonical deadline at most its actual one. Its marginal at the step it expires can still be used in the comparison.

Apply the two-action coverage reduction to the actual greedy path and $`O`$, using the original expirations. It gives comparison singletons $`x_o`$ summing to $`f(O)`$, with shared weights from noncommon greedy rows totaling at most $`\alpha\Delta_{s_i}f(S_{i-1})`$ per row and at most $`\alpha x_o`$ per column. Before expiration, $`x_o`$ minus the sharing received so far is at most the actual $`f`$-marginal. Set $`y_o=g(\{o\})`$ and $`b_i=\min_{j\le i}\Delta_{s_j}(f+g)(S_{j-1})`$. Every future greedy action was feasible at all earlier steps and its $`f`$-marginal does not increase, so $`\Delta_{s_i}f(S_{i-1})\le b_i`$. The reduced price for a comparison action is nonincreasing while feasible and bounded by the actual greedy gain, so it is also bounded by $`b_t`$ at each eligible step $`t`$. Retain only the shares strictly before the canonical deadline, keeping $`x_o`$ fixed. This changes no eligible price after the reassignment. The running-minimum prices sum to at most the actual greedy value. Adding the comparison action with maximum $`y_o`$ first in the expansion of $`g(O)`$ gives $`r g(O)\le\sum_o y_o-\beta\max_o y_o`$. After a common scaling to enforce (E1), these inequalities prove the lower bound in (E2), for every tie rule. [Two-action coverage reduction](https://github.com/puzi12138/k-bp-greedy-ratios/blob/6db7137316a9b3e599d7d724c3c91e6bdfb09e17/proofs/k-bp-fixed-labels.md)

**Realization.** For $`j=1,\ldots,m`$, use label $`j`$ for the $`n`$ greedy rows of stage $`j`$. Each of these rows has its same-element comparison on label $`m+j`$. The $`n`$ additional comparison columns with deadline $`jn`$ use independent elements on label $`j`$. If $`N`$ is odd, the last $`n`$ greedy rows use label $`m+1`$ and have their same-element comparisons on label $`2m+1`$. Each label has exactly $`n`$ comparison actions. The canonical deadlines hold on this path. After the $`L`$ scheduled rows, fill remaining capacities with actions on new elements of arbitrarily small value.

Give each greedy row singleton coverage $`b_i`$ and each comparison action singleton coverage $`x_o`$. Use a separate resource for each pair of positive shared weight $`w_{io}`$ and fill out the singletons with private resources. The row and column inequalities in (E1) give the $`f`$-curvature bound. Give each comparison action weight $`y_o`$ and every other action weight zero in

**(E4)**

```math
g(X)=\frac{\sum_{o\in X}y_o-\beta\max_{o\in X}y_o}{r},
\qquad \max\varnothing=0.
```

This function has increasing marginals, with singleton $`y_o`$ and largest marginal at most $`y_o/r`$. Along greedy, comparison $`g`$-marginals are exactly their singletons. Every feasible comparison action has marginal at most the current price by (E1). The greedy rows never share resources with one another. Adding strictly decreasing small private bonuses to the prescribed actions, including the final capacity-filling actions, makes each greedy choice strict. Add an independent pair of tiny witness elements on an existing label. Their coverage singletons have private fraction $`q`$ and common fraction $`\alpha`$. Their complementary weights are one each with joint bonus $`\beta/r`$, all scaled below the smallest greedy bonus. The independent pair attains both actual curvatures on the full legal domain. The comparison effective value is the program objective as $`u`$ can be set to $`\max_o y_o`$. Sending the greedy bonuses to zero proves the other inequality in (E2).

For the limit one may remove the term $`\beta u`$. Denote by $`P^\infty_{N,n}`$ the resulting maximum. Every instance gives a coefficient at most $`P^\infty_{N,n}`$, and every feasible point of (E1) can be cloned by replacing all actions by $`k`$ copies, with each singleton divided by $`k`$ and each shared weight divided into $`k^2`$ equal pieces. Each original row becomes one consecutive block. A comparison within that block can compete until its own corresponding greedy action, and the shares from preceding blocks already suffice for all such comparisons. The capacities are now equal to $`kn`$, the greedy cost tends to the old cost as bonuses vanish, and the comparison loses at most $`\beta\max_o y_o/k`$ relative to the objective with the term removed. The capacity-direction limit therefore gives

**(E5)**

```math
\gamma_N^{=}=\frac r{\displaystyle\sup_{n\ge1}P^\infty_{N,n}}.
```

The single program at capacity $`n`$ gives a uniform error bound. Set $`D_0=[2r+(1+\alpha)q]/q^2`$ and $`P_*=\sup_{k\ge1}P^\infty_{N,k}`$. Then

**(E5a)**

```math
\frac{P_*}{1+D_0/n}\le P^\infty_{N,n}\le P_*,
\qquad
\frac{r}{(1+D_0/n)P^\infty_{N,n}}
\le\gamma_N^{=}\le\frac{r}{P^\infty_{N,n}} .
```

To prove this, take a finite feasible point with effective coefficient $`R\ge2`$ in (E5). Coefficient two is feasible by using first-stage prices one, taking its $`2k`$ comparison quotes equal to one, and setting all later prices and values to zero. Use mass $`1/k`$ for each row or column, and express prices as value per unit mass. Normalize total greedy gain to one, and set $`T=2/q`$. Delete all leading rows of price greater than $`T`$ and their corresponding same-element columns. Their mass $`a`$ is at most $`H_{\rm hi}/T`$, where $`H_{\rm hi}`$ is the deleted greedy gain. As $`T>2`$, all deletions occur in the first stage, and its last row survives. For every surviving column subtract the shared coverage from deleted rows from both its coverage singleton and its loss. This preserves its prices in the retained part and its curvature bound.

A removed column's effective value is at most its cutoff price plus its received share. The total lost effective value, including the adjustment of surviving columns, is at most $`(1+\alpha)H_{\rm hi}`$ because each deleted share is charged once. Restore the missing mass immediately before the first stage's last row, using the price of that row and zero-valued comparison columns. All comparisons are feasible in the linear program because the inserted rows face the same price bound as the following row. The restoring price is at most $`H'/(1-a)`$, where $`H'=1-H_{\rm hi}`$ is the retained greedy gain. Therefore the added greedy gain $`H_{\rm add}`$ is at most $`H_{\rm hi}/T`$ and at most $`H'/(T-1)`$, by $`a\le H_{\rm hi}/T`$. Since $`R(1-1/T)\ge2(1-q/2)=1+\alpha`$, the new effective value is at least

**(E5b)**

```math
R-(1+\alpha)H_{\rm hi}\ \ge\ R H'+R H_{\rm hi}/T
\ge\ R(H'+H_{\rm add}).
```

By (E5) and the universal exchange guarantee, the new effective value is at most $`U(H'+H_{\rm add})`$. It is also at least $`R-(1+\alpha)+(1+\alpha)H'`$, with $`R-(1+\alpha)\ge q`$ and $`H'\ge(1-1/T)(H'+H_{\rm add})`$. Therefore $`H'+H_{\rm add}\ge q/[r+(1+\alpha)/T]`$. On normalizing again to unit greedy gain, all price densities are at most $`D_0`$.

Clone this bounded-price point until the fine capacity is divisible by the target $`n`$. In each stage, partition the fine rows into $`n`$ consecutive blocks of mass $`1/n`$, and replace each block by one row of that mass at the price of its first fine row. The new greedy gain is at most $`1+D_0/n`$. This follows by summing the first-to-last price decrease within each block and using monotonicity. The same-element columns of each block form one group of mass $`1/n`$. The independent columns of each ordinary stage form a separate group of mass one at the final block's deadline, which can be represented by $`n`$ identical columns. For each group keep its mean initial quote $`\pi=x+y`$ and set

**(E5c)**

```math
x=(\pi-b_d)_+/\alpha,\qquad y=\pi-x,
```

where $`b_d`$ is the new deadline price for that group. Since each old deadline price is at most the new one, the old column curvature floors imply $`q\pi\le b_d`$. The required cumulative coverage for a group before a row at time $`t`$ is its mass times $`(\pi-b_{\min(t,d)})_+`$. Compare this demand to the fine program at the start of block $`t`$. If $`t\le d`$, the comparison price equals the original price at the start of that block. If $`t>d`$, the new frozen price is at least each member's old frozen price. Jensen's inequality therefore bounds each group demand by the corresponding fine demand, while the supply from preceding blocks weakly increases. Satisfy the cumulative demands in order from unused earlier supply. Total coverage singleton value weakly decreases, because the old column budget forced $`x_o\ge(\pi_o-b_{d_o})_+/\alpha`$ and the positive part is convex. Total initial quote stays fixed, so the effective value $`\sum_o(r x_o+y_o)`$ weakly increases. The resulting point proves $`P^\infty_{N,n}\ge R/(1+D_0/n)`$. Take the supremum over $`R`$ to obtain (E5a). [Universal exchange guarantee and capacity-direction limit](https://github.com/puzi12138/k-bp-greedy-ratios/blob/6db7137316a9b3e599d7d724c3c91e6bdfb09e17/proofs/k-bp-capacity-proportions.md)

## Scalar formula for an even number of labels

Write

**(E6)**

```math
w(\theta)=(1-\theta/2)^\alpha,\qquad
I(\theta)=\int_0^\theta w(x)\,dx,\qquad
Q(\theta)=(1-\theta)w(\theta),\qquad J(\theta)=I(\theta)+Q(\theta).
```

Let $`\mathcal R_m^0`$ be the capacity-unrestricted stage coefficient with $`m`$ ordinary stages and zero final-stage coverage value. Equivalently, set $`B=2+\alpha-\beta`$ and $`\mu=1-\beta/\alpha`$. For $`R\in[2,B]`$ initialize $`p_0=0`$ and make $`m-1`$ updates. Define $`\mathcal R_m^0`$ as the unique root of the last line.

**(E7)**

```math
\begin{aligned}
U_R(\theta)&=2-\beta I(\theta)-RJ(\theta),\qquad
C(\theta)=\alpha(2-I(\theta))/q,\\
p_{j+1}&=\max\left\{p_j,\ \mu+\max_{0\le\theta\le1}
\frac{U_R(\theta)+p_j\alpha Q(\theta)}{C(\theta)}\right\},\\
0&=\max_{0\le\theta\le1}\{U_R(\theta)+p_{m-1}\alpha Q(\theta)\}.
\end{aligned}
```

Then

**(E8)**

```math
\gamma_{2m}^{=}=\frac r{\mathcal R_m^0}.
```

Indeed, the $`2m`$-label canonical program comprises $`m`$ ordinary stages of $`n`$ steps each, with two comparison columns per row on average and no further columns. The ordinary-stage comparison leading to (F2) applies directly to it. Within a stage, the first $`t`$ cutoff columns are frozen at their recorded prices, and $`2n-t`$ comparison actions still compete at the next price. The resulting budget uses stage loss at most $`\alpha H_t`$ and at most the stage's total internal allocation. This gives the same scalar comparison, with every final-stage variable zero. Backward elimination from the zero final-stage price yields (E7). [Ordinary-stage comparison and backward elimination, (F1)–(F3) and (7.3)](https://github.com/puzi12138/k-bp-greedy-ratios/blob/6db7137316a9b3e599d7d724c3c91e6bdfb09e17/proofs/k-bp-fixed-labels.md)

For the reverse inequality, take a maximizing choice with transfers only to the next ordinary stage, using its incoming budget at equality, as in the backward elimination. If a stage has scale $`\lambda_j`$, angle $`\theta_j`$, and transfers to the next stage, then

**(E9)**

```math
\frac{\lambda_{j+1}}{\lambda_j}=\frac{qQ(\theta_j)}{2-I(\theta_{j+1})}\le q .
```

Use the ordinary-stage coverage construction with $`n`$ rows in every stage. The receiving columns can have initial singleton quote at most $`\lambda_{j+1}/(qn)`$. The preceding stage's minimum greedy price is $`(\lambda_j/n)[w(\theta_j)+o(1)]`$, and

**(E10)**

```math
\frac{\lambda_{j+1}}{qn}\le
\frac{\lambda_j}{n}\frac{w(\theta_j)}{2-I(1)} .
```

Since $`2-I(1)>1`$, every future stage's actions are below the current stage's greedy prices for sufficiently large $`n`$. The later scales in (E9) only improve this comparison. Zero-scale remaining stages may use zero-valued actions. The finite construction rounds the change point in each stage and may first shrink positive transfers by a common factor tending to one to fit the discrete row and column bounds. Place the same-element comparison actions in their separate labels as in (E1), so no label needs capacity above $`n`$. Strict bonuses and the same curvature witness preserve this path. This matches (E7) along equal integer capacities.

## The effect of one additional equal-capacity label

Let $`M=\mathcal R_1^0=\max_{0\le\theta\le1}(2-\beta I(\theta))/J(\theta)`$. For every $`m\ge1`$,

**(E11)**

```math
\begin{cases}
\gamma_{2m+1}^{=}=\gamma_{2m}^{=}=\Gamma_{m+1},& r/q\le\mathcal R_m^0,\\
\gamma_{2m+1}^{=}\lt \Gamma_{m+1}\lt \gamma_{2m}^{=},& r/q>\mathcal R_m^0 .
\end{cases}
```

For the first case, remove the last $`n`$ columns and rows from the odd canonical program to get the even ordinary-stage subproblem. Each removed column $`o`$ has its own later deadline, where $`q x_o+y_o\le b_{d_o}`$ by the column bound. Its effective comparison value is at most $`(r/q)b_{d_o}`$ because $`r>q`$. The effective coefficient of the whole program is therefore at most $`\max(\mathcal R_m^0,r/q)`$. The even construction fits after adding one zero-value label. In the capacity-unrestricted formula (F2) the tail value is bounded above by $`rW`$ and its cost is at least $`qW`$. Removing it shows $`R_{m+1}=\mathcal R_m^0`$ whenever $`r/q\le\mathcal R_m^0`$.

For the second case, $`R_{m+1}>\mathcal R_m^0`$. To see this, use a maximizing zero-tail point and transfer its available final ordinary-stage coverage to a fully precovered tail, so that an added comparison coverage $`W`$ costs $`qW`$ and increases the numerator by $`rW`$. The maximizing point can have a positive final ordinary-stage scale and $`Q(\theta_m)>0`$ except when $`m=1`$ and $`\beta=0`$. For $`m=1`$, $`\beta>0`$ the maximizing angle lies inside $`(0,1)`$. For $`m\ge2`$, the two-stage zero-tail coefficient exceeds $`M`$. At trial value $`M`$ the second stage can be inserted at zero stage surplus and gain $`\mu`$ per unit transferred into it. In the first stage an interior $`M`$-maximizer has positive outgoing budget. If $`\beta=0`$, the $`M`$-maximizer is $`\theta=1`$, and moving left loses only $`O((1-\theta)^2)`$ while making outgoing budget of order $`1-\theta`$. Thus $`\mathcal R_m^0>M`$. At this root the first-stage angle is less than one, since its bracket at $`\theta=1`$ is negative. Each receiving angle minimizes $`( (R+\beta)I+kQ-2)/(2-I)`$ for $`k=R-\alpha p_j\le R`$, with derivative positive at one because $`2r-R I(1)<0`$. Hence every ordinary stage in the adjacent-transfer maximizer has positive scale and outgoing budget. In the exceptional case $`m=1,\beta=0`$ the same leftward perturbation makes room for a fully precovered tail and its positive surplus outweighs the quadratic loss. These arguments prove $`R_{m+1}>\mathcal R_m^0`$. Also $`R_{m+1}<r/q`$, because the ordinary stages alone have coefficient at most $`\mathcal R_m^0`$, while a tail with no ordinary stages has coefficient $`r/\int_0^1 e^{-\alpha x}\,dx<2`$. The compactness of (F2) then gives strictness. Thus $`r/q>\mathcal R_m^0`$ is exactly the strictly positive-tail condition for $`m+1`$ unrestricted labels.

It remains to show $`\gamma_{2m+1}^{=}<\Gamma_{m+1}`$ in the second case. Take the maximizing adjacent-transfer solution for $`R=R_{m+1}`$ with positive tail, and write $`\theta`$ for its last ordinary-stage angle. With $`s=(W-L_{\rm in})/W`$, where $`L_{\rm in}`$ is the tail's incoming coverage, the unrestricted tail equation has $`q<s<qe^\alpha`$. Set $`k=Rq/s`$ and $`t=s/q`$. The last ordinary stage uses its full outgoing coverage $`\alpha\lambda_m Q(\theta)`$ on the tail.

Set $`a(\theta)=\alpha(1-\theta)/(2-\theta)`$ and $`D(\theta)=(1+a(\theta))I(\theta)+Q(\theta)`$. The angle $`\theta`$ is interior, and its stationary condition implies

**(E12)**

```math
k[2(1+a(\theta))-D(\theta)]=2(R+\beta-1).
```

For $`m=1`$, the outer root gives $`(R+\beta)I+kQ=2`$ at the minimizing angle. Its derivative divided by $`w`$ is $`R+\beta-k(1+a)`$. At $`\theta=1`$ this is positive. If the minimizing angle were zero, the root would give $`k=2`$ and the derivative would be negative because $`R<2+\alpha-\beta`$. Interior stationarity together with the root gives (E12). For $`m\ge2`$, the last ordinary angle is the first receiving-stage minimizer in backward elimination. The derivative of $`((R+\beta)I+kQ-2)/(2-I)`$ has sign opposite to $`k[2(1+a)-D]-2(R+\beta-1)`$. This expression is positive at zero since $`k\ge2`$ and $`R<2+\alpha-\beta`$. It is negative at one since $`k\le R`$ and $`R I(1)>2r`$. The first inequality $`k\ge2`$ follows from the accepted sign tests in the unrestricted recursion. Thus (E12) holds in both cases.

The tail equation and (E12) now give

**(E13)**

```math
\frac{D(\theta)}2-a(\theta)=1-t+\frac r k
=q+\int_1^t q(1-\log v/\alpha)\,dv>q.
```

Here $`t<e^\alpha`$ and $`D'=a'I\le0`$, so $`D(\theta)\le1`$. Thus $`1/2-a(\theta)>q`$, or $`\theta>2q`$. Since $`s-q<q(e^\alpha-1)<2\alpha q`$, it follows that

**(E14)**

```math
\frac{W}{\lambda_m}=\frac{\alpha Q(\theta)}{1-s}\lt w(\theta).
```

This strict bound makes the $`n`$ tail comparison singletons $`W/n`$ smaller than the last ordinary stage's plateau price, and (E9)–(E10) keep them below prices in earlier stages. Use the $`2m+1`$ canonical label assignment. Precover the tail comparison actions uniformly from the plateau in the last ordinary stage. In the last $`n`$ rows, the $`i`$th greedy action uses the element of the $`i`$th tail comparison action under its other label. Redistribute up to $`\alpha`$ times the current price among the remaining $`n-i`$ tail actions, in equal shares and only until their prices reach $`qW/n`$. If $`v_i`$ is the tail price and $`W_n\to W`$ is the finite total singleton coverage, the recurrence is

**(E15)**

```math
v_1=\frac{s W_n}{n},\qquad
v_{i+1}=\max\left\{\frac{qW_n}{n},\left(1-\frac{\alpha}{n-i}\right)v_i\right\}
\quad(1\le i\lt n).
```

One may take $`W_n`$ to be the full finite plateau share divided by $`1-s`$. The column loss is then everywhere within the curvature budget, and each row uses at most its available share. The product in (E15), before the price reaches its floor, converges to $`(1-x)^\alpha`$ at $`x=i/n`$. This convergence is uniform on any compact interval before one, by a logarithmic expansion and Riemann sums. The positive floor is reached at a fraction tending to $`1-(q/s)^{1/\alpha}<1`$, so summing the gains gives

**(E16)**

```math
\lim_{n\to\infty}\sum_{i=1}^n v_i
=\int_0^1\max\{qW,sW(1-x)^\alpha\}\,dx
\lt \int_0^1\max\{qW,sW e^{-\alpha x}\}\,dx.
```

The strict inequality holds on an initial interval of positive length since $`s>q`$. All ordinary-stage and comparison values converge to the unrestricted maximizing values, and the last rows strictly reduce the limiting greedy cost. The same private bonuses and independent curvature pair apply. This proves the second line of (E11).

## Three equal capacities

For $`m=1`$, (E11) determines exactly when three equal capacities have the same limiting ratio as two. At $`\beta=0`$ the condition is $`1/q\le M`$ with $`M=(1+\alpha)/(1-2^{-(1+\alpha)})`$. The finite three-label ratio is also the two-label finite product whenever $`1/q\le M_n`$, where

**(E17)**

```math
M_n=\frac{1+\alpha}{1-\tfrac12\displaystyle\prod_{j=n}^{2n-1}(1-\alpha/j)} .
```

Indeed the first $`n`$ rows of (E1) use exactly the two-label finite comparison for $`\beta=0`$, and the last $`n`$ rows have coefficient at most $`1/q`$. The two-label finite matching construction embeds into three labels. In particular (E17) applies for all $`n`$ if $`\alpha\le1/2`$.

At $`(\alpha,\beta)=(0.9,0.2)`$, the two-label equal-capacity limit is about $`0.332987544759`$. The three-label equal-capacity ratio satisfies

**(E18)**

```math
\Gamma_3\lt \gamma_3^{=}\le \frac{134574552}{436000531}
=0.308656853447731\ldots \lt  \Gamma_2.
```

The first strict inequality follows from the fixed-proportion criterion for three labels. The capacity-unrestricted endpoints are approximately $`\Gamma_3=0.297013173738`$ and $`\Gamma_2=0.310748898120`$. A direct analytic bound gives $`\gamma_3^{=}>0.3015920`$. A finer finite certificate gives $`0.307817<\gamma_3^{=}<0.308038`$. [Analytic lower bound](lower-gap.md) · [Finite interval certificate](bracket.md)

The rational upper bound in (E18) is a feasible point of (E1) at $`n=20`$ with the term $`\beta u`$ removed, followed by cloning. The first twenty row prices are

- $`1000001,979070,958090,937218,916645,896021,875638,855431`$, followed by twelve copies of $`835171`$.

The last twenty are

- $`116675,111148,105591,100001,94376,88713`$, five copies of $`83518`$, two copies of $`58012`$, then $`21183,18006,14765`$, and four copies of $`11668`$.

Give each of the forty ordinary comparison columns initial quote $`\pi_o=999999`$. In the final twenty columns, in deadline order, use four copies of $`999999`$, then $`943749,887124`$, five copies of $`835170`$, two copies of $`580115`$, then $`211826,180052,147642`$, and four copies of $`116674`$. Set $`x_o=(\pi_o-b_{d_o})_+/\alpha`$ and $`y_o=\pi_o-x_o`$. These are nonnegative. Before rescaling to $`\sum b_i=1`$, the rational data satisfy

**(E19)**

```math
\sum_o(\pi_o-b_{\min(t,d_o)})_+\ \le\ \alpha\sum_{i\lt t} b_i
\qquad(1\le t\le40).
```

At each step allocate each increase in cumulative demand from unused earlier row supply. This constructs the $`w_{io}`$ in (E1), since every demand is nondecreasing and becomes constant at its deadline. Evaluating $`r\sum_i b_i/(\sum_o\pi_o-\beta\sum_o x_o)`$ gives the fraction in (E18). [Fixed-proportion criterion](https://github.com/puzi12138/k-bp-greedy-ratios/blob/6db7137316a9b3e599d7d724c3c91e6bdfb09e17/proofs/k-bp-capacity-proportions.md)
