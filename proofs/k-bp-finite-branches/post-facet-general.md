# A sharp branch after the two-level profile for three equal capacities

**English** · [简体中文](post-facet-general.zh-CN.md)

Consider three labels of capacity $`n\ge3`$, actual curvatures $`0\le\beta\lt \alpha\lt 1`$, and greedy selection by largest feasible marginal. Put $`q=1-\alpha`$, $`r=1-\beta`$ and $`\mu=1-\beta/\alpha`$. Write $`\Gamma_{3,n}`$ for the infimum of the greedy value divided by positive optimum at the prescribed capacities. The finite deadline theorem controls every tie rule and realizes feasible tables at the given curvatures by a limit of strictly greedy instances. [Finite deadline theorem](../k-bp-fixed-n-directions/serial.md)

## Exact branch and its domain

Set

**(1)**

```math
\begin{gathered}
\delta=\frac{\alpha}{2n},\qquad s=1-\delta,\qquad T=q[1+(n-1)\delta],\\ b^*=(1,\underbrace{s,\ldots,s}_{n-1},q,\underbrace{qs,\ldots,qs}_{n-2},qT),\\ H_*=1+(n-1)s+q+(n-2)qs+qT,\\ W_*=(2n-1)\delta+\alpha[1+(n-2)s+T],\\ R=\frac{H_*+ns-\beta+\mu W_*}{H_*}.
\end{gathered}
```

Use the following coefficients.

**(2)**

```math
\begin{gathered}
S=q(R-1+\mu),\qquad \lambda_3=\mu-S,\qquad a=1-R-S+\alpha\lambda_3,\\ \lambda_2=-\frac{(n-1)a+n(1-S)}{2n},\qquad
\lambda_1=S-\lambda_2,\qquad d=nq\lambda_3-\lambda_2.
\end{gathered}
```

Then

**(3)**

```math
\boxed{\displaystyle
\Gamma_{3,n}=r/R
\quad\Longleftrightarrow\quad
\lambda_2\ge0,\quad\lambda_3\ge0,\quad
0\le d\le\lambda_1,\quad a+2n\lambda_2\le0 .}
```

When (3) fails the true worst-case ratio is strictly smaller than $`r/R`$. For fixed $`n,\alpha`$, $`R`$ and all coefficients in (2) are affine in $`\beta`$. Thus the domain of (3) along the $`\beta`$ axis is the intersection of explicit half-lines with $`[0,\alpha)`$.

For $`n=3,\alpha=9/10`$, this domain is exactly $`0\le\beta\le63/248`$. On it,

**(4)**

```math
\Gamma_{3,3}=\frac{4347(1-\beta)}{10(1197-572\beta)} .
```

In particular, $`(\alpha,\beta)=(9/10,1/5)`$ gives $`8694/27065`$.

## The active cuts and a matching table

The deadline list contains one column at every step $`1,\ldots,2n`$ and $`n`$ extra columns at step $`n`$. For an arbitrary nonincreasing nonnegative price vector $`b`$, let $`p_o=b_{d_o}`$, $`H=\sum_i b_i`$, and $`C_j`$ be the cut for step $`j`$. The fixed-price optimum with the factor $`r`$ is

**(5)**

```math
C_j=\alpha\sum_{i\lt j}b_i+\sum_o\min\{(b_j-p_o)_+,\,\alpha p_o/q\},\qquad
W=\min_j C_j,\qquad
V=H+nb_n-\beta b_1+\mu W.
```

At any prices, the cut at $`j`$ bounds the selected sharing by the earlier row supply plus the lengths below height $`b_j`$ in the intervals $`[p_o,p_o/q]`$. Taking the lowest $`W`$ units of height selects initial segments of the intervals. Assign them in descending height order using chronological row supplies. For each $`j`$ the cut inequality pays for all heights strictly exceeding $`b_j`$ before step $`j`$. At a column deadline this pays for its whole length, up to a set of measure zero at the interval endpoint. Taking $`x_o`$ equal to the selected length divided by $`\alpha`$, and adjusting the complementarity singleton to preserve residual price $`p_o`$, gives (5). The first column has $`y=b_1`$, so the maximal-singleton deduction is exactly $`\beta b_1`$. [Fixed-price elimination](../k-bp-three-two-level.md#1-eliminating-shared-weights-at-fixed-prices)

At $`b^*`$ one has $`q\lt T\lt s\lt 1`$. In particular, $`s-T=\alpha-\delta[1+(n-1)q]\gt 0`$. The active cuts are exactly $`1,2,n+1`$. For the first two, respectively, the sharing terms are $`(2n-1)\delta+\alpha[1+(n-2)s+T]`$ and $`\alpha+(s-q)+(n-2)\alpha s+\alpha T`$. They agree by $`2n\delta=\alpha`$. At step $`n+1`$ the cut is

```math
\alpha[1+(n-1)s]+(n-2)q\delta+q(1-T)=W_*.
```

For $`3\le j\le n`$ the cut excess is $`\alpha(j-2)s`$. At $`j=n+2`$ it is $`q[\alpha-(n-1)\delta]\gt 0`$, and each successive cut through $`2n-1`$ adds $`\alpha qs`$. The last cut has excess

**(6)**

```math
C_{2n}(b^*)-W_*
=q[(n-2)(\alpha s-\delta)+T-q]\gt 0.
```

There is also a direct sharing table. The first row sends $`\delta`$ to each of the $`2n-1`$ other early columns and the first late column. The early columns then remain at their final prices. Give the late columns pure coverage singleton values $`1,s,\ldots,s,T`$. From rows $`2,\ldots,n`$, give them respectively $`\alpha-\delta`$, $`s-q`$ per middle column and $`T-q`$ for the last column. These requirements sum to $`(n-1)\alpha s`$, exactly the remaining early supply. The next row sends $`q\delta`$ to each of the $`n-1`$ still feasible late columns, using at most $`\alpha q`$. The last column needs a further $`q(s-T)`$, which the $`n-2`$ priced middle rows can supply since $`T\gt qs`$. The first early column has $`x=0,y=1`$, and every other early column has $`x=\delta/\alpha,y=1-\delta/\alpha`$. Thus all column curvature budgets and competing price constraints hold. The deadline realization uses pairwise coverage resources, with arbitrarily small decreasing rewards and independent curvature witnesses as needed. Its comparison assignment is feasible at exactly $`n`$ slots per label and yields (1).

## Proof of the certificate

Write $`X=b_1`$, $`E=b_n`$, $`U=b_{n+1}`$, $`Q=\sum_{j=n+2}^{2n-1} b_j`$, $`Y=b_{2n}`$, and $`A=\sum_{i=1}^n b_i`$. Selecting the indicated terms of the minima in (5) gives the following linear bounds for the three active cuts.

**(7)**

```math
\begin{gathered}
L_1^{\rm cap}=2nX-A-nE+\frac{\alpha}{q}(U+Q+Y),\\ L_1^{\rm lin}=2nX-A-nE+X-U+\frac{\alpha}{q}(Q+Y),\\ L_2=(1+\alpha)X-A-nE+2n b_2-U+\frac{\alpha}{q}(Q+Y),\\ L_3=\alpha A+(n-1)U-Q-Y .
\end{gathered}
```

The first two forms each bound $`C_1`$. At $`b^*`$ the first late column is at the intersection of their two terms. At step 2, each middle late column is at the intersection of the terms. Replacing its cap by its other term adds $`b_2-b_j/q`$ to $`L_2`$, where $`j`$ is that column's deadline. All these forms are tight at $`b^*`$.

If (3) holds, bound $`\mu W`$ by $`(\lambda_1-d)L_1^{\rm cap}+dL_1^{\rm lin}+\lambda_2 L_2+\lambda_3 L_3`$. These nonnegative weights sum to $`\mu`$. Substitute this bound in $`F=V-RH`$. The common coefficient of $`Q,Y`$ is $`1-R+\alpha S/q-\lambda_3=0`$, and the coefficient of $`U`$ is $`n\lambda_3-(\lambda_2+d)/q=0`$. The coefficient of $`A`$ is $`a`$. The coefficient on a uniform change of $`b_2,\ldots,b_n`$ is $`(n-1)a+n(1-S)+2n\lambda_2=0`$. The coefficient of $`X`$ after separating it from $`A`$ is zero because the bound is tight at $`b^*`$ and $`F(b^*)=0`$. The remaining bound is

**(8)**

```math
F\le a\sum_{i=2}^n(b_i-b_n)+2n\lambda_2(b_2-b_n)\le0.
```

Here $`a+2n\lambda_2\le0`$ and $`\lambda_2\ge0`$ imply $`a\le0`$, while $`\sum_{i=2}^n(b_i-b_n)\ge b_2-b_n`$. Thus the guarantee holds for every price vector and every greedy tie rule. The matching table gives the other inequality.

For necessity, suppose $`b^*`$ maximizes $`V/H`$. On a neighborhood along any feasible direction at $`b^*`$, the directional derivative of $`F`$ is the minimum of the derivatives of the finitely many active linear forms of (5). Global optimality means this minimum is nonpositive on the tangent cone. The linear program that maximizes a scalar bounded above by all these directional derivatives has optimum zero. Its dual gives nonnegative weights for the active forms, totaling $`\mu`$ on the cuts, such that their combination bounds $`F`$ nonpositively on the tangent cone.

Group the weights by cuts $`1,2,n+1`$ and denote them by $`\lambda_1,\lambda_2,\lambda_3`$. Let $`d`$ be the cut-1 weight on $`L_1^{\rm lin}`$. Cut 2 can initially also have weighted terms $`d_j(b_2-b_j/q)`$ for $`n+2\le j\le2n-1`$, with $`d_j\ge0`$. Both signs of a perturbation in $`Y`$ are allowed, so its coefficient is zero, giving $`S=q(R-1+\mu)`$. Both signs of a simultaneous change of the middle late prices are allowed. Their weighted coefficient sum is then $`-\sum_j d_j/q=0`$, forcing all $`d_j=0`$. Both signs in $`U`$ and in the uniform early plateau change give the remaining identities in (2). An increase of $`b_2`$ alone is allowed, giving $`a+2n\lambda_2\le0`$. This forces (3). If (3) fails, a feasible direction with strictly positive derivative improves the profile and the finite deadline theorem realizes this improvement.

## All optimal prices in the strict region

When all the inequalities in (3) are strict, the entire set of optimal prices with $`b_1=1`$ is

**(8a)**

```math
\begin{gathered}
b=(1,\underbrace{s,\ldots,s}_{n-1},q,q\zeta_2,\ldots,q\zeta_n),\\ s\ge \zeta_2\ge\cdots\ge\zeta_n,\qquad
\sum_{j=2}^n\zeta_j=(n-2)s+T,\qquad
\zeta_2\ge1-\frac{\alpha}{n-1}.
\end{gathered}
```

Equality in (8) forces $`b_2=\cdots=b_n`$. Both forms of cut 1 have positive weight, forcing $`U=q`$. The first two cuts must agree. The difference of their linear forms at these prices is $`2n(1-b_2)-\alpha`$, forcing $`b_2=s`$. Tightness of the caps in the cut-2 bound then gives $`\zeta_j\le s`$, and equality of cuts $`1,n+1`$ fixes the sum in (8a). This sum and the upper bounds imply $`\zeta_n\ge T\gt q`$.

Conversely, with these prices, all cuts up to $`n+1`$ attain or exceed the common minimum at $`1,2,n+1`$. For $`2\le k\le n`$, the excess of cut $`n+k`$ over cut $`n+1`$, divided by $`q`$, is

**(8b)**

```math
\Delta_k=\alpha-(n-1)+(1+\alpha)\sum_{j=2}^{k-1}\zeta_j
                 +(n-k+1)\zeta_k .
```

This uses $`\zeta_j\ge T\gt q`$ so that each remaining late column takes the linear term. The condition on $`\zeta_2`$ in (8a) is exactly $`\Delta_2\ge0`$. To bound $`k\ge3`$, take $`e_j=s-\zeta_j`$. These deficits are nondecreasing and have sum $`s-T`$, so
$`\sum_{j=2}^{k-1}e_j+(n-k+1)e_k\le s-T`$. Substitution gives

**(8c)**

```math
\Delta_k\ge \delta[1-(n-1)\alpha]+\alpha\sum_{j=2}^{k-1}\zeta_j
\ge \alpha\left[1+\frac1{2n}-\alpha\left(\frac{n-1}{2n}+\frac1{n-1}\right)\right]\gt 0 .
```

The last inequality uses $`n\ge3`$ and $`(n-1)/(2n)+1/(n-1)\lt 1`$. Thus (8a) suffices and covers every optimizer. For $`n=3,\alpha=9/10`$ and $`0\le\beta\lt 63/248`$, the final two normalized prices are $`q\zeta_2,q(49/50-\zeta_2)`$ with $`11/20\le\zeta_2\le17/20`$.

## Adjacency to the two-level domain

Let $`R_0=(2+r-\beta/n)/(1+q)`$ be the two-level coefficient. The linear combination from (7) with the algebraic weights (2) is zero at every price vector that is constant on rows $`2,\ldots,n`$, after adding $`H+nb_n-\beta b_1-RH`$. This identity uses no sign condition on the weights. At $`b=(1,\ldots,1,q,\ldots,q)`$ the cut-2 form has excess $`\alpha`$ and the other forms are tight. Evaluating there gives

**(9)**

```math
R-R_0=\frac{\alpha\lambda_2}{n(1+q)} .
```

With $`B_0=1+(R_0-1)/\mu`$, the published two-level test uses $`t_0=\max(qB_0,1-B_0/n,0)`$ and

```math
P(t)=(n-1)[R_0-1-\mu\alpha+\mu(1+\alpha)t]+n(\mu t-1).
```

If the right-hand side defining $`\lambda_2`$ in (2) is evaluated at $`R_0`$ instead of $`R`$, it is $`P(qB_0)/(2n)`$. Its slope as a function of $`R`$ is

```math
m=\frac{(n-1)[1+(1+\alpha)q]+nq}{2n}\lt \frac32 .
```

By (9), $`[1-m\alpha/(n(1+q))]\lambda_2=P(qB_0)/(2n)`$, so the signs coincide. At an interior boundary point with $`0\lt \beta\lt \alpha`$,

**(10)**

```math
\max(1-B_0/n,0)\lt  qB_0\lt 1,\qquad P(qB_0)=0,
```

$`\lambda_2=0`$, and the other inequalities of (3) are strict. In detail, $`S=\mu qB_0`$, $`\lambda_3=\mu(1-qB_0)\gt 0`$, and $`0\lt d=nq\lambda_3\lt S=\lambda_1`$ follows from $`qB_0\gt 1-B_0/n`$. Also $`a=-n(1-S)/(n-1)\lt 0`$. Because $`P(qB_0)`$ is strictly increasing in $`\mu`$ at fixed $`\alpha`$, a decrease of $`\beta`$ of sufficiently small positive size gives $`\lambda_2\gt 0`$ with the other signs preserved. This is the first optimal branch on that side of (10). [Two-level criterion and projection](../k-bp-three-two-level.md#4-the-curvature-threshold-and-a-strict-drop-from-two-labels)

Such a boundary exists for every $`n\ge3`$. Let $`q`$ be slightly below $`1/(n+1)`$. At $`\mu_{\min}=q(n-\alpha)/[\alpha(n-q)]`$ the published test has $`qB_0=1`$ and $`P(1)\lt 0`$. The unique zero of $`P(qB_0)`$, an affine function of $`\mu`$ with positive slope, lies just above $`\mu_{\min}`$. As $`q`$ tends to $`1/(n+1)`$, it tends to $`n/(n^2+n-1)\in(0,1)`$. Since $`qB_0`$ decreases strictly with $`\mu`$, its value at the zero is slightly below 1 and strictly above $`1-B_0/n`$. Therefore (10) applies and (3) holds in an open region adjoining the two-level domain.

For $`n=3,\alpha=9/10`$, direct substitution gives $`s=17/20`$, $`T=13/100`$ and

```math
\begin{gathered}
\lambda_2=\frac{20(63-248\beta)}{13041},\qquad
\lambda_3=\frac{25(126-151\beta)}{4347},\\ d=\frac{25(125\beta+126)}{26082},\qquad
\lambda_1-d=\frac{155\beta+504}{8694},\qquad
-a-6\lambda_2=\frac{5(2617\beta+1386)}{8694}.
\end{gathered}
```

All signs except that of $`\lambda_2`$ are strict on $`[0,63/248]`$, proving (4) and the exact interval of validity of this profile.
