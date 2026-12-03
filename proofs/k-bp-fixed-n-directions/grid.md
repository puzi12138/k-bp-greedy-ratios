# A finite price grid for a fixed capacity direction

[Main theorem](capacity-directions.md) · [简体中文](grid.zh-CN.md)

Fix $`N\ge2`$, a positive capacity direction $`p=(p_1,\ldots,p_N)`$, and actual curvatures $`0\le\beta<\alpha<1`$. Set $`q=1-\alpha`$ and $`r=1-\beta`$. Use the cumulative price formulation, where $`H`$ is the greedy value and $`V`$ is the effective comparison value. The directional coefficient is $`\mathcal R(p)=\sup V/H`$, and the limiting greedy ratio is $`\gamma(p)=r/\mathcal R(p)`$. Write $`P=\sum_a p_a`$, $`p_{\min}=\min_a p_a`$, and $`U=2+\alpha-\beta`$.

Choose $`0<\eta<\min(1,p_{\min}/2)`$ and define

```math
L=\left\lceil\frac{\log((r+U)/(q\eta^2))}{\log(1+\eta)}\right\rceil,
\qquad B=L+1,\qquad
A(\eta)=(1+2\eta/p_{\min})(1+(1+P)\eta).
```

Let $`\mathcal R_\eta(p)`$ be the coefficient for the $`B`$ prices $`\eta,\eta(1+\eta),\ldots,\eta(1+\eta)^L`$, used in decreasing order. A choice of the deadline $`D_a\in\{1,\ldots,B\}`$ for each label specifies a linear program. Allow an empty deadline level and require all greedy rows on label $`a`$ to be at or before $`D_a`$. It suffices to take $`\max_a D_a=B`$, so the number of programs is at most $`B^N-(B-1)^N\le NB^{N-1}`$. If all capacities are equal, permutation of labels reduces the count to $`\binom{B+N-2}{N-1}`$ by sorting the deadlines. Each program has $`O(N^2B^2)`$ variables and constraints. The exact optima give

**(G1)**

```math
\mathcal R_\eta(p)\le\mathcal R(p)\le A(\eta)\mathcal R_\eta(p),
\qquad
\frac{r}{A(\eta)\mathcal R_\eta(p)}\le\gamma(p)\le\frac{r}{\mathcal R_\eta(p)}.
```

The interval has width at most $`r[A(\eta)-1]/2`$. Thus $`O_{p,\alpha,\beta}(\varepsilon^{-1}\log(1/\varepsilon))`$ price levels, chosen in advance, give absolute error at most $`\varepsilon`$. Equivalently the truncation error with $`B`$ price levels is $`O_{p,\alpha,\beta}(\log B/B)`$. The argument accounts for all labels sharing a price level, including labels whose last greedy rows are tied in price.

## 1. Bounds and deletion of high prices

The formulation gives $`2\le\mathcal R(p)\le U`$. For the lower bound, use greedy mass $`p_{\min}`$ at price one on a smallest-capacity label and give the same elements comparison actions on another label. Give the comparison an independent mass $`p_{\min}`$ on the smallest label. Both sets of comparison actions have deadline price one and zero coverage loss. The other greedy rows have price zero.

For the upper bound, charge the price $`b_{d_o}`$ of a comparison column to its row if its deadline comes from that element's occupation. Otherwise charge it to its label $`a`$, whose deadline price is $`b_{D_a}`$. Each row is charged at most once through its element. The mass charged to each label $`a`$ is at most $`p_a`$, and $`p_a b_{D_a}`$ is at most the total greedy value on that label. Thus the price terms sum to at most $`2H`$. For any common column, its per-unit effective value obeys

```math
r(b_{d_o}+\ell_o)\le b_{d_o}+(1-\beta/\alpha)\ell_o.
```

This follows from $`q\ell_o\le\alpha b_{d_o}`$. The right-hand side also gives the effective value of an ordinary column. At the final price level the cumulative budget gives $`\sum_o m_o\ell_o\le\alpha H`$. It follows that $`V\le(2+\alpha-\beta)H`$.

Take a profile with $`H=1`$ and coefficient $`R_0=V\ge2`$, and let $`R_0`$ tend to $`\mathcal R(p)`$. Use the budget constraints to assign shared coverage from individual greedy row types to comparison columns. Between price levels such coverage comes from rows selected before that level. Within a level it can supply the additional loss of common columns after its noncommon rows are selected.

Let $`T\ge2/p_{\min}`$. Delete the initial levels with $`b_i>T`$ and the comparison columns on the elements of those levels. Denote the deleted mass by $`t`$, its greedy value by $`H_{\rm hi}`$, and the retained greedy value by $`H'=1-H_{\rm hi}`$. Since $`t\le1/T<p_{\min}`$, each label retains positive greedy mass. In particular every label deadline remains at a retained level.

For each retained comparison column subtract the per-unit share $`z`$ received from deleted rows from its loss $`\ell_o`$. Before its deadline an ordinary column's affine demand expression decreases by $`z`$. For a common column the expression before selection decreases by $`(1+\beta q/\alpha)z\ge z`$. Wherever the demand is the full loss, it decreases by $`z`$. All demands are nonnegative, so in each case the new demand is at most the positive part of the old demand minus $`z`$. The remaining allocations meet these demands because at each retained boundary the old allocation had already delivered all of $`z`$. The loss bound in terms of the deadline price still holds. The decrease of the effective value of a retained column is at most its removed share, since the coefficient of its loss is at most one.

A deleted comparison column has its deadline at its row's level, since the entire deleted prefix has mass below each label's capacity. Its per-unit effective value is at most its row price plus its loss. Every removed share is charged once, either toward the loss of a deleted column or toward a decrease in the value of a retained column. The deleted rows supply at most $`\alpha H_{\rm hi}`$, so the retained comparison value satisfies

**(G2)**

```math
V'\ge R_0-(1+\alpha)H_{\rm hi}\ge R_0 H'.
```

If $`H'=0`$, every retained row of positive mass has zero price. Every surviving column's deadline price is then zero, whether its deadline comes from its row or its label. By curvature its loss is zero as well. This gives $`V'=0`$, contradicting $`V'\ge R_0-(1+\alpha)>0`$. Hence $`H'>0`$.

For each label $`a`$, put its deleted mass $`\delta_a`$ back as greedy mass with no same-element comparison at the last retained level with positive greedy mass on that label. This level is at or before $`D_a`$. The original comparison columns keep their deadlines and allocations, and their masses still fit the capacities. Write $`H_{\rm add}`$ for the added greedy value. If the last retained occupied price of label $`a`$ is $`b`$, each of its $`p_a-\delta_a`$ retained greedy units has price at least $`b`$. Consequently

**(G3)**

```math
H_{\rm add}\le H'\sum_{a=1}^N\frac{\delta_a}{p_a-\delta_a}
\le\frac{2t}{p_{\min}}H',
\qquad
\frac{V'}{H'+H_{\rm add}}\ge\frac{R_0}{1+2/(T p_{\min})}.
```

The restored profile satisfies the upper bound $`V'\le U(H'+H_{\rm add})`$. Combining this with (G2) and $`t\le p_{\min}/2`$ gives

**(G4)**

```math
R_0\le (1+\alpha)(1-H')+2U H',
\qquad
H'\ge \frac{q}{r+U}.
```

Indeed $`R_0-(1+\alpha)\ge q`$ and $`2U-(1+\alpha)=r+U`$. Normalize the restored profile back to greedy value one by rescaling all prices and losses. Its maximum price is at most $`(r+U)T/q`$. With $`T=1/\eta`$ this lies at or below the top grid price.

## 2. Rounding and merging prices

Round every price up to the next grid value. Prices at or below $`\eta`$ round to $`\eta`$. The increase $`\Delta_i=\widehat b_i-b_i`$ satisfies $`\Delta_i\le\eta+\eta b_i`$. The normalized profile has total greedy mass $`P`$ and value one, giving

**(G5)**

```math
\sum_{i,a,k}m_{iak}\Delta_i\le (1+P)\eta.
```

For each column set $`\widehat\ell_o=(\ell_o-\Delta_{d_o})_+`$. If $`\ell_o\ge\Delta_{d_o}`$, an ordinary column retains its initial quote $`b_{d_o}+\ell_o`$, and the selected price at each earlier level rises weakly. If $`\ell_o<\Delta_{d_o}`$, the new quote is the rounded deadline price and needs no sharing. The demand weakly decreases, and the effective value increases by

```math
\Delta_{d_o}-(1-\beta/\alpha)\min(\ell_o,\Delta_{d_o})\ge0.
```

For a common column with deadline $`i`$ and $`\ell_o\ge\Delta_i`$, the initial quote changes by $`[r-(1+\beta q/\alpha)]\Delta_i\le0`$. If $`\ell_o<\Delta_i`$, the new quote is $`r\widehat b_i`$ and needs no sharing. The mandatory loss at selection decreases weakly. Its effective value increases by $`r[\Delta_i-\min(\ell_o,\Delta_i)]\ge0`$. The loss bounds still hold because prices increase and losses decrease. The available supply weakly increases at every level. Therefore rounding reduces the coefficient by at most the factor $`1+(1+P)\eta`$.

Merge each group of equal rounded prices into one level. Send each label deadline to the merged level containing its original deadline. Ordinary columns have constant demand within the group even when their deadline is inside it, since both the current price and the deadline price then equal the group's price. The merged start demand for the common columns of the group uses each column's prior quote. The old start boundary satisfies this demand for all of them. The old end boundary supports their entire losses. For columns outside the group the demand is constant across it, and the total supply of the group is preserved.

Within each merged level, group by greedy label and same-element comparison label, with zero for absence from the comparison. Sum their masses and take the mass-weighted mean of the losses in each column type. Each ordinary group has one deadline price. The prior demand of every common group is a positive part of an affine function of its loss, and its mandatory or frozen demand is linear in that loss. Thus aggregation does not increase demands. The deadline prices and the affine effective values are preserved. The resulting profile is feasible with at most $`N(N+1)`$ greedy row types at each price. The matching construction chooses all noncommon rows at a price before the common blocks there. A label that fills within the level can cease offering comparison candidates at that moment. The ordinary demands for the entire level are already funded at its start.

## 3. Fixed grid and linear programs

All columns already have their full loss by $`\max_a D_a`$, and every greedy row belongs to a level at or before that index. Delete trailing levels after this index. If the price there is $`\eta(1+\eta)^j`$, scale all prices and losses by $`(1+\eta)^{-j}`$ to place this deadline at $`\eta`$. The coefficient is invariant under this scaling, and every remaining price belongs to the same grid. Now fill in missing higher or intermediate levels with empty levels. Keep every deadline attached to its own grid value. A demand at an empty level is at most its value at the subsequent retained level's start. The supply there equals the supply immediately before that retained level. This verifies the empty boundaries and leaves $`\max_a D_a=B`$. In particular an independent comparison column still uses its label's own deadline, regardless of the position of the last occupied level.

Fix a deadline vector. For each column of mass $`m_o`$, use a loss variable $`z_o=m_o\ell_o`$ with $`0\le z_o\le(\alpha/q)b_{d_o}m_o`$. All prices and deadline indices are fixed. Each ordinary cumulative demand is

```math
[m_o(b_{d_o}-b_{\min(i,d_o)})+z_o]_+.
```

For a common column, each prior demand is $`[m_o(r b_{d_o}-b_i)+(1+\beta q/\alpha)z_o]_+`$. Its mandatory or frozen demand is $`z_o`$. Introduce a nonnegative demand variable bounded below by each relevant affine expression and use this variable in the corresponding cumulative budget. Its minimum admissible value is the required positive part, so this is an exact linearization.

To maximize the coefficient, divide the mass, loss and demand variables by $`H`$. Use a variable $`\lambda=1/H`$, replace the capacity values on the right-hand sides by $`p_a\lambda`$, impose normalized greedy value one and maximize the normalized effective value. The constraints imply

```math
\frac{1}{P b_{\max}}\le\lambda\le\frac{1}{P b_{\min}},
\qquad b_{\min}=\eta,\qquad b_{\max}=\eta(1+\eta)^L.
```

Thus $`\lambda>0`$. Dividing the normalized variables by $`\lambda`$ recovers the original masses and their comparison value. There are $`O(N^2B)`$ row and column types, with at most two budget boundaries per level at which to impose each column's demand. This proves the stated linear program size. Variables are bounded by the mass equalities, the curvature constraints, and the cumulative budgets, so the maximum over the finitely many feasible branches exists.

By (G3) and (G5), the final grid coefficient is at least $`R_0/A(\eta)`$. Taking the supremum yields the upper bound on $`\mathcal R(p)`$ in (G1). The other direction follows by restricting its feasible profiles to the grid. We have $`\mathcal R_\eta(p)\ge2/A(\eta)`$, so the interval in (G1) has width at most $`r[A(\eta)-1]/2`$. The rate follows from $`A(\eta)-1=O_p(\eta)`$ and $`L=O_{p,\alpha,\beta}(\eta^{-1}\log(1/\eta))`$.

## 4. Numerical certificates and real parameters

Rational data for $`p,\alpha,\beta,\eta`$ give rational linear programs. A verified rational feasible solution gives a lower bound on the grid coefficient and hence an upper bound on $`\gamma(p)`$. An upper bound on the coefficient requires a verified upper bound for every branch. Together with the truncation factor this gives the lower bound on $`\gamma(p)`$. A finite list of rational primal and dual certificates verifies the resulting interval.

For positive directions $`p,p'`$ let $`a_-=\min_a p'_a/p_a`$ and $`a_+=\max_a p'_a/p_a`$. Scale the entire profile's masses by $`a_-`$ and add $`p'_a-a_-p_a`$ mass of rows with no comparison at each label's deadline. The old deadlines are valid, the comparison value scales by $`a_-`$, and the new greedy value is at most $`a_+H`$ because $`p_a b_{D_a}`$ is at most the greedy value on label $`a`$. Applying this argument in both directions gives

**(G6)**

```math
\frac{a_-}{a_+}\mathcal R(p)\le\mathcal R(p')\le\frac{a_+}{a_-}\mathcal R(p).
```

The same inequalities apply to a fixed grid. This transfers rational certificates to any positive real direction specified by sufficiently accurate coordinate bounds.

An explicit continuity bound also transfers rational certificates between curvature pairs. Use primes for the new values and put

```math
c=1+\beta q/\alpha,\qquad c'=1+\beta' q'/\alpha',\qquad
t=\min(1,\alpha'/\alpha),\qquad
s=\min\{t,\alpha'q/(\alpha q'),tc/c'\},\qquad
\kappa=(t\beta-\beta')_+/c'.
```

Change each ordinary loss to $`s\ell_o`$ and each common loss to $`(s\ell_o-\kappa b_{d_o})_+`$. These changes preserve the loss bounds for the new curvatures. The new supply is at least $`t`$ times the old supply and all new demands are at most $`t`$ times the old demands. For ordinary columns this uses $`s\le t`$ and $`b_{d_o}\le b_{\min(i,d_o)}`$. For common prior demands, $`c's\le tc`$ and $`r'-tr-c'\kappa\le1-t`$, so the new affine expression before taking its positive part is at most $`t`$ times the old one when the new loss is positive. If it is zero, the new prior demand vanishes since $`r'b_{d_o}\le b_i`$. Common mandatory and frozen losses decrease to at most $`t`$ times their old values.

Using the total loss bound $`\sum_o m_o\ell_o\le\alpha H`$ and $`\sum_{o\ \mathrm{common}}m_o b_{d_o}\le H`$ gives

**(G7)**

```math
\mathcal R_{\alpha',\beta'}(p)\ge\mathcal R_{\alpha,\beta}(p)
-\left[|\beta'-\beta|+\kappa+
\alpha\left(1-s+\max\left\{|\beta'/\alpha'-\beta/\alpha|,|\beta'-\beta|\right\}\right)\right].
```

Indeed an ordinary column loses at most $`(1-s+|\beta'/\alpha'-\beta/\alpha|)\ell_o`$ of effective value per unit mass. A common column loses at most $`(|\beta'-\beta|+\kappa)b_{d_o}+(1-s+|\beta'-\beta|)\ell_o`$. The reverse bound follows by swapping the pairs. The bracket tends to zero as the pairs approach each other in the stated curvature range. This argument also preserves any fixed grid. Consequently sufficiently precise rational bounds on computable real parameters yield arbitrarily narrow certified intervals.
