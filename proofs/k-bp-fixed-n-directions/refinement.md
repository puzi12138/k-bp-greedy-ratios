# Splitting labels and convergence uniform over capacity directions

[Main theorem](capacity-directions.md) · [简体中文](refinement.zh-CN.md)

Fix $`0\le\beta<\alpha<1`$ and let $`q=1-\alpha,\ r=1-\beta,\ U=2+\alpha-\beta,\ x=q/2`$. For any positive capacity direction $`p`$, the price coefficient $`R(p)`$ and the greedy ratio satisfy $`\gamma(p)=r/R(p)`$. [Price formula](prices.md)

## Splitting a label

Replace each label $`a`$ by any finite set of sublabels with positive capacities $`t_{a,u}p_a`$, where $`\sum_u t_{a,u}=1`$. Let $`\widetilde p`$ be the resulting direction. Then

**(S1)**

```math
R(\widetilde p)\ge R(p),\qquad\gamma(\widetilde p)\le\gamma(p).
```
All sublabels inherit their parent's deadline. Split a row with no comparison according to its greedy label's fractions. For a row whose comparison uses a different parent label $`k`$, distribute its mass over sublabel pairs in proportions $`t_{a,u}t_{k,v}`$. A common row instead places its comparison on the same sublabel as the greedy action. Split each independent column by its comparison label's fractions. Copy the losses per unit mass. Sublabel row masses now equal their own capacities, and their comparison masses fit these capacities. Each column retains its price, loss, deadline and status as common or ordinary. Thus every cumulative demand and supply, and both values $`H,V`$, are preserved. For example three equal labels can represent two labels of proportions $`1:2`$ by splitting the second label into two.

## The equal direction maximizes the guarantee

For fixed $`N`$ write $`\gamma_N^{\mathrm{eq}}=\gamma(1,\ldots,1)`$. Then

**(S3)**

```math
\sup_{p\in(0,\infty)^N}\gamma(p)=\gamma_N^{\mathrm{eq}} .
```
To prove this, use a feasible point of the equal-capacity program (E1) with capacity $`n`$. For $`m=\lfloor N/2\rfloor`$ its first $`m`$ stages have $`n`$ rows each, one same-element alternative per row and $`n`$ independent columns per stage. If $`N`$ is odd there are a further $`n`$ rows with one alternative apiece. Write $`b_i,x_o,y_o,w_{io}`$ for the row prices, comparison coverage and complementarity singletons, and shared weights. The limiting comparison objective is $`r\sum_o x_o+\sum_o y_o`$, as cloning removes the finite maximum-singleton deduction. [Equal-capacity program and cloning](equal.md)

Order the target capacities increasingly. Give every row $`i`$ of stage $`j`$ mass $`\mu_i=p_j/n`$, and every column $`o`$ expiring in stage $`j`$ mass $`\mu_o=p_j/n`$. A row now has price density $`b_i/\mu_i`$, and a column has cover and complementarity densities $`x_o/\mu_o,y_o/\mu_o`$. Keep $`w_{io}`$ as the **total** shared weight. Each row and column has its original total budget. For a competitor still available at row $`i`$, its stage is no earlier than that row's stage, so $`\mu_i\le\mu_o`$ and its price satisfies
```math
\frac{x_o+y_o-\sum_{h\lt i}w_{ho}}{\mu_o}
\le\frac{b_i}{\mu_o}\le\frac{b_i}{\mu_i}.
```
The rescaled row prices remain nonincreasing. In stage $`j\le m`$ use label $`j`$ for the rows and independent columns, and label $`m+j`$ for their alternatives. The latter need only $`p_j\le p_{m+j}`$ places. In odd dimension the extra stage uses greedy label $`m+1`$ and comparison label $`2m+1`$. Its earlier comparisons on label $`m+1`$ have already lost their elements, and it has no independent column on that label. All comparison actions cease to be available by the end of their designated stages. Fill unused greedy capacity at zero price.

These ordinary columns can be put in the variables of (2)–(4) by taking the positive part of the initial quote minus the deadline price as their loss. The explicit shares satisfy the cumulative budgets, and the effective comparison score is at least the original $`r\sum_o x_o+\sum_o y_o`$. The greedy cost is still $`\sum_i b_i`$. The price realization thus applies at fixed $`n`$ in the target direction. Taking the supremum over all equal-capacity templates in (E5) gives $`R(p)\ge R(1,\ldots,1)`$. Equality in (S3) follows by choosing $`p=(1,\ldots,1)`$. Together with (S2), this identifies the largest deviation from $`r/U`$ among all $`N`$-label directions and gives an explicit exponential upper bound on it.

## A bound independent of the shape of the direction

Order the capacities $`p_1\le\cdots\le p_N`$. Write $`P=\sum_a p_a`$, and let $`K`$ be the largest index with $`\sum_{j=1}^Kp_j\le P/2`$. Thus $`\lfloor N/2\rfloor\le K<N`$. Define
```math
H_K=\sum_{j=0}^{K-1}x^j,\qquad d_K=(\alpha-\beta)\frac{x^{K-1}}{H_K}.
```
For every direction,

**(S2)**

```math
U-d_K\le R(p)\le U,\qquad
0\le \gamma(p)-\frac{r}{U}\le\frac{r d_K}{U(U-d_K)} .
```
In particular $`\sup_{p\in(0,\infty)^N}[\gamma(p)-r/U]=O_{\alpha,\beta}(x^{\lfloor N/2\rfloor})`$. The estimate holds when the direction itself changes with $`N`$. It supplies an upper rate for this difference.

Use $`K`$ positive stages followed by one zero-price level. In stage $`j`$ greedy uses label $`j`$ throughout, with total mass $`p_j`$ and unit price
```math
b_j=x^{j-1}/p_j .
```
Thus it fills this label. Give the comparison an independent mass $`p_j`$ on label $`j`$ and one alternative for each greedy element of this stage. Route all these alternatives to labels $`K+1,\ldots,N`$, for example in proportion to their capacities. They have enough space since their capacities sum to at least the mass of the first $`K`$ stages. The independent columns of stage $`j`$ expire at label saturation and its alternatives expire at their elements' selection. Both have deadline price $`b_j`$. All other greedy slots are filled with unpaired rows at price zero.

Set the loss of both column types of stage 1 to zero. For $`j\ge2`$ use loss $`\alpha b_j/q`$. Their initial quote is $`b_j/q\le b_{j-1}/2`$, since $`p_j\ge p_{j-1}`$. Hence they require no reductions before stage $`j`$ starts. The required reduction at that start totals $`2p_j\alpha b_j/q=\alpha x^{j-2}`$, precisely the supply of the previous stage. Frozen earlier demands have already been paid. All columns are ordinary. Formula (4) therefore gives
```math
V=2H_K+(\alpha-\beta)\sum_{j=0}^{K-2}x^j,\qquad H=H_K .
```
The sum is zero for $`K=1`$. This proves the first lower bound in (S2). The upper bound follows by charging the deadline prices to their elements or labels, and summing the coverage budgets as in the grid proof. Since $`U-d_K\ge2`$ and $`K\ge\lfloor N/2\rfloor`$, the uniform estimate follows. [Grid proof](grid.md)
