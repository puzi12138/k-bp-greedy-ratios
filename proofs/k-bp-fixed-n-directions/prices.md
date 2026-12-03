# The sharp greedy ratio in a prescribed capacity direction

[Main theorem](capacity-directions.md) · [简体中文](prices.zh-CN.md)

Fix $`N\ge2`$ labels and a positive real vector $`p=(p_1,\ldots,p_N)`$. Each element receives at most one label. An action assigns one unused element to a label. The objective $`h=f+g`$ is defined on all legal assignments, including backgrounds exceeding a label capacity. Both summands vanish at the empty assignment and are monotone. Under compatible extensions, the marginal of $`f`$ decreases and that of $`g`$ increases. Fix actual curvatures $`0\le\beta<\alpha<1`$, and put $`q=1-\alpha,\ r=1-\beta`$. The smallest ratio of an $`f`$-marginal to its positive singleton is $`q`$, and the smallest ratio of a $`g`$-singleton to its positive marginal is $`r`$. A zero component has curvature zero. Greedy adds an available action of greatest marginal until none fits. Let $`\Gamma(C)`$ denote the infimum of greedy value divided by positive optimum, over finite instances with these actual curvatures and all tie choices at integer capacities $`C`$.

**Theorem.** The following optimization gives the sharp limit along every sequence of positive integer vectors $`C^{(n)}/n\to p`$. Write $`R(p)`$ for the supremum below. Then

**(1)**

```math
\gamma(p)=\lim_{n\to\infty}\Gamma(C^{(n)})=\frac{r}{R(p)},\qquad R(p)=\sup_{H>0}\frac{V}{H}.
```
The reverse bound holds with strict greedy choices, even when several labels have the same last price or the final greedy prices vanish.

## Price data

Choose finitely many prices $`b_1\ge\cdots\ge b_B\ge0`$ and a cutoff $`D_a\in\{1,\ldots,B\}`$ for each label. A row has price level $`i`$, greedy label $`a`$, and comparison label $`k`$ on the same element, where $`k=0`$ means that the comparison leaves it unassigned. Its mass is $`m_{iak}\ge0`$, with $`m_{iak}=0`$ for $`i>D_a`$. The row masses on $`a`$ sum to $`p_a`$. Every row with $`k>0`$ carries a comparison column of that mass on label $`k`$. Each label may have one further independent column using elements outside the rows. Total comparison mass per label is at most its capacity. A **common** column has $`k=a`$. All other columns are **ordinary**. A row column has deadline $`d_o=\min(i,D_k)`$, and an independent column on $`k`$ has $`d_o=D_k`$. A comparison is still allowed at its deadline.

Write $`m_o`$ for column mass. Pick one loss $`0\le\ell_o\le\alpha b_{d_o}/q`$ per column. At each level $`t`$ the following are the required shares per unit mass at the start and at the end. Write $`u_+=\max(u,0)`$. For ordinary columns use

**(2)**

```math
U_o^-(t)=U_o^+(t)=(b_{d_o}+\ell_o-b_{\min(t,d_o)})_+ .
```
For a common column write $`j=d_o`$, $`v_o=r b_j+(1+\beta q/\alpha)\ell_o`$. Before level $`j`$ both requirements are $`(v_o-b_t)_+`$. At the start of $`j`$ the requirement is still $`(v_o-b_j)_+`$. At its end and thereafter it is $`\ell_o`$. The loss bound gives $`(v_o-b_j)_+\le\ell_o`$. Define supply $`s_i=\alpha b_i\sum_{a,k\ne a}m_{iak}`$. The requirements on all boundary sums are

**(3)**

```math
\sum_o m_o U^-_o(t)\le\sum_{i\lt t}s_i,\qquad
\sum_o m_o U^+_o(t)\le\sum_{i\le t}s_i .
```
The two objective quantities are

**(4)**

```math
H=\sum_{i,a,k}m_{iak}b_i,\qquad
V=\sum_{o\ {\rm ordinary}}m_o[b_{d_o}+(1-\beta/\alpha)\ell_o]
+r\sum_{o\ {\rm common}}m_o(b_{d_o}+\ell_o).
```
There are at most $`N(N+1)`$ row types per price level and $`N`$ independent columns. A label can physically fill earlier than its declared cutoff. The last occupied level of each label is also a valid choice, with a suitable adjustment of ordinary losses. [Cutoff proof](cutoffs.md)

## From an instance to a feasible profile

First use the actual direction $`p'=C/n`$. Append zero-valued elements as needed to fill the capacities. Fix an optimum $`O`$ and greedy prefix $`S_t`$ after step $`t`$, with chosen action $`s_t`$. Express the value of the instance divided by $`n`$ using mass $`1/n`$ per action and the original marginals as price densities. Let $`a_i=\Delta_{s_i}h(S_{i-1})`$, $`F_i=\Delta_{s_i}f(S_{i-1})`$, and $`b_i=\min_{t\le i}a_t`$. A later chosen action could compete at every earlier step. Diminishing $`f`$-marginals and nonnegative $`g`$-marginals give $`F_i\le b_i`$. The first price is positive since a positive optimum and $`r>0`$ imply a positive singleton.

For each $`o\in O`$, let $`e(o)`$ be the step at which greedy occupies its element, or one past the end if that never occurs. Order the common actions first in greedy order and the others in decreasing $`e(o)`$. Let $`B_o`$ consist of the predecessors of $`o`$ in this order. Put $`c_{o,t}=\Delta_o f(S_t\cup B_o)`$ for $`t<e(o)`$ and $`x_o=c_{o,0}`$. The union is legal. The sequence decreases weakly, stays above $`q x_o`$, and is at most the true marginal of $`o`$ at $`S_t`$. The sum of the $`x_o`$ equals $`f(O)`$.

For every $`i<e(o)`$ the decrease $`c_{o,i-1}-c_{o,i}`$ can be supplied to column $`o`$ by row $`i`$. If $`s_i`$ is common, all these decreases are zero because $`s_i`$ precedes every surviving column. Its own remaining coverage is $`F_i`$ since its common predecessors have already been selected. Otherwise let $`O_i=\{o:e(o)>i\}`$. The preceding actions omitted in telescoping over $`O_i`$ are common actions already in $`S_{i-1}`$. The total decrease therefore equals

**(5)**

```math
f(O_i\mid S_{i-1})-f(O_i\mid S_i)
=F_i-\Delta_{s_i}f(S_{i-1}\cup O_i)\le\alpha F_i .
```
Here $`f(X\mid Y)=f(X\cup Y)-f(Y)`$. Discard sharing received at or after the step that fills the column's label. Before each feasible step the retained residual coverage is still $`c_{o,t}`$. The total loss per column is at most $`\alpha x_o`$.

For an ordinary column put $`y_o=g(\{o\})`$ and $`z=x_o+y_o`$. Its residual coverage plus $`y_o`$ is nonincreasing while feasible, and is bounded at each such step by the running minimum price. Put $`\ell_o=(z-b_{d_o})_+`$. The received coverage before the deadline is at least $`\ell_o`$ and at every earlier step is at least (2). We have $`\ell_o\le\alpha x_o`$ and $`qz\le b_{d_o}`$. Its contribution in (4) per unit mass is at least $`r x_o+y_o`$: for $`z\ge b_{d_o}`$ this follows from $`z-\beta \ell_o/\alpha\ge z-\beta x_o`$, and for $`z<b_{d_o}`$ it follows directly.

For a common column selected at step $`j`$, take $`\ell_o=x_o-F_j`$. Then $`F_j\ge q\ell_o/\alpha`$ and $`F_j\le b_j`$. Its $`g`$-singleton is at least $`r(a_j-F_j)`$. Thus the prior quote $`v_o\le x_o+r(b_j-F_j)\le x_o+g(\{o\})`$. The actual sharing before a feasible step bounds the prior requirement there, and all of $`\ell_o`$ was received strictly before selection. These observations give (3). Merge independent columns on each label by taking their mass-weighted mean loss. Convexity of (2) preserves feasibility and (4) is affine in the loss.

Expand $`g(O)`$ by adding the common actions in greedy order and then all ordinary columns. The common marginal in this expansion is at most its selection marginal by increasing returns. Each ordinary marginal is at most its singleton divided by $`r`$. With $`\Delta=\sum_i(a_i-b_i)/n`$, the resulting inequalities are

**(6)**

```math
h(S)/n=H+\Delta,\qquad
r h(O)/n\le V+r\Delta .
```
A profile consisting only of common actions with zero loss has $`V/H=r`$, so $`R(p')\ge r`$. This proves $`r h(O)\le R(p')h(S)`$.

## Taking the capacity limit

The capacity sensitivity follows directly from the profiles. For two positive directions $`p,p'`$, put $`u=\min_a(p'_a/p_a)`$, $`v=\max_a(p'_a/p_a)`$. Multiply all masses of a profile for $`p`$ by $`u`$ and restore each missing row mass $`p'_a-u p_a`$ as noncommon rows with $`k=0`$ at level $`D_a`$. Each original row on label $`a`$ costs at least $`b_{D_a}`$ per unit mass. The new greedy cost is thus at most $`vH`$, while effective comparison value is $`uV`$ and the budgets still hold. Interchanging the directions gives

**(7)**

```math
\frac{u}{v}R(p)\le R(p')\le\frac{v}{u}R(p).
```
Equation (6) now gives the necessary asymptotic bound. For the reverse implication, the construction using $`n p_a+O(1)`$ slots proves (1) for the coordinatewise floors. For an arbitrary $`C^{(n)}/n\to p`$, use the same fixed finite list of blocks. Scale the target count of each positive row block on label $`a`$ by $`C^{(n)}_a/(n p_a)=1+o(1)`$ before integer rounding and reserving triggers. Keep every column's desired density divided by $`n`$. Row budgets then require at most $`o(1/n)`$ extra private weight per clone. Remove $`o(n)`$ comparison clones from the designated assignment if needed to fit the label capacities. The construction has finitely many blocks, so both the comparison correction and the extra cost of strictly ordering the blocks are $`o(1)`$. This yields the upper bound $`rH/V`$ for every profile with $`V>0`$. [Matching construction](realization.md)
