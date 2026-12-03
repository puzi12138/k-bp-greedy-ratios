# When the smallest capacities sum to half the total

[Main theorem](capacity-directions.md) · [简体中文](half.zh-CN.md)

Fix actual curvatures $`0\le\beta<\alpha<1`$, put $`q=1-\alpha`$, $`r=1-\beta`$, and order the positive direction $`p_1\le\cdots\le p_N`$. Let $`P=\sum_a p_a`$ and $`L_k=\sum_{a\le k}p_a`$, with $`1\le k<N`$. Write $`Z_k=\mathcal R_k^0`$ for the zero-tail scalar coefficient for $`k`$ ordinary stages, so the limiting guarantee for $`2k`$ equal capacities is $`r/Z_k`$. Then

**(H1)**

```math
2L_k\ge P\ \Longrightarrow\ \gamma(p)\ge r/Z_k,\qquad
2L_k\le P\ \Longrightarrow\ \gamma(p)\le r/Z_k.
```

In particular, if $`2L_k=P`$, then $`\gamma(p)=r/Z_k=\gamma(1^{2k})`$. The average of the smallest $`k`$ coordinates is at most the overall average, so equality requires $`k\ge\lceil N/2\rceil`$. For $`p=(1,1,1,1,2)`$, $`L_3=3=P/2`$ and the answer is the limiting guarantee for six equal capacities. [Equal-capacity scalar coefficient](equal.md)

## Lower bound from the actual saturation times

First take positive integer capacities $`C`$ whose $`k`$ smallest coordinates sum to at least half their total $`M=\sum_a C_a`$. Append zero-valued elements to complete the trajectory. Let $`T_j`$ be the step that fills the $`j`$th label in the actual saturation order, with $`T_0=0`$ and $`m_j=T_j-T_{j-1}`$. The labels that fill need not be in capacity order. At time $`T_k`$, their capacities sum to at least the sum of the $`k`$ smallest coordinates of $`C`$, and that sum is at most $`T_k`$. Hence $`2T_k\ge M`$.

Give each step through $`T_k`$ one canonical comparison deadline at that step. At each $`T_j`$ also give $`m_j`$ canonical deadlines equal to $`T_j`$. In the actual path, an optimal action's last feasible step is the earlier of the step that occupies its element and the step that fills its label. It can still compete at the start of that step. If $`T_j\le v<T_{j+1}`$, at most $`v`$ optimal elements have been occupied, and the labels already full contain at most $`T_j`$ optimal actions. The number of actual deadlines through $`v`$ is thus at most $`v+T_j`$, the canonical count there. At $`T_k`$ the canonical list already has $`2T_k`$ entries, at least the number of optimal actions. Sorting both lists increasingly pairs each optimal action with a canonical deadline no later than its actual one. Fill any excess canonical positions with zero columns.

Apply the two-action coverage reduction, keeping the comparison coverage singletons $`x_o`$ and the supermodular singletons $`y_o`$. For every column discard the incoming weights from its new deadline onwards. This preserves its residual price at every step through the deadline, since a price uses only weights from strictly earlier steps. Use the running minima $`b_i`$ of the actual greedy gains. A residual coverage price plus $`y_o`$ is nonincreasing while feasible, so it is at most $`b_i`$. Each row's coverage supply is at most $`\alpha b_i`$, and the column curvature budgets still hold. These are the zero-tail ordinary-stage constraints for lengths $`m_1,\ldots,m_k`$. The zero-tail stage bound applies to every such list of positive lengths and yields

**(H2)**

```math
r\,h(O)\le r\sum_o x_o+\sum_o y_o
\le Z_k\sum_{i\le T_k}b_i\le Z_k\,h(S).
```

For real $`p`$ with $`2L_k\ge P`$ and $`2k>N`$, take $`C_a^{(n)}=\lfloor np_a\rfloor+N`$. The coordinates remain ordered, and the common increment contributes $`N(2k-N)`$ to the first $`k`$ capacities minus the remaining capacities. Flooring alone can lower that difference by at most $`k`$. Thus the finite lower bound applies along this sequence. If $`2k=N`$, the hypothesis and the ordering force all coordinates of $`p`$ to be equal, and equal integer capacities suffice. The direction limit is the same along every positive integer sequence with $`C^{(n)}/n\to p`$. [Coverage and zero-tail stage bounds](https://github.com/puzi12138/k-bp-greedy-ratios/blob/6db7137316a9b3e599d7d724c3c91e6bdfb09e17/proofs/k-bp-fixed-labels.md) · [Direction limit](prices.md)

## Matching the coefficient in the capacity direction

Assume $`L_k\le P/2`$. Start with the all-ordinary template for $`2k`$ equal capacities at a fixed integer template capacity $`s`$, with the single maximum-weight deduction omitted. Each of its $`k`$ stages has $`s`$ rows, one comparison column per step with deadline at that step, and $`s`$ independent columns with deadline at the stage end. Denote its row prices by $`b_i`$, its comparison weights by $`x_o,y_o`$, and its shared weights by $`w_{io}`$. The supremum of the effective coefficient $`(r\sum_o x_o+\sum_o y_o)/\sum_i b_i`$ of these finite templates over $`s`$ equals $`Z_k`$. [All-ordinary template and the capacity limit](equal.md)

Give the rows and columns of stage $`j`$ mass $`\mu_j=p_j/s`$ apiece, and divide their respective prices or singleton weights by $`\mu_j`$. A column belongs to the stage of its deadline. Keep each shared weight as a total. Suppose row $`i`$ is in stage $`h`$ and column $`o`$ expires in stage $`j`$. Whenever $`i`$ is at or before that deadline, $`h\le j`$ and $`\mu_h\le\mu_j`$. Its new price is bounded as follows.

**(H3)**

```math
\frac{x_o+y_o-\sum_{t\lt i}w_{to}}{\mu_j}\le
\frac{b_i}{\mu_j}\le\frac{b_i}{\mu_h}.
```

The new row prices are nonincreasing, and the row and column curvature budgets in total weight are preserved. Use label $`j`$ for the greedy rows and for the independent comparison columns of stage $`j`$. Route each same-element comparison column to labels $`a>k`$ in fractions $`p_a/(P-L_k)`$. Split its associated greedy row into the same fractions. Distribute a shared weight across split recipient and supplier blocks in the product of their fractions, preserving the sharing per unit mass at both ends. Label $`a>k`$ then receives comparison mass $`p_aL_k/(P-L_k)\le p_a`$. Fill all greedy slots on labels $`a>k`$ at price zero after stage $`k`$. An independent column competes through its label's saturation step. A same-element column competes through the step taking its element, including the last step of stage $`k`$ when applicable. After that step every comparison column has expired.

To express these explicit shares in the price formula, for each column take $`\ell=(x+y-b_d)_+`$, where $`x,y`$ are its rescaled singleton densities and $`b_d`$ is its rescaled deadline price. The last eligible price bound gives $`\ell\le\alpha x`$ and $`\ell\le\alpha b_d/q`$. The assigned shares meet its cumulative demands. Its effective contribution per unit mass is at least $`rx+y`$. Independent columns on the same label can be merged using the mass-weighted mean loss, by convexity of the demand. Thus the new profile attains at least the template's effective coefficient.

For each fixed template the strict realization theorem applies along every $`C^{(n)}/n\to p`$. Integer rounding and the difference from $`np`$ change each block count by $`o(n)`$. If the comparison capacity is exactly used in the direction, remove any excess comparison clones after rounding. Each removed clone has value impact $`O(1/n)`$ by the curvature bounds, so the total change tends to zero. The greedy construction still fills the prescribed integer capacities. Taking the capacity limit for each fixed template and then the supremum over $`s`$ gives $`\gamma(p)\le r/Z_k`$. [Price formula](prices.md) · [Strict realization](realization.md)
