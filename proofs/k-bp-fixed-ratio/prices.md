# An exact price variational formula for unequal label-capacity proportions

[Main results](fixed-ratio.md) · [简体中文](prices.zh-CN.md) · [A finite price grid with a certified error](grid.md)

Fix actual curvatures $0\le\beta<\alpha<1$, and put $q=1-\alpha$, $r=1-\beta$. The objective $h=f+g$ is normalized and monotone on all legal assignments to two labels, with at most one label per element. Under extensions preserving existing labels, the $f$-marginal decreases and is at least $q$ times its singleton value. The $g$-marginal increases and is at most $1/r$ times its singleton value. Greedy repeatedly chooses an action of maximum feasible marginal, fixes its label, and stops when no action is feasible. For a prescribed positive integer capacity vector $C$, let $\Gamma(C)$ be the infimum of greedy value divided by positive optimal value.

For a fixed real $\rho>1$ we determine

$$
\gamma(1,\rho)=\lim_{n\to\infty}\Gamma((n,\lfloor\rho n\rfloor)).
$$

The variational data are a finite list of nonincreasing prices, the masses of greedy and comparison actions at those prices, and one coverage loss per type of comparison action. Cumulative inequalities compare the coverage already needed at each price with the coverage already available. The formula allows greedy to select some actions of the comparison assignment. The number of price levels is allowed to vary.

## 1. Prices and action masses

Take any finite price list $b_1\ge\cdots\ge b_B\ge0$. One unit of mass represents $n$ elements in the limit. The label capacities in mass units are $c_1=1$ and $c_2=\rho$. Choose a first full label $a_0$ and its cutoff level $u$. Write $a_1$ for the other label and set $D_{a_0}=u$, $D_{a_1}=B$. After level $u$ only label $a_1$ can be used by the greedy rows. Adjacent levels may have equal prices, so a level can also be split at the same price. If a label fills partway through its cutoff level, some competition ends earlier within that level.

At level $`i`$ there are rows of type $`(a,k)`$ with mass $`m_{iak}\ge0`$. Here $`a\in\{1,2\}`$ is the greedy label and $`k\in\{0,1,2\}`$ is the label of the same element in the comparison assignment, with $`k=0`$ when the element is absent from that assignment. The sum of row masses on each label $`a`$ must equal $`c_a`$. Every positive-mass row type with $`k\ne0`$ has a corresponding comparison column with the same mass. If $`k=a`$ call it a **common column**, since its greedy and comparison actions coincide. All other columns are **ordinary**. On each label there may also be one independent ordinary column on elements used only by the comparison assignment. The total comparison mass on each label is at most its capacity. Write $`m_o`$ for the mass of column $`o`$, and put

$$
d_o=\min(i,D_k)\quad\text{for a same-element column},\qquad
d_o=D_k\quad\text{for an independent column}.
$$

A common column always has $d_o=i$. For each column choose a scalar $\ell_o$, the coverage received per unit mass from greedy rows strictly before the column ceases to be available. In a common column, this includes coverage received within its own level before that column is selected. Require

**(1)**

$$
0\le\ell_o\le\frac{\alpha}{q}b_{d_o}.
$$

Write $x_+=\max(0,x)$. The cumulative requirements per unit mass at the start and end of level $i$ are $U_o^-(i)$ and $U_o^+(i)$. For an ordinary column set

$$
U_o^-(i)=U_o^+(i)=\bigl(b_{d_o}+\ell_o-b_{\min(i,d_o)}\bigr)_+.
$$

For a common column with cutoff $`j`$, put $`v_o=r b_j+(1+\beta q/\alpha)\ell_o`$. For $`i\lt j`$, both requirements are $`(v_o-b_i)_+`$. At $`i=j`$ set $`U_o^-(j)=(v_o-b_j)_+`$ and $`U_o^+(j)=\ell_o`$. For $`i\gt j`$, both are $`\ell_o`$. Inequality (1) gives $`U_o^-(j)\le\ell_o`$. The increase within level $`j`$ allows other greedy rows at the same price to cover some resources before this common column is selected.

Only rows whose actions are absent from the comparison assignment can supply coverage. Set

$$
s_i=\alpha b_i\sum_{a,\ k\ne a}m_{iak}.
$$

The cumulative budget conditions are

**(2)**

```math
\sum_o m_o U_o^-(i)\le\sum_{h\lt i}s_h,\qquad
\sum_o m_o U_o^+(i)\le\sum_{h\le i}s_h
\qquad(1\le i\le B).
```

The greedy value is $H=\sum_{i,a,k}m_{iak}b_i>0$. The effective comparison value, which includes a factor of $r$, is

**(3)**

```math
V=\sum_{o\ {\rm ordinary}}m_o\,[b_{d_o}+(1-\beta/\alpha)\ell_o]
+r\sum_{o\ {\rm common}}m_o\,(b_{d_o}+\ell_o).
```

**Theorem.** With the supremum over all the data above,

**(4)**

$$
\boxed{\qquad \gamma(1,\rho)=\frac{r}{\mathcal R(1,\rho)},\qquad
\mathcal R(1,\rho)=\sup \frac{V}{H}.\qquad}
$$

For a fixed number of price levels, each level has six row types, and there are at most two additional independent columns. The masses, prices, and column losses determine all the constraints. The lower bound applies to every greedy tie rule. The reverse construction can make every choice on the specified greedy path strict. The constraints are homogeneous in the prices and losses, so one can impose $H=1$.

## 2. Extracting price data from a greedy trajectory

Consider a finite instance with capacities $(n,\lfloor\rho n\rfloor)$. Divide all objective values and marginal gains by $n$. Every original action then has mass $1/n$, and its price is the density obtained by multiplying its normalized marginal by $n$. Until the masses are assigned, the step and column quantities below denote these densities. Add zero-value elements so that the greedy trajectory fills both capacities. Fix one such trajectory $S_i$ and an optimum $O$, with $S_0=\varnothing$. Let $a_i$ be the actual step gain density and $F_i$ its $f$ part. Set $b_i=\min_{t\le i}a_t$. Every later selected action was feasible at each earlier step. Since its $f$-marginal can only decrease, $F_i\le b_i$.

Use the two-action coverage reduction on this greedy trajectory and $O$. It gives each comparison action $o$ a coverage singleton $x_o$ such that their sum is the density-scale $f(O)$, meaning $n$ times the normalized value. It sends shared coverage only from greedy actions outside $O$ to comparison actions whose elements remain free after that step. Each row supplies at most $\alpha F_i$ and each column loses at most $\alpha x_o$. Throughout the steps at which a comparison action is feasible, its coverage singleton minus the shared resources received so far is at most its original $f$-marginal. At the step selecting a common action, its remaining coverage is exactly $F_i$, and that common action supplies no resources. The reduction orders common actions first in greedy order, followed by the other comparison actions in reverse order of loss of element availability. A row's sharing equals the loss of the surviving columns' conditional marginals. Their sum telescopes to the change in the row marginal on adjoining all surviving columns. Discard any resource sent at or after a column's cutoff due to label capacity, since it never lowers a feasible comparison. All sharing used below is from steps strictly before the action is selected, its element is occupied, or its label fills. At the cutoff step the action may still be a candidate. [Full coverage reduction, §2.3](https://github.com/puzi12138/k-bp-greedy-ratios/blob/6db7137316a9b3e599d7d724c3c91e6bdfb09e17/proofs/k-bp-fixed-labels.md)

**Ordinary columns.** Write $`y_o=g(\{o\})`$ on the density scale and $`p=x_o+y_o`$, and let $`d`$ be the cutoff step. The coverage remaining at a feasible comparison plus $`y_o`$ is nonincreasing along the prefix and is bounded by the actual candidate marginal at that step. It is therefore bounded by $`b_i`$ at step $`i`$, since the action could also compete at every earlier step. At least $`\ell=(p-b_d)_+`$ has already been received before the cutoff. The column curvature budget gives $`\ell\le\alpha x_o`$ and $`q p\le b_d`$. In the case $`p\ge b_d`$, the requirements in (2) follow by substituting $`b_d+\ell=p`$ in the ordinary column formula and by retaining the requirement at the cutoff for later levels. Its effective value satisfies

$$
b_d+(1-\beta/\alpha)\ell=p-\beta\ell/\alpha\ge r x_o+y_o.
$$

If $p<b_d$, take $\ell=0$. The price $b_d$ then bounds its effective value and adds no coverage requirement.

**Common columns.** Let $`j`$ be the selection step, and take $`\ell=x_o-F_j`$. The column budget gives $`F_j\ge q\ell/\alpha`$ and $`x_o\ge\ell/\alpha`$. The common action's $`g`$ gain at that step is $`a_j-F_j`$. Curvature implies $`g(\{o\})\ge r(a_j-F_j)\ge r(b_j-F_j)`$. Consequently the stated initial price satisfies

```math
r b_j+(1+\beta q/\alpha)\ell
\le x_o+r(b_j-F_j)\le x_o+g(\{o\}).
```

Before step $j$, the requirements in (2) are bounded by the coverage the original rows supplied by that point, since the original coverage remaining plus the $g$ singleton competes at every earlier step and is nonincreasing. By the time this action is selected it has received all of $\ell$. Adding the common actions to the empty assignment in greedy order first and then adding the ordinary columns gives, in densities,

$$
g(O)\le\sum_{j\ {\rm common}}(a_j-F_j)+\sum_{o\ {\rm ordinary}} y_o/r .
$$

The inequality for the common $g$ terms follows from increasing marginals because each relevant original greedy prefix contains the previous common actions. Thus the original effective comparison value can exceed that in (3) by at most $r\sum_{j\ {\rm common}}(a_j-b_j)/n$. The new greedy value has reduced the original normalized greedy value by $\sum_i(a_i-b_i)/n$. An all-common profile with zero coverage loss gives $V/H=r$ for any capacity direction. Therefore $\mathcal R\ge r$, and the decrease in the denominator pays for the possible excess in the comparison value. A positive original optimum implies the first greedy singleton is positive and hence $H>0$.

Take one level per original greedy step and mass $1/n$ per action. The budgets follow from the coverage reduction, since the available amount received by any given column is bounded by the earlier noncommon row supplies. For a common column at its own level, the full loss was already supplied strictly before that step. Independent ordinary columns on the same label can be merged, using the mass-weighted mean for $\ell_o$. The requirements are convex in $\ell_o$ and the effective values are affine, so merging does not increase the requirements and preserves the value. The first label that actually fills determines the cutoff level $u$. In particular both labels can occur among the rows before this cutoff.

To place the extracted data in the exact real direction $(1,\rho)$, let $\delta=\rho-\lfloor\rho n\rfloor/n$. Adjoin mass $\delta$ of large-label rows of type $(2,0)$ at the level of that label's last original row. Keep the level order and the same price at this level. These new rows can be placed immediately before its original row, and they need not supply any coverage. The original column cutoff prices and demands remain unchanged, including when a common column occupies the original last row. When the larger label fills first, the enlarged cutoff level is still $u$. The added denominator is at most $\delta H/(\lfloor\rho n\rfloor/n)$, since all original rows of the larger label have price at least its last price. Together with the preceding allowance for $a_i-b_i$, this shows that the original ratio is at least

```math
\frac{r}{\mathcal R(1,\rho)\,[1+\delta/(\lfloor\rho n\rfloor/n)]}.
```

The factor in brackets tends to one. This proves the lower bound for the limit and also covers integer directions, in which $\delta=0$. The capacity-direction limit agrees with that along any positive integer sequence tending to the same direction after normalization. [Existence and continuity of capacity-direction limits](https://github.com/puzi12138/k-bp-greedy-ratios/blob/6db7137316a9b3e599d7d724c3c91e6bdfb09e17/proofs/k-bp-capacity-proportions.md)

## 3. Recovering shared coverage from cumulative budgets

Fix feasible data with finitely many levels. The demand for each column is nondecreasing and ends at $m_o\ell_o$. Allocate resources in two passes at each level $i$.

1. Before level $i$, raise each column's assigned share to $m_oU_o^-(i)$ using unused budgets from earlier noncommon rows. The first inequality in (2) gives sufficient total supply.
2. Within level $i$, put all the noncommon rows before the common blocks. These rows supply $s_i$. Use this supply and any unused earlier supply to meet the remaining demand $m_o(\ell_o-U_o^-(i))$ of each common column with cutoff $i$. The second inequality in (2) guarantees enough supply, and the other columns' demands do not increase in this pass.

The allocation specifies resources that take effect when their source rows are selected. Using an earlier row only lowers a candidate price earlier. An ordinary column's demand has reached $m_o\ell_o$ at the start of its cutoff level, so ordinary sharing is strictly before that level. A common column can receive resources from noncommon rows of its own level, which precede the common block and use different elements. Each column receives exactly its total demand, and each row's total use is within its budget.

Split each level into blocks of pure row types with noncommon blocks first. Give each noncommon greedy row coverage singleton $b_i$, with the part outside shared resources private. For an ordinary column use

$$
x_o=\ell_o/\alpha,\qquad y_o=b_{d_o}-q\ell_o/\alpha.
$$

Its initial density is $x_o+y_o=b_{d_o}+\ell_o$, and $r x_o+y_o=b_{d_o}+(1-\beta/\alpha)\ell_o$. For a common column at level $j$ use

**(5)**

$$
x_o=\ell_o/\alpha,\qquad F_o=q\ell_o/\alpha,\qquad g_o^*=b_j-F_o.
$$

Here $`F_o`$ is the residual coverage after all assigned shared resources have been covered. Before the designated selection block its required $`g`$ singleton is $`r g_o^*`$, so the initial price is $`x_o+r g_o^*=v_o`$. At selection, its target gain is $`F_o+g_o^*=b_j`$.

## 4. Common-action complementarity and integer capacities

For each positive-mass type, use $`nm+O(1)`$ main elements for mass $`m`$. Their actual per-action values are the price densities divided by $`n`$. Before each common block insert one trigger action on a separate element with the same greedy label. Fix such a block at level $`j`$, write $`u`$ for the number of its chosen main actions and $`t\in\{0,1\}`$ for whether the trigger has been chosen, and give this block an independent component

**(6)**

```math
G_{\rm group}(u,t)=
\frac{g_o^* u+(b_j+\beta g_o^*)t-\beta g_o^*{\bf1}_{u+t\gt 0}}{n}.
```

This is a modular function minus a coverage term, and its marginals increase. A main action has singleton $`r g_o^*/n`$ and largest marginal $`g_o^*/n`$. The trigger has singleton $`b_j/n`$ and largest marginal at most $`(b_j+\beta g_o^*)/n`$. Since $`g_o^*\le b_j`$, its singleton is at least $`r`$ times its largest marginal. Along the specified path no main action of the block is selected before the trigger. Its main actions therefore have the smaller $`g`$ price before the trigger and the larger one afterwards. Selecting the entire common block for comparison without its trigger incurs only one deduction $`\beta g_o^*/n`$.

Use a separate function $(\sum v-\beta\max v)/r$ on all ordinary comparison actions, with $v=y_o/n$ for each clone and $v=0$ elsewhere. Its marginals increase and its actual curvature is at most $\beta$. Because the specified path selects no ordinary comparison action, its contribution to each ordinary candidate marginal is $y_o/n$. On the comparison assignment, it incurs only one deduction $\beta\max v/r$. Both constructions are defined on the full legal domain.

For a total amount $w_{ho}$ allocated from a row block $h$ to a column $o$, give each clone of column $o$ exactly $w_{ho}/(n m_o)$ of the amount, divided equally among the clones of row block $h$. Implement each pair's share as a separate resource. The actual column singleton coverage and each cumulative reduction are then exactly their target density divided by $n$. With $nm+O(1)$ clones on both sides, each source row clone has total sharing within $O(n^{-2})$ of its target amount on the actual value scale. An $O(n^{-2})$ increase in its private coverage meets the per-action row curvature bound even if the ideal row budget is tight. Each resource has holders on at most two different elements. At the prescribed selection of any noncommon row, its resources have not been covered by comparison actions on the path, since its holders are ordinary or later common columns.

For each label first reserve one slot for every trigger of that label. Round the positive row masses on that label to counts of $nm+O(1)$, using one positive-mass block to absorb the bounded rounding error after reserving the trigger slots. All positive-mass blocks have positive counts for large $n$. The main counts plus triggers give exactly $(n,\lfloor\rho n\rfloor)$. Round the independent comparison counts to $nm_o+O(1)$ as well. Same-element columns and common columns use their row's main elements and therefore have that row's count. If the designated comparison exceeds a capacity, remove $O(1)$ of its selected actions on that label. Its total value loss is $O(1/n)$: for fixed data all singletons are $O(1/n)$, and the curvature bounds give the same order for every allowed marginal. The actions removed from the designated comparison may still remain in the instance.

Follow the price levels in order, putting the noncommon blocks first and each common trigger immediately before its main block. No trigger or main action becomes infeasible before its scheduled step. On any label the unused capacity equals the number of that label's actions still scheduled, since the counts include all reserved triggers. Thus when the last scheduled block on a label includes a trigger, there is room for that trigger and the entire remaining block. If the actual first saturation occurs earlier within its cutoff level, or earlier than a declared cutoff with no remaining rows on that label, it only removes comparison candidates earlier.

At the start of a level the active ordinary columns have the reductions in (2) already in place, and the untriggered common columns obey the same comparison bound. A column can still compete temporarily before its element is occupied or its label fills inside this level. The lower bound on its reduction at the start of the level covers that comparison as well. At the start of a common block, all its $\ell_o$ has been supplied by earlier rows, so (5) and (6) give its prescribed price after the trigger. Every future trigger and every future noncommon action has density at most the current price, apart from the $O(n^{-2})$ correction in actual noncommon gains.

Give the finitely many blocks strictly decreasing modular bonuses of order $n^{-2}$, with gaps larger than these corrections. Give the trigger within its block priority over its main actions and break ties among the main actions by still smaller strictly decreasing bonuses. Such modular terms can be assigned per action, ordered by its scheduled position, and chosen to have total $o(1)$. A future ordinary comparison action has no such bonus, and a future common action's cheap price remains bounded until its trigger. After a trigger no external block is activated. These bonuses make every scheduled step a strict maximum, even at a zero-price level. Add two independent witness actions on fresh elements before choosing the final bonus scales. Each witness has private coverage $q$, a shared resource of weight $\alpha$ with the other, and $g$ singleton one with an extra $\beta/r$ when both are used. Scale the entire independent pair below the smallest strict margin. The pair certifies the actual curvatures on the full legal domain without affecting the chosen path.

The sum of actual greedy gains tends to $H$. All comparison coverage is disjoint across comparison actions, including the common columns, since only noncommon rows supplied their shared weights. Formula (6) and the ordinary complementarity component give the effective comparison value in (3), up to the $o(1)$ loss from rounding and the finitely many deductions. Thus $r$ times the actual comparison value tends to $V$. Whenever $V>0$, the actual optimum is at least this comparison value and the limiting greedy ratio is at most $rH/V$. Data with $V=0$ do not affect a positive supremum. Combining this construction with Section 2 proves (4).

## 5. Which label fills first

Suppose both labels have room before each of the first $\lceil C/2\rceil$ greedy steps, where $C$ is the sum of the two capacities. A feasible comparison has at most $2\lceil C/2\rceil$ actions. The equal-capacity prefix argument uses only these two properties, so it gives the bound $r/M$ with

```math
w(\theta)=(1-\theta/2)^\alpha,\quad
I(\theta)=\int_0^\theta w(x)\,dx,\quad
Q(\theta)=(1-\theta)w(\theta),\quad
M=\max_{0\le\theta\le1}\frac{2-\beta I(\theta)}{I(\theta)+Q(\theta)}.
```

In the strictly positive-tail region $r/q>M$, the result for fixed proportions gives $\gamma(1,\rho)<r/M$ for every $\rho>1$. Consequently any sequence of trajectories approaching this directional infimum eventually fills the smaller label before the half-capacity step. The larger label alone has capacity at least $\lceil C/2\rceil$. Formula (4) retains both orders for its universal bound, while extremizing sequences in this curvature region use the smaller-label-first case. [Equal-capacity prefix proof and strict unequal-capacity construction](https://github.com/puzi12138/k-bp-greedy-ratios/blob/6db7137316a9b3e599d7d724c3c91e6bdfb09e17/proofs/k-bp-capacity-proportions.md)
