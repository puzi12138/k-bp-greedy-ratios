# Common actions and Hall conditions for capacity assignment

[Main theorem](capacity-directions.md) · [简体中文](hall.zh-CN.md)

Fix a positive capacity direction $`p=(p_1,\ldots,p_N)`$ with $`N\ge2`$, actual curvatures $`0\le\beta<\alpha<1`$, and write $`q=1-\alpha`$, $`r=1-\beta`$, and $`\mu=1-\beta/\alpha`$. Fix a price list $`b_1\ge\cdots\ge b_B\ge0`$ and a label cutoff $`D_j\in\{1,\ldots,B\}`$ for each $`j`$. The price formula maximizes the effective comparison value $`V`$ divided by the greedy value $`H>0`$. This appendix reduces the number of row types needed for each fixed price list and cutoff vector. [Price formula and notation](prices.md)

A row at level $`i`$ uses a greedy label $`a`$ with $`i\le D_a`$. A **common row** has the same action in the comparison assignment. A **substitution row** shares its element with a comparison action on a different label. An **empty row** has no associated comparison action. An independent comparison column uses an element outside all greedy rows. Every comparison column outside the common rows is called ordinary.

## 1. Moving cutoffs and exchanging common actions

For an ordinary column with cutoff price $`h`$ and per-unit loss $`\ell`$, the two boundary demands at level $`t`$ coincide. Its allowable loss and effective value are

**(H1)**

```math
0\le\ell\le\alpha h/q,\qquad
U^-(t)=U^+(t)=(h+\ell-\max(b_t,h))_+,\qquad
V_{\mathrm{unit}}=h+\mu\ell .
```

Here $`x_+=\max(0,x)`$. If its cutoff is moved earlier to price $`h'\ge h`$, set $`\ell'=(\ell-(h'-h))_+`$. If $`h'-h\le\ell`$, the initial quote $`h'+\ell'`$ stays fixed and $`\max(b_t,h')`$ weakly increases. If $`h'-h>\ell`$, the new demand is zero everywhere. Thus each boundary demand weakly decreases. The loss bound holds because $`\ell'\le\ell\le\alpha h'/q`$. The effective value changes by $`h'-h-\mu(\ell-\ell')\ge0`$.

Consider a common column selected at level $`i`$, with price $`b=b_i`$ and loss $`\ell`$. Write

**(H2)**

```math
x=\ell/\alpha,\qquad g^*=b-q\ell/\alpha,\qquad
v=x+rg^*,\qquad
V_{\mathrm{unit}}=r(b+\ell).
```

Its demand before selection is $`(v-b_t)_+`$, including at the start of level $`i`$. At the end of level $`i`$ and thereafter the demand is $`\ell`$. To convert it to an ordinary column on another label, keep its element and let $`h\ge b`$ be its new cutoff price. The new loss

**(H3)**

```math
\ell'=(v-h)_+\le(v-b)_+=(\ell-\beta g^*)_+\le\ell=\alpha x
```

is within the new loss bound. If $`v\ge h`$, the new demand equals $`(v-b_t)_+`$ up to the new cutoff and is $`\ell'`$ afterwards. Equivalently it is $`\min\{\ell',(v-b_t)_+\}`$ at every level. If $`v<h`$, this last expression also gives the demand, which is zero. At every boundary through the start of the original selection level, it is at most the old demand. At the end of that level and thereafter, it is at most $`\ell`$. In particular, the conversion never uses coverage from the level at whose start it is required. If $`v\ge h`$, the new effective value $`v-\beta\ell'/\alpha`$ is at least $`r(x+g^*)=r(b+\ell)`$. If $`v<h`$, the new value $`h`$ is at least as large. The greedy row now supplies shared coverage at the same price because it has become noncommon.

If two different labels have positive common mass, take equal amounts from their common rows and exchange the comparison labels of these portions. Both greedy-label and comparison-label totals remain unchanged. Applying (H3) to each portion weakly decreases demand at every boundary and weakly increases effective comparison value and the available supply. Choose the exchanged amount to exhaust the smaller common mass. Each operation removes at least one label from the set with positive common mass, so finitely many operations leave common mass on at most one label. The operations may split masses. Identical row types can be merged by averaging their losses with mass weights, because each boundary demand is convex in the loss and the effective value is affine.

There is also a condition for removing the last common mass. Suppose it is on label $`a`$ and has size $`C_a`$. Let $`J`$ be a set of other labels with $`D_j\ge D_a`$ for all $`j\in J`$ and $`\sum_{j\in J}p_j\ge p_a`$. The comparison mass in $`J`$ using elements of greedy label $`a`$ is at most $`p_a-C_a`$. Thus at least $`C_a`$ units among the comparison capacities in $`J`$ are vacant or occupied by comparison actions on other elements. Move the common columns on $`a`$ into exactly $`C_a`$ units of these places. If a place was occupied, move its original comparison action to label $`a`$. For a reassigned action that shares a greedy element, that element's greedy label differs from $`a`$. The action therefore remains ordinary. Its cutoff becomes weakly earlier because $`D_a\le D_j`$, so the first operation in this section applies. Each moved common column is converted by (H3). The transfers preserve the comparison capacity inequalities.

For general capacities, the formula can maximize over the label $`c`$ on which common mass is permitted. Alternatively, one can fix $`c`$ in advance whenever every $`a\ne c`$ satisfies the sufficient condition

**(H4)**

```math
\sum_{j\ne a:\ D_j\ge D_a}p_j\ge p_a .
```

Indeed, after the pair exchanges, a remaining common mass on $`a\ne c`$ can then be removed in full. For equal capacities, any label $`c`$ of latest cutoff satisfies this condition, since the single label $`c`$ can receive the transfer from every $`a\ne c`$. The selected label may itself have no common mass.

## 2. Assigning comparison labels to substitution rows

A substitution row at level $`i`$ with comparison label $`j`$ originally has deadline $`\min(i,D_j)`$. If $`D_j<i`$, move that comparison action to a new independent element on the same comparison label and make the associated greedy row empty. Its cutoff, demands, and effective comparison value stay the same. The greedy supply also stays the same. The remaining substitution rows have deadline equal to their row level. This allows us to describe a substitution column by its row level first, and assign its comparison label later.

Let $`A_j`$ be the substitution row mass using greedy label $`j`$, $`C_j`$ the common row mass on that label, and $`I_j`$ the independent comparison mass on comparison label $`j`$. The comparison capacity left for substitution rows on target label $`j`$ is $`v_j=p_j-C_j-I_j`$. They must be assigned to a target different from their greedy label. The conditions for such an assignment are

**(H5)**

```math
v_j\ge0,\qquad \sum_j A_j\le\sum_j v_j,\qquad
A_j\le\sum_{k\ne j}v_k\quad(1\le j\le N).
```

In the bipartite flow network, source label $`j`$ has supply $`A_j`$ and reaches every target except $`j`$. A set of at least two distinct source labels reaches every target, so its Hall condition follows from the total-capacity condition. For a single source the Hall condition is the last inequality in (H5). The empty set has zero supply. These are all cuts needed for the source-to-target transportation problem. A feasible flow can split the substitution rows of each greedy label in proportion to the amounts assigned to its target labels. If a target cutoff is earlier than a row's level, apply the ordinary cutoff move of §1 to the corresponding portion. This only reduces demand and increases effective comparison value.

One can impose that the comparison assignment fills every label. After the flow, fill each remaining target vacancy with independent comparison mass with loss zero at the cutoff price of that label. The added value is nonnegative and the added coverage demand is zero. It follows that we can impose $`A=\sum_j A_j=\sum_j v_j`$. The last condition in (H5) then becomes $`A_j\le A-v_j`$. The map to this representation leaves the greedy value fixed. Reconstruction by a flow can raise the effective comparison value while keeping every original capacity constraint. Consequently the compressed and original formulae have the same supremum.

## 3. Assigning greedy labels to time blocks

Fix a label $`c`$ on which common rows are allowed. For each level $`i`$, write $`A_i^{\mathrm{row}},E_i,C_i^{\mathrm{row}}`$ for the total masses of substitution rows, empty rows, and common rows. The common rows use label $`c`$ at levels $`i\le D_c`$. Define $`C_c=\sum_i C_i^{\mathrm{row}}`$ and $`C_j=0`$ for $`j\ne c`$. The available noncommon greedy mass on label $`j`$ is $`u_j=p_j-C_j`$. Keep $`v_j=u_j-I_j\ge0`$ and $`A=\sum_i A_i^{\mathrm{row}}=\sum_j v_j`$. Introduce upper bounds $`z_j`$ on the amount of substitution row mass that greedy may send to label $`j`$. Require

**(H6)**

```math
0\le z_j\le u_j,\qquad z_j\le A-v_j,\qquad
\sum_i(A_i^{\mathrm{row}}+E_i)=\sum_j u_j .
```

For fixed $`z`$ satisfying (H6), the greedy label assignment with substitution mass at most $`z_j`$ on every label $`j`$ exists if and only if, for $`1\le i,k\le B+1`$,

**(H7)**

```math
\sum_{t\ge i}A_t^{\mathrm{row}}+\sum_{t\ge k}E_t
\ \le\ \sum_{j:D_j\ge k}u_j+\sum_{j:i\le D_j\lt k}z_j .
```

Here the sums of row masses run through level $`B`$, so a starting index $`B+1`$ represents no rows of that type. Use a flow network with one node for each pair of level and noncommon row type, supplied by that pair's mass. An empty row node at level $`t`$ reaches the label nodes $`j`$ with $`D_j\ge t`$. A substitution row node reaches a separate entrance for each of those labels. Entrance $`j`$ leads to its label node through an edge of capacity $`z_j`$, and label node $`j`$ leads to the sink through an edge of capacity $`u_j`$. Row-to-entrance and row-to-label edges may have unlimited capacity.

For a finite cut, let $`i`$ and $`k`$ be the earliest source-side substitution level and empty level, with $`B+1`$ if the corresponding set is empty. The source-side row nodes of each type can be extended to include all later levels of that type. This leaves the set of labels or entrances forced by those rows unchanged and can only decrease the cut capacity, because fewer row-supply edges are cut. Labels directly reached by empty rows must lie on the source side, where they charge $`u_j`$. For a label reached only through a substitution entrance, the entrance must lie on the source side. The cut can charge either $`z_j`$ at that entrance or $`u_j`$ at the label. The least charge is $`z_j`$ by (H6). An unreached label and entrance can both lie on the sink side and charge zero. For a given pair of suffixes the minimum cut capacity is therefore the supply of all rows outside the suffixes plus the right side of (H7). The maximum-flow minimum-cut theorem gives (H7) as an exact feasibility condition. Since total supply equals total label capacity, a full flow fills every label to $`u_j`$. Its substitution mass on label $`j`$ is at most $`z_j\le A-v_j`$, so the previous flow can assign all comparison labels.

For fixed cutoffs the right side of (H7) depends only on the two sets of labels with $`D_j\ge i`$ and $`D_j\ge k`$. Within a range giving the same pair of sets the left side is largest at the smallest indices. Thus it suffices to check

**(H8)**

```math
i,k\ \in\ \{1\}\cup\{D_j+1:1\le j\le N\}.
```

There are at most $`(N+1)^2`$ such inequalities. If $`D_j<B`$ for all labels, the boundary $`\max_jD_j+1`$ already gives the strongest inequality for an empty reachable label set, including the cases with $`B+1`$.

## 4. Preserving demands when merging types

All substitution columns at the same row level have the same cutoff price before target labels are assigned. Their losses can be merged by taking a mass-weighted average. Independent columns may also be merged at any common cutoff price, and common columns may be merged at their own level. At each boundary the demand is either affine in the loss or the positive part of an affine function. Jensen's inequality makes the merged demand no larger than the separate demands. The effective value is affine in the loss, so it is preserved. If a merged independent column uses labels with different cutoff indices at an equal price, its full loss is already required at the start of the first level at that price. Splitting it by the prescribed independent masses therefore respects the earliest of those cutoffs.

For the linear formulation use a total loss $`L=m\ell`$ for each column of mass $`m`$, with $`0\le L\le \alpha hm/q`$ at cutoff price $`h`$. The total demands for an ordinary column and for a common column before selection are respectively

**(H9)**

```math
\bigl((h-\max(b_t,h))m+L\bigr)_+,\qquad
\bigl((r b_i-b_t)m+(1+\beta q/\alpha)L\bigr)_+ .
```

For a common column the demand at the end of its own level and at later boundaries is $`L`$. The loss bound forces $`L=0`$ when $`m=0`$. For each positive part one can use a nonnegative auxiliary variable bounded below by its affine argument and include that variable in the cumulative coverage budget. This is equivalent to the original inequality, since the auxiliary variable can take the positive-part value. The supply at level $`i`$ is $`\alpha b_i(A_i^{\mathrm{row}}+E_i)`$. Both $`H`$ and $`V`$ are linear in masses and total losses.

On a positive price grid, the fixed-price ratio can be optimized by a Charnes–Cooper transformation. Set $`\lambda=1/H`$ and divide all masses, total losses, total demands, and entrance capacities $`z_j`$ by $`H`$. Replace each original capacity $`p_j`$ by $`\lambda p_j`$, leaving the prices and cutoffs fixed. Impose $`\widetilde H=1`$ and maximize $`\widetilde V`$ in the resulting linear program. Since the scaled greedy mass sums to $`\lambda\sum_j p_j`$, every feasible point satisfies

**(H10)**

```math
\frac{1}{b_1\sum_j p_j}\le \lambda\le\frac{1}{b_B\sum_j p_j}
\qquad(b_B>0).
```

In particular $`\lambda>0`$, and dividing the scaled variables by $`\lambda`$ recovers the original profile, with $`\widetilde V=V/H`$.

If the fixed list contains a zero price, one may instead keep the original capacity constraints and maximize the linear surplus $`V-RH`$ at a trial coefficient $`R`$. A feasible profile with $`H=0`$ has $`V=0`$: all its positive-mass greedy rows have zero price, every label has positive greedy mass at or before its cutoff and therefore has zero cutoff price, and all positive-mass comparison columns then have zero cutoff price and zero loss. Thus, on any branch admitting $`H>0`$, the maximum surplus is positive exactly when $`R`$ is below the branch supremum of $`V/H`$. One can discard branches without a positive denominator. The exchange operations and the two flows preserve the supremum of the original price formula.
