# Label cutoffs and the geometric price grid

[Main theorem](capacity-directions.md) · [简体中文](cutoffs.zh-CN.md)

Let $`p_a\gt 0`$ be the capacity mass on label $`a`$, where $`1\le a\le N`$. Take prices $`b_1\ge\cdots\ge b_B\ge0`$ and a declared cutoff $`D_a\in\{1,\ldots,B\}`$ for each label. A greedy row of type $`(a,k)`$ on level $`i`$ has mass $`m_{iak}\ge0`$ and is allowed if $`i\le D_a`$. Here $`k`$ is the comparison label of the same element, with $`k=0`$ for an element outside the comparison. The row masses on label $`a`$ sum to $`p_a`$. An ordinary comparison column of label $`k`$ has deadline $`d=\min(i,D_k)`$ if attached to a row at level $`i`$, and $`d=D_k`$ if independent. A common column corresponds to a row of type $`(a,a)`$ and has deadline $`i`$ at its own level $`i`$.

For an ordinary column with loss $\ell$, the required shared coverage per unit mass at either boundary of level $h$ is

$$
\bigl(b_d+\ell-b_{\min(h,d)}\bigr)_+.
$$

For a common column selected on level $i$, put $v=r b_i+(1+\beta q/\alpha)\ell$ with $q=1-\alpha$ and $r=1-\beta$. Its demand follows $(v-b_h)_+$ up to the start of level $i$, reaches $\ell$ at the end of level $i$, and is frozen thereafter. The loss bound $0\le\ell\le(\alpha/q)b_d$ ensures the demand is nondecreasing. The cumulative start budget uses supply from strictly earlier levels. The cumulative end budget also includes the current noncommon rows' supply.

## Combining levels of equal price

In a stepwise extraction, take $D_a$ to be the step at which label $a$ fills. An ordinary comparison action on label $k$ can compete at its cutoff step, just before its label fills or its element is taken. Its deadline is the earlier of those two steps, using only the label's saturation step for an independent column. Replacing indices by their price levels takes this earlier index to the earlier of the two levels and preserves the deadline price.

Replace each consecutive group of levels with the same price by one level. For an ordinary column, the demand at each boundary within this group is the same even if its deadline lies in the group. The demand at the new start and end for a common column selected within the group is respectively its prior demand at the first old start and its full loss at the last old end. For a common column selected outside the group, the two demands equal the corresponding old boundary demands. Thus the old first start and old last end certify the new budgets before aggregating columns.

Within each new level, add row masses of each type $(a,k)$. For their comparison columns, use the mass-weighted mean loss. Every ordinary column in a merged type has the same deadline price, since its associated row and comparison label now determine the deadline level. At each boundary the ordinary demand is a positive part of an affine function of the loss. For common columns the prior demand is also the positive part of an affine function of the loss, and the full loss is linear. Convexity therefore bounds the merged demand by the sum of the original demands. The loss bound and the affine comparison scores are preserved by averaging. The total greedy gain and the supply up to each retained boundary are preserved by adding masses.

In the matching construction, process each level with all noncommon rows first and all common blocks afterwards. At the start of the level, every ordinary candidate that can still compete has received the required reduction from earlier levels. This includes an independent candidate of a label that will fill within that level. Its price is at most the level price through its last feasible step. Each unselected common block initially uses its prior quote. It receives the rest of its loss from the same-level supply before its trigger is chosen. Since the trigger and its following block use slots reserved on their own label, this order is feasible for any number of labels ending on the level. A label can fill before other labels on the same level or on a level earlier than its declared cutoff. At every step the actual feasible comparison actions are among those covered by the budgets. Thus every price needs one level, even when several labels fill there.

## Reducing the cutoff choices

Every allowed branch has a last occupied level $\widehat D_a$ for each label, with $\widehat D_a\le D_a$. One may use $\widehat D_a$ as the cutoff. For an ordinary column, let $d'$ be the new deadline and put

$$
\Delta=b_{d'}-b_d\ge0,\qquad \ell'=(\ell-\Delta)_+.
$$

If $\ell\ge\Delta$, the initial quote $b_d+\ell$ is preserved. Since $d'\le d$, the bound against which it is compared at each level increases weakly. If $\ell<\Delta$, the new initial quote is $b_{d'}$ and the new demand is zero. In both cases the loss bound remains valid and the demand does not increase at any level. The ordinary effective comparison increment per unit mass is

```math
\Delta-(1-\beta/\alpha)\min\{\ell,\Delta\}\ge0.
```

The common columns, supplies, and greedy gain are unaffected. The relaxed deadline branches therefore have the same maximum as the branches using the actual last occupied levels.

Consider now a positive geometric grid $b_i=\eta(1+\eta)^{B-i}$. In an assignment with actual last occupied levels, let $j=\max_a\widehat D_a$. Multiply every price and loss by $(1+\eta)^{-(B-j)}$ and move every occupied level and every cutoff forward by $B-j$ indices. The prices remain on the grid, the last occupied price becomes $b_B$, and homogeneity preserves the ratio. The deadline of each independent column moves with its own label's cutoff. Hence its cutoff price is rescaled by the same factor as its loss, even when that column remains feasible through the last greedy step.

The grid can include empty levels. Before a subsequent occupied level, every current demand is at most its demand at the start of that occupied level, and the accumulated supply is the same. After the last occupied level, all deadlines have passed and all demands are frozen. Thus empty levels preserve feasibility when the cutoffs are carried along with the occupied levels. To compute the grid optimum, it suffices to enumerate

```math
D\in\{1,\ldots,B\}^N,\qquad \max_a D_a=B.
```

There are $B^N-(B-1)^N\le N B^{N-1}$ branches. For fixed $D$, the row and comparison capacities and the positive-part budgets are linear after using the loss totals $z_o=m_o\ell_o$. Dividing mass and loss totals by the greedy gain and introducing its positive reciprocal gives a linear objective and linear constraints. There are $O(N^2B^2)$ variables and constraints per branch, since each pair of a column and a level contributes at most two positive parts. The grid optimum is the maximum of these linear programs. Labels of equal capacity can be permuted to put their cutoffs in increasing order. For equal capacities on all $N$ labels, this leaves $\binom{B+N-2}{N-1}$ branches.
