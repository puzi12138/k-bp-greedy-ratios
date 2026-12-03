# Realizing a price profile at fixed integer capacities

[Main theorem](capacity-directions.md) · [简体中文](realization.zh-CN.md)

Fix $`N\ge2`$, a direction $`p\in(0,\infty)^N`$, and actual curvatures $`0\le\beta<\alpha<1`$. Write $`q=1-\alpha`$ and $`r=1-\beta`$. Consider any feasible finite price profile with prices $`b_1\ge\cdots\ge b_B\ge0`$ and greedy value $`H>0`$. At level $`i`$, each block groups the rows of one greedy label and one comparison label, where comparison label $`0`$ indicates an element outside the comparison assignment. A common block uses the same action in both assignments. All other greedy blocks are noncommon. Each label $`j`$ has total greedy mass $`p_j`$, and all its blocks have level at most its declared cutoff $`D_j`$. Comparison masses on that label sum to at most $`p_j`$.

For a comparison column $`o`$ of mass $`m_o`$, let $`d_o`$ be the minimum of its greedy element's level and its comparison label's cutoff, or the label cutoff alone on an independent element. For a common column, $`d_o`$ is its own block's level. The total loss per unit mass is $`\ell_o\in[0,\alpha b_{d_o}/q]`$. Its cumulative demand per unit mass at the start and end of each level is $`U_o^-(i)`$ and $`U_o^+(i)`$. For an ordinary column both are $`(b_{d_o}+\ell_o-b_{\min(i,d_o)})_+`$. For a common column, set $`v_o=r b_{d_o}+(1+\beta q/\alpha)\ell_o`$. The demand starts at $`(v_o-b_i)_+`$ up to and including level $`d_o`$. It reaches $`\ell_o`$ at the end of level $`d_o`$ and freezes at that value. Let $`s_i`$ be $`\alpha b_i`$ times the noncommon mass of level $`i`$. Feasibility includes the two cumulative budgets

**(R1)**

```math
\sum_o m_o U_o^-(i)\le\sum_{k\lt i}s_k,\qquad
\sum_o m_o U_o^+(i)\le\sum_{k\le i}s_k.
```

We construct finite instances with capacity $`C(n)=(\lfloor np_1\rfloor,\ldots,\lfloor np_N\rfloor)`$ for every sufficiently large integer $`n`$. Their scheduled greedy assignment $`S_n`$ and a feasible comparison $`O_n`$ satisfy

**(R2)**

```math
h(S_n)=H+O(n^{-1}),\qquad
r h(O_n)=V+O(n^{-1}),\qquad
V=\sum_{o\ {\rm ordinary}}m_o\bigl[b_{d_o}+(1-\beta/\alpha)\ell_o\bigr]
+r\sum_{o\ {\rm common}}m_o(b_{d_o}+\ell_o).
```

Every scheduled action is the unique feasible maximizer at its step. The constants in the errors may depend on the fixed profile.

## Scheduling shared coverage

Each column's cumulative demand is nondecreasing, because $`U_o^+(i-1)\le U_o^-(i)\le U_o^+(i)`$. In particular, for a common column $`v_o-b_{d_o}\le\ell_o`$ follows from its curvature budget. Process levels in increasing order. Before level $`i`$, use any unused supply from noncommon blocks at earlier levels to raise each allocated column total to $`m_oU_o^-(i)`$. The first inequality in (R1) guarantees sufficient supply. Within level $`i`$, put all noncommon blocks before the common blocks. Use the new supply and any remaining earlier supply to raise each total to $`m_oU_o^+(i)`$. This second pass increases only the totals of common columns whose cutoff is $`i`$. The second inequality in (R1) guarantees sufficient supply.

This yields nonnegative weights $`w_{eo}`$ from each noncommon block $`e`$ of level $`i(e)`$ to each column $`o`$. If $`m_e`$ is the mass of block $`e`$, these weights satisfy

**(R3)**

```math
\sum_o w_{eo}\le \alpha b_{i(e)}m_e,\qquad
\sum_e w_{eo}=m_o\ell_o.
```

Each allocation is supplied as soon as its source is selected. A source for an ordinary column lies strictly before its cutoff level, where the entire demand is already required at the start. A source for a common column can also lie in its cutoff level, among the noncommon blocks scheduled before it. Thus every source precedes the intended use of its resource. The source and target always use distinct elements. For an ordinary column on a greedy element this follows because its cutoff is at most the level of that element. For a common column it follows from the separation of common and noncommon blocks.

## Integer elements and objective

Reserve one slot on label $`j`$ for every trigger of a common block on that label. Each positive greedy block $`e`$ receives $`M_e=nm_e+O(1)`$ main elements, with at most one block on each label absorbing the bounded rounding error. Since every $`p_j>0`$, each label has a positive block and each positive block has at least one element for large $`n`$. Main elements and triggers then use exactly $`\lfloor np_j\rfloor`$ slots on label $`j`$. The columns on greedy elements use their block's main elements, with the indicated comparison label. An independent comparison column receives its own $`K_o=nm_o+O(1)`$ elements. Thus every column $`o`$ has $`K_o=nm_o+O(1)`$ elements, and different columns use disjoint elements. Each trigger uses a separate element, with its designated action on the label of its block.

For each allocated weight $`w_{eo}`$, put one coverage resource on each pair consisting of a source action in block $`e`$ and a comparison action in column $`o`$. Every pair has its own resource of weight $`w_{eo}/(n m_o M_e)`$, with those two actions as its holders. A comparison action therefore receives exactly $`w_{eo}/(n m_o)`$ from block $`e`$. Put $`x_o=\ell_o/\alpha`$ and add private coverage of weight $`q\ell_o/(\alpha n)`$ to each comparison action. Its coverage singleton is $`x_o/n`$, of which it can lose at most $`\ell_o/n`$. All of that loss has occurred by the scheduled selection of a common action.

All the source clones of a noncommon block $`e`$ have the same total shared coverage $`t_e`$. The rounded counts and (R3) give

**(R4)**

```math
t_e=\sum_o\frac{K_o w_{eo}}{n m_o M_e}
=\frac{\sum_o w_{eo}}{n m_e}+O(n^{-2})
\le \frac{\alpha b_{i(e)}}{n}+O(n^{-2}).
```

Give each source clone enough private coverage to make its singleton $`A_e=\max\{b_{i(e)}/n,t_e/\alpha\}`$. The private weight is nonnegative, its possible loss is at most $`\alpha A_e`$, and $`0\le A_e-b_{i(e)}/n\le K/n^2`$ for some constant $`K`$ independent of $`n`$ and $`e`$. In particular, the per-action correction is the same throughout a block. Before a source action is chosen along the schedule, its shared resources are uncovered. Their other holders are ordinary comparison actions, which the schedule never selects, or common actions in later blocks.

For an ordinary column, set $`y_o=b_{d_o}-q\ell_o/\alpha\ge0`$. Give each of its comparison actions weight $`y_o/n`$, and write $`v_a`$ for this weight on action $`a`$, with $`v_a=0`$ elsewhere. Use the following contribution to $`g`$, with the maximum on the empty set interpreted as zero:

**(R5)**

```math
G_{\rm ord}(S)=
\frac{\sum_{a\in S}v_a-\beta\max_{a\in S}v_a}{r}.
```

Its marginal on an action of weight $`v`$ against maximum weight $`M`$ is $`[v-\beta(v-M)_+]/r`$. This marginal is nondecreasing in $`M`$ and belongs to $`[v,v/r]`$. Throughout the scheduled trajectory no ordinary comparison action has been selected, so its marginal from (R5) is exactly $`y_o/n`$. Its initial total quote is $`(b_{d_o}+\ell_o)/n`$.

For each common block of column $`o`$ at level $`i=d_o`$, define $`F_o=q\ell_o/\alpha`$ and $`g_o^*=b_i-F_o\ge0`$. In this block let $`u`$ count chosen main actions and $`t\in\{0,1\}`$ indicate selection of its trigger. Give the block a separate contribution to $`g`$:

**(R6)**

```math
G_o(u,t)=
\frac{g_o^* u+(b_i+\beta g_o^*)t-\beta g_o^*\mathbf 1_{\{u+t>0\}}}{n}.
```

The marginals are nondecreasing, since the only deduction is the first activation. A main action has singleton $`r g_o^*/n`$ and largest marginal $`g_o^*/n`$. The trigger has singleton $`b_i/n`$ and largest marginal at most $`(b_i+\beta g_o^*)/n`$. Since $`g_o^*\le b_i`$ and $`r(1+\beta)\le1`$, its singleton is at least $`r`$ times that largest marginal. Before its trigger or any action of its block has been selected, a common action has initial quote $`(x_o+r g_o^*)/n=v_o/n`$ less its covered weight. After the trigger, and after all supplying blocks have been selected, its total marginal is $`(F_o+g_o^*)/n=b_i/n`$.

Take $`f`$ to be the weighted coverage just described and take $`g=G_{\rm ord}+\sum_o G_o`$, with the sum over common columns. All remaining action weights are zero. These functions are normalized and monotone on legal assignments. Coverage gives diminishing $`f`$ marginals, (R5) and (R6) give increasing $`g`$ marginals, and each curvature bound holds on the full legal domain, including backgrounds exceeding the capacities.

## Strict greedy choices and capacity cutoffs

Schedule the levels in order, with all noncommon blocks before the common blocks in a level. In a common block put the trigger immediately before its main actions. At each step, the unused capacity of a label equals the number of its remaining scheduled actions. This gives feasibility for every scheduled action, including the trigger and all main actions of a block on a label about to fill. A label physically fills no later than its declared cutoff level, because none of its rows or triggers lies after that level.

An ordinary action still available in level $`i`$ must satisfy $`i\le d_o`$. If its element is scheduled on another label, selection of that element removes it. Exhausting its comparison label also removes it. At the start of level $`i`$ the shared coverage already delivered satisfies $`U_o^-(i)`$, so every such candidate has unperturbed marginal at most $`b_i/n`$, including at its last feasible step. An untriggered common action has the same bound from its start-of-level demand, whether its block is scheduled in the current level or later. Before a trigger is selected its unperturbed marginal is the price of its own level divided by $`n`$. Every future noncommon row has marginal at most the price of its own level divided by $`n`$ plus $`K/n^2`$. Physical saturation at different steps in a single price level only removes candidates. After a trigger is selected, it activates only the remaining main actions of the current block.

Order all the finitely many blocks as prescribed and number them $`e=1,\ldots,J`$. Give every scheduled action in block $`e`$ an extra modular $`f`$ singleton equal to

**(R7)**

```math
\frac{(J-e)(K+2)}{n^2}+\delta_a,\qquad
0\lt \delta_a\le\frac1{n^2},
```

where $`\delta_a`$ decreases strictly in the scheduled order within the block. This gives the trigger priority within its own block. A scheduled action has unperturbed marginal at least $`b_i/n`$. A later block has price at most $`b_i/n`$ and its source correction is at most $`K/n^2`$. The block difference in (R7) more than offsets the correction and the possible difference in $`\delta_a`$. Noncommon actions within a block have identical unperturbed marginals along the schedule. At the selection of a trigger, its untriggered main actions have unperturbed marginal at most that of the trigger. When the trigger has been selected, those actions have identical unperturbed marginal. Thus (R7) gives strict comparisons within a block as well. Ordinary actions carry no bonus, and the positive $`\delta_a`$ beats them even when an ordinary price equals the scheduled price. These inequalities inductively yield the exact schedule under greedy, at zero-price levels as well. The modular addition preserves the curvature bound for $`f`$.

Finally add two fresh elements, each with a designated action on one of the existing labels, and take these labels distinct. Give the two actions private $`f`$ coverage $`q`$ each and shared coverage $`\alpha`$. Give each $`g`$ singleton one and their conjunction an additional $`\beta/r`$. Scale this independent component by a positive factor small enough that every witness marginal is below the least $`\delta_a`$ in (R7). Neither action is selected by greedy. In the legal background containing the other witness, the $`f`$ marginal is $`q`$ times its singleton and the $`g`$ marginal is $`1/r`$ times its singleton. The actual curvatures are therefore $`\alpha`$ and $`\beta`$. When $`\beta=0`$, the construction has modular $`g`$ with a positive singleton and the attained $`g`$ curvature is zero.

## Values and asymptotic matching

The main actions contribute $`H+O(n^{-1})`$ to the greedy value, by their rounded counts and (R4). The finitely many triggers contribute $`O(n^{-1})`$, and the total of the modular bonuses is $`O(n^{-1})`$. Let $`O_n^\sharp`$ take all comparison actions and no triggers. It is a legal assignment. Its coverage sums the comparison singletons, since each shared resource has at most one comparison holder. Its contribution from (R5) is $`\sum_{o\ {\rm ordinary}}K_o y_o/(rn)`$ up to a single deduction of size $`O(n^{-1})`$. Its contribution from (R6) is $`\sum_{o\ {\rm common}} K_o g_o^*/n`$ up to one deduction of size $`O(n^{-1})`$ per block. The identities $`r x_o+y_o=b_{d_o}+(1-\beta/\alpha)\ell_o`$ for ordinary columns and $`x_o+g_o^*=b_{d_o}+\ell_o`$ for common columns therefore give $`r h(O_n^\sharp)=V+O(n^{-1})`$.

If $`O_n^\sharp`$ exceeds any label capacity, delete its excess actions on that label. The number of deletions is bounded independently of $`n`$, since the comparison masses respect $`p`$. All such actions have singleton $`O(n^{-1})`$ in both components and every marginal is $`O(n^{-1})`$ by the curvature bounds. The resulting feasible $`O_n`$ still satisfies (R2). For $`V>0`$, the optimum is at least $`h(O_n)`$, so the limiting upper bound on the greedy ratio for this family is $`rH/V`$. Taking profiles approaching the variational supremum gives the matching bound at the prescribed direction and with strict greedy choices.

The construction also works along any positive integer capacities $`C^{(n)}`$ with $`C^{(n)}/n\to p`$. Scale the target main counts on label $`j`$ by $`C^{(n)}_j/(np_j)`$ before rounding and reserving trigger slots. The resulting row and column counts are $`nm+o(n)`$ for a block or column of mass $`m`$. In (R4) the per-clone correction becomes $`o(n^{-1})`$. Let $`E_n`$ be its maximum over all blocks and use the gap $`E_n+2/n^2`$ between block bonuses in (R7). The bonuses still give strict greedy choices and sum to $`o(1)`$. Comparison trimming removes $`o(n)`$ actions of marginal $`O(n^{-1})`$. Thus both errors in (R2) are $`o(1)`$ along the given sequence.
