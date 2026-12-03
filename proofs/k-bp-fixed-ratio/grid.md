# A finite price grid with a certified error

[Main results](fixed-ratio.md) · [简体中文](grid.zh-CN.md) · [An exact price variational formula for unequal label-capacity proportions](prices.md)

Fix $0\le\beta<\alpha<1$ and a positive capacity direction $p=(p_1,p_2)$, such as $(1,\rho)$. Keep $q=1-\alpha$, $r=1-\beta$, and the price variational problem from the preceding section. Let $\mathcal R=\mathcal R(p)$ be its supremum of effective comparison value $V$ divided by greedy value $H$, so $\gamma(p)=r/\mathcal R$. Set $U=2+\alpha-\beta$, $p_{\min}=\min_j p_j$, and $P=p_1+p_2$. The exchange guarantee gives $\mathcal R\le U$.

Choose $`0\lt \eta\lt \min\{1,p_{\min}/2\}`$ and define

```math
L=\left\lceil
\frac{\log\!\bigl((r+U)/(q\eta^2)\bigr)}{\log(1+\eta)}
\right\rceil,\qquad
A(\eta)=(1+2\eta/p_{\min})(1+(1+P)\eta).
```

Let $\mathcal R_\eta$ be the maximum when the permissible prices are $\eta,\eta(1+\eta),\ldots,\eta(1+\eta)^L$, with one price allowed to split into two consecutive levels at the first label saturation. At most $2(L+1)$ linear programs determine this maximum. The price grid gives the certified interval

$$
\mathcal R_\eta\le\mathcal R\le A(\eta)\mathcal R_\eta,\qquad
\frac{r}{A(\eta)\mathcal R_\eta}\le\gamma(p)\le\frac{r}{\mathcal R_\eta}.
$$

Its width is at most $r[A(\eta)-1]/2$. Hence absolute error $\varepsilon$ requires $O_{p,\alpha,\beta}(\varepsilon^{-1}\log(1/\varepsilon))$ price levels, chosen in advance. With a budget of $B$ price levels, the resulting truncation error is $O_{p,\alpha,\beta}(\log B/B)$. The estimates also hold for nonrational capacity directions.

## Removing the high-price prefix

The variational value satisfies $\mathcal R\ge2$. Fill the smaller label at price one, give each of its greedy elements an alternative comparison action on the other label, and give the comparison another equally large group of independent actions on the smaller label. All comparison actions have unit price and zero coverage loss. The remaining greedy actions have zero price. This gives $V/H=2$. We may therefore take a feasible price profile of ratio $R_0\ge2$ with $H=1$ and let $R_0$ approach $\mathcal R$.

Use the cumulative budget constraints to assign explicit shared coverage. Within each price level put the greedy actions outside the comparison first. A comparison action outside the greedy assignment has coverage singleton $x_o$, constant complementarity quote $y_o$, and effective value $r x_o+y_o$. A common action at step type $i$ has coverage singleton $x_i$, total allocated loss $\ell_i$, and complementarity gain $g_i$ at selection. Its chosen price is $b_i=x_i-\ell_i+g_i$, its complementarity quote before selection is $r g_i$, and its effective comparison value is $r(b_i+\ell_i)$. The shared coverage budget of a noncommon greedy type is at most $\alpha b_i$ per unit mass.

Let $T\ge 2/p_{\min}$. Delete the initial blocks with $b_i>T$, and delete any comparison action on their elements. Denote the deleted greedy mass by $t$, its value by $H_{\rm hi}$, and the remaining greedy value by $H'=1-H_{\rm hi}$. Since $H=1$, we have $t\le1/T$. The deleted prefix cannot fill either label, so both original last blocks remain.

For each surviving comparison type, subtract from both its coverage singleton and its total assigned loss the shared weight $z$ received from the deleted prefix. Every surviving comparison price is then unchanged along the retained part of the path. The curvature bound holds since $w\le\alpha x$ implies $w-z\le\alpha(x-z)$. For a deleted noncommon comparison action, its effective value is at most its price when its element is assigned plus its received coverage, since both labels still have room at that time. A deleted common action has effective value $r(b_i+\ell_i)\le b_i+\ell_i$. All these received amounts and the losses subtracted from surviving types can be charged to the deleted shared coverage budget at most once. Thus the remaining effective comparison value satisfies

$$
V'\ge R_0-(1+\alpha)H_{\rm hi}\ge R_0 H'.
$$

The second inequality uses $R_0\ge2>1+\alpha$. In particular $H'>0$. If $H'=0$, both labels are open before the first retained block, whose price is zero. All surviving ordinary comparison quotes there would be zero, and all common actions would have zero selection price and zero loss by curvature. This would give $V'=0$ in contradiction to $V'\ge R_0-(1+\alpha)>0$.

For each label $j$, put back its deleted mass $\delta_j$ as an independent modular block just before the last retained block on that label, at the price of that last block. Before the insertion, the new block's price is at most each chosen price. At insertion, its price equals the next chosen price. The original last block still fills the label, because its positive mass was reserved and the original label usage is restored after the insertion. The inserted block needs no shared coverage and supplies none in this witness. The comparison continues to fit the original capacities $p$. Its added greedy cost satisfies

$$
H_{\rm add}\le H'\sum_{j=1}^2\frac{\delta_j}{p_j-\delta_j}
\le \frac{2t}{p_{\min}}H'.
$$

The first inequality uses the fact that each price among the $p_j-\delta_j$ retained units selecting label $j$ is at least the price of its last block.

The resulting explicit data can be returned to the preceding section's loss variables without decreasing the effective comparison value. For an ordinary comparison column with current singleton sum $x+y$ and deadline price $b_d$, set $\ell=(x+y-b_d)_+$ and use the new coverage and complementarity weights $\ell/\alpha$ and $b_d-q\ell/\alpha$. If $x+y\ge b_d$, the singleton sum is unchanged. At each earlier boundary, the shared weight already assigned sufficed to bring the old quote down to the current price. If $x+y<b_d$, the new quote $b_d$ requires no shared weight. The new effective value is at least $r x+y$ for the original $x,y$, by the column curvature bound. For a common column let $\ell=x-F$ be its retained loss, where $F$ is its retained coverage marginal at selection and $b=F+g$ is its chosen price. Replace its coverage singleton by $\ell/\alpha$ and its complementarity selection gain by $b-q\ell/\alpha$. The previous $F$ was at least $q\ell/\alpha$. The new prior quote decreases by $\beta(F-q\ell/\alpha)$, while the chosen price and effective value $r(b+\ell)$ are preserved. The old edges thus witness the cumulative requirements for both types.

The new ratio is at least $R_0/(1+2/(T p_{\min}))$. It also obeys the exchange bound $V'\le U(H'+H_{\rm add})$. Combining the two inequalities for $V'$ gives

$$
R_0\le (1+\alpha)(1-H')+U(1+2t/p_{\min})H',
\qquad H'\ge \frac{q}{r+U}.
$$

Indeed, $R_0-(1+\alpha)\ge q$ and $2U-(1+\alpha)=r+U$. After normalizing the padded greedy value back to one, all prices are therefore at most $(r+U)T/q$. Choosing $T=1/\eta$ places them below the top grid point.

## Rounding and combining the price levels

Round every price upward to the grid, taking $\widehat b_i=\eta$ when $0\le b_i\le\eta$. With $\Delta_i=\widehat b_i-b_i$, each increase is at most $\eta+\eta b_i$. At $H=1$ the total increase is bounded by

$$
\sum_i m_i\Delta_i\le(1+P)\eta.
$$

For every ordinary column choose the new loss $`\widehat\ell_o=(\ell_o-\Delta_{d_o})_+`$. If $`\ell_o\ge\Delta_{d_o}`$, the initial quote $`\widehat b_{d_o}+\widehat\ell_o`$ is unchanged and all earlier greedy prices have risen weakly. If $`\ell_o\lt \Delta_{d_o}`$, its new quote is $`\widehat b_{d_o}`$ and needs no sharing. The new demand at each boundary is weakly smaller. Its effective value increases by

```math
\Delta_{d_o}-(1-\beta/\alpha)\min\{\ell_o,\Delta_{d_o}\}\ge0.
```

For a common column at level $`j`$, take $`\widehat\ell_j=(\ell_j-\Delta_j)_+`$. If $`\ell_j\ge\Delta_j`$, the prior quote changes by $`[r-(1+\beta q/\alpha)]\Delta_j\le0`$. Otherwise the prior quote is $`r\widehat b_j`$ and needs no sharing. The mandatory loss at selection also drops weakly, and its effective value increases by $`r[\Delta_j-\min\{\ell_j,\Delta_j\}]\ge0`$. Both curvature constraints still hold because losses decrease and prices rise. Every noncommon supply budget increases weakly. Rounding therefore preserves feasibility, and the ratio decreases by at most a factor $`1+(1+P)\eta`$.

Combine consecutive blocks with the same rounded price into one level, splitting that level at the first saturation if necessary. Within each level group by greedy label and whether the comparison uses the same element with the same label, an alternate label, or no label. Thus there are at most six greedy types per level. Add masses within a type and use the mass-weighted mean loss. The deadline price of an ordinary column stays the same under this grouping. It is determined by the element's greedy level or an earlier label saturation. Within the level its demand is constant, including across its deadline. Each such demand is a convex function of the loss.

For a common type, the start-of-level demand is its demand before selection and the end-of-level demand is its entire loss. The former is convex and the latter linear in the loss. At the old first block of the level, every common type of this level was still subject to its prior quote or already had its stronger mandatory loss. Thus the grouped start demand is at most the old start demand. At the end of the level all of that level's common columns required their entire losses. The grouped end demand is at most the old end demand, and the level's total noncommon supply stays unchanged. The start budget uses only earlier levels. The end budget includes the noncommon supply of the current level. They suffice because the construction chooses all noncommon actions of the level before the common actions. Earlier saturation within a declared level can only remove candidates before their declared deadlines. It leaves the capacity and past prices valid.

Both effective comparison value and greedy value are unchanged by this grouping. There are at most $L+2$ resulting levels, with at most $6(L+2)$ greedy types and two independent comparison columns. The normalized ratio is at least $R_0/A(\eta)$. Taking the supremum over $R_0$ proves $\mathcal R\le A(\eta)\mathcal R_\eta$. The reverse comparison $\mathcal R_\eta\le\mathcal R$ follows by restriction.

## Linear programs and the error interval

Fix a possible ordering of the price levels and a declared first saturated label and level. Multiplying all prices and losses by a common positive scalar preserves feasibility and the ratio. If the last price is $\eta(1+\eta)^j$, first scale by $(1+\eta)^{-j}$ so the last price is $\eta$. We can then insert any missing higher or intermediate grid levels with zero masses. On such a level each frozen demand is unchanged, and each other demand is at most its value at the next occupied level's start. A zero-mass level adds no supply, so the budgets remain valid. Ending at $\eta$ ensures unoccupied levels do not change the last label's deadline price. We may therefore use the entire grid and enumerate only which label fills first and where to split its saturation price. Put consecutive copies of that price immediately before and after the saturation boundary. Either copy may have zero mass where allowed, which includes a saturation strictly between successive price values. This gives at most $2(L+1)$ linear programs.

For a fixed branch, introduce masses for the six available greedy types at each level and for each independent comparison column. A comparison action sharing its element with a greedy action uses its corresponding greedy mass. Its capacity constraints and deadline are fixed by its label and the branch. For each comparison column introduce the variable $z_o=m_o\ell_o$. The column curvature constraint is $0\le z_o\le(\alpha/q)b_{d_o}m_o$. For an ordinary column, the demand counted at a level's start or end is

$$
\bigl[m_o(b_{d_o}-b_{\min(i,d_o)})+z_o\bigr]_+.
$$

For a common column, the prior demand is the positive part of $m_o(r b_j-b_i)+(1+\beta q/\alpha)z_o$, and the forced or frozen demand is $z_o$. Introduce a nonnegative upper-bound variable for each positive part and constrain it to be at least the corresponding affine expression. Count these variables in the start and end budgets. This linearization is exact because they can always take the smallest admissible values.

To maximize the ratio, divide all mass, loss, and demand variables by $H$ and introduce $\lambda=1/H$. Replace each capacity on the right of a mass constraint by $p_j\lambda$, impose the normalized greedy value one, and maximize the normalized effective comparison value. The constraints imply

$$
\frac1{P b_{\max}}\le\lambda\le\frac1{P b_{\min}},
$$

where $b_{\min}=\eta$ and $b_{\max}=\eta(1+\eta)^L$. In particular $\lambda>0$, and dividing the optimized masses and loss totals by it recovers a profile at the original capacities. The LPs have $O((L+2)^2)$ variables and constraints. The maximum of their exact optimal values is $\mathcal R_\eta$.

Since $\mathcal R_\eta\ge2/A(\eta)$, the displayed interval has width at most $r[A(\eta)-1]/2$. The asymptotic estimates follow from $A(\eta)-1=O_p(\eta)$ and $L=O_{p,\alpha,\beta}(\eta^{-1}\log(1/\eta))$. With rational inputs and rational $\eta$, the grid and LP data are rational, and exact primal and dual values give certified numerical endpoints. A feasible rational primal witness alone gives the upper bound on $\gamma(p)$ from its achieved ratio. The lower bound uses the exact grid maximum or a verified upper bound on that maximum.
