# An arithmetic price grid with a linear accuracy bound

[Main theorem](capacity-directions.md) · [简体中文](additive.zh-CN.md)

Fix $`N\ge2`$, a positive real capacity direction $`p=(p_1,\ldots,p_N)`$, and actual curvatures $`0\le\beta<\alpha<1`$. Put $`q=1-\alpha`$, $`r=1-\beta`$, $`p_{\min}=\min_a p_a`$, $`P=\sum_a p_a`$, and $`U=2+\alpha-\beta`$. Use the fixed-direction price formulation with greedy value $`H`$, effective comparison value $`V`$, and $`R(p)=\sup V/H`$. Its limiting worst ratio is $`\gamma(p)=r/R(p)`$ along every positive integer sequence $`C^{(n)}/n\to p`$. The formula applies to every greedy tie rule and its matching instances can have strict choices. [Directional theorem](prices.md)

Set

**(A1)**

```math
M=\frac{2r+(1+\alpha)q}{q^2 p_{\min}}.
```

The supremum defining $`R(p)`$ is unchanged if one imposes $`H=1`$ and restricts all prices to $`[0,M]`$. For $`\eta>0`$, let $`B=\lceil M/\eta\rceil`$, and use the $`B`$ prices $`\eta,2\eta,\ldots,B\eta`$ in decreasing order. Denote the resulting grid coefficient by $`R^{\rm ar}_\eta(p)`$. Then

**(A2)**

```math
R^{\rm ar}_\eta(p)\le R(p)\le(1+P\eta)R^{\rm ar}_\eta(p),
\qquad
\frac{r}{(1+P\eta)R^{\rm ar}_\eta(p)}
\le\gamma(p)\le\frac{r}{R^{\rm ar}_\eta(p)}.
```

The interval has width at most $`rP\eta/2`$. A predetermined $`O_{p,\alpha,\beta}(1/\varepsilon)`$ price levels therefore suffice for absolute error $`\varepsilon`$.

## 1. Restricting the highest price

The price formulation satisfies $`2\le R(p)\le U`$. A coefficient of two comes from filling a smallest label with unit-price rows, each paired with a comparison action on a different label, and adding the same mass of independent unit-price comparison actions on the first label. Other greedy rows have price zero. For the upper bound, charge each comparison action's deadline price either to its greedy row, if it expires at that row, or to its comparison label. The combined charge is at most $`2H`$, and total loss adds at most $`(\alpha-\beta)H`$ to the effective value. [Price and loss bounds](grid.md)

Choose a feasible profile with $`H=1`$ and $`R_0=V\ge2`$. Use the cumulative budgets to assign the shared coverage to its columns. Put $`T=2/(q p_{\min})`$. Delete the prefix of levels with price above $`T`$, along with comparison columns attached to its rows. Write $`t`$ for the deleted greedy mass, $`x`$ for its greedy value and $`H'=1-x`$ for the retained greedy value. Then $`t\le x/T < p_{\min}`$, so every label retains positive greedy mass and each label deadline remains in the retained part.

For each surviving column, remove from its loss the share it received from the deleted rows. The ordinary and common demand formulas reduce its required share by at least that amount until the requirement reaches zero. Every retained boundary had already received the deleted share. The surviving allocation therefore still pays all demands. Each deleted comparison column has its own row's deadline price, since no label fills in the deleted prefix. Its effective value is at most its deadline price plus its allocated loss. The decreases in surviving comparison value are at most their removed shares. All lost shares use the deleted row budget, at most $`\alpha x`$. Thus the retained effective comparison value satisfies

**(A3)**

```math
V'\ge R_0-(1+\alpha)x.
```

In particular $`V'>0`$. If $`H'=0`$, every retained row of positive mass has price zero, and all surviving comparison deadlines have price zero. The curvature constraint would force their losses and effective values to zero. Thus $`H'>0`$.

For each label $`a`$ restore its deleted mass $`\delta_a`$ as rows with no paired comparison at its last retained occupied level. The existing deadlines remain valid. Every retained row on label $`a`$ costs at least the price of that last level. The total restored greedy cost $`H_{\rm add}`$ obeys

**(A4)**

```math
H_{\rm add}\le H'\sum_a\frac{\delta_a}{p_a-\delta_a}
\le H'\frac{t}{p_{\min}-t}
\le\frac{(1-x)x}{T p_{\min}-x}
\le\frac{x}{T p_{\min}}.
```

The last inequality follows from $`T p_{\min}\ge1`$. Since $`R_0\ge2`$, we have $`R_0/(T p_{\min})\le R_0-1-\alpha`$. Equations (A3) and (A4) give $`V'\ge R_0(H'+H_{\rm add})`$.

Let $`H''=H'+H_{\rm add}`$. The bound $`t\le1/T`$ in (A4) gives $`H'\ge (1-q/2)H''`$. Applying $`V'\le U H''`$ to (A3) yields

**(A5)**

```math
R_0-1-\alpha\le U H''-(1+\alpha)H'
\le [r+(1+\alpha)q/2]H''.
```

Since $`R_0-1-\alpha\ge q`$, rescaling the restored profile to $`H=1`$ gives maximum price at most $`T[r+(1+\alpha)q/2]/q=M`$. The coefficient has weakly increased. Choosing such profiles with $`R_0`$ tending to $`R(p)`$ proves the restriction.

A verified coefficient lower bound $`R_*\ge2`$ can reduce the cap if $`R_*<R(p)`$ or a feasible profile attains $`R_*`$. Write $`d=R_*-1-\alpha`$ and take $`T=R_* /(d p_{\min})`$ in the same argument for $`R_0\ge R_*`$. Equation (A4) gives $`R_0H_{\rm add}\le(R_0-1-\alpha)x`$, and $`H'\ge(1-d/R_*)H''`$. Equation (A5) with $`d/R_*`$ in place of $`q/2`$ gives the cap

**(A6)**

```math
M_*=\frac{1}{p_{\min}}\left(\frac{U}{d}+\frac{r(1+\alpha)}{d^2}\right).
```

In each case the supremum is determined by profiles with $`R_0\ge R_*`$. At $`R_*=2`$ the cap is (A1).

## 2. Arithmetic rounding and certificates

Round all prices up to the next arithmetic grid point, using $`\eta`$ for any price below it. The increase $`\Delta_i`$ at each level is at most $`\eta`$, so the new greedy value is at most $`1+P\eta`$. For each column set $`\widehat\ell_o=(\ell_o-\Delta_{d_o})_+`$. For an ordinary column the new initial quote stays fixed or becomes its rounded deadline price with zero loss. Earlier greedy prices increase weakly. Its cumulative demand therefore decreases weakly, and its effective value increases by $`\Delta_{d_o}-(1-\beta/\alpha)\min(\ell_o,\Delta_{d_o})\ge0`$. For a common column the initial quote decreases weakly when its new loss is positive, because $`r-(1+\beta q/\alpha)\le0`$. If the new loss is zero, its initial quote is $`r\widehat b_{d_o}`$ and needs no share. Its full loss decreases weakly, while the sum of its price and loss increases weakly. All row supply budgets increase weakly.

Combine adjacent levels with equal rounded price and carry each label's deadline to its merged level. Ordinary demands are constant within a merged level. Common columns use the prior requirements at its start and the full requirements for its own columns at its end. The old first and last boundaries support these demands. Within each row type the mean loss preserves value and weakly reduces the summed demands by convexity. Empty levels can be inserted with all cutoffs attached to their own rounded prices. At any such level the demand is bounded by that at the next retained boundary with the same cumulative supply. After the last cutoff all demands are frozen. This verifies feasibility on the fixed arithmetic grid. [Merging levels and keeping label deadlines](cutoffs.md)

For each vector $`D\in\{1,\ldots,B\}^N`$ of allowed deadlines, the linear program uses total loss $`z_o=m_o\ell_o`$, nonnegative variables for the positive parts, and normalization by the positive greedy value. The grid optimum is the maximum of these programs. There are at most $`B^N`$ branches with $`O(N^2 B^2)`$ variables and constraints each. Labels of equal capacity can be permuted into increasing deadline order. If all capacities are equal this gives $`\binom{B+N-1}{N}`$ branches. All cutoff indices are eligible on this grid. The separate geometric grid permits the additional restriction $`\max_a D_a=B`$. [Linear programs and the geometric cutoff count](grid.md)

The rounded profile has coefficient at least $`R_0/(1+P\eta)`$. Restriction to grid profiles gives the other inequality in (A2). As $`R^{\rm ar}_\eta(p)\ge2/(1+P\eta)`$, the difference of the ratio endpoints in (A2) is at most $`rP\eta/2`$. For example, take $`\eta=2\varepsilon/(rP)`$ to obtain the stated accuracy.

Rational $`p,\alpha,\beta,\eta`$ give rational linear programs. A verified rational feasible point certifies a lower bound for the grid coefficient. Verified dual upper bounds on every cutoff program certify the other endpoint. For computable real inputs, one can solve a nearby rational problem and transfer its certified interval using capacity and curvature continuity. This gives arbitrarily small verified errors along any prescribed positive real capacity direction. [Explicit continuity bounds](grid.md)
