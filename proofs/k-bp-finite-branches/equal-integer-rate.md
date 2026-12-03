# An explicit convergence bound from finite equal capacities

**English** · [简体中文](equal-integer-rate.zh-CN.md)

Fix $`N\ge2`$ labels and actual curvatures $`0\le\beta\lt \alpha\lt 1`$. The normalized monotone objective $`f+g`$ has decreasing $`f`$-marginals and increasing $`g`$-marginals on compatible assignments. Each element may receive at most one label. Greedy selects a feasible action of largest current marginal gain. Write $`\Gamma_{N,n}`$ for the infimum of greedy value divided by positive optimum at capacity $`n`$ per label, over all finite instances and all tie choices. Let $`\gamma_N^{\rm eq}`$ denote the limiting ratio along equal capacities. Put

```math
q=1-\alpha,\qquad r=1-\beta,\qquad
k=\lfloor N/2\rfloor,\qquad
s=\left\lceil\frac{(2+\beta)(1+\alpha)}q\right\rceil.
```

For every integer $`n\gt s`$, the exact ratio at that capacity brackets the limit with relative error at most $`s/n`$ measured against $`\Gamma_{N,n}`$.

**(1)**

```math
\boxed{(1-s/n)\Gamma_{N,n}\ \le\ \gamma_N^{\rm eq}\ \le\ \Gamma_{N,n}.}
```

The interval width is at most $`rs/[n(2-\beta/(kn))]`$, and hence at most $`rs/[n(2-\beta)]`$. The error constant can therefore be chosen independently of $`N`$. In particular, the finite ordered-cut formula gives both endpoints of (1) by evaluating the ratio at a single prescribed integer capacity. [Finite ordered-cut formula](three-ordered-profiles.md)

## The band-end bound

Use $`n`$ bands of rows in each of $`\lceil N/2\rceil`$ stages, with a nonincreasing nonnegative price $`b_i`$ on each band. Every band $`i`$ has a comparison group of size $`c_o=1`$ due at $`d_o=i`$. At the end of each of the first $`k`$ stages there is an additional group of size $`c_o=n`$. Let $`X_o,Y_o`$ be the two singleton sums for group $`o`$, and let $`w_{io}`$ be the shared coverage from row $`i`$ to that group. These variables are nonnegative. The band-end program maximizes $`V=\sum_o(rX_o+Y_o)`$ subject to

**(2)**

```math
\begin{gathered}
\sum_i b_i=1,\qquad
w_{io}=0\quad(i\gt d_o),\qquad
\sum_o w_{io}\le\alpha b_i,\qquad
\sum_i w_{io}\le\alpha X_o,\\ X_o+Y_o-\sum_{t\le i}w_{to}\le c_o b_i\qquad(i\le d_o).
\end{gathered}
```

The time-grid theorem shows that $`R=\max V`$ satisfies $`R\ge r/\gamma_N^{\rm eq}`$. The maximum exists because row prices, shares, and singleton sums are bounded by (2). Setting all first-stage row prices to $`1/n`$, giving its $`2n`$ comparison actions complementarity singleton $`1/n`$, and setting all other weights to zero gives $`R\ge2`$. [Time-grid theorem](../k-bp-fixed-n-directions/time.md)

## Moving the payments to the starts of the bands

Take a maximizer in (2). Delete its first $`s`$ rows and the size-one groups due there. Let $`H_0`$ be the sum of the deleted prices and $`H_1=1-H_0`$. Remove all incoming shares from those rows to surviving groups. For each surviving group, subtract the removed amount $`u_o`$ from $`X_o`$, keeping every later residual quote unchanged. This preserves nonnegativity because $`u_o\le\alpha X_o`$, and preserves the column budget because $`\alpha X_o-u_o\le\alpha(X_o-u_o)`$.

Every deleted group contributes at most its deadline price plus its incoming shares, by (2) and $`r\le1`$. A surviving group loses at most the shares it received from the deleted rows. The two charges use disjoint shares and their sum is at most $`\alpha H_0`$. The surviving value $`V_1`$ satisfies

**(3)**

```math
V_1\ge R-(1+\alpha)H_0=R H_1+(R-1-\alpha)H_0.
```

We have $`H_1\gt 0`$. If $`H_1=0`$, all surviving prices and row supplies vanish. Their band-end quote constraints then force every surviving singleton to vanish, in contradiction with (3) and $`R\ge2\gt 1+\alpha`$.

Move the $`n-s`$ remaining first-stage rows to the front and add $`s`$ rows at the end of that stage, all at its original last price $`b_n`$. Give the new size-one groups zero weights and put the size-$`n`$ group due at the end of this stage at its restored deadline. That group and all groups due later already meet the bound at $`b_n`$ at the last original band's end, so they also meet it throughout the added rows. The added cost is at most $`sH_1/(n-s)`$ because the $`n-s`$ retained first-stage prices are all at least $`b_n`$.

Write $`a_i`$ for the resulting prices, where $`a_1=b_{s+1}`$. Set the new first price to $`c=(1+\alpha)a_1`$ and each subsequent price to the preceding band's $`a_{i-1}`$. The first band-end comparison and its supply bound $`\alpha a_1`$ imply $`X_o+Y_o\le c_o c`$ for every group, since $`c_o\ge1`$. For every later band before or at the group's deadline, its quote at the start is already bounded at the preceding band's end. Delete the edges from each group's new deadline row to that group and keep the adjusted singletons. Those edges occur in none of its band-start comparisons. The row and column budgets still hold, and all remaining shares come from strictly earlier rows than their target deadlines. In particular, the original final first-stage row may now send to the size-$`n`$ group that expires at the restored stage end.

Let $`H'`$ be the new total price and $`A=n/(n-s)`$. The price shifts add $`c-a_D\le c`$, where $`D=\lceil N/2\rceil n`$. Monotonicity of the original prices also gives $`H_0\ge s a_1`$. Thus

**(4)**

```math
H'\le A H_1+c,\qquad H_0\ge s a_1.
```

## Realization at the prescribed integer capacity

Use one actual greedy action per row. Replace every size-$`n`$ group by $`n`$ comparison columns with equal shares of its weights and incoming coverage. The result is a feasible equal-capacity deadline table with exactly the prescribed capacity $`n`$ on each label. The first-step constraint bounds every comparison action's complementarity singleton by $`c`$. With $`z`$ the maximum such singleton, the effective comparison value in the finite deadline theorem is therefore at least $`V_1-\beta c`$. Its realization supplies strictly greedy instances approaching this table's guarantee at the exact integer capacities and actual curvatures. [Finite deadline theorem (E1)–(E2)](../k-bp-fixed-n-directions/equal.md)

On $`R\ge2`$, the increasing function $`(R-1-\alpha)/(R+\beta)`$ is at least $`q/(2+\beta)`$. The definition of $`s`$ and (4) give $`(R-1-\alpha)H_0\ge(R+\beta)c`$. Combined with (3) and $`A\ge1`$, this yields

**(5)**

```math
V_1-\beta c\ge R H_1+R c\ge R H'/A.
```

It follows that $`r/\Gamma_{N,n}\ge R/A`$, while $`R\ge r/\gamma_N^{\rm eq}`$. This proves the first inequality in (1). For the other inequality, the integer-ray theorem gives $`\gamma_N^{\rm eq}=\inf_{\ell\ge1}\Gamma_{N,\ell}`$. [Capacity-direction limit, §3](../k-bp-capacity-proportions.md#3-convergence-for-fixed-capacity-proportions)

Finally, give price one to the first $`k`$ stages and zero to every remaining row of the finite table. Give all $`2kn`$ comparison columns due in those first $`k`$ stages unit complementarity singleton, with every other weight zero. The finite effective comparison value is $`2kn-\beta`$ and the total greedy price is $`kn`$. Hence $`\Gamma_{N,n}\le r/(2-\beta/(kn))`$, giving the stated width.
