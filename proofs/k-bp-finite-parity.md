# Adding one label at fixed equal capacity

**English** · [简体中文](k-bp-finite-parity.zh-CN.md)

Fix a positive integer $`n`$ of slots per label and an integer $`m\ge1`$. Each element may receive at most one label. The objective, greedy rule and actual curvatures are as in the [finite two-label theorem](k-bp-finite-equal.md). Let $`E=\Gamma_{2m,n}`$ and $`O=\Gamma_{2m+1,n}`$ denote the infima of greedy value divided by positive optimum over finite instances and tie rules. Both infima fix the indicated capacities and curvatures.

## Exact criterion

Put $`q=1-\alpha>0`$ and $`r=1-\beta>0`$. Then

```math
\begin{aligned}
E\le q &\quad\Longrightarrow\quad O=E,\\
E>q &\quad\Longrightarrow\quad
q\lt\frac{m+1}{m/E+1/q}\le O\lt E .
\end{aligned}
```

Thus adding the label strictly lowers the guarantee exactly when the even-label guarantee exceeds $`1-\alpha`$. For the transition from two to three labels, the [finite formula for the two-label value](k-bp-finite-equal.md) makes this an explicit test at every capacity. Earlier [equal-capacity results](k-bp-fixed-n-directions/equal.md) give the corresponding criterion in the large-capacity limit in the interior curvature range.

### Removing the last rows

Use the homogeneous form of the [finite deadline program, (S3)–(S5)](k-bp-fixed-n-directions/serial.md). At equal capacity all label orders are admissible. The even list has $`L=mn`$ rows. It has one column of deadline $`i`$ for each $`1\le i\le L`$, and another $`n`$ at each $`jn`$ for $`1\le j\le m`$. The odd list appends $`n`$ rows, with exactly one new column due on each appended row. The coefficient in either program is the maximum of $`V/\sum_i b_i`$, with nonincreasing row prices $`b_i`$ and

```math
V=\sum_o(rx_o+y_o)-\beta\max_o y_o.
```

Here $`x_o,y_o`$ are the two singleton weights of column $`o`$. A preceding row $`i`$ can send at most $`\alpha b_i`$ in total. A column can receive at most $`\alpha x_o`$. At each eligible step its residual singleton sum is at most the row price. An optimal point exists after the prices are normalized to sum to 1. Appending zero rows and columns to an even point gives $`O\le E`$.

For an odd point, let $`H`$ be the sum of the first $`L`$ prices and $`T`$ the sum of the other $`n`$. Set $`P_e=r/E`$. Removing the last rows and their columns gives a feasible even point, and the removed maximum penalty can only improve the value of this restriction. For any appended column of deadline $`i`$, its deadline inequality and its own sharing budget give $`qx_o+y_o\le b_i`$. With $`B=\max(1,r/q)`$ we obtain

```math
V\le P_e H+B T,\qquad T\le H/m .
```

The price inequality follows by comparing the average of the last $`n`$ prices to that of the first $`mn`$. We have $`P_e\ge2-\beta/n>1`$: set the first $`n`$ prices to 1, the rest to zero, and give unit $`y`$ to the $`2n`$ columns due by step $`n`$. If $`E\le q`$ then $`B\le P_e`$, proving equality. If $`E>q`$ then $`B=r/q>P_e`$. Maximizing the right-hand quotient using $`T\le H/m`$ gives $`r/O\le(mP_e+r/q)/(m+1)`$, which is the asserted lower bound on $`O`$.

### A strict improvement

Suppose $`P_e\lt r/q`$. Take an even maximizer. Its last price is positive. Otherwise let $`j`$ be its first zero price, so $`j\ge2`$. All columns with deadline at or after $`j`$ satisfy $`qx_o+y_o\le b_j=0`$ by the step-$`j`$ constraint and the column budget. Since $`q>0`$ these columns and their incident sharing vanish. Row $`j-1`$ therefore sends nothing.

Give one column of deadline $`j`$ a small weight $`x=\varepsilon>0`$ and $`y=0`$. Row $`j-1`$ sends it $`\alpha\varepsilon`$, and set $`b_j=q\varepsilon`$. Taking $`\varepsilon\le b_{j-1}`$ preserves the price order and all earlier comparisons. The value increases by $`r\varepsilon`$ at price cost $`q\varepsilon`$. Homogeneous rescaling restores normalization and strictly improves the ratio, contradicting maximality.

Now append the odd rows and columns to the even maximizer. Its last row formerly had no later column to receive sharing and has positive price. Use it to fund precisely the same perturbation on the first appended column and set the other appended prices to zero. Again the new value per added price is $`r/q>P_e`$. Thus $`r/O>P_e`$, proving strictness.

## Three labels and curvature endpoints

For $`\alpha=1`$ and $`\beta\lt1`$, adding a third label strictly lowers the two-label guarantee at every finite $`n`$. The matching profile for a minimizing index in the [two-label formula](k-bp-finite-equal.md) has last price $`\ell_{p+1}>0`$. Give the first appended column coverage $`\varepsilon`$, shared entirely with the last old row. Its new deadline price is zero. The coefficient gains $`r\varepsilon`$ with no extra price.

At three unit capacities the [interior formula (S9)](k-bp-fixed-n-directions/serial.md) extends to all $`0\le\alpha\le1`$ and $`\beta\lt1`$:

```math
\Gamma_{3,1}
=\min\left\{\frac{r}{1+r},\frac{r(1+q)}{1+2r}\right\}.
```

The deadlines are $`(1,1,2)`$. Scale $`b_1=1`$ and put $`z=\max y_o\le1`$. The first two columns, including the global penalty, contribute at most $`2r+\beta z\le1+r`$. Write $`x,y`$ for the final column. Then $`x+y\le1`$ and $`b_2\ge qx+y`$. The coefficient is at most $`(1+r+rx+y)/(1+qx+y)`$ on this triangle. Its maximum occurs at a vertex. The values are $`1+r`$, $`(1+2r)/(1+q)`$, and $`1+r/2`$. These vertices are feasible by taking unit $`y`$ on each first-step column and sharing $`\alpha x`$ from the first row to the last column. This proves the formula. At $`\beta=1`$ the infimum is zero at all the capacities considered here.

The hypothesis $`q>0`$ matters for higher label counts. At $`(\alpha,\beta)=(1,0)`$ every $`N\ge3`$ with equal positive capacity $`n`$ has exact ratio $`1/3`$. In the serial program set the first $`n`$ prices to 1, the rest to zero. Assign unit $`y`$ to the $`2n`$ columns due by step $`n`$. Choose $`n`$ later columns, each with unit $`x`$ and a unit share from a different one of the first $`n`$ rows. All eligible price bounds hold and the coefficient is 3. The opposite inequality follows from the [general greedy bound](k-bp-greedy.md). Thus, for instance, four and five labels have the same finite guarantee at this curvature pair.
