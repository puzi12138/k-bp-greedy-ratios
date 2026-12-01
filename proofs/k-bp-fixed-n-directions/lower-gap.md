# A uniform gap below the next even-label coefficient

[Main theorem](capacity-directions.md) · [简体中文](lower-gap.zh-CN.md)

Let $`Z_m`$ be the zero-tail coefficient for $`m`$ ordinary stages. Thus $`\gamma_{2m}^{\rm eq}=r/Z_m`$. Fix $`0\le\beta<\alpha<1`$, and let

```math
c_\alpha=\frac{2^{-\alpha}}{I(1)},\qquad
d_m=(r/q-Z_m)_+,\qquad
U_m=\frac{c_\alpha Z_m+d_m Z_{m+1}}{c_\alpha+d_m}.
```

For every positive integer $`n`$ and every greedy tie rule on $`2m+1`$ labels of capacity $`n`$, we have

```math
\frac{h(S)}{h(O)}\ge\frac{r}{U_m}>\frac{r}{Z_{m+1}}.
```

The strict gap survives in the limit. If $`r/q\le Z_m`$, then $`U_m=Z_m`$ and this recovers $`\gamma_{2m+1}^{\rm eq}=\gamma_{2m}^{\rm eq}`$.

## The last stage has only one deadline per row

Use the canonical equal-capacity LP with its finite complementarity discount omitted. It upper bounds $`r h(O)/h(S)`$ for every original greedy path. Split the canonical rows at $`n,2n,\ldots,(m+1)n`$, making $`m+1`$ stages each of $`n`$ rows. The first $`m`$ stages have the usual two groups of comparison columns, one expiring at its own row and one at the last row of its stage. The final stage has only one comparison column per row, expiring at that row.

For stage $`j`$ let $`H_j`$ be the sum of the greedy prices in the stage, let $`V_j`$ be the sum of its stage-start comparison quotes, and let $`D_j`$ be the total within-stage shared coverage allocated to that stage's own columns. Even in the final stage one can use the ordinary two-column upper count by adding $`n`$ zero columns with the deadline at the stage end. The ordinary stage comparison therefore gives parameters $`\theta_j,\lambda_j`$ such that

```math
H_j=\lambda_j J(\theta_j),\qquad
D_j=\alpha\lambda_j I(\theta_j),\qquad V_j\le2\lambda_j.
```

The same input and output constraints as for ordinary stages follow. Indeed, if a column receives incoming coverage $`a`$ from earlier stages and local coverage $`b`$, the curvature bound gives $`x\ge(a+b)/\alpha`$. Its stage-start quote $`v=x+y-a`$ is at least $`q a/\alpha+b/\alpha`$. Its effective comparison value obeys $`r x+y\le v+(1-\beta/\alpha)a-\beta b/\alpha`$. Summing gives the ordinary-stage incoming constraint and the standard effective-value bound, retaining a deficit $`2\lambda_j-V_j`$. The outgoing bound follows from the row budgets after subtracting $`D_j`$.

In the final stage, summing the comparison inequalities at each column's own deadline yields $`V_{m+1}-D_{m+1}\le H_{m+1}`$. Thus its retained deficit satisfies

```math
2\lambda_{m+1}-V_{m+1}
\ge H_{m+1}
\left(\frac{2-\alpha I(\theta_{m+1})}{J(\theta_{m+1})}-1\right).
```

The term in parentheses is at least $`c_\alpha`$. To see this, put $`a(\theta)=(1-\theta)/(2-\theta)`$ and use $`I'=w`$ and $`J'=-\alpha a w`$. The derivative of $`(2-\alpha I)/J`$ has the sign of $`a(2-\alpha I)-J`$. The difference $`J-a(2-\alpha I)`$ is zero at $`\theta=0`$ and has derivative $`-a'(2-\alpha I)>0`$. Its ratio expression thus reaches its minimum at $`\theta=1`$. The identity $`(1+\alpha)I(1)=2-2^{-\alpha}`$ then gives $`c_\alpha`$. The deficit bound holds also for $`H_{m+1}=0`$, where both sides can be taken as zero.

Write $`H=\sum_j H_j>0`$, $`t=H_{m+1}/H`$, and $`X=(r\sum_o x_o+\sum_o y_o)/H`$. Keeping the last-stage deficit in the zero-tail bound with $`m+1`$ ordinary stages gives

```math
X\le Z_{m+1}-c_\alpha t.
```

Deleting the final rows and their columns gives the ordinary $`m`$-stage program of total cost $`H(1-t)`$. Each deleted column has deadline price $`b_{d_o}`$, and the curvature and greedy inequalities there give $`q x_o+y_o\le b_{d_o}`$. Since $`r/q>1`$, its effective value is at most $`(r/q)b_{d_o}`$. There is exactly one such column for each final row. Therefore

```math
X\le Z_m+(r/q-Z_m)t\le Z_m+d_m t.
```

Weight the last two bounds by $`d_m/(c_\alpha+d_m)`$ and $`c_\alpha/(c_\alpha+d_m)`$, respectively. This gives $`X\le U_m`$.

For strictness, $`Z_{m+1}>Z_m`$. Here is a direct verification in the zero-tail recursion. At the root $`R=Z_m`$, the last test $`\max_\theta\{U_R(\theta)+p_{m-1}\alpha Q(\theta)\}`$ is zero. Dividing its bracket by the positive incoming budget leaves maximum zero, so another backward update sets $`p_m\ge 1-\beta/\alpha`$. The new outer test at $`\theta=0`$ is at least $`2+\alpha-\beta-Z_m>0`$. The last inequality follows from the strict fixed-label bound, which also bounds the zero-tail specialization. The unique root of the decreasing test therefore increases. Since $`c_\alpha>0`$ and $`d_m<\infty`$, we conclude $`U_m<Z_{m+1}`$.

## A rational certificate at $`(\alpha,\beta)=(0.9,0.2)`$

For three equal capacities take $`m=1`$. The zero-tail roots can be bounded by $`Z_1<2.402493`$ and $`Z_2<2.683662`$ using the accompanying interval recursion. The derivative signs reduce both angular optimizations to endpoints or to a single bracketed stationary point. The program bounds every rational tenth power root by comparing positive integers. All other interval operations use rational arithmetic.

A simpler certificate uses $`Z_1\le 2403/1000`$, $`Z_2\le671/250`$, and $`c_\alpha>139/200`$. To verify the last inequality, let $`w=2^{-9/10}`$. Then $`w>278/519`$ because $`(278/519)^{10}<2^{-9}`$, and $`c_\alpha=(19/10)w/(2-w)`$. Here $`r/q=8`$. On $`Z_m\le Z_{m+1}<8`$, the expression for $`U_m`$ is nondecreasing in both coefficients and nonincreasing in $`c_\alpha`$. The conservative inputs yield

```math
\gamma_3^{\rm eq}
\ge \frac{5033600}{16692433}
>\frac{603}{2000}=0.3015>0.2981.
```

The interval refinement in the program also certifies $`\gamma_3^{\rm eq}>0.3015920`$. The number $`0.301592056684`$ approximates the analytic lower bound $`r/U_1`$.
