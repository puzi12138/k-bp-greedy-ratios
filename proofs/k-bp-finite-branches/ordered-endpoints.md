# Curvature boundaries for finite deadline programs

**English** · [简体中文](ordered-endpoints.zh-CN.md)

Fix a finite ordinary deadline list with $`D`$ rows and at least one comparison column at every deadline $`1,\ldots,D`$. Write $`m_j`$ for the number of columns at step $`j`$, and $`M(j)=\sum_{i\le j}m_i`$. In particular this covers the canonical deadline list for every number $`N\ge2`$ of equal-capacity labels. For a prescribed unequal integer capacity vector it applies separately to each serial deadline list. The admissibility condition in the serial theorem determines when the maximum over these lists yields a matching instance at the prescribed capacities. [Finite deadline theorem](../k-bp-fixed-n-directions/serial.md)

Use nonincreasing nonnegative row prices $`b_i`$, with $`b_{D+1}=0`$, and put $`u_j=b_j-b_{j+1}`$, $`H=\sum_{i=1}^D b_i`$, $`B=\sum_{j=1}^D m_j b_j`$. The effective comparison value is $`V`$, which includes the factor $`r=1-\beta`$. When the deadline program is sharp, its coefficient $`R=\sup V/H`$ gives the worst-case ratio $`r/R`$ for $`\beta\lt 1`$. The extracted lower bound holds for every tie rule. Strict instances approaching the ratio have the prescribed actual curvatures. [Interior-curvature candidate formula](three-ordered-profiles.md)

## Complementary curvature at least as large as submodular curvature

The first-deadline column can have $`x_o=0`$, $`y_o=b_1`$, so the maximum complementarity singleton in the objective is $`b_1`$. Indeed all columns satisfy $`x_o+y_o\le b_1`$, and the first-deadline column needs no incoming sharing. Replacing this column increases its unpenalized objective by at least $`\beta(b_1-y_o)`$, which pays for any increase of the maximum penalty.

For $`0\le\alpha\le\beta\lt 1`$, the deadline inequality and the column sharing budget give $`r x_o+y_o\le p_o+(\alpha-\beta)x_o\le p_o`$ at deadline price $`p_o`$. Setting all $`x_o=0`$, $`y_o=p_o`$, and all sharing to zero attains the bound. Thus the fixed-price value is $`V=B-\beta b_1`$. Since $`V/H`$ is an average of the following $`D`$ quotients with weights $`ju_j/H`$, the exact coefficient of the deadline list is

**(1)**

```math
R=\max_{1\le j\le D}\frac{M(j)-\beta}{j}.
```

For $`N`$ equal capacities $`n`$, let $`m=\lfloor N/2\rfloor`$. The coefficient is $`2-\beta/(mn)`$. Indeed $`M(j)\le2j`$ for $`j\le mn`$, with equality at $`j=mn`$, while $`M(j)=j+mn`$ for the remaining steps of the odd-label list. The sharp ratio is therefore $`r/(2-\beta/(mn))`$.

## Submodular curvature one

Suppose $`\alpha=1`$ and $`0\le\beta\lt 1`$. At fixed row prices, a column due at price $`p_o`$ can have total singleton value $`p_o+\ell_o`$ with $`x_o=\ell_o`$, $`y_o=p_o`$. For any original feasible column with total singleton at least $`p_o`$, keep its first $`\ell_o=x_o^{\rm old}+y_o^{\rm old}-p_o`$ units of sharing. The old deadline constraint ensures this much sharing is available, and the old column budget ensures $`\ell_o\le x_o^{\rm old}`$. Truncation preserves every earlier quote and the new effective value $`p_o+r\ell_o`$ is at least its original value. A column with total singleton below $`p_o`$ can instead have $`(x_o,y_o)=(0,p_o)`$ and receive no sharing. The first-deadline normalization still gives the maximum penalty $`\beta b_1`$.

Associate to each column the height interval $`[p_o,b_1]`$. The portion of its selected length $`\ell_o`$ above the current quote must be paid before that step. At step $`e`$ the earlier supply is $`\sum_{h\lt e} b_h`$, and among all intervals the available length below $`b_e`$ is $`\sum_{j\gt e}m_j(b_e-b_j)`$. This proves the cut upper bound. Conversely fill the lowest available heights up to the least cut value, then pay for them in descending height order using chronological earlier supplies. Each cut ensures the required length above the current quote has been paid. At a column's deadline this is its entire selected length up to an endpoint of measure zero. Therefore

**(2)**

```math
\begin{gathered}
C_e=\sum_{h\lt e}b_h+\sum_{j\gt e}m_j(b_e-b_j),\\ W=\min_{1\le e\le D}C_e,\qquad V=B-\beta b_1+rW.
\end{gathered}
```

When $`p_o=0`$, the interval $`[0,b_1]`$ can still receive shared coverage. For example, in the three-label list with equal capacity $`n`$, set the first $`n`$ prices to 1 and all later prices to zero. The $`n`$ later columns can receive one unit of coverage each before the zero-price rows. Here $`H=W=n`$. This profile illustrates why the normalization $`H-W=1`$ is unavailable at this boundary.

Normalize $`b_1=1`$. The cut coefficient at step $`e`$, evaluated on the unit step price $`b_i=\mathbf1_{i\le j}`$, is

**(3)**

```math
T_{e;j}=
\begin{cases}
j,\qquad j\lt e,\\ e-1+M(D)-M(j),\qquad j\ge e.
\end{cases}
```

The optimum can be taken at a vertex of the compact set $`\sum_j u_j=1,\ u_j\ge0,\ -1\le w\le T_e\cdot u`$ for all $`e`$. A convex combination has a ratio given by a denominator-weighted average. Since $`r\gt 0`$, an optimum has $`w=W\ge0`$. If the decrease support has size $`m`$, the optimal vertex admits $`m`$ independent tight cut equations on $`(u_J,w)`$ in addition to normalization. A failure of full rank would allow a small feasible perturbation in both directions while retaining the positive support.

On a positive constant-price platform the later cuts strictly increase by the added earlier supply, so only the first step can be tight. When a zero platform is present, every cut there has value $`H`$. Moreover all those cuts have the same coefficient $`j`$ on every coordinate $`j\in J`$ by (3), so their projections agree. Hence there are at most $`m+1`$ possible tight cuts on that support. Choose $`m`$ of them, solve the tight equations with $`\sum_j u_j=1`$, and retain the solutions with positive support and all cuts satisfied. The maximum of the affine functions $`V/H`$ given by these solutions is the exact coefficient. The candidate systems and retained prices are independent of $`\beta`$, and the number of systems is at most

**(4)**

```math
\sum_{m=1}^D\binom Dm(m+1)=(D+2)2^{D-1}-1.
```

For three equal capacities the simpler formula $`R=2+r-\beta/n`$ holds on this boundary. In (2), $`W\le H`$ by the last cut, and $`B-\beta b_1\le (2-\beta/n)H`$ by the bound above on the step-price coefficients of $`B-\beta b_1`$. The two-level endpoint profile just described attains both bounds. At $`\beta=1`$, the sharp ratio is zero for every fixed positive capacity vector under consideration. [Two-element construction](../k-bp-capacity-proportions.md)
