# When two price levels give the sharp greedy ratio for three equal label capacities

**English** · [简体中文](k-bp-three-two-level.zh-CN.md)

There are three labels with $`n`$ slots each. Each element receives at most one label. At every step greedy chooses a feasible action of largest marginal gain for the normalized monotone objective $`h=f+g`$. Along compatible extensions the marginals of $`f`$ decrease and those of $`g`$ increase. Their actual curvatures $`\alpha,\beta`$ are measured on the full assignment domain. Write $`\Gamma_{3,n}`$ for the infimum of greedy value divided by positive optimum over finite instances and tie choices with these capacities and curvatures. First assume

```math
0\le\beta\lt \alpha\lt 1,\qquad q=1-\alpha,\quad r=1-\beta,\quad \mu=1-\beta/\alpha .
```

## The criterion

For $`n\ge2`$ put

```math
R=\frac{2+r-\beta/n}{1+q},\qquad B_0=1+\frac{R-1}{\mu},\qquad t_0=\max\{qB_0,\,1-B_0/n,\,0\}.
```

Define

```math
P(t)=(n-1)[R-1-\mu\alpha+\mu(1+\alpha)t]+n(\mu t-1).
```

Then

**(1)**

```math
\Gamma_{3,n}=\frac rR \quad\Longleftrightarrow\quad t_0\le1\ \land\ P(t_0)\le0 .
```

When the test fails, $`\Gamma_{3,n}\lt r/R`$. When it holds, every tie rule satisfies the bound, and instances with strict greedy choices approach it at the given capacities and actual curvatures. For $`n=1`$ the coefficient $`r/\Gamma_{3,1}`$ is $`\max\{2-\beta,(2+r-\beta)/(1+q)\}`$. [Three unit capacities](k-bp-finite-parity.md)

The projection of the equality region onto the $`\alpha`$-axis is precisely $`[n/(n+1),1)`$. A unique $`\beta`$ works at its left endpoint. At every larger $`\alpha\lt 1`$ an interval of positive length works. In particular, for each finite $`n\ge2`$, (1) holds on the open set

**(2)**

```math
0\lt 1-\beta\lt \frac1{4n},\qquad 0\lt 1-\alpha\lt \frac{1-\beta}{4}.
```

There the third label strictly lowers the guarantee obtained with two labels of the same capacity. Another example occurs at $`n=2,\alpha=9/10,\beta=1/5`$, where $`\Gamma_{3,2}=44/135`$. For every fixed $`0\le\beta\lt \alpha\lt 1`$, the equal-capacity limit satisfies

**(3)**

```math
\gamma_3(1,1,1)\lt \frac{r(1+q)}{2+r}.
```

## 1. Eliminating shared weights at fixed prices

The integer-capacity deadline theorem gives $`D=2n`$ nonincreasing, nonnegative row prices $`b_i`$, one comparison column due at each step and $`n`$ further columns due at step $`n`$. Let $`d_o`$ and $`p_o=b_{d_o}`$ be the deadline and price of column $`o`$. Write $`H=\sum_i b_i`$ and $`B=\sum_o p_o=H+nb_n`$. All label orders have the same admissible list. In its realization the first stage uses label 1 with comparison actions on the same elements using label 2. The extra columns use distinct elements on label 1. The second stage uses label 2 and its comparison actions use label 3. The theorem accounts for common actions in the lower bound and gives matching instances with strict greedy choices. [Finite deadline theorem, (S3)–(S8)](k-bp-fixed-n-directions/serial.md)

The theorem identifies $`r/\Gamma_{3,n}`$ with $`\sup_{b:H\gt 0} V(b)/H`$. Row $`h`$ can supply at most $`\alpha b_h`$. Column $`o`$ has initial singleton weights $`x_o,y_o`$, may receive at most $`\alpha x_o`$, and must have residual price at most $`b_j`$ at each step $`j\le d_o`$. Only sharing supplied strictly before a step lowers its residual price there. We claim the optimum at fixed $`b`$ is

```math
V(b)=B-\beta b_1+\mu W(b).
```

**(4)**

```math
W(b)=\min_{1\le e\le D}\left\{\alpha\sum_{h\lt e}b_h+
      \sum_o\min\!\left((b_e-p_o)_+,\,\frac{\alpha}{q}p_o\right)\right\}.
```

This elimination works for any ordinary deadline list having a column due at the first step. In a cut at $`e`$, only columns with $`d_o\gt e`$ can contribute to the second term. For them $`b_e-p_o\ge0`$. Each cut, and hence its minimum, is concave and piecewise linear on the price cone.

**Normalizing the columns.** A first-step column has no incoming sharing. Replace it by $`(x,y)=(0,b_1)`$. Its increase $`b_1-rx-y`$ before the maximum penalty is at least $`\beta(b_1-y)`$, which covers the possible increase of that penalty. Hence the maximum $`y`$ can be fixed at $`b_1`$. For every other column let $`s=x+y\le b_1`$. If $`s\lt p_o`$, replace it by $`(0,p_o)`$ and discard its sharing. Otherwise keep the earliest $`l=s-p_o`$ units of its incoming sharing. At every competing step $`j`$, the amount needed is $`(s-b_j)_+\le l`$, so truncation at $`l`$ preserves the price inequalities. Set $`x=l/\alpha`$ and $`y=p_o-ql/\alpha`$. The original column budget implies $`l/\alpha`$ is at most the original $`x`$, so the new $`y`$ is nonnegative. The initial price stays $`s`$ and the objective before penalty becomes $`p_o+\mu l`$, at least its old value.

**The cut bounds are attainable.** Associate to column $`o`$ the interval $`[p_o,p_o/q]`$. Its selected length $`l`$ starts at the bottom. By the beginning of step $`e`$, each selected unit above height $`b_e`$ must already have been paid. Columns with deadlines at or before $`e`$ have their entire selected length at or above that height. Thus total length is at most the sum of earlier supplies and the total available interval length below $`b_e`$, exactly the cut in (4).

Conversely take the lowest $`L`$ units of height across the disjoint union of intervals, with $`L`$ the least cut. This selects an initial segment in each column. The first cut keeps the selected heights at most $`b_1`$. At step $`e`$ the length selected above $`b_e`$ is the positive part of $`L`$ minus the total interval capacity below $`b_e`$. Every cut bounds this length by the cumulative supply before $`e`$. Pay for the selected lengths in descending height order, using row supplies in chronological order. By every step all required heights have been paid. In particular, every column is fully paid before its deadline. This realizes $`L`$ and proves (4).

## 2. The two active cuts

Normalize $`b_1=1`$. Give the first $`n`$ rows price 1 and the last $`n`$ price $`q`$. Then $`H=n(1+q)`$, $`B=n(2+q)`$, and $`W=n\alpha`$. Exactly two cuts are active, $`e=1`$ and $`e=n+1`$. The cut excess in the rest of the first stage is $`\alpha(e-1)\gt 0`$, and in the rest of the second stage it is $`\alpha q(e-n-1)\gt 0`$. For a realizing table, each early row sends $`\alpha`$ to a distinct late column of coverage singleton 1. Each of the $`2n`$ early columns has complementarity singleton 1. Each late row has private coverage $`q`$. This achieves $`V/H=R`$.

Write the perturbed prices as $`1-\varepsilon a_i`$ and $`q+\varepsilon c_i`$ in the respective stages. The full tangent cone is

```math
0=a_1\le\cdots\le a_n,\qquad c_1\ge\cdots\ge c_n .
```

Every such direction is feasible for sufficiently small positive $`\varepsilon`$. Put $`A=\sum_i a_i,\ C=\sum_i c_i,\ C_-=\sum_i\min(c_i,0)`$. The derivatives of the two active cuts are

**(5)**

```math
L_1=A+n a_n-C+C_-/q,\qquad L_2=-\alpha A+n c_1-C.
```

In the first cut a late column contributes $`\min(-c_i,\alpha c_i/q)=-c_i+\min(c_i,0)/q`$. The second cut uses the first late price and counts only early supplies. With $`F=V-RH`$, the base point has $`F=0`$ and its directional derivative is

**(6)**

```math
F'=(R-1)A-n a_n-(R-1)C+\mu\min(L_1,L_2).
```

Concavity gives global optimality if all these derivatives are nonpositive. A strictly positive derivative gives a strict improvement with the same integer capacities by a sufficiently small perturbation and the realization theorem.

## 3. Testing all directions with one weight

Let $`g_1,g_2`$ be the two versions of (6) using $`L_1,L_2`$, respectively. They are concave and positively homogeneous. The coordinatewise downward closure of their joint image on the direction cone is a convex cone by superadditivity. If no direction improves both, this cone is disjoint from the open positive quadrant. Finite-dimensional separation gives a nonzero nonnegative normal. Normalize it to $`(t,1-t)`$. Then $`tg_1+(1-t)g_2\le0`$ on every direction. This condition is also sufficient.

The early part of the weighted derivative is

```math
K A+n(\mu t-1)a_n,\qquad K=R-1-\mu\alpha+\mu(1+\alpha)t .
```

For $`K\ge0`$ the largest $`A=(n-1)a_n`$ is attained by setting $`a_2=\cdots=a_n`$. For $`K\lt 0`$ both terms are nonpositive. Testing this direction also gives necessity. Thus the early condition is exactly $`P(t)\le0`$.

The late part, divided by $`\mu`$, is

```math
-B_0 C+n(1-t)c_1+(t/q)C_-.
```

The directions $`(0,\ldots,0,-1)`$ and $`(1,0,\ldots,0)`$ give $`t\ge qB_0`$ and $`t\ge1-B_0/n`$. Conversely, the coefficient $`t/q-B_0`$ on $`C_-`$ is then nonnegative, and $`n(1-t)c_1\le B_0\sum_i(c_i)_+`$. Thus both conditions together suffice. The smallest allowable weight is $`t_0`$ if $`t_0\le1`$. Since $`P(t)`$ is strictly increasing, the early test at this one weight proves (1).

## 4. The curvature threshold and a strict drop from two labels

Fix $`\alpha`$ and vary $`0\lt \mu\le1`$. Put

```math
d=R-1=A_0+K_0\mu,\qquad A_0=\frac{1-\alpha/n}{1+q},\quad K_0=\frac{\alpha(1+1/n)}{1+q},\quad U=(n-1)(1+\alpha)+n.
```

The condition $`qB_0\le1`$ is equivalent to

```math
\mu\ge\mu_{\min}=\frac{q(n-\alpha)}{\alpha(n-q)}.
```

Write $`P(t)=(n-1)(d-\mu\alpha)-n+U\mu t`$. At $`\mu_{\min}`$ we have $`qB_0=t_0=1`$ and $`d=\alpha\mu_{\min}/q`$, so

```math
\alpha(n-q)P(1)=(n-\alpha)\bigl[(n-1)\alpha+(2n-1)q\bigr]-n\alpha(n-q)
=(2n-1)((n+1)q-1).
```

As a function of $`\mu`$, $`P(qB_0)`$ is affine with positive slope $`(n-1)(K_0-\alpha)+Uq(1+K_0)`$, since $`K_0-\alpha=\alpha(1/n-q)/(1+q)\gt -q`$. If $`q\gt 1/(n+1)`$, no permissible $`\mu`$ passes. At equality only $`\mu_{\min}`$ passes. For $`q\le1/(n+1)`$, $`\mu_{\min}`$ increases with $`q`$ and is at most $`n/(n^2+n-1)\lt 1`$. For $`q\lt 1/(n+1)`$, $`P(1)\lt 0`$ persists on a right neighborhood of $`\mu_{\min}`$, where $`t=1`$ is feasible. This proves the projection and endpoint assertions.

For a fixed $`\alpha`$ in the projection, the entire admissible set in $`\mu`$ is one closed interval. Indeed $`qB_0\gt 0`$, so after imposing $`\mu\ge\mu_{\min}`$ it suffices to require $`P(qB_0)\le0`$ and $`P(1-B_0/n)\le0`$. Each is affine in $`\mu`$ because $`\mu B_0=\mu+d`$. Intersecting their two half-lines with $`[\mu_{\min},1]`$ gives the interval, whose left endpoint is $`\mu_{\min}`$. The corresponding $`\beta`$ interval follows by $`\beta=\alpha(1-\mu)`$.

Taking $`t=1`$ gives the sufficient conditions $`R\le r/q`$ and $`(n-1)R\le(2n-1)\beta/\alpha`$. In (2), $`r/q\gt 4,\ R\lt 2`$, and $`(2n-1)\beta/\alpha\ge(2n-1)(1-r)\gt 2n-2`$. Both conditions are strict.

For the two-label comparison put $`R_2=2-\beta/n`$. In the two-label deadline table use the first cut and normalize $`b_1=1`$. The standardized contribution of each column satisfies $`p+\mu l\le1-(\beta/\alpha)(1-p)`$. Set $`A=\sum_i(1-b_i)`$ and $`a_n=1-b_n`$. Then

```math
V-R_2H\le(R_2-\beta/\alpha)A-n(\beta/\alpha)a_n\le0
```

whenever $`(n-1)R_2\le(2n-1)\beta/\alpha`$, since $`R_2-\beta/\alpha\gt 0`$ and $`A\le(n-1)a_n`$. Equal prices with zero sharing attain $`R_2`$. On (2), $`r\gt qR_2`$, so $`R\gt R_2`$ and the condition just used follows from that for $`R`$. This proves the strict drop. The same argument applies immediately to the right of $`\mu_{\min}`$ when $`q\lt 1/(n+1)`$, where $`qB_0\lt 1`$ and $`P(1)\lt 0`$.

At $`n=2,\alpha=9/10,\beta=1/5`$ we get $`R=27/11,\ \mu=7/9,\ B_0=221/77,\ t_0=221/770`$. The residual is $`P(t_0)=-1237/3300`$, giving $`\Gamma_{3,2}=44/135`$. At the same curvatures and $`n=3`$, $`t_0=16/55,\ P(t_0)=268/2475\gt 0`$, so $`\Gamma_{3,3}\lt 66/205`$.

## 5. A strict gap at every fixed interior curvature pair as capacity grows

First omit the maximum penalty in the finite table, so $`V^\circ=B+\mu W`$. At the base prices the coefficient is $`R_\infty=(2+r)/(1+q)`$ for every $`n`$. Equations (5) and (6) and the optimality test still apply with $`R_\infty`$ in place of $`R`$, because the omitted term is constant under the normalization $`b_1=1`$.

If the base prices were optimal for arbitrarily large $`n`$, the separating weights would satisfy $`t_n\ge1-B_0/n`$ with $`B_0=1+(R_\infty-1)/\mu`$ fixed. Thus $`t_n\to1`$. The condition $`qB_0\le1`$ reduces to $`\alpha\mu\ge q`$, while dividing $`P(t_n)\le0`$ by $`n`$ and passing to the limit gives

```math
0\ge R_\infty-2+2\mu=\frac{(3+q)\mu-q}{1+q}.
```

This requires simultaneously $`\mu\ge q/\alpha`$ and $`\mu\le q/(3+q)`$, which is impossible. Hence some finite $`n_0`$ admits an improved price profile with $`H=1`$ and $`V^\circ=R_\infty+\delta`$ for some $`\delta\gt 0`$.

Clone every row and column $`L`$ times, dividing prices and singleton weights by $`L`$ and distributing every shared weight uniformly over the $`L^2`$ corresponding pairs. A supplying row was strictly earlier than the deadline of its column. All its clones still precede the deadline block. Assign the step columns to their respective cloned rows and the extra columns to the end of the first stage. Prices within each block are constant and the residual candidate prices only decrease inside it. Thus the table is feasible at capacity $`n_0L`$, keeps $`H`$ and the unpenalized objective unchanged, and pays only $`1/L`$ of the original maximum penalty. The strict realization at the prescribed actual curvatures therefore gives $`\liminf_{L\to\infty}r/\Gamma_{3,n_0L}\ge R_\infty+\delta`$. The limit exists along the entire integer ray by the capacity-direction theorem. This proves (3). For general parameters the limiting value is given by the earlier variational characterization. [Capacity-direction theorem](k-bp-fixed-n-directions/capacity-directions.md)

## 6. Curvature boundaries

Let $`n\ge1,\ \beta\lt 1`$. Normalizing the first-deadline column as above gives $`z=b_1`$. For incoming sharing $`\ell_o`$, the deadline and column budget give $`x_o+y_o-\ell_o\le p_o`$ and $`\ell_o\le\alpha x_o`$.

If $`\alpha\le\beta`$, then $`r x_o+y_o\le p_o`$ in every column. Since $`b_n\le H/n`$ and $`b_1\ge b_n`$,

```math
V\le B-\beta b_1\le H+(n-\beta)b_n\le(2-\beta/n)H.
```

Price the first $`n`$ rows at 1 and the others at zero. Set $`y_o=1`$ for the $`2n`$ columns due in the first stage and all other weights to zero. This attains the bound, giving $`\Gamma_{3,n}=r/(2-\beta/n)`$.

If $`\alpha=1`$, then $`\ell_o\le x_o`$ and $`\sum_o\ell_o\le H`$. Write the contribution of each column as $`r\ell_o+[r(x_o-\ell_o)+y_o]`$. The bracket is at most $`p_o`$. Using the same standardized first column gives

```math
V\le rH+B-\beta b_1\le(1+r)H+(n-\beta)b_n\le(2+r-\beta/n)H.
```

Use the preceding prices and first-stage columns. Give each of the remaining $`n`$ columns $`x_o=1`$ and one shared unit from a distinct early row. Their deadlines follow the first stage and all price inequalities hold. Hence $`\Gamma_{3,n}=r/(2+r-\beta/n)`$. The realization theorem makes all greedy choices strict and calibrates the actual curvatures with arbitrarily small perturbations in both constructions. At $`\beta=1`$ the infimum is zero for every curvature $`\alpha`$ and every positive capacity. [Two-element witness](k-bp-capacity-proportions.md)
