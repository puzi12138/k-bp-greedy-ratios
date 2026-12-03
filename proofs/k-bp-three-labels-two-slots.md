# The exact greedy ratio for three labels with two slots each

**English** · [简体中文](k-bp-three-labels-two-slots.zh-CN.md)

Each of three labels has capacity two, and each element may receive at most one label. The normalized monotone objective has the form $`h=f+g`$, with diminishing marginals for $`f`$ and increasing marginals for $`g`$ on compatible extensions. Their actual curvatures are $`\alpha`$ and $`\beta`$, measured on the full legal assignment domain. At each step greedy chooses a feasible action of largest marginal gain. Let $`\Gamma_{3,2}`$ be the infimum of greedy value divided by positive optimum over finite instances and tie choices at these capacities and curvatures.

## Exact formula

For $`0\le\beta\lt \alpha\lt 1`$, put

```math
q=1-\alpha,\qquad r=1-\beta,\qquad \mu=1-\beta/\alpha,\qquad
A=(2+q)/3,\qquad L=(3+q)/4,\qquad z_L=q^2(2-L).
```

Let $`\mathcal P`$ be the five rows of prices $`(x,y,z)`$ and sharing totals $`w`$ below.

| $`x`$ | $`y`$ | $`z`$ | $`w`$ |
| --- | --- | --- | --- |
| $`1`$ | $`0`$ | $`0`$ | $`0`$ |
| $`A`$ | $`0`$ | $`0`$ | $`\alpha`$ |
| $`1`$ | $`q`$ | $`q`$ | $`2\alpha`$ |
| $`A`$ | $`qA`$ | $`q^2 A`$ | $`\alpha[1+(1+q)A]`$ |
| $`L`$ | $`q`$ | $`z_L`$ | $`\alpha(1+L)+q-z_L`$ |

Then

**(1)**

```math
\Gamma_{3,2}
=\frac{r}{\displaystyle\max_{(x,y,z,w)\in\mathcal P}
       \left(1+\frac{2x-\beta+\mu w}{1+x+y+z}\right)} .
```

The bound holds for every tie rule. For each choice of curvatures in the stated range, instances with strict greedy choices approach the bound with both curvatures held fixed. The other parts of the curvature square were established previously. The ratio is zero if $`\beta=1`$, it is $`r/(2-\beta/2)`$ if $`\alpha\le\beta\lt 1`$, and it is $`r/(2+r-\beta/2)`$ if $`\alpha=1`$ and $`\beta\lt 1`$. [Three-label curvature boundary proof](k-bp-three-two-level.md#6-curvature-boundaries)

## 1. The deadline formula at capacity two

The finite deadline theorem and the sharing formula identify $`r/\Gamma_{3,2}`$ with the maximum over prices $`(1,x,y,z)`$, where $`1\ge x\ge y\ge z\ge0`$. The deadlines of the six comparison columns are $`1,2,2,2,3,4`$, with corresponding prices $`1,x,x,x,y,z`$. The theorem gives the same scalar objective as in (1), with $`w=W(x,y,z)`$. It also supplies the finite-instance lower bound and the strict greedy realizations. [Finite deadline theorem](k-bp-fixed-n-directions/serial.md) · [Sharing formula (4)](k-bp-three-two-level.md#1-eliminating-shared-weights-at-fixed-prices)

Write $`k=\alpha/q`$ and set $`m(s,p)=\min(s-p,kp)`$ for $`s\ge p`$. The sharing formula in this deadline list is

```math
W=\min(W_1,W_2,W_3,W_4).
```

```math
W_1=3m(1,x)+m(1,y)+m(1,z),\qquad
W_2=\alpha+m(x,y)+m(x,z).
```

```math
W_3=\alpha(1+x)+m(y,z),\qquad
W_4=\alpha(1+x+y).
```

In fact $`W_3\le W_4`$, since $`m(y,z)\le\alpha y`$, with equality at $`z=qy`$.

## 2. Eliminating the last two prices

For fixed $`x`$ and $`T=y+z`$, define

```math
U=\min\{\alpha,3(1-x)\},\qquad
V=\min\{\alpha+x,4-3x\},\qquad
D=\alpha(1+x).
```

The separate terms in $`m`$ give the bounds

**(2)**

```math
W\le U+kT,\qquad W\le V+kT-y/q,\qquad W\le D+2y-T.
```

For the first bound, use $`m(1,x)\le1-x`$ and cap all terms with the last two prices by $`k`$ times their prices in both $`W_1`$ and $`W_2`$. For the second bound use $`m(1,x)\le1-x`$, $`m(1,y)\le1-y`$, $`m(x,y)\le x-y`$, and cap the terms with $`z`$ by $`kz`$. The third follows from $`m(y,z)\le y-z`$. Averaging the last two bounds with weights $`2q/(1+2q)`$ and $`1/(1+2q)`$ cancels $`y`$, so that

**(3)**

```math
W\le \widehat W(x,T)=
 \min\left\{U+kT,\frac{D+2qV+(1-2q)T}{1+2q}\right\}.
```

The lines in (3) intersect at

**(4)**

```math
T_\ast(x)=q\bigl[D+2qV-(1+2q)U\bigr]\ge0 .
```

Indeed $`D\ge U`$ and $`V\ge U`$ on $`[0,1]`$. The slope of the first line exceeds that of the second by $`1/[q(1+2q)]`$. Thus the first line applies on $`[0,T_\ast]`$, and the second applies on $`[T_\ast,\infty)`$.

Use (3) in the objective in (1) and allow any $`T\ge0`$ for the upper bound. For fixed $`x`$, the quotient is fractional linear in $`T`$ on each interval. A quotient of affine functions with positive denominator has derivative of constant sign or is constant, so the supremum is the greatest of its values at $`0,T_\ast,\infty`$. At infinity the coefficient is $`1+\mu(1-2q)/(1+2q)`$, which is at most $`2-\beta/2`$ since $`\mu\le1-\beta`$. The first row of the table gives $`2-\beta/2`$.

At $`T=0`$ the numerator uses $`U`$. The only break of $`U`$ is at $`x=A`$, so the same fractional linear argument leaves $`x=0,A,1`$. At $`T=T_\ast(x)`$, use $`\widehat W=U+kT_\ast`$. Both $`T_\ast`$ and $`U+kT_\ast`$ are affine on each of the intervals with endpoints $`0,A,L,1`$, since these are all the breaks of $`U,V`$. The affine denominators remain positive, so those four $`x`$-values suffice. The value at $`x=0`$ has $`T_\ast(0)=0`$ and coefficient $`1+\alpha-2\beta\le2-\beta/2`$.

The remaining five pairs $`(x,T)`$ are

**(5)**

```math
(1,0),\quad (A,0),\quad (1,2q),\quad
(A,q(1+q)A),\quad (L,q+z_L).
```

These are exactly the table's five choices after keeping only $`x`$ and $`T=y+z`$.

## 3. Attainment in the original deadline list

All five rows respect the ordered prices. The first two have $`y=z=0`$. Since $`A\ge q`$, at $`x=A`$ both $`W_1`$ and $`W_2`$ equal $`\alpha`$ and $`W_3=\alpha(1+A)`$. At $`x=1`$, $`W_1=0`$. The third gives $`W_1=W_3=2\alpha`$ and $`W_2=3\alpha`$. In all three cases the minimum agrees with (3).

In the fourth row, $`y=qA`$ and $`z=qy`$, with $`q\le A\le1`$. Hence $`3m(1,A)=\alpha`$, and the terms from $`y,z`$ in $`W_1,W_2`$ are both capped by their $`k`$-weighted prices. Both cuts equal $`\alpha+k(y+z)`$. The third cut is $`\alpha(1+A)+\alpha y`$, which is the same value.

In the fifth row, $`q^2\le z_L\le qL\le q\le L`$. The middle inequality follows from $`L-q(2-L)=(1-q)(3-q)/4`$. Using these inequalities in the cuts gives

```math
W_1=3(1-L)+\alpha+kz_L,\quad
W_2=\alpha+L-q+kz_L,\quad
W_3=\alpha(1+L)+q-z_L.
```

Here $`3(1-L)=L-q`$, and $`W_2-W_3=qL-2q+z_L/q=0`$. The common value agrees with $`U+kT_\ast`$ in (3). This proves that each candidate upper bound is attained in the deadline table. Applying the finite realization theorem proves the tightness assertions in (1).

## 4. Distinct parameter regions

All five rows are needed for this maximum. The following rational curvature pairs give a strict winner in each row by direct substitution in (1). Each pair also has a neighborhood with the same winner by continuity.

| Winning row | $`\alpha`$ | $`\beta`$ | Largest coefficient in (1) | $`\Gamma_{3,2}`$ |
| --- | --- | --- | --- | --- |
| 1 | $`1/2`$ | $`2/5`$ | $`9/5`$ | $`1/3`$ |
| 2 | $`1/2`$ | $`1/20`$ | $`117/55`$ | $`209/468`$ |
| 3 | $`9/10`$ | $`1/5`$ | $`27/11`$ | $`44/135`$ |
| 4 | $`2/3`$ | $`1/4`$ | $`693/344`$ | $`86/231`$ |
| 5 | $`4/5`$ | $`1/5`$ | $`2321/1024`$ | $`4096/11605`$ |

For fixed $`\alpha`$, each coefficient is affine in $`\beta`$. Each row's winning set at that $`\alpha`$, including ties, is the intersection of the allowable curvature interval with four explicit linear inequalities.
