# A two-parameter formula for the three-label equal-capacity limit

**English** · [简体中文](three-label-two-parameters.zh-CN.md) · [Theorems and certificates](README.md)

Let $`0\le\beta\lt \alpha\lt 1`$, $`q=1-\alpha`$, $`r=1-\beta`$, and $`\mu=1-\beta/\alpha`$. Write $`\gamma_3^{=}`$ for the limiting worst ratio when all three capacities are $`n`$ and $`n\to\infty`$. The lower bound ranges over all tie rules. The matching families have the three prescribed capacities, exact curvatures, and strict greedy choices. We use the continuous ordinary deadline table and the minimal call function theorem. [General odd-label reduction](odd-equal-free-boundaries.md)

## Formula

Define $`\Phi(x)=0`$ for $`x\lt 1`$. For $`x\ge1`$ set

**(1)**

```math
\Phi(x)=x^{1/\alpha}\sum_{j=0}^{\lfloor\log x/d\rfloor}
 \frac{(-q^{1/\alpha}/\alpha)^j}{j!}(\log x-jd)^j,
\qquad d=-\log q.
```

Use $`1`$ for the $`j=0`$ term, including at $`x=1`$. Choose a tail price distribution $`\nu`$ of mass one and a nonnegative deficit budget $`K`$ by either of these rules.

- **Varying tail.** Take $`0\lt a\lt b\le1`$. Put $`\sigma=1/\Phi(b/a)`$ and $`K=\alpha a\sigma`$. The cumulative probability at price $`p`$ is $`0`$ for $`p\lt a`$, $`\sigma\Phi(p/a)`$ for $`a\le p\lt b`$, and $`1`$ for $`p\ge b`$.
- **Constant tail.** Take $`0\le t\le1`$ and $`K\ge\alpha t`$. Set $`\nu=\delta_t`$. This includes a zero tail and permits slack in the budget.
- **Zero-deficit varying tail.** Take $`0\lt m\le1`$ and $`0\lt b\le1`$. Set $`K=0`$ and $`\nu=(1-m)\delta_0+m\mathrm{Unif}[0,b]`$.

For each family write $`t=\int p\,d\nu(p)`$ and

**(2)**

```math
\lambda=\frac{K+q^{-1}\int\min(p,q)\,d\nu(p)-(1+\alpha)t}{\alpha}.
```

If $`\lambda\ge1`$, take the least head cost $`h=1`$. For $`0\le\lambda\lt 1`$, let $`B\in(1,e^\alpha]`$ be the unique solution of

**(3)**

```math
B^{1/\alpha}\left(1+\lambda+\int\left[1-\max\{1,\min(B,p/q)\}^{-1/\alpha}\right]d\nu(p)\right)=2.
```

The least head cost is then

**(4)**

```math
h=\frac{2B-1+\alpha\lambda+\int\bigl(\min(B,p/q)-1\bigr)_+\,d\nu(p)}{1+\alpha}.
```

Take the maximum over the three families above. Then

**(5)**

```math
\boxed{\displaystyle
\frac r{\gamma_3^{=}}=1+\alpha-\beta+
\max\frac{1-\mu K}{h+t}.}
```

The formula uses two scalar parameters in each family. Equation (3) is a monotone scalar root. The integrals split at the geometric price thresholds in (1) and at the indicated truncations, where they evaluate by powers and logarithms.

## Reduction of the tail distribution

The continuous table has two unit stages with an extra unit comparison mass at the end of the first stage. Call its price $`c`$. If $`c=0`$, the inverse coefficient is at most $`1+\alpha-\beta\lt 2`$. A flat positive head and a zero tail give coefficient $`2`$, so we may take $`c\gt 0`$ and scale it to $`1`$. Head prices lie above or at $`1`$ and tail prices lie below or at $`1`$.

For fixed head cost $`h`$, tail cost $`t`$, and budget $`K\gt 0`$, the general theorem gives a least feasible call function $`J(y)=\int(p-y)_+\,d(\nu_{\rm head}+\nu)(p)`$. Its lower obstacle is $`\max(0,h-y,h+t-2y)`$. The difference from the obstacle vanishes near zero and at $`1`$, and is convex on each side of its corner at $`t`$ in $`[0,1]`$. If it also vanishes at $`t`$, it vanishes throughout $`[0,1]`$ and the tail is concentrated at $`t`$. Otherwise it is positive on exactly one interval $`(a,b)`$ with $`0\lt a\lt t\lt b\le1`$. This argument includes $`t=0`$ or $`t=1`$, for which the distribution must be constant. The least possible deficit of a constant tail is $`\alpha t`$, the jump at its only price.

On a varying tail put $`T(y)=J(y)-(h-y)`$ for $`0\le y\le1`$. Thus $`T(y)=t-y`$ for $`y\le a`$ and $`T(y)=0`$ for $`y\ge b`$ in this interval. On $`(a,b)`$ the tight cut equation is

**(6)**

```math
\alpha y T'(y)=(1+\alpha)T(y)-T(qy)/q+\alpha^2t/q+K.
```

The right derivative at $`a`$ is $`-1+K/(\alpha a)`$. It lies strictly between $`-1`$ and $`0`$ because $`K\gt 0`$ and $`T(a)\gt 0`$. At $`b`$ the left derivative is nonpositive. The cut at $`b`$ with tail slope zero requires $`T(qb)/q-\alpha^2t/q-K\le0`$, so (6) gives a nonnegative left derivative there. At $`b=1`$ this tail-only condition follows from the full cut, since head mass at $`1`$ can only add to the deficit there. Hence the left derivative is zero and there is no atom at the upper end of the varying tail.

The cumulative tail count is $`1+T'_+(y)`$. Upon differentiating (6) and rescaling by $`a`$, it is $`\sigma\Phi(y/a)`$, where $`\sigma=K/(\alpha a)`$ and $`\alpha x\Phi'(x)=\Phi(x)-\Phi(qx)`$ with $`\Phi(1)=1`$. On the log scale $`z=\log x`$, the equation for $`e^{-z/\alpha}\Phi(e^z)`$ has derivative $`-(q^{1/\alpha}/\alpha)e^{-(z-d)/\alpha}\Phi(e^{z-d})`$. Integrating one delay interval at a time gives (1). The cumulative function is strictly increasing. On the first interval $`1\le x\lt 1/q`$ it is $`x^{1/\alpha}`$. On each later interval the delayed value is bounded by the cumulative function at the start of the interval. The differential equation preserves and then increases that starting value. As the count reaches one continuously at $`b`$, $`\sigma=1/\Phi(b/a)`$.

Conversely, in the varying family the atom at $`a`$ contributes $`\alpha a\sigma=K`$ to the tail deficit. Its derivative through the varying interval is $`\alpha y\nu'(y)-\nu((qy,y))=0`$ by the defining equation of $`\Phi`$. Above $`b`$ the deficit is nonincreasing, and below $`a`$ it is zero. Here $`\nu'(y)`$ denotes the density of the continuous part at almost every $`y\gt a`$.

At $`K=0`$, a constant tail must have $`t=0`$. If the tail varies, convexity gives one interval of positive difference from the obstacle, $`(a,b)`$, by the same zero-set argument on the two sides of $`t`$. If $`a\gt 0`$, the zero-deficit equation (6) with history $`T=t-y`$ continues that affine function uniquely by the method of steps, which contradicts the positive difference. Hence $`a=0`$. The singular initial-interval result gives $`T(y)=t-my+C y^2`$ throughout this arc. The conditions $`T(b)=T'_-(b)=0`$, with the same endpoint argument as for (6), give $`C=m/(2b)`$ and $`t=mb/2`$. Thus the tail has a mass $`1-m`$ at zero and constant density $`m/b`$ on $`(0,b)`$. Here $`0\lt m\le1`$ by the unit mass. Conversely this distribution has zero deficit on $`[0,b]`$ because the density makes $`\alpha y\nu'(y)=\nu((qy,y))`$ there. Its deficit can only decrease above $`b`$. This verifies the tail cuts of all three families, including the tail-only cut at $`1`$. [Attainment and the singular initial interval](attainment.md)

## Least possible head cost

For a fixed tail and budget define its deficit at height $`y`$ by

```math
Y_t(y)=\int_{p\le y}\left[\alpha p-\min(y-p,\alpha p/q)\right]d\nu(p).
```

For $`1\le y\lt 1/q`$, let $`C(y)`$ denote the mass of head prices at most $`y`$, including any atom at $`1`$. The head deficit is $`\alpha yC(y)-(1+\alpha)\int_1^y C(s)\,ds`$, since every head price present in this cut is above $`qy`$. The extra comparison mass contributes the subtraction $`y-1`$. The cut inequality therefore gives

**(7)**

```math
\alpha y C(y)\le K+(y-1)-Y_t(y)+(1+\alpha)\int_1^y C(s)\,ds.
```

At $`1`$ the residual budget permits head mass $`\lambda=(K-Y_t(1))/\alpha`$, which equals (2) and is nonnegative for all three families. If it is at least one, all head mass can take price $`1`$. Otherwise choose an atom of mass $`\lambda`$ at $`1`$ and maintain equality in (7) until the cumulative head count reaches one. Its differential equation is

**(8)**

```math
\alpha y C'(y)=C(y)+\nu((qy,1])+1.
```

The right-hand side is at least one. The cumulative head count reaches one by $`e^\alpha\lt 1/q`$, and is strictly increasing before reaching one. Beyond that height all rows are in the cut. Their deficit is nonincreasing, because the remaining reduction terms are nondecreasing. Thus this head is feasible. The inequality (7) has a nonnegative integral kernel. Subtract its equality solution and apply the integral comparison to the positive part to see that any admissible cumulative head count is bounded above by this one until it reaches one. Thereafter the bound follows from the unit mass. This gives the least possible mean head price.

Solving (8) by the integrating factor $`y^{-1/\alpha}`$ gives the root (3) at $`C(B)=1`$. Integrating (8) from $`1`$ to $`B`$, and using $`\int_1^B C(y)\,dy=B-h`$ and the mass $`\lambda`$ already at $`1`$, gives (4). In the constant-head case $`h=1`$ the choice of an all-at-one head remains feasible for every allowed slack $`K`$.

Every candidate of (5) now gives a feasible continuous table and hence a family of finite instances by the general theorem. For the reverse bound, take an optimal continuous table, which exists by bounded attainment. Its inverse coefficient is at least two, so $`1-\mu K\gt 0`$. The least call function at the same scalar data gives one of the three tail types. Substituting the least-cost head for that tail and deficit budget cannot decrease the objective. Thus the maximum in (5) is attained and equals the sharp coefficient. [Bounded attainment](attainment.md)

## Numerical check

In the explicit low-curvature positive-tail region, the matching profile takes the third family with $`b=q`$ and $`m=2(2\alpha^{2/(1+\alpha)}-1)/\alpha`$. At $`(\alpha,\beta)=(0.7,0.2)`$, this gives ratio approximately $`0.34823923`$. [Explicit positive-tail branch](three-label-branch.md)

At $`(\alpha,\beta)=(0.9,0.2)`$, floating-point maximization gives a varying tail near $`b=0.1387213`$, $`\log(b/a)=2.315397`$, and ratio $`0.30792656`$. This falls within the previously certified interval $`(0.307817,0.308038)`$. These decimals illustrate the two-parameter formula. The exact statement and its matching construction follow from the preceding proof. [Published interval certificate](https://github.com/puzi12138/k-bp-greedy-ratios/blob/cdf882df616f94eb1475fa1c04013dfad5fa475c/proofs/k-bp-fixed-n-directions/bracket.md)
