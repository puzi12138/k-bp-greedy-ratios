# Quadratic decision for a curvature-one capacity table

[简体中文](chain-dp.zh-CN.md) · [Theorems and reproduction](REPRODUCE.md) · [General finite formula](../k-bp-alpha-one-capacities/general.md) · [Exact evaluator](capacity_dp.py)

Fix actual submodular curvature $`1`$ and complementary curvature $`0\le\beta\lt 1`$, and put $`r=1-\beta`$. The general finite theorem represents the inverse greedy coefficient $`r/\Gamma`$ by the maximum over retained serial deadline tables. Fix one such table. Let $`P`$ be the total capacity and $`M(j)`$ the number of columns whose deadline is at or before the end of row $`j`$, with $`M(0)=0`$. Let $`L`$ be the last row allowed to have positive price. For a capacity greater than $`P/2`$, the table keeps all $`P`$ comparison columns even when the last positive price precedes the last deadline. The data needed here are $`P`$ and $`M(0),\ldots,M(L)`$.

**Theorem.** For a trial inverse coefficient $`\lambda`$, deciding whether the table optimum $`R^*`$ is greater than, equal to, or less than $`\lambda`$ takes $`O(L^2)`$ arithmetic operations and comparisons. For reduced rational $`\beta=b/q`$, the exact value and one optimal price chain take $`O(L^2[L\log P+\log(q+1)])`$ rational operations. For real $`\beta`$ in a model with exact real arithmetic, division, and comparisons, the exact value and a chain take $`O(L^4)`$ operations and comparisons. For prescribed capacities evaluate the retained orders and take the largest value. These bounds are per order. In particular, with at most $`N!`$ retained orders, the rational algorithm is pseudopolynomial for fixed $`N`$ when capacities are given in binary.

## The decision objective

Set $`h(w)=P-M(w)`$, and use $`(x)_+=\max(x,0)`$. Write a chain of positive constant-price intervals as $`(0,t_1],(t_1,t_2],\ldots,(t_{k-1},t_k]`$, with $`t_k\le L`$ and initial price $`a_1=1`$. Put $`t_0=0`$. The finite chain theorem gives its inverse coefficient $`R=(B-\beta+r W)/H`$, where $`H`$ is the sum of the row prices, $`B`$ is the sum of deadline prices over the comparison columns, and $`W=H-(t_k-t_{k-1}-h(t_k))_+ a_k`$. For fixed $`\lambda`$ define the local price contribution

**(1)**

```math
G_\lambda(v,w)=M(w)-M(v)-(\lambda-r)(w-v),\qquad
H(R-\lambda)=\sum_{i=1}^k a_iG_\lambda(t_{i-1},t_i)
-r(t_k-t_{k-1}-h(t_k))_+a_k-\beta .
```

This follows by substituting the expression for $`W`$. For a chain with at least two intervals, the first cut is tight and gives $`W=P-B`$. Thus with $`S=B-H`$ and $`K=H-W`$ one also has $`2H=P+K-S`$ and $`2H(R-\lambda)=(\lambda+\beta)S-(\lambda-\beta)K-2\beta-(\lambda-1-r)P`$. Equation (1) also works for a single interval.

## A backward recursion

Let $`F(v)`$ be the maximum contribution to the right side of (1), **before** the constant deduction $`\beta`$, from a suffix starting at $`v+1`$ with unit entering price and at least two positive intervals. The value is absent if no such suffix exists. Write $`v\lt w\lt z\le L`$ for the successive endpoints in a two-interval suffix and set

**(2)**

```math
d=w-v,\qquad S_{wz}=(h(z)-(z-w))_+,\qquad
K_{wz}=((z-w)-h(z))_+ .
```

The final price factor in the finite chain theorem is $`(h(w)-d)/(h(w)-S_{wz})`$. The denominator is positive since $`h(w)\gt 0`$ and $`h(w)-h(z)+(z-w)\gt 0`$. The factor lies strictly between zero and one precisely when $`S_{wz}\lt d\lt h(w)`$. Consequently the best contribution ending with two intervals and fixed first endpoint $`w`$ is

**(3)**

```math
G_\lambda(v,w)+(h(w)-d)\max_{\substack{w\lt z\le L\\ S_{wz}\lt d}}
\frac{G_\lambda(w,z)-r K_{wz}}{h(w)-S_{wz}},
\qquad d\lt h(w).
```

Discard the term if the maximum has an empty range or $`d\ge h(w)`$. To continue beyond the last two intervals, the ordinary price factor is $`1-d/h(w)`$. Its contribution is

**(4)**

```math
G_\lambda(v,w)+\left(1-\frac{d}{h(w)}\right)F(w),
\qquad d\lt h(w),\quad F(w)\text{ present}.
```

Take the best over $`w=v+1,\ldots,L-1`$ and over (3)–(4), computing $`v`$ in decreasing order. Every multi-interval chain either ends in two intervals or has a suffix with at least two intervals after its first one. Its score is linear in the entering price. The continuation factor is positive on every allowed transition, so the maximizing suffix remains optimal after this scaling. These facts give the recursion by backward induction. They also allow the chosen endpoints to be recorded and followed to recover a chain.

Single intervals may be scored directly. The decision value is

**(5)**

```math
D(\lambda)=\max\left\{
\max_{1\le t\le L}\bigl[G_\lambda(0,t)-r(t-h(t))_+-\beta\bigr],
\quad F(0)-\beta
\right\}.
```

If $`F(0)`$ is absent, omit its term. By (1), $`D(\lambda)`$ is the maximum of $`H(R-\lambda)`$ over all candidates. Since every candidate has $`H\gt 0`$, the sign of $`D(\lambda)`$ is the sign of $`R^*-\lambda`$.

## A quadratic bound

Enumerating all triples $`v\lt w\lt z`$ in (3) gives an $`O(L^3)`$ decision algorithm. The quotient in (3) depends only on $`(w,z)`$ and $`\lambda`$. For fixed $`w`$, one backward pass gives its suffix maxima over $`z=w+1,\ldots,L`$. Since $`h`$ is nonincreasing, $`S_{wz}`$ is nonincreasing in $`z`$. The condition $`S_{wz}\lt d`$ therefore restricts the maximization in (3) to a suffix, possibly empty. The positive coefficient $`h(w)-d`$ permits direct use of its precomputed maximum.

For linear storage, process the middle endpoints $`w=L-1,\ldots,1`$. At endpoint $`w`$, the current maximum $`F(w)`$ is final, since every transition that updates it has a larger middle endpoint. Build the suffix-maximum array for this $`w`$, then scan $`v=0,\ldots,w-1`$. In this order $`d=w-v`$ decreases, so the first admissible $`z`$ moves only to the right. Advance a pointer until $`S_{wz}\lt d`$ or the range ends, and use (3) and (4) to update $`F(v)`$. Record the maximizing middle endpoint and either the terminal endpoint or a pointer to the already finalized $`F(w)`$. Discard the temporary array when this $`w`$ is finished.

Each $`w`$ costs $`O(L)`$ operations and comparisons, for a total of $`O(L^2)`$ per order. The decision algorithm needs $`O(L)`$ numbers and pointers. The construction uses only the first $`L`$ deadline counts and the full count $`P`$, including when $`M(L)\lt P`$.

## Recovering an exact value and a chain

**Rational parameter.** All prices of any chain have a common integer denominator $`T\le P^{L-1}`$. In fact, $`a_1=1`$ and every price transition has an integer denominator between $`1`$ and $`P`$, so one may take the product of the transition denominators. The numbers $`TH,TB,TW`$ are integers. The reduced denominator of $`R`$ is at most

**(6)**

```math
qTH\le qPT\le Q,\qquad Q=qP^L .
```

Here $`H\le L\le P`$ since the first price is one and all later prices lie in $`[0,1]`$. For a serial table $`M(j)\le 2j`$. Writing $`u_j=b_j-b_{j+1}\ge0`$ for price drops, one has $`B=\sum_j M(j)u_j\le2\sum_j j u_j=2H`$. Together with $`W\le H`$ and positive single-interval candidates, this gives $`R^*\in[0,3]`$. Bisect this interval using (5), stopping if an equality occurs or the interval length is strictly less than $`Q^{-2}`$. Distinct reduced fractions with denominators at most $`Q`$ differ by at least $`Q^{-2}`$. The interval midpoint is less than $`1/(2Q^2)`$ from $`R^*`$, so the continued-fraction criterion for error less than $`1/(2d^2)`$ for denominator $`d`$ identifies $`R^*`$ among the midpoint's convergents. There are $`O(\log Q)`$ bisections and $`O(\log Q)`$ convergents to check up to denominator $`Q`$. At $`\lambda=R^*`$ run the decision algorithm with the maximizing endpoints retained to recover one chain. This is a rational operation count. For a rational query of bit length $`b_\lambda`$, the reduced numerators and denominators in a decision call have bit length $`O(L\log P+\log(q+1)+b_\lambda)`$. Each retained quantity uses a single suffix, with price denominators bounded by products of the displayed transition denominators.

**Exact real parameter.** Simulate the decision algorithm symbolically at the unknown $`\lambda=R^*`$. Every candidate in its comparisons is an affine function of $`\lambda`$. A retained maximum is represented by the affine function of one maximizing candidate, together with its endpoints. When comparing two affine functions, equal slopes allow direct comparison of the intercepts. For distinct slopes evaluate the ordinary decision algorithm at their intersection $`\lambda_0`$. By (5) its sign locates $`R^*`$ relative to $`\lambda_0`$ and settles the comparison. A zero result has already found $`R^*`$. If the simulation runs through (5), the winning line represents one full chain and has slope $`-H\lt 0`$. Its unique root is $`R^*`$. There are $`O(L^2)`$ simulated comparisons and each calls at most one $`O(L^2)`$ decision. At a root found during the simulation, one additional decision recovers a chain. This operation count concerns one prescribed real $`\beta`$.

The general finite theorem converts the recovered prices into a matching family with the specified integer capacities and actual curvatures, and with strictly greedy choices. Its lower bound covers every tie rule. [General finite formula](../k-bp-alpha-one-capacities/general.md)
