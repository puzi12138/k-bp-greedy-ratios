# Greedy approximation with fixed label-capacity proportions

[简体中文](capacity-directions.zh-CN.md)

An element may receive one of $`N`$ labels, each with its own capacity. The objective is a sum of two monotone functions, one with diminishing marginals and one with increasing marginals. Greedy assigns an unused element to an available label with greatest marginal gain. Fix $`N\ge3`$, actual curvatures $`0\le\beta<\alpha<1`$, and a positive real capacity direction $`p`$. Write $`r=1-\beta`$ and $`q=1-\alpha`$.

**Sharp result for every direction.** Over all finite instances and tie choices, let $`\Gamma(C)`$ be the infimum of greedy value divided by positive optimal value at capacity $`C`$. For every integer sequence $`C^{(n)}/n\to p`$,
```math
\lim_{n\to\infty}\Gamma(C^{(n)})=\gamma(p)=r/\sup(V/H).
```
Here $`H`$ is the greedy value in a finite list of decreasing price levels. $`V`$ bounds $`r`$ times the comparison value. Rows record a greedy label and the label, if any, used by the comparison on the same element. One coverage loss per comparison type and two cumulative constraints per price level suffice. Both the value and the capacity direction are matched by instances with exactly the specified labels and curvatures, in which every greedy choice is strict. [Full formula and extraction](prices.md) · [Matching construction](realization.md)

At a level where several labels fill, an ordinary comparison can still compete on the step filling its label. Its required reduction must already be funded when the level begins. A common action can receive further sharing before it is selected at that level, so its entire loss is required at the end. These two inequalities cover every order of saturation within the level. Two applications of the finite network flow theorem further reduce the data to three greedy row masses per price level. [Deadlines and empty price levels](cutoffs.md) · [Capacity flow reduction](hall.md)

**Predetermined precision.** A uniformly bounded price range suffices without a loss in the supremum. Rounding upward on an arithmetic grid gives $`B=O_{p,\alpha,\beta}(1/\varepsilon)`$ levels for absolute error $`\varepsilon`$. Each chosen vector of label deadlines gives one linear program. A multiplicative geometric grid gives an alternative with $`O_{p,\alpha,\beta}(\varepsilon^{-1}\log(1/\varepsilon))`$ levels and at most $`B^N-(B-1)^N`$ deadline vectors. Both bounds are independent of the integer scale of the capacities. [Arithmetic grid](additive.md) · [Geometric grid and parameter errors](grid.md)

## Equal capacities

At every finite common capacity $`n`$, a single linear program gives the exact worst ratio for **all** $`N`$. It needs $`\lceil N/2\rceil n`$ greedy rows and $`Nn`$ comparison columns. Sorting the true last feasible steps gives a list of deadlines which a single explicit assignment realizes. For label capacities permitting the corresponding assignments in every saturation order, there is also an exact finite formula for unequal integer capacities. [Equal capacities](equal.md) · [Unequal integer capacities](serial.md)

For $`2m`$ equal-capacity labels the limiting ratio is $`r/Z_m`$, where $`Z_m`$ is the unique root given by $`m-1`$ scalar updates with a zero-value final stage. Let $`\Gamma_{m+1}^{\rm free}`$ denote the sharp ratio with $`m+1`$ labels and freely varying capacities. For odd label counts,
```math
\begin{cases}
\gamma(1^{2m+1})=\gamma(1^{2m})=\Gamma_{m+1}^{\rm free},& r/q\le Z_m,\\
\gamma(1^{2m+2})<\gamma(1^{2m+1})<\Gamma_{m+1}^{\rm free}<\gamma(1^{2m}),& r/q>Z_m .
\end{cases}
```
Here $`1^j`$ denotes $`j`$ unit coordinates. In the first case the odd value also strictly exceeds the following even value. The positive-tail odd value is determined to arbitrary precision by the variational theorem. A scalar formula evaluating it throughout that region remains open. [Parity and the matching families](equal.md) · [Strict lower gap](lower-gap.md)

For $`(\alpha,\beta)=(0.9,0.2)`$ and three equal labels, capacities $`(1,1,1)`$ and $`(2,2,2)`$ give the exact finite ratios $`22/65`$ and $`44/135`$. In the limit a certified pair of bounds is
```math
0.307817<\gamma(1,1,1)<0.308038.
```
The lower bound uses a rational dual bound on a relaxation of the deadline constraints. The upper bound uses a feasible rational comparison family. The unrestricted three- and two-label ratios are about $`0.297013173738`$ and $`0.310748898120`$, respectively. [Time-bin bounds](bracket.md) · [Finite and limiting certificates](../../code/k-bp-fixed-n-directions/EQUAL_TRIPLE.md)

For every equal-capacity label count there is also a single time-bin program that gives a two-sided approximation with $`O(1/m)`$ error using $`m`$ bins per stage. Its error constant is independent of the number of labels. [Time-bin error and construction](time.md)

## How the guarantee depends on the direction

If the $`k`$ smallest coordinates sum to half the total capacity, the direction has the exact value $`r/Z_k`$, equal to the guarantee for $`2k`$ equal capacities. Thus $`p=(1,1,1,1,2)`$ has the six-equal-label value for every curvature pair in the theorem. [Half of the total capacity](half.md)

Equal capacities maximize the limiting guarantee among **all** positive directions with a given label count. To realize any equal-capacity comparison in an arbitrary direction, order the capacities, scale the mass of each stage to its new capacity, and divide densities by the same factor. Later comparison columns remain affordable at every earlier step. Splitting any one label into prescribed subcapacities can only decrease the limiting guarantee. Uniformly over positive $`N`$-label directions the guarantee tends to $`r/(2+\alpha-\beta)`$, with deviation at most $`O_{\alpha,\beta}((q/2)^{\lfloor N/2\rfloor})`$. [Proof and explicit finite-$`N`$ bound](refinement.md)

The fixed-label and fixed-proportion theorems supply the existing unrestricted scalar recursion and comparison values. [Published proofs at the previous release](https://github.com/puzi12138/k-bp-greedy-ratios/tree/e659b8365a2192d6a535116bb9349ca6d9f7a53d/proofs) · [Reproduction instructions](../../code/k-bp-fixed-n-directions/README.md)
