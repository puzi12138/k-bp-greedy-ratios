# Four equal capacities at submodular curvature one

[Arbitrary capacities](general.md) · [简体中文](four-equal.zh-CN.md) · [Reproduction](REPRODUCE.md)

Each element can receive one label, and each of the four labels has capacity $`n`$. Greedy always chooses a feasible action of largest marginal gain for a normalized monotone objective $`h=f+g`$. The $`f`$ marginals decrease and the $`g`$ marginals increase along compatible extensions. The actual curvatures are measured on the full legal assignment domain. Define $`\Gamma_{4,n}(1,\beta)`$ as the infimum of greedy value divided by positive optimum over finite instances at actual curvatures $`\alpha=1`$ and $`\beta`$ and all greedy tie choices. Set $`r=1-\beta`$ for $`0\le\beta\lt 1`$. For $`n\ge2`$,

**(1)**

```math
\begin{aligned}
\Gamma_{4,n}(1,\beta)&=\frac{r}{\max(A,B,C,D)},\\ A&=3-\frac{n+1}{n}\beta,\\ B&=\frac{(2n-1)[8n-(2n+3)\beta]}{6n^2-4n+1},\\ C&=\frac83-\frac{2(n+1)}{3n}\beta,\\ D&=2-\frac{\beta}{2n}.
\end{aligned}
```

The maximizing lines occur in the order $`A,B,C,D`$, with successive switches

**(2)**

```math
\beta_1=\frac{n(2n^2-4n+3)}{2n^3-2n^2+1},\qquad
\beta_2=\frac{8n(n-1)}{8n^2-3n-2},\qquad
\beta_3=\frac{4n}{4n+1}.
```

For $`n\ge3`$ these switches strictly increase. For $`n=2`$, $`\beta_1=\beta_2=2/3`$, and $`B`$ is optimal just at that shared switch. For $`n=1`$ remove $`B`$ and use the switches $`1/2`$ and $`4/5`$. For $`\beta=1`$, the worst-case ratio is zero. The lower bound on the ratio holds for every tie rule. The matching instances keep the given capacities and actual curvatures and have strictly greedy choices.

## Deadline cuts

In the equal-capacity deadline theorem, the first $`n`$ rows use one label, the next $`n`$ rows use another, and the remaining greedy rows can be filled at zero price. The serial deadline theorem gives the same table, since every serial order is admissible for four equal capacities. [Equal-capacity deadline theorem](../k-bp-fixed-n-directions/equal.md) · [Serial deadline theorem](../k-bp-fixed-n-directions/serial.md)

The number of comparison columns with deadline at most $`j`$ is

**(3)**

```math
M_j=j+n\mathbf1_{j\ge n}+n\mathbf1_{j=2n},\qquad 1\le j\le2n.
```

Write the nonincreasing row price as $`b_i=\sum_{j\ge i}u_j`$, where $`u_j\ge0`$. Its sum is $`H=\sum_jj u_j`$ and its first value is $`b_1=\sum_j u_j`$. The price attached to a comparison column is its deadline price. The sum of these prices is $`\sum_j M_j u_j`$. At curvature $`1`$, make the first-deadline column pure complementary with singleton $`b_1`$. The increase in its unpenalized value pays for the increase in the deduction $`\beta\max_o y_o`$, since its previous singletons $`x_o,y_o`$ satisfy $`x_o+y_o\le b_1`$.

For another column, put $`p=b_d`$ for its deadline price and $`s=x_o+y_o`$ for its initial quote. If $`s\lt p`$, use pure complementary singleton $`p`$. If $`s\ge p`$, retain its earliest $`s-p`$ units of incoming sharing, which are available by the deadline, and use singletons $`x_o'=s-p`$ and $`y_o'=p`$. At an earlier competing step $`i`$, the required payment $`(s-b_i)_+`$ is at most $`s-p`$, so truncating the incoming weights preserves the quote bounds. The original coverage singleton is at least $`s-p`$. Reducing it at fixed $`s`$ weakly increases the effective contribution $`s-\beta x_o`$. Consequently each standardized column can have a coverage singleton equal to its shared weight and a complementary singleton equal to its deadline price. For purposes of the upper bound we may use the effective objective

**(4)**

```math
V=\sum_j(M_j-\beta)u_j+rW,
```

where $`W`$ is the total shared coverage. At the beginning of row $`e`$, the already paid sharing is bounded by $`\sum_{h\lt e}b_h`$. A column with deadline $`d_o\gt e`$ can still receive at most $`b_e-b_{d_o}`$, and the other columns must already be fully paid. Evaluating the resulting linear cut on each unit step price gives

**(5)**

```math
W\le\sum_j T_{e;j}u_j,\qquad
T_{e;j}=\begin{cases}j,&j\lt e,\\ e-1+4n-M_j,&j\ge e.\end{cases}
```

The constructions below attain the upper bounds needed at the optimum. For any nonnegative cut weights $`\pi_e`$ with sum one, a sufficient upper certificate for $`V\le RH`$ is

**(6)**

```math
Rj\ge M_j-\beta+r\sum_e\pi_e T_{e;j}\qquad(1\le j\le2n).
```

## Four matching price sequences

In the profiles below, an exponent denotes repetition. Normalize $`b_1=1`$. The $`2n`$ comparison columns due in the first stage all have coverage zero and complementary singleton one. Put the other columns on the second stage's $`n`$ greedy elements and on $`n`$ independent elements due when its label fills. Use each column's deadline price as its complementary singleton. The allocations in the table specify its coverage singleton and its coverage sharing.

| Line | Row prices | Shared coverage and realization |
|---|---|---|
| $`A`$ | $`(1^n,0^n)`$ | Send $`1/2`$ to each of the last $`2n`$ columns during the first stage. Their initial price is $`1/2`$ and their entire coverage is gone before the second stage. |
| $`B`$ | $`(1^n,1/2,d^{n-1})`$, $`d=(n-1)/(2n-1)`$ | Send $`1/2`$ to each of the last $`2n`$ columns in the first stage. The first row of the second stage sends $`1/2-d`$ to each of the $`2n-1`$ later columns, using exactly $`1/2`$ in total. These columns all have initial price one. |
| $`C`$ | $`(1^n,(1/2)^n)`$ | Send $`1/2`$ to each of the last $`2n`$ columns in the first stage. The later rows use private coverage. These columns all have initial price one. |
| $`D`$ | $`(1^{2n})`$ | Give every comparison column pure unit complementary value. Give all positive greedy rows private unit coverage. |

For the first-stage payments, each of its $`n`$ rows sends $`1/(2n)`$ to each of the $`2n`$ later columns. Label the four classes $`1,2,3,4`$ and use labels $`1,2`$ in greedy stages one and two, respectively. Assign the comparison columns on the greedy elements of stages one and two to labels $`3,4`$, respectively. Assign the independent columns to labels $`1,2`$, respectively. Every comparison label uses exactly $`n`$ slots. Shared payments use different elements because the payer row precedes the deadline. They can each be implemented as a separate coverage resource. Private coverage fills the unused row budget.

Give each scheduled greedy action a strictly decreasing positive modular bonus, including the zero-price fillers. Comparison actions have the stated singleton complementary marginals along the greedy path. To implement these, assign a weight $`y_a`$ to each comparison action and zero elsewhere, and use $`g(X)=(\sum_{a\in X}y_a-\beta\max_{a\in X}y_a)/r`$ with empty maximum zero. Thus at each step the scheduled choice is strict. The first-stage comparison columns contain a compatible pair of unit weights witnessing $`\beta`$. Every positive shared column can lose its full coverage after the payment rows, witnessing submodular curvature one. For the unshared profile $`D`$, add a pair of compatible actions on fresh elements sharing a tiny positive coverage resource, scaled below the smallest bonus. Then the greedy order is strict and the curvature is one. Sending the bonuses and witness scale to zero gives the required ratio upper bounds through the feasible comparison assignment.

The pairs $`(H,W)`$ in the four profiles are $`(n,n)`$, $`(n+1/2+(n-1)d,n+1/2)`$, $`(3n/2,n)`$, and $`(2n,0)`$. Substituting them and the deadline-price sums in (4) gives (1).

## Upper bound by certificates at the switches

At $`\beta=0`$, use $`M_j\le2j`$ and $`W\le H`$ in (4) to get $`V/H\le3`$. At $`\beta=\beta_3`$, the $`e=1`$ cut gives $`W\le4n b_1-\sum_j M_j u_j`$. Since $`4nr=\beta`$ at this switch, (4) gives $`V\le\beta\sum_j M_j u_j\le2\beta H`$. This equals $`C(\beta_3)=D(\beta_3)`$. To get the upper certificate for the affine table objective at $`\beta=1`$, for every step $`j`$ one has $`M_j-1\le 2j-1\le (2-1/(2n))j`$. Therefore the endpoint certificate gives the line $`D`$ there.

For the first switch put $`\beta=\beta_1`$ and $`R=A(\beta_1)=B(\beta_1)`$. Take cuts $`e=n+1,n+2`$, with respective weights $`t,1-t`$, where

**(7)**

```math
t=\frac{n^2-n+1}{(n-1)(2n-1)}.
```

These weights are nonnegative for $`n\ge2`$. Substitution gives equality in (6) at $`j=n,n+1,2n`$. For $`j\lt n`$, the slack in (6) is $`(1-\beta/n)j+\beta\gt 0`$. For $`n+2\le j\lt 2n`$, it is $`\beta(n+2n-j)-R(2n-j)`$. If such steps exist, their smallest slack is at $`2n-j=n-2`$, since $`R\gt \beta`$. There it is

**(8)**

```math
\beta(2n-2)-R(n-2)=\frac{n(5n-4)}{2n^3-2n^2+1}\gt 0.
```

For the second switch put $`\beta=\beta_2`$ and $`R=B(\beta_2)=C(\beta_2)`$. Take cuts $`e=n+1,1`$ with respective weights $`t,1-t`$, where $`t=4n/(5n-2)`$. The weights are nonnegative for $`n\ge2`$. Again (6) is tight at $`j=n,n+1,2n`$. For $`j\lt n`$, the slack is $`\beta j+4n^2/(8n^2-3n-2)\gt 0`$. For $`n+1\le j\lt 2n`$, it is $`\beta(n+2n-j)-R(2n-j)`$, which is nonnegative because $`R(n-1)=\beta(2n-1)`$ and $`2n-j\le n-1`$.

The objective of any fixed feasible table is affine in $`\beta`$ at fixed $`H`$. Therefore interpolation between these five upper certificates gives the corresponding line of (1) on each of the four intervals. The explicit price sequences attain the lines. The switches satisfy

**(9)**

```math
\beta_2-\beta_1=\frac{n(n-2)(6n^2-4n+1)}{(8n^2-3n-2)(2n^3-2n^2+1)},\qquad
\beta_3-\beta_2=\frac{12n^2}{(4n+1)(8n^2-3n-2)}.
```

For $`n=1`$, set $`b_1=1`$ and $`b_2=v\in[0,1]`$. The two-cut upper bound is $`W\le\min(1,2(1-v))`$. The resulting upper expression for $`V/H`$ is fractional linear on the intervals with endpoints $`0,1/2,1`$. Its maximum is at one of those endpoints, already attained by profiles $`A,C,D`$. Their lines switch at $`1/2,4/5`$.

For $`\beta=1`$, put a unit complementary reward only on a pair of compatible actions on two distinct elements. Give positive modular bonuses tending to zero to scheduled greedy actions using those two elements with other labels. The two rewarded actions have individual value zero along this schedule, and the greedy result loses their joint reward. A smaller independent pair with shared coverage sets the actual submodular curvature to one. This gives ratio tending to zero while preserving strict choices and the original capacities.

For example, at $`n=3`$ and $`\beta=3/4`$ the three-price profile $`B`$ gives $`R=345/172`$ and $`\Gamma_{4,3}(1,3/4)=43/345`$. The profiles $`A`$ and $`C`$ both give inverse coefficient $`2`$ there.

For each fixed $`0\le\beta\lt 1`$, the first switch tends to one as $`n\to\infty`$. The exact inverse coefficient is therefore $`3-(1+1/n)\beta`$ for all sufficiently large $`n`$, and the equal-direction limit is $`r/(3-\beta)`$.

[Arbitrary capacities](general.md) · [简体中文](four-equal.zh-CN.md)
