# Finite capacity bounds at submodular curvature one

**English** · [简体中文](alpha-one-partition.zh-CN.md)

Fix $`N\ge2`$, a positive integer capacity vector $`C=(C_1,\ldots,C_N)`$, and actual curvatures $`\alpha=1`$, $`0\le\beta\lt 1`$. Each element can receive at most one label. Greedy repeatedly takes a feasible action of largest marginal gain for $`h=f+g`$, with both components normalized and monotone. The marginals of $`f`$ decrease and those of $`g`$ increase along compatible extensions. Let $`\Gamma(C;1,\beta)`$ be the infimum of the greedy value divided by the positive optimum over finite instances and greedy tie orders at these capacities and curvatures. Write

```math
r=1-\beta,\qquad P=\sum_{i=1}^N C_i,\qquad
K=\max_{I\subseteq\{1,\ldots,N\}}\min\left\{\sum_{i\in I}C_i,\ \sum_{i\notin I}C_i\right\}.
```

Thus $`1\le K\le P/2`$. The following upper bound on the inverse coefficient holds for every capacity vector.

**(1)**

```math
\frac{r}{\Gamma(C;1,\beta)}
\le
\begin{cases}
2+r-\beta/K,\qquad P\ge 3K,\\ 2+r-3\beta/P,\qquad P\lt 3K,\ rP\ge\beta,\\ 2-\beta/K+r(P-2K)/K,\qquad P\lt 3K,\ rP\le\beta.
\end{cases}
```

The bound is sharp in the first and third cases for every $`C`$. It is also sharp in the second case when the capacities are equal and $`N\ge5`$. For $`P\lt 3K`$ and $`0\lt \beta\lt P/(P+1)`$, the nested capacity condition (8) characterizes exactly which capacity vectors attain the second line. The guarantee applies to every greedy tie rule. Strictly greedy finite instances with the given capacities and exact curvatures approach each stated sharp value.

## Bounds from the deadlines

Consider any serial deadline list for $`C`$, with one comparison column due at each step of the serial order and extra columns due when a label fills. The extra multiplicity equals the capacity of the label that fills. Keep only the first $`P`$ columns, as in the finite deadline theorem. That theorem bounds $`r/\Gamma(C;1,\beta)`$ above by the largest table coefficient over all label orders, including those whose serial deadlines are only used as a relaxation. Write $`D`$ for the last retained deadline, $`d_o`$ for the deadline of column $`o`$, and $`b_1\ge\cdots\ge b_D\ge0`$ for the row prices. Rescale so $`b_1=1`$. Define

```math
p_o=b_{d_o},\qquad H=\sum_{h=1}^D b_h,\qquad B=\sum_{o=1}^P p_o .
```

For $`0\le t\le D`$, let $`M(t)`$ count the retained deadlines at or before $`t`$ and $`s(t)`$ total the capacities of the labels completed by that step. Then $`s(t)\le t`$, and

**(2)**

```math
M(t)\le\min(P,t+s(t)),\qquad M(t)-t\le \min(s(t),P-t)\le K.
```

Indeed $`s(t)`$ is the capacity of a subset and $`P-t\le P-s(t)`$. Also $`M(t)\le2t`$. Each normalized nonincreasing price sequence is a convex combination of unit step sequences with breakpoint $`t`$, whose values of $`B,H`$ are $`M(t),t`$. Equivalently the weight of the breakpoint $`t`$ is $`b_t-b_{t+1}`$, with $`b_{D+1}=0`$. This proves $`B\le\min(2H,H+K,P)`$. [Serial deadline theorem, (S3)–(S6)](../k-bp-fixed-n-directions/serial.md)

The table objective is $`V=\sum_o(rx_o+y_o)-\beta z`$, where $`x_o,y_o`$ are the coverage and complementarity singletons and $`z`$ can be taken as $`\max_o y_o`$. A column due on step one receives no shared weight. Replacing its weights $`(x,y)`$ by $`(0,1)`$ increases $`rx+y`$ by at least $`\beta(1-y)`$, since $`x+y\le1`$. This pays for the possible increase of the maximum penalty. We can take $`z=1`$.

For any remaining column let $`s=x+y\le1`$ be its initial price and $`p`$ its deadline price. When $`s\lt p`$, replacing the column by $`x=0,y=p`$ and discarding its shared weights is feasible and weakly increases its contribution. When $`s\ge p`$, its deadline constraint entails an incoming amount at least $`s-p`$. Keep only the earliest $`l=s-p`$ units of incoming weights. Before any competing step $`j`$, the original accumulated payment is at least $`(s-b_j)_+`$, and this required amount is at most $`l`$. Keeping the earliest units therefore preserves the price constraints. Set $`x=l,y=p`$. The column budget at $`\alpha=1`$ is then tight. Its old $`x`$ was at least $`l`$, so reducing $`x`$ at fixed $`s`$ weakly increases the contribution $`s-\beta x`$.

After these replacements each column uses exactly $`l_o`$ units of shared weight and contributes $`p_o+r l_o`$, with $`0\le l_o\le1-p_o`$. The total row supply is $`H`$. This proves the bound

**(3)**

```math
V\le B-\beta+r\min(H,P-B).
```

From (2)–(3), when $`H\le K`$ we have $`V/H\le2+r-\beta/H`$. When $`H\ge K`$, we have $`V/H\le1+r+(K-\beta)/H`$. Both are at most $`2+r-\beta/K`$.

If $`P\lt 3K`$, then $`P/3\lt K`$. In the first range below use $`B\le2H`$ and the row supply. In the other ranges use $`V\le rP+\beta B-\beta`$ from (3), with $`B\le2H`$ or $`B\le H+K`$, respectively.

**(4)**

```math
\frac VH\le
\begin{cases}
2+r-\beta/H,\qquad H\le P/3,\\ 2\beta+(rP-\beta)/H,\qquad P/3\le H\le K,\\ \beta+[rP+\beta(K-1)]/H,\qquad H\ge K .
\end{cases}
```

The first expression is nondecreasing in $`H`$ and the third is nonincreasing. At the two common endpoints these three expressions agree. The middle expression is nonincreasing when $`rP\ge\beta`$ and nondecreasing when $`rP\le\beta`$. The resulting upper bounds are the second and third lines of (1).

## Sharpness from a capacity partition

Choose a subset of labels of total capacity $`K`$. The other labels have total capacity $`P-K\ge K`$. Choose $`K`$ distinct greedy elements. On each, specify a greedy action in the first group and a comparison action in the second group. Across the $`K`$ greedy actions use every first-group slot. Give each comparison action complementarity singleton one. Introduce $`K`$ independent comparison elements, again with unit complementarity singletons, and assign these $`K`$ columns to all the slots in the first group. The $`2K`$ comparison actions are compatible and fit within the capacities.

Put $`L=\min(K,P-2K)`$. On $`L`$ more independent elements choose a comparison action in the second group for each element, using slots left over from the $`K`$ original comparison actions there. Each of these last $`L`$ actions shares a separate unit coverage resource with a different scheduled first-group greedy action. Each other scheduled first-group greedy action receives a private unit of coverage. Use the supermodular function

```math
g(X)=\frac{\sum_{a\in X}y_a-\beta\max_{a\in X}y_a}{r},\qquad \max_{a\in\varnothing} y_a=0 ,
```

where the only nonzero $`y_a`$ belong to the $`2K`$ unit complementarity actions. The first-group greedy actions have unperturbed marginal one. The comparison actions have marginal at most one while these greedy actions are taken. Afterward the $`2K`$ positive-complementarity actions are blocked by labels or occupied elements, and the $`L`$ other comparison actions have lost all their coverage value. Fill the remaining capacities with zero-price rows on fresh elements.

Give the scheduled greedy actions strictly decreasing positive modular bonuses, including the fillers, and send the bonuses to zero. At each step the scheduled action then strictly beats all competitors. Two compatible unit complementarity actions attain $`\beta`$, since the marginal of the second is $`1/r`$ after the first. The fully shared pairs attain $`\alpha=1`$ when $`L\gt 0`$. If $`L=0`$, use two fresh compatible actions that share a positive coverage resource of arbitrarily small weight, smaller than the least scheduled bonus. The pair can use two different existing labels. Its two singletons are equal to the common weight, and each action has zero $`f`$-marginal in the background consisting of the other. The comparison assignment retains its value. Thus the effective comparison value divided by the limiting greedy value is

**(5)**

```math
\frac{2K-\beta+rL}{K}=2-\beta/K+rL/K.
```

When $`P\ge3K`$, $`L=K`$. When $`P\lt 3K`$, $`L=P-2K`$. Equation (5) matches the first and third lines of (1) in their respective ranges. For three equal capacities $`n`$, $`P=3n`$ and $`K=n`$, so this proves the exact endpoint formula $`r/(2+r-\beta/n)`$ for all $`n\ge1`$.

## Sharpness for equal capacities with at least five labels

Let every capacity be $`n`$, with $`N\ge5`$ and $`rP\ge\beta`$. Then $`K=n\lfloor N/2\rfloor`$ and $`P\lt 3K`$. Set $`\ell=\lfloor N/3\rfloor`$ and $`\theta=N/3-\ell`$. Use the exact equal-capacity deadline table. Give the first $`\ell`$ stages of $`n`$ rows each price one. If $`\theta\gt 0`$, give the next stage of $`n`$ rows price $`\theta`$. Every remaining row has price zero. All positive stages occur among the first $`\lfloor N/2\rfloor`$ stages and have $`n`$ extra columns due at their final row. In particular

**(6)**

```math
H=n(\ell+\theta)=P/3,\qquad B=2H .
```

Make $`x_o=1-p_o`$ and $`y_o=p_o`$, so every column begins at price one and requires exactly $`1-p_o`$ units of sharing. When $`\theta=0`$, the $`P-2\ell n=\ell n`$ zero-deadline-price columns each receive one unit out of the first $`\ell n`$ rows. Their deadlines follow those rows. All other columns need zero sharing.

When $`\theta\gt 0`$, first give $`1-\theta`$ units of sharing to each of the $`P-2\ell n`$ columns due after the price-one block. This pays for the drop to $`\theta`$ before the middle stage begins. The required amount fits because

**(7)**

```math
(P-2\ell n)(1-\theta)\le \ell n
\quad\Longleftrightarrow\quad
\ell\ge3(1-\theta).
```

For $`\theta=1/3`$ the hypothesis $`N\ge5`$ gives $`\ell\ge2`$, and for $`\theta=2/3`$ it gives $`\ell\ge1`$. The columns due at price $`\theta`$ now have their full incoming share. For the later columns, use any unused first-block supply and the middle-stage supply to send the remaining $`\theta`$ per column before the zero-price block. The total shares required are $`P-B=H`$, so all these payments fit. Both sets of payments precede the affected deadlines and give the required inequalities at every step.

There are columns with $`y_o=1`$, hence the table achieves $`V=B-\beta+rH`$. By (6) its coefficient is $`2+r-3\beta/P`$. The equal-capacity realization gives strict greedy instances at the specified capacities and actual curvatures, proving the second line of (1) in this case. [Equal-capacity deadline theorem, (E1)–(E2)](../k-bp-fixed-n-directions/equal.md)

## When the second bound is sharp

Take $`P\lt 3K`$ and $`0\lt \beta\lt P/(P+1)`$, so $`rP\gt \beta\gt 0`$. Then $`r/\Gamma(C;1,\beta)=2+r-3\beta/P`$ if and only if there are nested sets of labels $`I\subseteq J`$, of respective total capacities $`s,t`$, satisfying

**(8)**

```math
s\le P/3\le t\le P/2,\qquad t\le (P+s)/3.
```

Suppose the bound is sharp. The maximum of the serial relaxations equals the upper bound by (S5) and (1), and is attained in the compact normalized feasible set of some order. For this table set $`b_1=1`$ and standardize the columns as in (3). The strict monotonicities in (4) force $`H=P/3`$. Both $`B\le2H`$ and the total shared-weight bound $`W\le H`$ must be equalities, since $`V=B-\beta+rW`$. Thus $`W=P-B`$, and every column has $`l_o=1-p_o`$ and initial price one.

Let $`\lambda_j=b_j-b_{j+1}`$, with $`b_{D+1}=0`$. Since $`B=2H`$, each $`\lambda_j\gt 0`$ has $`M(j)=2j`$. By (2), at such a $`j`$ the set of completed labels has capacity $`j`$ and $`j\le P/2`$. Its set of completed labels is nested in those at subsequent steps. At step $`v+1`$, all columns with earlier deadlines have received their full sharing, and all other columns have received at least $`1-b_{v+1}`$. Hence

**(9)**

```math
\begin{gathered}
H=W\le\sum_{h=1}^v b_h+\sum_o (b_{v+1}-p_o)_+,\\ 0\le\sum_{j\gt v}(P+v-3j)\lambda_j\qquad (0\le v\lt D).
\end{gathered}
```

In the second line, the first term on the preceding right-hand side is $`\sum_j\min(v,j)\lambda_j`$, and the second is $`\sum_{j\gt v}(P-M(j))\lambda_j`$. If any $`j=P/3`$ has positive weight, its completed labels give $`s=t=P/3`$. Otherwise the weighted mean $`\sum_j j\lambda_j=P/3`$ has consecutive supporting indices $`s\lt P/3\lt t`$ on its two sides. Using $`v=s`$ in (9) forces $`t\le(P+s)/3`$. Their completed label sets give (8).

Conversely, if a label set has capacity $`P/3`$, apply the capacity partition construction with that set as the first group. It uses $`P/3`$ greedy rows at price one, $`2P/3`$ unit complementarity columns, and $`P/3`$ fully shared coverage columns. This includes $`s=t=P/3`$.

For $`s\lt P/3\lt t`$, put $`\theta=(P/3-s)/(t-s)`$. Fill $`I`$ using $`s`$ greedy rows of price one, then fill $`J\setminus I`$ using $`t-s`$ greedy rows of price $`\theta`$. Give each row a same-element comparison action on a label outside $`J`$. Add one independent comparison action per slot of $`J`$. The labels outside $`J`$ have $`P-t\ge t`$ slots for the same-element actions and $`P-2t`$ slots left for independent comparison actions. The two comparison actions associated with each row in $`I`$ have unit complementarity weight and zero coverage. The two associated with each row in $`J\setminus I`$ have complementarity weight $`\theta`$ and coverage $`1-\theta`$. The remaining $`P-2t`$ actions have unit coverage and zero complementarity.

Each action outside the first $`2s`$ comparison actions receives $`1-\theta`$ units of sharing from the first stage, which fits by $`(P-2s)(1-\theta)\le s`$ from (8). Then give each of the last $`P-2t`$ actions its remaining $`\theta`$ units. These payments use the remaining first-stage supply and the second-stage supply. They fit because the total comparison coverage equals the total greedy price $`P/3`$. Each shared resource uses one row and one comparison action, on distinct elements. At the beginning of the second stage the first $`2s`$ comparison actions have lost feasibility through an element conflict or label saturation, and each still-feasible comparison has price at most $`\theta`$. After the second stage any remaining feasible comparison action has zero marginal. Complete the greedy path with the same vanishing bonuses as before. The first $`2s`$ actions contain a compatible pair of unit complementarity weights, since (8) gives $`s\gt 0`$ when $`t\gt P/3`$. They witness $`\beta`$. Also $`t\le(P+s)/3\lt P/2`$, so there is a final unit coverage column. It lies on a label outside $`J`$ and can be added to the background of positive-price greedy actions, where its $`f`$-marginal is zero. This witnesses $`\alpha=1`$. The total deadline-price contribution of the comparison is $`B=2s+2\theta(t-s)=2P/3`$ and its effective value is $`B-\beta+rP/3`$. Its limiting ratio gives the stated equality.

With four equal capacities $`n`$, the only two possible total capacities bracketing $`P/3=4n/3`$ in (8) would be $`s=n,t=2n`$. They violate $`2n\le(4n+n)/3`$, so the coefficient is strictly below $`2+r-3\beta/P`$ throughout $`0\lt \beta\lt P/(P+1)`$.

## Example

With five unit capacities and $`\beta=1/5`$, the retained row prices are $`(1,2/3,0)`$ and the deadlines are $`(1,1,2,2,3)`$. The first row shares $`1/3`$ with each of the last three columns. The second row shares $`2/3`$ with the final column. This yields $`r/\Gamma=67/25`$ and the sharp greedy ratio $`20/67`$.
