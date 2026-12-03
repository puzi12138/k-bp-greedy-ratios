# Exact two-label greedy ratios at submodular curvature one

[简体中文](two-label.zh-CN.md) · [Theorems and reproduction](REPRODUCE.md)

Each element can receive at most one label. Fix two positive integer capacities $`s\le c`$ and actual curvatures $`\alpha=1`$ and $`\beta`$. Greedy chooses a feasible action of largest marginal gain for a normalized monotone objective $`f+g`$. The marginals of $`f`$ decrease and those of $`g`$ increase along compatible extensions. Curvature is measured on the full legal assignment domain. Let $`\Gamma(s,c;1,\beta)`$ be the infimum of the greedy value divided by the positive optimum over finite instances and greedy tie choices.

## Finite formula and switches

For $`0\le\beta\lt 1`$ write $`P=s+c`$, $`F=c-s`$, $`r=1-\beta`$ and $`R=r/\Gamma(s,c;1,\beta)`$. If $`F\ge s`$, then $`R=2+r-\beta/s`$. If $`0\le F\lt s`$, define the following candidates.

**(1)**

```math
\begin{aligned}
T&=\min(s-1,s-F),&
a_t&=\frac{P-1-t}{P-1},&
H_t&=\frac{P-(F+t)a_t}{2},\\ R_t&=1+r+\frac{(\beta s+r(F+t))a_t-\beta}{H_t}
\quad(0\le t\le T),&
R&=\max_{0\le t\le T}R_t .
\end{aligned}
```

When $`T\ge1`$, the optimal indices occur in the order $`T,T-1,\ldots,0`$ as $`\beta`$ increases. Each index uniquely maximizes the candidate values on a nonempty open interval. Exactly two neighboring indices maximize at each switch. To compute the switches, use $`x=P-1-t`$ and define

**(2)**

```math
\begin{aligned}
D(x)&=x^2-(2c-1)x+P(P-1),\\ N_\beta(x)&=(P-1)(rP-\beta)+\beta s x,\\ Q(x,\beta)&=\beta s D(x)-(2x+2-2c)N_\beta(x),\\ \beta_x&=\frac{-Q(x,0)}{Q(x,1)-Q(x,0)}
\quad (P-1-T\le x\le P-2).
\end{aligned}
```

The switch at $`\beta_x`$ connects $`t=P-1-x`$ to $`t-1`$. These rational numbers lie in $`(0,1)`$ and strictly increase with $`x`$. The sign of $`Q(x,\beta)`$ determines whether the candidate at $`x+1`$ exceeds, ties, or falls below that at $`x`$. Binary search finds the maximizing index with $`O(\log(T+1))`$ sign comparisons when $`T\ge1`$.

If $`T=0`$, the sole index is $`t=0`$. In particular, $`(s,c)=(1,1)`$ gives $`\Gamma=r/(2-\beta)`$. Capacities $`(1,c)`$ with $`c\ge2`$ use the case $`F\ge s`$. For $`(3,5)`$ the inverse coefficient is the maximum of $`8/3-\beta`$ and $`(56-26\beta)/19`$. The switch is $`16/21`$ and $`\Gamma(3,5;1,1/2)=19/86`$.

All lower bounds hold for every greedy tie rule. Matching instances keep the prescribed integer capacities and actual curvatures and make every greedy choice strict. At $`\beta=1`$ the infimum is zero.

## A price table for the smaller label first

The finite serial deadline theorem gives an upper bound on $`R`$ by price tables for the two label orders. The table represents feasible comparison actions until their last feasible step, including that step. There is one deadline per step and there are additional deadlines equal to a label's capacity at its saturation step. Keep the earliest $`P`$ deadlines. In the order starting with $`s`$, the cumulative deadline count by the end of step $`v`$ is $`v`$ if $`v\lt s`$ and $`\min(P,v+s)`$ if $`v\ge s`$. In the other order the count is $`v`$ until step $`c`$, when all $`P`$ columns are due. The first order therefore dominates every prefix. Shortening the sorted deadlines and discarding payments at and after the new deadline preserves the numerator and every remaining price constraint. The earlier cutoff also trims unused terminal row prices. [Finite serial deadline theorem, (S3)–(S7)](../k-bp-fixed-n-directions/serial.md)

With coverage and complementary singletons $`x_o,y_o`$, the table numerator is $`r\sum_o x_o+\sum_o y_o-\beta\max_o y_o`$. The row prices $`b_1\ge\cdots\ge b_c\ge0`$ bound the competing values, and row $`i`$ has at most $`b_i`$ of coverage to share with columns due strictly later. For a column $`o`$ with deadline $`j`$, write $`p_o=b_j`$. First replace a column due on step one by pure complementarity weight $`b_1`$. If its old singletons were $`x,y`$, then $`x+y\le b_1`$ and the increase $`b_1-rx-y`$ pays for up to $`\beta(b_1-y)`$ of extra maximum penalty. For each other column with initial price $`v=x+y\ge p_o`$, keep the earliest $`v-p_o`$ units of incoming share. The deadline guarantee makes these units available and gives $`v-p_o\le x`$. Since every earlier quote is at least $`p_o`$, truncation preserves the earlier constraints. Use coverage singleton $`v-p_o`$ and complementary singleton $`p_o`$. If $`v\lt p_o`$, use pure complementary singleton $`p_o`$. These replacements weakly increase the effective comparison value. The maximum complementary singleton is $`b_1`$.

A column with share $`l_o`$ now chooses the bottom segment $`[p_o,p_o+l_o]`$ of $`[p_o,b_1]`$. The amount above $`b_e`$ must have been paid before step $`e`$. The cut at $`e`$ bounds the total share by the earlier supply plus all available height up to $`b_e`$. Conversely, choose the lowest available heights up to the smallest cut, and pay the selected heights from largest to smallest in successive row budgets. Each cut guarantees that the cumulative payment above $`b_e`$ fits before that row. The entire selected segment of a column is thus paid before its deadline. The maximal total sharing $`W`$ and the resulting score are

**(3)**

```math
\begin{aligned}
W&=\min_{1\le e\le c}\left\{\sum_{i\lt e}b_i+\sum_o(b_e-p_o)_+\right\},\\ R_{\mathrm{tab}}&=\frac{B-\beta b_1+rW}{H},
& B&=\sum_o p_o,& H&=\sum_{i=1}^{c}b_i .
\end{aligned}
```

In particular $`W\le H`$. If $`F\gt 0`$, the $`F`$ rows after step $`s`$ contain one deadline each. Clear their prices, whose old sum is $`E`$. This lowers $`B`$ by $`E`$, leaves the earlier cuts weakly larger and sets the later cuts to $`H-E`$. Hence the numerator falls by at most $`(1+r)E`$. A profile with first $`s`$ prices one and later prices zero gives $`H=s`$, $`B=2s`$ and $`W=\min(s,F)`$. Its coefficient exceeds $`1+r`$ by $`\beta(1-1/s)+r\min(s,F)/s\gt 0`$. For any profile of score $`R_{\mathrm{tab}}\gt 1+r`$, clearing a tail of cost $`E\gt 0`$ increases the score by at least $`[R_{\mathrm{tab}}-(1+r)]E/(H-E)`$. Thus the maximization can use zero tail prices. When $`F=0`$ the table already ends at step $`s`$.

With tail prices zero, $`B=H+s b_s`$. If $`F\ge s`$, normalize $`b_1=1`$ and use $`H\le s`$, $`B\le2H`$ and $`W\le H`$ to obtain $`R_{\mathrm{tab}}\le2+r-\beta/s`$. The unit-price prefix attains this coefficient. If $`F\lt s`$, a profile with $`b_s=0`$ has coefficient at most $`1+r`$. The unit-price prefix attains at least $`1+r`$, including when $`\beta=0`$ and $`F=0`$. It suffices to consider $`b_s\gt 0`$.

## The finite candidates from a backward recurrence

Normalize $`b_s=1`$ and let $`U=H-W`$. For $`e\lt s`$ the height term in the cut is $`(P-e)b_e-\sum_{i=e+1}^s b_i-s`$. There is one deadline at each of these positive steps before $`s`$, $`s`$ extra deadlines at $`s`$, and $`F`$ zero-price columns. The cut at $`s`$ has height term $`F`$. Substitution into (3) gives

**(4)**

```math
\begin{aligned}
R_{\mathrm{tab}}&=1+r+\frac{s-\beta b_1-rU}{H},&
U&=H-W,\\ U&\ge (1-F)_+,&
b_e&\ge\frac{s+2\sum_{i=e+1}^s b_i-U}{P-e-1}
\quad(1\le e\lt s).
\end{aligned}
```

We can restrict $`U`$ to $`[(1-F)_+,s-F]`$. If a profile has $`U\gt s-F`$, the unit-price prefix uses $`H=s`$, $`b_1=1`$ and $`U=s-F`$, all weakly smaller than the original quantities. Its score is at least that of the original if the increment over $`1+r`$ was positive, and otherwise it already reaches $`1+r`$.

For fixed $`U`$ in this interval, monotonicity of the bounds in the later prices gives the componentwise least nonincreasing profile by backward induction.

**(5)**

```math
\widehat b_s=1,\qquad
\widehat b_e=\max\left\{\widehat b_{e+1},
\frac{s+2\sum_{i=e+1}^s \widehat b_i-U}{P-e-1}\right\}
\quad(e=s-1,\ldots,1).
```

This minimizes both $`b_1`$ and $`H`$. Thus it suffices for maximizing the increment in (4) whenever that increment is positive. Also $`\widehat H\ge s\ge U`$, and (4) guarantees feasibility of sharing $`\widehat H-U`$.

To evaluate the recurrence, count rows backwards from its last row. If the previous $`\ell-1`$ rows in this order have price one, the fractional term for the $`\ell`$-th row exceeds one exactly when $`\ell\gt F+U`$. Once the fraction becomes active at row $`e`$, the fraction at row $`e-1`$ is $`\widehat b_e(P-e+1)/(P-e)`$ and remains active. On each interval $`p\le F+U\le p+1`$ the first active term and all its predecessors are affine in $`U`$. The price sum and the first price are therefore affine there. The score in (4), which has positive denominator, attains its maximum on each interval at an endpoint. When the interval for $`U`$ is a singleton, use its sole endpoint.

The endpoint profiles follow by starting with $`p`$ unit-price rows at the end and applying the recurrence to every earlier row.

**(6)**

```math
\widehat b_i=\max\left\{1,\frac{P-i}{c+p-1}\right\}
\quad(1\le i\le s),\qquad U=p-F,\qquad
\max(1,F)\le p\le s .
```

Putting $`t=s-p`$ yields exactly $`0\le t\le T`$. After rescaling to $`b_1=1`$, the final plateau is $`a_t`$, the sum of prices is $`H_t`$, and the deficit $`U`$ becomes $`(s-F-t)a_t`$. Substitution in (4) gives (1) as an upper bound. For $`F=0`$ the final plateau has at least one row. For $`0\lt F\lt s`$, the index $`t=s-F`$ is permitted and yields full sharing $`W=H_t`$.

## Matching at prescribed capacities and curvatures

The scheduled first $`s`$ greedy actions fill the smaller label on distinct elements. Give each of these elements a comparison action on the larger label. Add $`s`$ independent comparison actions on the smaller label and $`F`$ independent comparison actions on the larger one. This comparison is feasible. The first $`2s`$ actions have the specified early deadlines and the last $`F`$ can stay feasible until the larger label fills.

For each $`t`$ in (1) use the prices in (7). Give each early comparison column with deadline $`j`$ a complementary singleton $`y_o=b_j`$ and a coverage singleton $`1-b_j`$. Each of the last $`F`$ columns has $`y_o=0`$ and coverage singleton one. For every $`i\le t`$, row $`i`$ pays $`1/(P-1)`$ to each of the $`P-i`$ later columns. Their residual quotes at step $`t+1`$ all equal $`a_t`$. Assign the remaining $`a_t`$ payment for each of the $`F`$ late columns to a separate row among the remaining $`s-t`$ positive rows. This fits because $`F\le s-t`$. At step $`s+1`$ every still-feasible comparison has zero marginal, and this continues until the larger label fills. For $`F\ge s`$ use a prefix with price one, pure unit complementarity on the early columns, and $`s`$ distinct late columns each sharing a full unit with one prefix row.

Each payment is a separate coverage resource shared by its row and column. They use distinct elements, since a row only pays a column with a later deadline. Give private coverage to each row for its unused price. The $`y_a`$ in (7) are the stated comparison weights and zero on other actions.

**(7)**

```math
b_i=\begin{cases}
(P-i)/(P-1),&1\le i\le t,\\ a_t,&t\lt i\le s,\\ 0,&s\lt i,
\end{cases}
\qquad
g(X)=\frac{\sum_{a\in X}y_a-\beta\max_{a\in X}y_a}{r},
\qquad\max\varnothing=0 .
```

Along the greedy schedule the background has no complementary weights, so $`g`$ has marginal $`y_o`$ at a competing action. More generally, if the background maximum is $`m`$, the marginal for weight $`y`$ is $`[y-\beta(y-m)_+]/r`$. It increases with $`m`$ and ranges from $`y`$ to $`y/r`$. Two compatible comparison actions have positive weights, and adding the lesser after the greater attains curvature $`\beta`$. A positive, fully shared column witnesses $`\alpha=1`$. If all sharing is zero, two fresh compatible actions sharing a tiny positive coverage resource witness curvature one.

Fill the remaining larger-label slots with scheduled zero-price actions. Add strictly decreasing positive modular bonuses to all scheduled actions, with sum tending to zero. Any extra curvature witness has marginal below the smallest bonus. The bonuses make each scheduled choice strict. The greedy value tends to the sum of row prices. The constructed comparison is worth $`(B-\beta+rW)/r`$, so the optimum is at least this large. For $`\beta=1`$, use a pure reward for choosing two compatible actions on distinct elements and different labels. The two scheduled greedy actions occupy their elements using the opposite labels and vanishing positive modular bonuses. Add an independent smaller shared coverage witness and fill the remaining capacities with bonuses tending to zero. The comparison retains its pair reward while the greedy value tends to zero.

## Ordering the phases

Under $`T\ge1`$, the admissible $`x`$ satisfy $`x\ge c`$ and $`s\ge2`$. Substituting $`F+t=2c-1-x`$ into (1) gives

**(8)**

```math
\begin{aligned}
D(x)&=2(P-1)H_t,& R_t&=\beta+\frac{2N_\beta(x)}{D(x)},\\ Q(x+1,\beta)-Q(x,\beta)&=-2N_\beta(x+1),&
Q(P-2,1)&=2(2s-1)(P-1).
\end{aligned}
```

Here $`D(x)\gt 0`$ and $`N_\beta(x)\gt 0`$ for $`0\le\beta\le1`$, since its endpoint values are $`P(P-1)`$ and $`sx-(P-1)\ge(s-1)(c-1)\gt 0`$. The two adjacent candidates have difference of the sign of $`Q(x,\beta)`$ by cross multiplication. The first identity for $`Q`$ in (8) makes these signs change from positive to negative at most once as $`x`$ increases, with at most one zero. At $`\beta=0`$ each adjacent comparison is negative because $`2x+2-2c\gt 0`$. At $`\beta=1`$ every comparison is at least the last one in (8), hence positive. Each comparison is affine in $`\beta`$ and has its switch (2) in $`(0,1)`$. At $`\beta_x`$, the next comparison remains strictly negative, so $`\beta_{x+1}\gt \beta_x`$. This proves the full sequence of optimal indices and the claim about neighboring ties. The endpoint $`\beta=1`$ here evaluates the candidate lines to establish their order on $`\beta\lt 1`$.

## First correction under proportional scaling

Fix $`s,c,\beta`$ with $`\beta\lt 1`$. If $`c\ge2s`$, the coefficient at $`(ks,kc)`$ is $`2+r-\beta/(ks)`$ for every positive integer $`k`$. Otherwise use the following functions.

**(9)**

```math
\begin{aligned}
a(x)&=1-\frac{x-F}{P},&
A(x)&=\beta s+rx,& L(x)&=P-xa(x),\\ J(x)&=1+r+\frac{2A(x)a(x)}{L(x)},&
G(x)&=r(P+F-2x)+\beta s\bigl(a(x)^2-1\bigr),
\qquad F\le x\le s .
\end{aligned}
```

The unique maximizer of $`J`$ is $`x_*=s`$ when $`2rF\ge\beta s(1-a(s)^2)`$. Otherwise it is the unique root of $`G`$ in $`(F,s)`$. Indeed $`J'`$ has the sign of $`G`$, and $`G(F)=2rs\gt 0`$ and $`G'(x)\le-2r`$. Write $`J_*=J(x_*)`$, $`A_*=A(x_*)`$ and $`L_*=L(x_*)`$. Then

**(10)**

```math
\begin{aligned}
\frac{r}{\Gamma(ks,kc;1,\beta)}
 &= J_*-\frac{2}{k}\left(\frac{\beta}{L_*}
     +\frac{A_*(x_*-F)}{P L_*^2}\right)+O(k^{-2}),\\ \Gamma(ks,kc;1,\beta)
 &= \frac r{J_*}+\frac{2r}{kJ_*^2}\left(\frac{\beta}{L_*}
     +\frac{A_*(x_*-F)}{P L_*^2}\right)+O(k^{-2}).
\end{aligned}
```

To prove this, in (1) with capacities $`(ks,kc)`$ set $`x=F+t/k`$. The mesh has spacing $`1/k`$ and omits $`s`$ only if $`F=0`$. The candidate is $`J_k(x)`$, with the uniform expansion

**(11)**

```math
a_k(x)=1-\frac{x-F}{P-1/k},\qquad
J_k(x)=1+r+\frac{2[A(x)a_k(x)-\beta/k]}{P-xa_k(x)}
 =J(x)-\frac2k\left(\frac{\beta}{L(x)}
 +\frac{A(x)(x-F)}{P L(x)^2}\right)+O(k^{-2}).
```

The denominators are uniformly bounded away from zero for all large $`k`$. The same smooth expressions give $`J_k'-J'=O(1/k)`$ uniformly. If $`G(s)\lt 0`$ or $`G(s)=0`$, strict decrease of $`G`$ places every maximizing mesh point within $`O(1/k)`$ of $`x_*`$. Since $`J'(x_*)=0`$ in both cases, this displacement costs only $`O(k^{-2})`$, including when the mesh omits $`s`$. In the remaining case $`G(s)\gt 0`$, $`F\gt 0`$ and $`J_k`$ is increasing for all large $`k`$. The endpoint $`s`$ is then available and maximizes. Applying the uniform expansion and inverting yields (10). In this case the coefficient of $`1/k`$ in the ratio is positive. For $`\beta\gt 0`$ the term $`\beta/L_*`$ is positive. For $`\beta=0`$ the maximizer is $`x_*=s\gt F`$, so the term involving $`A_*(x_*-F)`$ is positive.

[简体中文](two-label.zh-CN.md) · [Theorems and reproduction](REPRODUCE.md)
