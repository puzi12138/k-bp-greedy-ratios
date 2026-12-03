# An ordered-cut formula for three equal label capacities

**English** · [简体中文](three-ordered-profiles.zh-CN.md)

Each of three labels has capacity $`n\ge1`$, and each element can receive at most one label. Greedy repeatedly chooses a feasible assignment of largest marginal gain. The objective $`h=f+g`$ is normalized and monotone. Marginals of $`f`$ decrease along compatible extensions, and marginals of $`g`$ increase. The actual curvatures $`\alpha,\beta`$ are measured on the full assignment domain. Let $`\Gamma_{3,n}(\alpha,\beta)`$ be the infimum of the greedy value divided by a positive optimum over finite instances and all tie choices at the specified capacities and curvatures. Throughout the formula below, assume

```math
0\le\beta\lt \alpha\lt 1,\qquad q=1-\alpha,\qquad r=1-\beta,\qquad \mu=1-\beta/\alpha,\qquad D=2n.
```

**Theorem.** For fixed $`n,\alpha`$, the rule in §2 generates fewer than $`13^{2n}`$ candidates, counting repetitions. Each candidate is specified by the lengths of its constant-price plateaus and a list of cuts with both indices nondecreasing. Determinants and finite comparisons give its two coefficients $`a,c`$. The set of candidates is independent of $`\beta`$, and

**(1)**

```math
\boxed{\displaystyle
\frac{r}{\Gamma_{3,n}(\alpha,\beta)}
=\max_{\text{retained candidates}}(a-c\beta).
}
```

The resulting guarantee holds for every finite instance and every tie rule. A strictly greedy family with the given integer capacities and actual curvatures approaches the ratio. The formula also applies at parameters for which the two-price profile is suboptimal. [Two-price criterion and curvature endpoints](../k-bp-three-two-level.md)

## 1. Linear cuts for fixed prices

The finite deadline theorem gives a table with one comparison column due at each step $`1,\ldots,D`$ and $`n`$ additional columns due at step $`n`$. A comparison action is still eligible at its deadline. Write $`M(0)=0`$, $`M(j)=j+n\mathbf 1_{\{j\ge n\}}`$, and $`m_j=M(j)-M(j-1)`$. For any nonincreasing row prices $`b_1,\ldots,b_D\ge0`$ with $`H=\sum_h b_h\gt 0`$, the fixed-price coefficient is $`V=\sum_jm_jb_j-\beta b_1+\mu W`$, where the attainable shared weight $`W`$ is

**(2)**

```math
W=\min_{1\le e\le D}\left[
\alpha\sum_{h\lt e}b_h+
\sum_{i\gt e}m_i\min\{b_e-b_i,\alpha b_i/q\}\right].
```

The deadline extraction includes arbitrary greedy trajectories, saturation orders, and actions common to the greedy and optimum assignments. In the reverse direction, the deadline theorem realizes any feasible table through pairwise shared coverage and vanishing perturbations for strict greedy choices and actual curvatures. The worst inverse coefficient is therefore $`\sup V/H`$. [Finite deadline theorem (S3)–(S8)](../k-bp-fixed-n-directions/serial.md) · [Attainability of (2), §1](../k-bp-three-two-level.md#1-eliminating-shared-weights-at-fixed-prices)

Normalize $`b_1=1`$ and let $`u_j=b_j-b_{j+1}`$, using $`b_{D+1}=0`$. Then $`u_j\ge0`$, $`\sum_j u_j=1`$, $`H=\sum_j j u_j`$, and $`\sum_i m_i b_i=\sum_j M(j)u_j`$. For $`1\le e\le k\le D`$ define

**(3)**

```math
T_{ek;j}=
\begin{cases}
\alpha j,\qquad j\lt e,\\ \alpha(e-1)+(M(k)-M(j))_++(\alpha/q)(M(j)-M(k))_+,\qquad j\ge e.
\end{cases}
\qquad
W=\min_{1\le e\le k\le D}T_{ek}\cdot u .
```

Here $`z_+=\max(z,0)`$. In (2), the first argument of the inner minimum is active for $`b_i\ge q b_e`$, and the second is active for $`b_i\le q b_e`$. Monotonicity lets one select the first argument for $`e\lt i\le k`$ and the second for $`i\gt k`$. At least one choice of $`k`$ minimizes all summands simultaneously, including when a price equals the threshold. Evaluating this linear cut on the unit step $`b_i=\mathbf 1_{\{i\le j\}}`$ gives its coefficient $`T_{ek;j}`$.

## 2. Generating the candidates

1. Choose a nonempty price-drop support $`J=\{j_1\lt \cdots\lt j_m\}\subseteq\{1,\ldots,D\}`$, with $`j_0=0`$. For each positive plateau, let $`s_i=j_{i-1}+1`$ be its first step and $`j_i`$ its last step. Prices after $`j_m`$ are zero.
2. Choose $`m`$ distinct pairs $`(e_h,k_h)`$, with each coordinate nondecreasing in $`h`$. Each $`e_h`$ is a plateau start, each $`k_h`$ is a plateau end, and $`e_h\le k_h`$ and $`e_h\le s_h`$. A start may occur at most twice. If it occurs twice, the associated ends must be adjacent members of $`J`$.
3. Form the $`m\times m`$ matrix whose first row consists of ones. Row $`h`$, for $`2\le h\le m`$, is $`T_{e_h k_h}-T_{e_1 k_1}`$ restricted to $`J`$. For a nonzero determinant, solve for $`u_J`$ with right-hand side $`(1,0,\ldots,0)^\top`$, and set coordinates outside $`J`$ to zero. Keep the solution if $`u_J\gt 0`$ coordinatewise and $`w=T_{e_1 k_1}\cdot u=\min_{e\le k}T_{ek}\cdot u`$.
4. Use the following coefficients in (1).

**(4)**

```math
a=\frac{\sum_j M(j)u_j+w}{\sum_j j u_j},
\qquad
c=\frac{1+w/\alpha}{\sum_j j u_j}.
```

For rational $`\alpha`$, the procedure uses exact rational arithmetic. For real $`\alpha`$, the matrix entries and (4) are rational functions of $`\alpha`$ on the domain specified by the determinant and feasibility tests. Run the same rule at singular parameter values. A singular choice of rows is skipped, and the completeness proof guarantees an invertible choice at an optimal vertex, including at degenerate parameters.

## 3. Completeness and the count

Use the compact polytope $`\sum_j u_j=1,\ u\ge0,\ -1\le w\le T_{ek}\cdot u`$ for all cuts. Since $`1\le H\le D`$, the quotient of two affine functions at a convex combination of vertices is the weighted average of their quotients with weights proportional to the denominators. Hence $`V/H`$ has a maximizing vertex. At any such vertex $`w=W\ge0`$ because $`\mu\gt 0`$. On the positive support $`J`$, the normalization leaves $`m`$ degrees of freedom in $`(u_J,w)`$. The vertex therefore has $`m`$ tight cut equations whose normals are independent modulo the normalization. Otherwise there would be a nonzero feasible perturbation of both signs.

**The first index.** If a step $`e`$ belongs to a positive plateau that starts at $`s_i`$, its fixed-$`e`$ minimum exceeds the one at $`s_i`$ by $`\alpha(e-s_i)b_e`$. All columns due after $`s_i`$ within this plateau have zero contribution to the inner minimum. If the final positive plateau has length $`L`$ and price $`p`$, its first-step cut is $`\alpha(H-Lp)`$, whereas each step of the subsequent zero plateau has minimum cut $`\alpha H`$. Thus tight cuts can start only at the first step of a positive plateau, and $`\sigma=\alpha H-W\gt 0`$.

**The second index.** For a tight start $`e`$, the integers minimizing its cut range from $`k_-=\max\{j:b_j\gt q b_e\}`$ to $`k_+=\max\{j:b_j\ge q b_e\}`$. Both are positive plateau ends. If they differ, they are adjacent members of $`J`$. On this interval, the coefficient in (3) for each $`j\in J`$ is affine as a function of $`M(k)`$, because no plateau end lies strictly between $`k_-`$ and $`k_+`$. Each intervening restricted row is therefore a convex combination of the two endpoint rows. The same combination applies to their cut equations in $`(u_J,w)`$. Keeping only the endpoints preserves the necessary span and hence the necessary rank. At successive tight starts the positive prices strictly decrease, so their threshold intervals for $`k`$ are ordered from left to right. This lets us order a full-rank choice by both indices. Repeating a start forces a later plateau price equal to $`q`$ times the price at that start.

**The number of starts in each prefix.** Normalize instead by $`\sigma=1`$. Write $`P_i`$ for the $`i`$-th positive plateau price, $`L_i=j_i-j_{i-1}`$ for its length, and $`A_i=M(j_i)-M(j_{i-1})`$ for its number of deadlines. The equation for a selected cut $`(s_i,j_g)`$ becomes

**(5)**

```math
\left(\alpha L_i-\sum_{\ell=i+1}^{g}A_\ell\right)P_i+
\sum_{\ell=i+1}^{g}(\alpha L_\ell+A_\ell)P_\ell+
\sum_{\ell\gt g}(\alpha L_\ell-\alpha A_\ell/q)P_\ell=1 .
```

The selected homogeneous cut equations in $`(u_J,w)`$ have a one-dimensional kernel. Both $`\sum u_j=1`$ and $`\sigma=1`$ intersect this line once. The invertible change from the differences $`u_J`$ to the prices $`P_i`$, together with eliminating $`w=\alpha H-1`$, gives an invertible system in (5). A row starting on plateau $`i`$ involves only $`P_i,\ldots,P_m`$. The first $`h`$ columns therefore need at least $`h`$ rows from the first $`h`$ starts. This is equivalent to $`e_h\le s_h`$ for the sorted rows. In particular, a first-step cut must be tight.

These arguments give a generating choice for each maximizing vertex. Conversely, every retained candidate has $`w=W`$ and gives a realizable fixed-price coefficient by (2). Substitution into $`V/H`$ gives (4) and proves (1). For any support of size $`m`$, the start multiplicities have at most $`3^m`$ choices and the nondecreasing list of ends has $`\binom{2m-1}{m}\lt 4^m`$ choices. Summing over supports bounds the count by $`\sum_{m=1}^{D}\binom Dm12^m=13^D-1`$.

### A scalar recursion for one cut per start

If each plateau start occurs exactly once, (5) is an invertible upper-triangular system. Start with $`P_m=1/(\alpha L_m)`$ and use the already determined prices on later plateaus to solve one equation at a time for $`P_{m-1},\ldots,P_1`$. Then normalize the prices to $`b_1=1`$. If a start has both adjacent end cuts $`j_g,j_{g+1}`$, their equality gives $`P_{g+1}=qP_i`$, and the general matrix rule applies. The first $`n=3,\alpha=9/10`$ branch in §5 has five positive plateaus and only three distinct active starts $`1,2,4`$, so the repeated-start case is needed.

When a first-step cut is tight, full use of the first-step budget sets the initial sum of singleton weights for each column with deadline price $`p`$ to $`\min(1,p/q)`$. The column uses all of its allowed heights in $`[p,\min(1,p/q)]`$. Its required payment before step $`e`$ is $`(\min(1,p/q)-\max(p,b_e))_+`$, which also gives the full payment for a column whose deadline has passed.

## 4. Certificates for individual branches

For a candidate coefficient $`R`$, take cut weights $`\lambda_{ek}\ge0`$ with $`\sum_{e,k}\lambda_{ek}=1`$. A sufficient condition for the global bound $`V\le RH`$ is

**(6)**

```math
M(j)-\beta+\mu\sum_{e,k}\lambda_{ek}T_{ek;j}\le Rj
\qquad(1\le j\le D).
```

Multiplying (6) by $`u_j`$ and summing proves the bound. If a realizable profile reaches $`R`$, the bound is sharp.

At the maximum $`R`$, such a certificate always exists. The coordinates $`ju_j/H`$ form a probability distribution, and every probability distribution on these coordinates arises from a normalized $`u`$. Thus maximizing $`V/H`$ is the finite zero-sum game with entries $`[M(j)-\beta+\mu T_{ek;j}]/j`$. A minimizing mixed column strategy gives (6). Against an optimal $`u`$, every cut with positive weight is tight. Its indices can therefore be sorted as in §3. All tight cut vectors lie in the affine hyperplane $`u\cdot T=W`$. Carathéodory's theorem gives a certificate with at most $`D`$ cuts. For this certificate, allow all integer $`k`$ between the two threshold endpoints. The endpoint interpolation in §3 preserves the restricted rows on $`J`$, while (6) also constrains $`j`$ outside $`J`$.

## 5. Two exact examples

For $`n=2,\alpha=7/10`$, write $`R=(1-\beta)/\Gamma_{3,2}`$. The four branches agree at their common endpoints. The rightmost endpoint $`\beta=\alpha`$ is included in the table for interpolation.

| $`\beta`$ interval | $`R`$ | Matching prices $`b`$ | $`W`$ |
| --- | --- | --- | --- |
| $`[0,1078/3313]`$ | $`(14990-8990\beta)/6197`$ | $`(1,23/30,23/100,69/1000)`$ | $`4193/3000`$ |
| $`[1078/3313,2128/5497]`$ | $`(21410-12410\beta)/8923`$ | $`(1,33/40,3/10,423/4000)`$ | $`5887/4000`$ |
| $`[2128/5497,8/17]`$ | $`(30-15\beta)/13`$ | $`(1,1,3/10,3/10)`$ | $`7/5`$ |
| $`[8/17,7/10]`$ | $`2-\beta/2`$ | $`(1,1,0,0)`$ | $`0`$ |

Below, $`ek`$ denotes $`(e,k)`$, and the slack is the right side of (6) minus its left side in coordinates $`j=1,2,3,4`$.

| $`\beta`$ | $`R`$ | Cut support | Weights in that order | Slack |
| --- | --- | --- | --- | --- |
| $`0`$ | $`14990/6197`$ | $`12,22,23,34`$ | $`(1937,1540,1020,1700)/6197`$ | $`(0,0,0,0)`$ |
| $`1078/3313`$ | $`6450/3313`$ | $`12,23,34`$ | $`(431,60,100)/591`$ | $`(0,0,0,0)`$ |
| $`2128/5497`$ | $`10230/5497`$ | $`12,13,34`$ | $`(659,60,100)/819`$ | $`(0,0,0,0)`$ |
| $`8/17`$ | $`30/17`$ | $`12`$ | $`1`$ | $`(30/119,0,0,0)`$ |
| $`7/10`$ | $`33/20`$ | Any one cut | $`1`$ | $`(27/20,0,13/20,13/10)`$ |

For any fixed profile, $`V/H`$ is affine in $`\beta`$. Interpolating these endpoint bounds gives the upper bounds throughout the intervals. Each displayed profile attains both endpoint bounds of its interval and therefore attains the interpolated bound throughout it. In the first branch the normalized maximizing prices are unique for $`0\le\beta\lt 1078/3313`$. At $`\beta=0`$ the four positive cut weights force all four cut equations to be tight. The candidate matrix for those equations has determinant $`100/3`$, giving the listed prices as its unique solution. If a profile is optimal in the interior, the interpolation forces both of its nonnegative endpoint slacks to vanish, so it also optimizes at $`\beta=0`$. This branch requires four distinct positive prices.

For $`n=3,\alpha=9/10`$, the ordered candidates independently give

```math
R=\max\left\{\frac{190}{69}-\frac{5720}{4347}\beta,\quad
              \frac{30}{11}-\frac{40}{33}\beta,\quad
              2-\frac{\beta}{3}\right\}.
```

The switches are at $`63/248`$ and $`24/29`$. The first branch is attained in the deadline table at prices $`(1,17/20,17/20,1/10,17/200,13/1000)`$, giving $`\Gamma_{3,3}(9/10,1/5)=8694/27065`$. The ordered enumeration and the direct cut certificates establish the same branches.

The rational implementation reproduces the two examples with the following commands. [Ordered enumeration and exact envelope](ordered-profiles.py)

~~~sh
python -B ordered-profiles.py 2 7/10
python -B ordered-profiles.py 3 9/10
~~~

## 6. Other finite deadline tables

For an ordinary deadline table with $`D`$ steps and $`m_j\ge1`$ comparison actions due at step $`j`$, use $`M(j)=\sum_{i\le j}m_i`$. The fixed-price elimination and the ordered-cut proof depend only on the deadline counts and on strict increase of $`M`$. Consequently (1)–(6) give the exact table coefficient with at most $`13^D-1`$ candidates. Ordinary here means that the reverse realization uses distinct labelled actions for the greedy and comparison assignments. Two actions on the same element with different labels remain allowed.

For any fixed number $`N\ge2`$ of equal capacities $`n`$, the finite deadline theorem gives one table. It has $`D=\lceil N/2\rceil n`$, one column per step, and $`n`$ additional columns at each of $`n,2n,\ldots,\lfloor N/2\rfloor n`$. The ordered-cut formula therefore also covers finite odd-label equal-capacity problems with a positive tail. To realize the table, pair the labels for the first $`\lfloor N/2\rfloor`$ stages. In each pair one label carries the greedy rows and the independent comparison columns, and the other carries the comparison columns on the greedy elements. If $`N`$ is odd, use an earlier comparison label for the last block of greedy rows and the remaining label for their same-element comparison actions. [Equal-capacity deadline theorem (E1)–(E2)](../k-bp-fixed-n-directions/equal.md)

For unequal capacities $`C`$ of total $`P=\sum_i C_i`$, generate candidates separately for the serial table of every label order, with its own $`D_\pi,M_\pi`$. If all orders are realizable, the maximum over the pooled candidate families gives $`r/\Gamma(C)`$. This includes a tied largest capacity and every $`C`$ with $`3\max_i C_i\le P+2`$. In general the maximum over all orders bounds $`r/\Gamma(C)`$ from above and the maximum over realizable orders bounds it from below. Equality of these two bounds suffices for an exact formula. [Serial deadline theorem and realizability (S1)–(S8)](../k-bp-fixed-n-directions/serial.md)

These formulas evaluate fixed integer capacities by a finite enumeration whose size depends on capacity. For limits along prescribed positive capacity directions, the exact directional variational formula and error bounds apply. [Capacity-direction theorem](../k-bp-fixed-n-directions/capacity-directions.md)

The same deadline tables admit an explicit step-price formula for $`0\le\alpha\le\beta\lt 1`$ and a smaller candidate family for $`\alpha=1,\ \beta\lt 1`$. [Curvature boundaries](ordered-endpoints.md)

## 7. An interior threshold cut can be necessary

Consider $`n=2,\alpha=7/10,\beta=2128/5497`$. The table in §5 gives $`R=10230/5497`$ and an optimal profile $`b=(1,1,3/10,3/10)`$. Its tight cuts are $`(1,2),(1,3),(1,4),(3,4)`$, of which $`(1,3)`$ lies inside the threshold plateau for the first step.

Suppose a certificate of the form (6) uses only the other three tight cuts, with weights $`x,y,z`$ in that order. The second coordinate must be tight because $`u_2\gt 0`$. Evaluating (6) there gives
```math
2y+\frac75z=\frac{200}{819},\qquad
y=\frac{100}{819}-\frac7{10}z,\qquad
x=\frac{719}{819}-\frac3{10}z .
```

The third coordinate then requires
```math
\frac73x+y+\frac{12}{5}z=\frac{5333}{2457}+z\le\frac{5333}{2457}.
```

Since $`z\ge0`$, this requires $`z=0`$. The first coordinate also requires $`2557/819-3z/10\le2527/819`$, or $`z\ge100/819`$. Thus the three endpoint cuts alone cannot certify this optimum. The weights $`(659,60,100)/819`$ on $`(1,2),(1,3),(3,4)`$ satisfy (6) with equality in every coordinate, certifying the profile.
