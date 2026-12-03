# A four-cut branch for three equal label capacities

**English** · [简体中文](second-four-cut.zh-CN.md)

Each of three labels has $`n\ge2`$ slots, and each element can receive at most one label. Greedy chooses a feasible action of largest marginal gain for the normalized monotone objective $`h=f+g`$. The marginals of $`f`$ decrease and those of $`g`$ increase along compatible extensions. The actual curvatures are measured on the full assignment domain. Assume

```math
0\le\beta\lt \alpha\lt 1,\qquad q=1-\alpha,\quad r=1-\beta,\quad \mu=1-\beta/\alpha.
```

Let $`\Gamma_{N,n}`$ be the infimum of greedy value divided by positive optimum over finite instances with $`N`$ labels of capacity $`n`$, the prescribed curvatures and all greedy tie choices. Write $`R_N=r/\Gamma_{N,n}`$.

## Exact branch and its domain

Define the prices and their sums by

**(1)**

```math
\begin{gathered}
w=1-\frac{\alpha}{2n-1},\qquad
U=qw,\qquad Z=U\left(1-\frac{\alpha}{n-1}\right),\\ H_0=1+(n-1)w,\qquad T=(n-\alpha)U,\qquad
R=\frac{2n-2\beta+(r/q)T}{H_0+T}.
\end{gathered}
```

The four cut weights and the intermediate residual coefficients are

**(2)**

```math
\begin{gathered}
v_D=r-qR,\qquad v_C=nqv_D,\\ v_A=\frac{R-1+\beta-\alpha\mu}{2n-1-\alpha},\qquad
v_B=\mu-v_A-v_C-v_D,\\ s_j=\frac{\beta}{\alpha}(2n-j)-R(n-j)
       +v_D[2n-j+\alpha(n-j)] (2\le j\lt n).
\end{gathered}
```

**Theorem.** One has $`R_3\ge R`$, and

**(3)**

```math
R_3=R
\quad\Longleftrightarrow\quad
v_A,v_B,v_C,v_D\ge0\ \text{ and }\ s_j\ge0\quad(2\le j\lt n).
```

At $`n=2`$ the residual condition is empty. For $`n\ge3`$, it suffices to check $`s_2`$ and $`s_{n-1}`$, because the coefficients $`s_j`$ are affine in $`j`$. All tests in (3) are affine in $`\beta`$ at fixed $`n,\alpha`$. When (3) holds, every tie rule has guarantee $`r/R`$, and strictly greedy instances at the prescribed capacities and actual curvatures approach this value.

There is a positive-length region below the two-level profile's curvature threshold. Define

**(4)**

```math
h_0=\frac{n-1}{2n-1},\qquad
h_1=\frac{n-2}{2n-2},\qquad
\alpha_-=\frac{n}{n+2-h_0},\qquad
\alpha_+=\frac{n}{n+1},\qquad
\beta_*=\frac{H_0-2nq}{H_0-2q}.
```

For every $`\alpha\in(\alpha_-,\alpha_+)`$, one has $`0\lt \beta_*\lt \alpha`$. The test (3) holds at $`\beta_*`$ and on an interval immediately to its left. On that left interval the exact three-label guarantee is strictly below the two-label guarantee at the same capacity and curvatures. Among $`0\lt \alpha\lt \alpha_+`$, the projection of the equality region onto the $`\alpha`$-axis is exactly $`[\alpha_-,\alpha_+)`$. At $`\alpha_-`$, the only admissible $`\beta`$ is $`\beta_*`$. The two-level profile can be optimal only at $`\alpha\ge\alpha_+`$. [Published two-level criterion, §4](../k-bp-three-two-level.md#4-the-curvature-threshold-and-a-strict-drop-from-two-labels)

## 1. Fixed-price cuts and a matching construction

The finite deadline table has one comparison column due at every step $`j=1,\dots,2n`$ and $`n`$ additional columns due at step $`n`$. The column counts and cumulative counts are $`a_j=1+n\mathbf 1_{\{j=n\}}`$ and $`M(j)=j+n\mathbf 1_{\{j\ge n\}}`$. A comparison action can compete at its deadline. A row supplies shared coverage only to columns with later deadlines. For nonincreasing prices $`b_1=1,\ldots,b_{2n}\ge0`$, put $`b_{2n+1}=0`$, $`u_j=b_j-b_{j+1}`$, $`H=\sum_j b_j`$, and $`B_{\rm tot}=\sum_j a_j b_j`$. The fixed-price effective comparison value is

**(5)**

```math
V=B_{\rm tot}-\beta+\mu W,\qquad
W=\min_{1\le e\le 2n} C_e,\qquad
C_e=\alpha\sum_{h\lt e}b_h+
    \sum_{d\gt e}a_d\min\{b_e-b_d,\alpha b_d/q\}.
```

The deadline theorem gives $`R_3=\max_b V/H`$. It extracts a valid table from every greedy trajectory and realizes feasible tables by limits of strictly greedy instances. Formula (5) follows by allocating the shared coverage to the lowest available height intervals at the fixed deadline prices. [Finite deadline theorem](../k-bp-fixed-n-directions/serial.md) · [Fixed-price elimination, §1](../k-bp-three-two-level.md#1-eliminating-shared-weights-at-fixed-prices)

For the cut $`(e,k)`$, use the price-difference term in the minimum for $`e\lt d\le k`$ and the column-budget term for $`d\gt k`$. This gives the linear bound $`T_{e,k}\cdot u`$, where $`z_+=\max(z,0)`$ and

**(6)**

```math
T_{e,k;j}=
\begin{cases}
\alpha j,\qquad j\lt e,\\ \alpha(e-1)+(M(k)-M(j))_++(\alpha/q)(M(j)-M(k))_+,\qquad j\ge e.
\end{cases}
\qquad
W=\min_{1\le e\le k\le2n}T_{e,k}\cdot u .
```

The identity follows because the price-difference term is minimal exactly when $`b_d\ge qb_e`$, allowing ties at the threshold. [Ordered-cut formula](three-ordered-profiles.md)

Consider the profile

**(7)**

```math
b^*=(1,\underbrace{w,\ldots,w}_{n-1},
             U,\underbrace{Z,\ldots,Z}_{n-1}).
```

It has $`q\lt w\lt 1`$ and $`U\gt Z\ge qU\gt 0`$. At $`e=1`$, the early columns contribute $`(2n-1)(1-w)=\alpha`$ to the second term of (5), and the late columns take their column-budget terms. At $`e=2`$, the earlier row supplies $`\alpha`$, and the first late price $`U=qw`$ is a threshold tie. Thus $`C_1=C_2=\alpha+(\alpha/q)T`$, with tight linear cuts $`A=(1,n)`$, $`B=(2,n)`$, and $`C=(2,n+1)`$. For $`3\le e\le n`$ the excess is $`\alpha(e-2)w`$.

At $`e=n+1`$ the later prices are at least $`qU`$, so $`D=(n+1,2n)`$ is tight. The value of this cut is $`\alpha H_0+(n-1)(U-Z)=\alpha(H_0+U)=\alpha+(\alpha/q)T`$. The cut at $`e=n+2`$ has the same value, and each subsequent cut has excess $`\alpha(e-n-2)Z`$. Therefore $`W=\alpha+(\alpha/q)T`$. Substitution using $`B_{\rm tot}=2n-\alpha+T`$ and $`H=H_0+T`$ gives $`V/H=R`$.

A direct realization uses greedy actions $`(u_i,1)`$, then $`(v_i,2)`$, for distinct elements $`u_i,v_i,\xi_i`$, $`1\le i\le n`$. The comparison actions are $`(u_i,2)`$, $`(\xi_i,1)`$, and $`(v_i,3)`$. The first group is due on steps $`1,\dots,n`$, the second group on step $`n`$, and the third group on steps $`n+1,\dots,2n`$. They form one feasible comparison assignment using all three capacities.

Give the first early column coverage singleton zero and complementary singleton one. Give each of the other $`2n-1`$ early columns coverage singleton $`(1-w)/\alpha`$ and complementary singleton $`1-(1-w)/\alpha`$. The first greedy row sends $`1-w`$ units to each of those columns. This consumes its full shared-coverage budget $`\alpha`$ and makes each remaining early quote $`w`$. Give the late columns pure coverage singleton $`U/q=w`$ for the first and $`Z/q`$ for the others. By the end of step $`n`$, rows $`2,\dots,n`$ pay the difference between each late singleton and $`U`$. All differences are nonnegative and their sum is $`T/q-nU=(n-1)\alpha w`$, exactly the combined capacity of the supplying rows. The first late row then sends $`U-Z`$ units to each remaining late column, consuming $`\alpha U`$ and setting every remaining late quote to $`Z`$. Each late column receives exactly $`\alpha`$ times its singleton by its deadline.

Realize each shared quantity with its own coverage resource for the corresponding pair of actions, and use private resources for the remaining singleton weights. The shared fraction of each action's singleton is at most $`\alpha`$, and the first greedy row covers an $`\alpha`$ fraction of the compatible comparison action $`(u_2,2)`$. This gives actual $`f`$-curvature $`\alpha`$. Define $`g(X)=(\sum_{o\in X}y_o-\beta\max_{o\in X}y_o)/r`$, with all other actions having zero $`y`$-weight and the empty maximum equal to zero. Every marginal lies between its singleton weight and that weight divided by $`r`$. Adding $`(\xi_1,1)`$ after $`(u_1,2)`$ attains the upper bound and gives actual $`g`$-curvature $`\beta`$.

Give all designated greedy actions strictly decreasing positive private bonuses, including the fresh filler actions for the last label, and let these bonuses tend to zero. The row prices and the column quotes above give a unique choice at every step. The greedy value tends to $`H_0+T`$. The comparison assignment has coverage $`1+T/q`$, total complementary weight $`2n-1`$, and largest complementary weight one. Its effective value is $`2n-2\beta+(r/q)T`$. This proves $`R_3\ge R`$. In the equality region the universal bound then also gives convergence of the ratio against the true optimum.

## 2. Proof of the four-cut criterion

Use the weights $`v_A,v_B,v_C,v_D`$ of (2), whose sum is $`\mu`$. If they are nonnegative, (6) gives the following bound for every price vector.

**(8)**

```math
RH-V\ge \sum_{j=1}^{2n}\widehat s_j u_j,\qquad
\widehat s_j=Rj-M(j)+\beta-\sum_{i\in\{A,B,C,D\}}v_i T_{i;j}.
```

At coordinate $`1`$, the four cut coefficients are $`2n-1,\alpha,\alpha,\alpha`$. The identity $`\widehat s_1=0`$ gives $`v_A`$. Across $`j=n+1,\dots,2n`$, the first three cuts have slope $`\alpha/q`$ and the fourth has slope $`-1`$. Setting the residual slope to zero gives $`v_D=r-qR`$. Between $`j=n`$ and $`j=n+1`$ the cut increments are $`\alpha/q,\alpha/q,-1,n-1`$. The equality of those two residuals gives $`v_C=nqv_D`$. The four cuts are tight at (7), which also has $`V=RH`$. Its positive price drops are at $`1,n,n+1,2n`$, so the identity in (8) at (7) forces $`\widehat s_n=\cdots=\widehat s_{2n}=0`$.

For $`2\le j\lt n`$, subtract the residual at $`n`$. The difference between coordinates $`j`$ and $`n`$ is $`2n-j`$ in each of the first three cuts and $`-\alpha(n-j)`$ in cut $`D`$. This yields $`\widehat s_j=s_j`$, so (3) is sufficient.

For necessity, a sharp coefficient $`R`$ admits a global certificate of the form (8), with weights on all linear cuts and all residuals nonnegative. In fact $`ju_j/H`$ ranges over all probability vectors. Maximizing $`V/H`$ therefore amounts to the finite zero-sum game with payoff $`[M(j)-\beta+\mu T_{e,k;j}]/j`$. An optimal minimizing strategy provides the certificate, with its weights multiplied by $`\mu`$. At every maximizing price vector, positive certificate weights can occur only on tight cuts, and positive price drops have zero residual.

For $`n\ge3`$, in (7) raise $`b_{n+2}`$ by $`\varepsilon`$ and lower $`b_{2n}`$ by $`\varepsilon`$. For sufficiently small $`\varepsilon\gt 0`$ the changed prices remain strictly between $`qU`$ and $`U`$, and their sum is unchanged. This preserves $`H,B_{\rm tot}`$ and the values of the cuts starting at $`1,2,n+1`$. The cut starting at $`n+2`$ increases by $`(n-1)\varepsilon`$, and all previously strict cuts remain strict by continuity. Exactly $`A,B,C,D`$ are tight linear cuts. The drops at $`1,n,n+1,2n`$ remain positive. If $`R_3=R`$, a certificate on the four cuts must have all four of these residuals zero. The equations used above uniquely determine the weights in (2), and the remaining early residuals must be nonnegative.

For $`n=2`$, the two additional tight cuts in (7) are $`E=(3,3)`$ and $`F=(4,4)`$. Their full coordinate vectors satisfy

**(9)**

```math
T_E=qT_B+\alpha T_C,\qquad T_F=\alpha T_D+qT_E .
```

Both are convex combinations of the four chosen cuts. Thus any global certificate can use only those four while preserving its residuals. All four price drops are positive, and the same equations again force (2). This proves (3), including $`R_3\gt R`$ when the test fails.

## 3. A nonempty interval below the two-level threshold

For the early profile alone, define $`P(\beta)=(2n-2\beta)/H_0`$. The equation $`P(\beta)=r/q`$ gives $`\beta_*`$, and

**(10)**

```math
\frac{\beta_*}{P(\beta_*)}=\frac{H_0-2nq}{2(n-1)},\qquad
\alpha h_1\lt \frac{\beta_*}{P(\beta_*)}\lt \alpha h_0
\quad\Longleftrightarrow\quad
\alpha_-\lt \alpha\lt \alpha_+ .
```

Indeed $`H_0=n-\alpha h_0`$, so the two bounds in (10) respectively require $`\alpha(n+2-h_0)\gt n`$ and $`\alpha(n+1)\lt n`$. In the stated range $`H_0-2nq\gt 0`$ and $`H_0\lt 2n-2\alpha`$, giving $`0\lt \beta_*\lt \alpha`$. Also $`h_0\lt 1`$, so the interval in $`\alpha`$ is nonempty.

At $`\beta_*`$ the coefficient $`R=P(\beta_*)=r/q`$ gives $`v_D=v_C=0`$, while $`v_B=Rh_0-\beta_*/\alpha\gt 0`$ and $`v_A=\alpha(R-\mu)/(2n-1-\alpha)\gt 0`$. Every intermediate residual is positive by (10) and $`(n-j)/(2n-j)\le h_1`$. On approaching $`\beta_*`$ from below one has $`r/q\gt P(\beta)`$, because $`1/q\gt 2/H_0`$. Equation (1) makes $`R`$ a positive weighted average of these two quantities, so both $`v_D`$ and $`v_C`$ become positive. The other strict inequalities persist by continuity.

The finite two-label table consists of the early rows and columns. The profile $`(1,w,\ldots,w)`$ realizes $`P(\beta)`$ there by the same sharing of the first row. In the two-label cut formula use $`(1,n),(2,n)`$ with weights $`\mu-\widetilde v_B,\widetilde v_B`$, where $`\widetilde v_B=P(\beta)h_0-\beta/\alpha`$. The residuals at $`1,n`$ vanish and the intermediate residuals are $`(\beta/\alpha)(2n-j)-P(\beta)(n-j)`$. At $`\beta_*`$ both weights and every intermediate residual are strictly positive, and the inequalities persist on a left neighborhood. This proves $`R_2=P(\beta)`$ there. Thus $`R_3=R\gt P(\beta)=R_2`$ on a positive-length interval to the left of $`\beta_*`$, giving the claimed strict decrease in the ratio. [Two-label finite deadline formula](../k-bp-finite-equal.md)

To check the left endpoint of the projection, $`v_D\ge0`$ first requires $`\beta\le\beta_*`$. For $`n=2`$ this already excludes all $`\alpha\lt \alpha_-`$, since there $`\beta_*\lt 0`$. For $`n\ge3`$, write $`c_R=-\partial_\beta R=(2+T/q)/(H_0+T)`$ and $`c_D=-\partial_\beta v_D=(H_0-2q)/(H_0+T)`$. Here $`0\lt c_D\lt 1`$, and the first identity below implies $`c_R\gt \alpha`$.

**(10a)**

```math
\begin{gathered}
(H_0+T)(c_R-\alpha)=2-\alpha+wq(nq+\alpha^2)\gt 0,\\ \partial_\beta s_2=(2n-2)(1/\alpha-c_D)+(n-2)(c_R-\alpha c_D)\gt 0 .
\end{gathered}
```

If $`\alpha\lt \alpha_-`$ and $`\beta_*\ge0`$, then $`s_2(\beta_*)\lt 0`$ by (10). Thus no $`\beta\le\beta_*`$ works. At $`\alpha=\alpha_-`$ and $`\beta=\beta_*`$, the two early weights are positive and the tail weights vanish. For $`n\ge3`$, (10) gives $`s_2=0`$ and all other intermediate residuals are nonnegative. Strict increase of $`s_2`$ excludes every smaller $`\beta`$. For $`n=2`$, $`\beta_*=0`$ already gives uniqueness.

For $`n=3`$, $`\alpha=7/10`$, the interval and value supplied by (3) are

**(11)**

```math
\frac{12789}{45317}\le\beta\le\frac{23}{53},
\qquad
R_3=\frac{39890-19890\beta}{16567}.
```

Here the left endpoint occurs when $`s_2=0`$, and $`v_D=v_C=0`$ at the right endpoint. [General ordered-cut enumeration](three-ordered-profiles.md)
