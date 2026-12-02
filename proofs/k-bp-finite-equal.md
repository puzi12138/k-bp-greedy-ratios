# Two equal label capacities: the finite sharp ratio

**English** · [简体中文](k-bp-finite-equal.zh-CN.md)

Each of two labels has $`k\ge1`$ slots, and each element may receive at most one label. Greedy chooses a feasible action of largest marginal value for the normalized monotone objective $`h=f+g`$. On compatible extensions, the marginals of $`f`$ decrease and those of $`g`$ increase. Their actual curvatures are $`\alpha,\beta\in[0,1]`$, measured on the full legal domain. Write $`\Gamma_k`$ for the infimum of greedy value divided by positive optimum over finite instances and tie choices with these fixed parameters.

## The finite formula

For $`\beta\lt1`$ put $`r=1-\beta`$. Define

```math
\ell_1=1,\qquad \ell_{i+1}=\ell_i\left(1-\frac{\alpha}{2k-i}\right)\quad(1\le i\lt k),
\qquad S_0=0,\quad S_p=\sum_{i=1}^p\ell_i.
```

**Theorem.** For each positive integer $`k`$ the exact ratio is

```math
\Gamma_k=r\min_{0\le p\lt k}\frac{A_p}{D_p},\qquad
A_p=S_p+(k-p)\ell_{p+1},\qquad D_p=2k-\beta(1+S_p).
```

The bound holds for every tie rule. The infimum can be approached with strict greedy comparisons at the same capacities and actual curvatures. For $`\beta=1`$ the infimum is zero for every $`k`$, by the two-element construction in the [capacity-proportions paper, §1.2](k-bp-capacity-proportions.md).

### Lower bound

Use the [finite deadline theorem, (S3)–(S5)](k-bp-fixed-n-directions/serial.md). With two equal capacities both label orders give the same admissible list of $`2k`$ deadlines: one at each step from 1 to $`k`$, and $`k`$ more at step $`k`$. Let $`b_i`$ be the nonincreasing greedy prices, $`H_t=\sum_{i=1}^t b_i`$, and let $`x_o,y_o`$ be the diminishing and increasing singleton weights of comparison action $`o`$. Write $`s_o=x_o+y_o`$ and $`z=\max_o y_o`$. Row $`i`$ can send total shared weight at most $`\alpha b_i`$ to columns with later deadlines. Column $`o`$ can receive at most $`\alpha x_o`$. At any step through its deadline, its singleton sum less the sharing received strictly before that step is at most the current price. The theorem identifies $`r/\Gamma_k`$ with the supremum of $`V/H_k`$, where $`V=\sum_o(rx_o+y_o)-\beta z`$. We use the homogeneous form with $`H_k>0`$.

Choose a column $`e`$ of deadline 1. It receives no sharing. Since $`z\ge y_e`$ and $`s_e\le b_1`$, its contribution including the maximum penalty is at most $`r b_1`$. Set

```math
T=b_1+\sum_{o\ne e}s_o,\qquad F=\sum_{o\ne e}x_o,\qquad
V\le T-\beta(b_1+F).
```

All columns have $`s_o\le b_1`$. Scale the variables so that $`T=2k`$. Then $`b_1\ge1`$ and $`0\le F\le2k-1`$. For $`1\le t\lt k`$, charge the first $`t`$ columns at their deadlines and the remaining $`2k-t`$ columns at step $`t+1`$. Use $`b_1`$ itself for $`e`$. The total sharing entering the resulting inequality comes from the first $`t`$ rows and goes to columns distinct from $`e`$. Its two budgets give

```math
2k\le H_t+(2k-t)b_{t+1}+\alpha\min(H_t,F).
```

This also holds at $`t=0`$ by $`b_1\ge1`$. Start $`u_0=0`$ and iterate

```math
u_{t+1}=u_t+\frac{2k-u_t-\alpha\min(u_t,F)}{2k-t}.
```

The update is nondecreasing in $`u_t`$ since $`2k-t\ge k+1\ge1+\alpha`$. Thus $`H_k\ge u_k`$. The unswitched solution has $`u_t=S_t`$, by the identity $`2k-(1+\alpha)S_t=(2k-t)\ell_{t+1}`$ for $`t\lt k`$. For $`S_p\le F\le S_{p+1}`$ with $`p\le k-2`$, the solution reaches $`S_{p+1}`$ at step $`p+1`$. Every subsequent increment has the same value $`(2k-S_{p+1}-\alpha F)/(2k-p-1)`$. It lies between $`\ell_{p+2}`$ and $`\ell_{p+1}`$ and is positive. Consequently $`u_k`$ is affine on each such interval, takes value $`A_p`$ at $`F=S_p`$, and equals $`S_k`$ throughout $`F\ge S_{k-1}`$. For $`k=1`$ the last branch is the entire domain.

Now $`V/H_k\le[2k-\beta(1+F)]/u_k`$. On each interval this is a ratio of affine functions with positive denominator, so its maximum occurs at an endpoint. On the constant final branch the numerator is nonincreasing. This proves $`V/H_k\le\max_p D_p/A_p`$.

### Sharpness

For $`\alpha>0`$ and any $`0\le p\lt k`$, take $`b_i=\ell_i`$ for $`i\le p`$ and $`b_i=\ell_{p+1}`$ thereafter. Each row $`i\le p`$ sends $`\alpha\ell_i/(2k-i)`$ to each of the $`2k-i`$ columns with later deadlines. The remaining rows send zero. For a column with total received weight $`w_o`$, set $`x_o=w_o/\alpha`$, $`y_o=1-x_o`$. These are nonnegative since $`x_o\le(k-1)/(k+1)\lt1`$. At every eligible step all live columns have received the same amount. Telescoping the price differences gives residual price $`b_i`$. Thus every row, column and price constraint is satisfied. We have $`\sum_o x_o=S_p`$, $`z=1`$ from column $`e`$, $`V=D_p`$ and $`H_k=A_p`$. For $`\alpha=0`$, all prices equal 1 and $`p=0`$ is optimal. Take $`x_o=0,y_o=1`$ with zero sharing.

For the realizing instance the greedy actions are $`(u_i,1)`$. The comparison uses $`(u_i,2)`$ and $`(v_i,1)`$ on distinct elements $`u_1,\ldots,u_k,v_1,\ldots,v_k`$. Each positive row–column share is a separate coverage resource. The increasing component on comparison weights is $`(\sum y-\beta\max y)/r`$ with maximum zero on the empty set. The realization part of the cited theorem adds vanishing private rewards and independent curvature witnesses. In particular, a witness for $`\alpha>0`$ when $`p=0`$ uses shared weight $`\alpha\delta`$ and private weight $`(1-\alpha)\delta`$ per action. Thus every instance retains the prescribed actual curvatures, including at $`\alpha=1`$. The feasible comparison furnishes the upper bound on the greedy-to-optimum ratio. Choosing a minimizing $`p`$ gives equality in the infimum.

## Where the minimizing index changes

For $`\alpha>0`$, $`k\ge2`$ and $`0\le p\le k-2`$, set

```math
d_p=\frac{\alpha(k-p-1)}{2k-p-1},\qquad
B_p=\frac{2k\,d_p}{A_p+d_p(1+S_p)} .
```

The first $`p`$ for which $`\beta\ge B_p`$ minimizes the formula. If there is none, take $`p=k-1`$. At equality the adjacent indices both minimize. Indeed $`A_{p+1}=A_p-d_p\ell_{p+1}`$ and $`D_{p+1}=D_p-\beta\ell_{p+1}`$. Cross multiplication gives $`A_{p+1}/D_{p+1}\le A_p/D_p`$ exactly when $`\beta\le B_p`$. The thresholds strictly decrease because

```math
\frac{2k}{B_{p+1}}-\frac{2k}{B_p}
=A_{p+1}\left(\frac1{d_{p+1}}-\frac1{d_p}\right)>0
\qquad(0\le p\le k-3).
```

In particular, for $`k\ge2`$ the zero-sharing extremizer already suffices when $`\beta\ge2k\alpha(k-1)/[k(2k-1)+\alpha(k-1)]`$. Then $`\Gamma_k=(1-\beta)k/(2k-\beta)`$. At $`k=1`$ this last formula holds for every curvature pair with $`\beta\lt1`$.

## First correction as capacity grows

Fix $`0\lt\beta\lt\alpha\le1`$. Write $`w(t)=(1-t/2)^\alpha`$, $`I(t)=\int_0^t w(s)\,ds`$ and

```math
J=I+(1-t)w,\quad D=2-\beta I,\quad
F_0=\frac{rJ}{D},\quad K=\frac{\alpha t w}{4},\quad
L=\frac{\alpha t w[1-\alpha(1-t)]}{4(2-t)}.
```

Let $`\theta`$ be the unique minimizer of $`F_0`$ on $`[0,1]`$. The [limiting ratio](k-bp-capacity-proportions.md) is $`F_0(\theta)`$. The finite formula gives the sharper expansion

```math
\Gamma_k=F_0(\theta)+\frac{C(\theta)}{k}+O_{\alpha,\beta}(k^{-2}),
\qquad
C(t)=r\,\frac{L(t)D(t)+\beta[1+K(t)]J(t)}{D(t)^2}.
```

In particular $`C(\theta)>0`$. To prove the expansion, put $`t=p/k`$. Expanding the logarithm of the product defining $`\ell_{p+1}`$ and using the right-endpoint sum formula gives

```math
\ell_{p+1}=w(t)\left[1+\frac{E(t)}k\right]+O_\alpha(k^{-2}),
\qquad E(t)=-\frac{\alpha(1+\alpha)t}{4(2-t)} .
```

Indeed the first-order sum uses $`g(s)=1/(2-s)`$ and has endpoint correction $`[g(t)-g(0)]/(2k)`$. The quadratic log term contributes $`-\alpha^2\int_0^t g(s)^2ds/(2k)`$, with $`\int_0^t g^2=g(t)-g(0)`$. All remainders are uniform in $`p`$ because the functions and their required derivatives are bounded on $`[0,1]`$. The identities $`(2k-p)\ell_{p+1}+(1+\alpha)S_p=2k`$ and $`(2-t)w+(1+\alpha)I=2`$ now give $`S_p/k=I+K/k+O_\alpha(k^{-2})`$. Hence $`A_p/k=J+L/k+O_\alpha(k^{-2})`$, with $`L=K+(1-t)wE`$, and $`D_p/k=D-\beta(1+K)/k+O_{\alpha,\beta}(k^{-2})`$. Division is uniform since $`D\ge2-\beta>0`$.

To pass to the discrete minimum, put $`b(t)=\alpha(1-t)/(2-t)`$. The derivative of $`F_0`$ has the sign of $`U=\beta J-bD`$. We have $`U'=-b'D>0`$, $`U(0)=\beta-\alpha\lt0`$ and $`U(1)>0`$. In fact $`F_0'=rwU/D^2`$, so $`F_0''(\theta)>0`$. By compactness $`F_0(t)-F_0(\theta)\ge c(t-\theta)^2`$ for some $`c>0`$. Compare a minimizing grid point with the nearest grid point to $`\theta`$. The uniform expansion above and the Lipschitz bound for $`C`$ give $`c|t-\theta|^2\le O(|t-\theta|/k+k^{-2})`$. Thus $`p=k\theta+O(1)`$, and integer rounding affects the ratio only at order $`k^{-2}`$.

For $`\beta=0\lt\alpha`$, the optimum is $`p=k-1`$, $`\theta=1`$ and $`F_0'(1)=0`$. The same expansion yields $`C(1)=\alpha\,2^{-3-\alpha}`$. For $`\alpha\le\beta\lt1`$, the exact zero-sharing formula gives $`\Gamma_k=r/2+r\beta/(4k)+O_\beta(k^{-2})`$.
