# The sharp greedy ratio at a fixed finite two-label capacity ratio

**English** · [简体中文](fixed-ratio.zh-CN.md)

An item can be assigned to one of two labels. Greedy adds the available assignment with the highest marginal value until no assignment fits. The objective is the sum of two normalized monotone functions, one with diminishing marginals and one with increasing marginals. Their actual curvatures on the full assignment domain are $\alpha$ and $\beta$. For a positive capacity pair $C$, let $\Gamma(C)$ be the infimum of greedy value divided by positive optimal value over finite instances and greedy tie rules. Fix $0\le\beta<\alpha<1$, write $q=1-\alpha$ and $r=1-\beta$, and let

$$
\gamma(1,\rho)=\lim_{n\to\infty}\Gamma(n,\lfloor\rho n\rfloor),\qquad 1<\rho<\infty.
$$

**For every fixed real $\rho$, an exact variational formula with matching two-label instances determines $\gamma(1,\rho)$.** Its variables are nonincreasing prices, masses of greedy and comparison actions by label, and one coverage loss per comparison type. At each price level the cumulative loss required at its start and at its end must fit the shared coverage supplied by those times. These two constraints suffice even if greedy selects an action of the optimum. A trigger action in the construction realizes the difference between that action's earlier comparison price and its marginal when selected. Integer rounding preserves the prescribed capacities. [The formula and both directions of proof](prices.md)

The optimization admits a uniform error bound. For a positive direction $p=(1,\rho)$ choose $0<\eta<1/2$, put $P=1+\rho$ and set $A=(1+2\eta)(1+(1+P)\eta)$. A predetermined geometric price grid gives a coefficient $R_\eta$ with

$$
\frac{r}{A R_\eta}\le\gamma(1,\rho)\le\frac{r}{R_\eta}.
$$

If the grid has $L+1$ prices, at most $2(L+1)$ linear programs suffice. The number of prices is $O_{\alpha,\beta,\rho}(\eta^{-1}\log(1/\eta))$. The bounds concern exact grid optima and the grid prescribed in the proof. [Grid size, linear programs and error bounds](grid.md)

## Two simpler formulas in the positive-tail region

Set $`w(x)=(1-x/2)^\alpha`$, $`I(\theta)=\int_0^\theta w(x)\,dx`$, $`Q(\theta)=(1-\theta)w(\theta)`$, $`J=I+Q`$ and $`M=\max_\theta(2-\beta I)/J`$. The equal-capacity ratio is $`r/M`$. Suppose $`r\gt qM`$, so approaching the capacity-unrestricted two-label ratio requires positive gain after the first label fills.

- **Near equal capacities**, a three-branch scalar differential equation and a two-parameter maximum give the exact ratio on an interval $1<\rho<1+\delta_0(\alpha,\beta)$. When $\beta>0$ a scalar equation with explicit conditions can certify the value at an individual proportion. At $(\alpha,\beta)=(0.9,0.2)$ those conditions hold throughout $1<\rho\le1.103$. The frozen budget in this matching construction is first exhausted at a ratio between $1.103$ and $1.104$. The right derivative of $\gamma(1,\rho)$ at $1$ is approximately $-0.067847918432$. [Near-equal formula](near-equality.md) · [Right derivative](derivative.md) · [Scalar equation](small-scalar.md) · [Interval certificate](small-certificate.md)
- **For sufficiently large finite $\rho$**, the fixed-direction value equals the worst ratio over all finite capacity pairs with ratio at most $\rho$. Its exact formula uses the tail integral up to $\rho/(\rho-1)$ and reoptimizes both parameters at that horizon. Explicit sufficient inequalities give a finite threshold for every fixed positive-tail curvature pair. At $(0.9,0.2)$ they certify every real $\rho\ge85$. [Large-ratio formula](large-ratio.md) · [Sufficient conditions](threshold.md) · [Rational threshold certificate](large-certificate.md)

| Capacity ratio $\rho$ at $(\alpha,\beta)=(0.9,0.2)$ | Sharp limiting greedy ratio, rounded |
|---:|---:|
| 1 | 0.332987544759 |
| 1.05 | 0.329636652131 |
| 1.10 | 0.326367519413 |
| 85 | 0.310991069547 |
| 100 | 0.310954500066 |
| 1000 | 0.310769334767 |
| Limit as $\rho\to\infty$ | 0.310748898120 |

At $\rho=2$, a verified 21-level profile and the unrestricted lower bound give $0.3107488981197<\gamma(1,2)<0.312398855218$. The general price formula applies throughout the interval between the simpler regimes. Determining the largest intervals for the shorter formulas remains open. A tail conditional on its available slots and coverage can itself be solved exactly when the prefix gain is free. At capacity ratio $2$, a mixture of matches and displaced comparison actions yields lower tail gain than either pure strategy. A separate rational example at $\rho=21/20$ demonstrates the cost of restricting tail actions to the final prefix price when constructing the entire instance. [Conditional tail value](conditional-tail.md) · [Fixed-ratio counterexample](mixed-example.md)

The published fixed-proportions theorem supplies the direction limit and the unrestricted asymptotic comparison. The scripts accompanying these proofs check the finite constructions, the scalar equations, and the interval certificates. [Published baseline](https://github.com/puzi12138/k-bp-greedy-ratios/blob/6db7137316a9b3e599d7d724c3c91e6bdfb09e17/proofs/k-bp-capacity-proportions.md) · [Reproduction instructions](../../code/k-bp-fixed-ratio/README.md)

## Rational certificate for the lower endpoint at ratio two

At $(\alpha,\beta)=(9/10,1/5)$, set $g_0=0.3107488981197$, $R=r/g_0$, and $s_+=0.127180830659058$, all as exact rationals. For $v=(s_+-q)/(s_++q)$, the series for $\log(s_+/q)$ gives the upper bound

$$
L=2\sum_{j=0}^{19}\frac{v^{2j+1}}{2j+1}
 +\frac{2v^{41}}{41(1-v^2)}.
$$

Direct rational substitution gives $q+(1-q/s_+-qL)/\alpha>g_0$. Since $q<s_+<q(1+\alpha)<qe^\alpha$, this implies $\Psi(s_+)>r/R$ for the increasing function $\Psi$ in §6 of the two-label proof. For a trial $R$ in the domain $[M,r/q]$ of the scalar equation, it follows that $K(R)=Rq/s(R)>K_-$, where $K_-=Rq/s_+$. [Scalar equation (10)](../k-bp-two-label-exact.md)

Put $`A=2-2(\beta+R)/(1+\alpha)`$ and $`C=2[K_--(\beta+R)/(1+\alpha)]`$. In the variable $`u=1-\theta/2`$, the surplus $`2-(\beta+R)I-K_-Q`$ is $`A+(K_--Cu)u^\alpha`$. Here $`C\gt 0`$, and differentiation gives the maximum at $`u_*=\alpha K_-/[(1+\alpha)C]\in(1/2,1)`$. With $`p=0.863961236137752`$, rational comparisons give $`K_--Cu_*\gt 0`$, $`u_*^9\lt p^{10}`$ and $`A+(K_--Cu_*)p\lt -28/10^{14}`$. Replacing $`K_-`$ by $`R\gt K_-`$ reduces the surplus to $`2-\beta I-RJ`$, so $`R\gt M`$. We also have $`R\lt r/q`$. The maximum in (10) is bounded above by the negative surplus bound with $`K_-`$, so the strict decrease in (10) gives $`R\gt R_*`$ and therefore $`\gamma(1,2)\ge r/R_*\gt g_0`$.
