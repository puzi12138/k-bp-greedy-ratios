# Greedy approximation with prescribed label-capacity proportions

**English** · [简体中文](k-bp-capacity-proportions.zh-CN.md)

[Reproduction instructions](../code/k-bp-capacity-proportions/README.md)

A later paper resolves the finite two-label equal-capacity question left open below, including the first correction to the limiting ratio. [Exact finite formula](k-bp-finite-equal.md)

Subsequent papers determine the exact limiting ratio at every prescribed positive capacity proportion in the curvature range $`0\le\beta<\alpha<1`$. [Two labels](k-bp-fixed-ratio/fixed-ratio.md) · [Three or more labels](k-bp-fixed-n-directions/capacity-directions.md)

Let $`\Gamma(C)`$ be the infimum of greedy value divided by positive optimal value for a fixed vector $`C`$ of label capacities and fixed actual curvatures $`(\alpha,\beta)`$. For two labels of equal capacity, the limiting value is

```math
\gamma(1,1)=\frac{1-\beta}{M},\qquad
M=\max_{0\le\theta\le1}\frac{2-\beta I(\theta)}{I(\theta)+(1-\theta)(1-\theta/2)^\alpha},
\qquad I(\theta)=\int_0^\theta(1-x/2)^\alpha\,dx .
```

Every finite equal-capacity instance satisfies this lower bound under every greedy tie rule. Instances with capacities $`(k,k)`$ approach it at rate $`O(1/k)`$. At $`(\alpha,\beta)=(0.9,0.2)`$, the limit is $`0.332987544759`$, compared with $`0.310748898120`$ when capacities can vary freely. Section 1 proves the equal-capacity result from the first $`k`$ steps. Section 2 gives exact finite-capacity values for $`\beta=0`$ with equal capacities and for $`\alpha\le\beta<1`$ with arbitrary two capacities.

For every fixed $`N\ge2`$, all capacity sequences with $`C^{(k)}/k\to u\in(0,\infty)^N`$ have the same limit $`\gamma(u)`$. Section 3 proves continuity and scale invariance, including for irrational proportions. Sections 4–7 treat two labels. Write $`q=1-\alpha`$, $`r=1-\beta`$, $`Q=(1-\theta)(1-\theta/2)^\alpha`$ and $`J=I+Q`$. For $`0\le\beta<\alpha<1`$, the unrestricted ratio $`\Gamma_2`$ is $`r/R_*`$, where

```math
R_*=\max_{0\le\theta\le1,\ z\ge0}
\frac{2-\beta I+rz}
{J+\int_0^1\max\{qz,(z-\alpha Q)e^{-\alpha x}\}\,dx}.
```

In the region $`r/q>M`$, any sequence approaching $`\Gamma_2`$ earns a positive fraction of greedy value after the first label fills. The following conclusions describe the effect of capacity proportions in this region.

- The infima for prescribed capacity pairs approach $`\Gamma_2`$ exactly when both the smaller capacity and the larger-to-smaller capacity ratio tend to infinity (§4).
- At each fixed $`\rho>1`$, the limiting ratio $`\gamma(1,\rho)`$ is strictly between $`\Gamma_2`$ and $`\gamma(1,1)`$. Its gap from $`\gamma(1,1)`$ is of order $`\rho-1`$ as $`\rho\downarrow1`$ (§§4, 6).
- As $`K\to\infty`$, both $`\gamma(1,K)-\Gamma_2`$ and $`\Gamma_{\le K}-\Gamma_2`$ have the same positive leading term $`L/K`$. Here $`\Gamma_{\le K}`$ takes the infimum over all finite capacities with ratio at most $`K`$. If $`(\theta_*,z_*)`$ maximizes the displayed quotient, then $`L=rqz_* /(2-\beta I(\theta_*)+rz_*)`$. At $`(0.9,0.2)`$ this is approximately $`0.020422999010`$ (§7).

When $`r/q\le M`$ in the same curvature interior, growth of the smaller capacity alone is necessary and sufficient for convergence to $`\Gamma_2`$. On the edge $`\alpha=1`$, $`\beta<1`$, along sequences with both capacities growing, the necessary and sufficient condition is that the limit inferior of the capacity ratio be at least $`2`$ (§§4–5). At $`\beta=1`$ the infimum is zero for every positive capacity vector. The exact value at a general fixed finite $`1<\rho<\infty`$ in the interior positive-tail region remains open.

For $`N\ge3`$ and $`0\le\beta<\alpha<1`$, let $`\Gamma_N`$ be the unrestricted fixed-$`N`$ ratio and put $`R_N=r/\Gamma_N`$. Section 8 proves

```math
\gamma(u)=\Gamma_N
\quad\Longleftrightarrow\quad
r/q\le R_N\quad\text{and}\quad 2\max_j u_j\ge\sum_j u_j .
```

Thus all equal positive proportions have a strict gap in this curvature range for $`N\ge3`$. On the curvature edges, every positive direction attains the corresponding unrestricted guarantee for $`N\ge3`$ (§9). Exact values in the strict-gap directions for three or more labels and a general closed formula at finite equal capacities when $`0<\beta<\alpha`$ remain open here.

The prefix and tail inequalities and the unrestricted two-label constructions used in §§4–7 are proved in §§2–7 of the two-label paper. The finite template in §3 and the stage formula in §8 use §§2, 6–7 of the fixed-label paper. Both links point to the versions used here. [Two-label theorem](https://github.com/puzi12138/k-bp-greedy-ratios/blob/ed0cc08e17c152f9c95449a804c4191ccad518d7/proofs/k-bp-two-label-exact.md) · [Fixed-label theorem](https://github.com/puzi12138/k-bp-greedy-ratios/blob/ed0cc08e17c152f9c95449a804c4191ccad518d7/proofs/k-bp-fixed-labels.md)

## 1. Exact asymptotic ratio for equal capacities

Write $`\Gamma(k,k;\alpha,\beta)`$ for the infimum of greedy value divided by positive optimal value over finite two-label instances with capacities $`(k,k)`$, actual submodular curvature $`\alpha`$, actual supermodular curvature $`\beta`$, and any greedy tie rule. A legal assignment uses each element at most once. The objective is $`h=f+g`$, where both components are normalized and monotone. Under compatible extensions, $`f`$ has decreasing marginals and $`g`$ has increasing marginals. The curvature parameters $`q=1-\alpha`$ and $`r=1-\beta`$ are the strongest constants for which $`\Delta_o f(X)\ge q f(\{o\})`$ and $`g(\{o\})\ge r\Delta_o g(X)`$ over all legal backgrounds $`X`$ where $`o`$ is addable. A zero component has curvature zero.

For $`0\le\alpha\le1`$ and $`0\le\beta<1`$, define

```math
w(x)=(1-x/2)^\alpha,\qquad I(\theta)=\int_0^\theta w(x)\,dx,\qquad
Q(\theta)=(1-\theta)w(\theta),\qquad J(\theta)=I(\theta)+Q(\theta),\qquad
M=\max_{0\le\theta\le1}\frac{2-\beta I(\theta)}{J(\theta)}.
```

Every finite equal-capacity instance satisfies $`h(S)/h(O)\ge r/M`$ for every greedy output $`S`$ and every optimum $`O`$ with $`h(O)>0`$. There are matching instances at each sufficiently large $`k`$ that approach $`r/M`$ under every tie rule. In particular,

```math
\lim_{k\to\infty}\Gamma(k,k;\alpha,\beta)
=\inf_{k\ge1}\Gamma(k,k;\alpha,\beta)=\frac rM.
```

The matching construction below gives $`\Gamma(k,k;\alpha,\beta)-r/M=O_{\alpha,\beta}(k^{-1})`$. For $`\beta=1`$ the infimum is zero at every $`k`$.

### 1.1. Lower bound for all finite equal capacities

Pad the ground set with zero-value elements if needed to run greedy for at least $`k`$ steps. Write $`s_i`$ for greedy step $`i`$, $`S_t=\{s_1,\ldots,s_t\}`$, $`a_i=\Delta_{s_i}h(S_{i-1})`$, and $`F_i=\Delta_{s_i}f(S_{i-1})`$. Put $`b_i=\min_{1\le j\le i}a_j`$ and $`H_t=\sum_{i=1}^t b_i`$, with $`H_0=0`$. Both labels have room at all prefixes of length $`t<k`$. For $`i\le k`$, every earlier prefix can compare $`s_i`$, and its $`f`$-marginal there is at least $`F_i`$. Nonnegativity of the $`g`$-marginals and the greedy comparisons give $`F_i\le b_i`$. Also $`H_k\le h(S)`$.

For $`t<k`$, record the marginal of every $`o\in O`$ in $`f`$ just before its element is assigned if that happens by step $`t`$. Otherwise record it at $`S_t`$. Let $`X_t`$ be the sum of the recorded marginals and let $`G_O=\sum_{o\in O}g(\{o\})`$. At a recording step $`i`$, the recorded $`f`$-marginal plus the $`g`$-singleton is at most $`b_i`$. Indeed, the action was feasible at every earlier step $`j\le i`$, its earlier $`f`$-marginal was at least the recorded one, and its earlier $`g`$-marginal was at least its singleton. For actions recorded at $`S_t`$, the same reasoning gives the bound $`b_{t+1}`$.

If the first $`t`$ steps assign $`u`$ elements of $`O`$, then $`O`$ has at most $`2k-u`$ actions recorded at $`S_t`$. Each of the $`t-u`$ steps assigning a different element has $`b_i\ge b_{t+1}`$. Therefore

```math
X_t+G_O\le H_t+(2k-t)b_{t+1},\qquad
X_t\ge q f(O),\qquad r g(O)\le G_O.
```

The curvature bounds give the second inequality by summing lower bounds on the recorded marginals, then using $`f(O)\le\sum_{o\in O}f(\{o\})`$. The third follows by adding the actions of $`O`$ one at a time.

For another bound on $`X_t`$, start with $`O`$ and enforce $`s_1,\ldots,s_t`$ in order. At each step keep a greedy action already in the current assignment. For an action to be inserted, first remove any conflicting action on its element. The assignment can temporarily exceed label capacities, since it stays in the legal domain. The $`f`$-loss of a removal is at most its recorded marginal because the other actions in the assignment include the previous greedy prefix. An insertion gives at least $`qF_i`$ by curvature. At the end, the $`f`$-gain of the surviving $`O`$-actions over $`S_t`$ is at most their recorded marginals. The greedy $`f`$-gain from each kept action already occurs in $`X_t`$, so telescoping gives $`f(O)\le X_t+\alpha\sum_{i\text{ inserted}}F_i\le X_t+\alpha H_t`$.

Let $`C=f(O)+G_O`$ and $`K=\min\{f(O),H_k\}`$. Combining the preceding inequalities yields

```math
C\le H_t+(2k-t)b_{t+1}+\alpha\min\{H_t,K\}\qquad(0\le t\lt k).
```

Here $`H_k>0`$, since $`r>0`$ and a positive optimum force at least one positive singleton in $`h`$, which greedy can compare on its first step. Choose the unique $`\theta\in[0,1]`$ with $`I(\theta)/J(\theta)=K/H_k`$, and put $`\lambda=H_k/J(\theta)`$. The ratio $`I/J`$ increases strictly from $`0`$ to $`1`$ because $`I`$ strictly increases and $`Q`$ strictly decreases.

For the discrete comparison, solve $`y'=C-y-\alpha\min(y,K)`$ from $`y(0)=0`$. The solution is nondecreasing. For a positive time increment $`v`$, the derivative at time $`s+v`$ is at most $`e^{-v}`$ times the derivative at $`s`$, because the right-hand side as a function of $`y`$ has slopes at most $`-1`$. From $`s_t=-\log(1-t/(2k))`$, the next time increment is $`-\log(1-1/(2k-t))`$, so the increase of the solution is at most the derivative at $`s_t`$ divided by $`2k-t`$. The corresponding discrete update is nondecreasing in its current value because $`2k-t\ge k+1\ge1+\alpha`$. The last displayed inequality therefore implies $`H_t\ge y(s_t)`$ by induction, including $`t=k`$.

For $`C=2\lambda`$, in the coordinate $`x=2(1-e^{-s})`$ the solution is $`\lambda I(x)`$ up to $`x=\theta`$, where it reaches $`K`$. It then grows linearly with slope $`\lambda w(\theta)`$ in $`x`$, and reaches $`\lambda J(\theta)=H_k`$ at $`x=1`$. These formulas include $`K=0`$ and $`K=H_k`$. For $`C_2>C_1`$, the difference $`z=y_{C_2}-y_{C_1}`$ is nonnegative by scalar comparison, and satisfies $`z'\ge C_2-C_1-(1+\alpha)z`$. Thus $`z`$ is strictly positive at positive times. In particular, the endpoint strictly increases with $`C`$, so the actual $`C`$ is at most $`2\lambda`$. Since $`f(O)\ge K=\lambda I(\theta)`$, we conclude

```math
r h(O)\le r f(O)+G_O=C-\beta f(O)
\le\lambda(2-\beta I(\theta))\le M H_k\le M h(S).
```

The comparison remains valid for $`\alpha=1`$ and $`k=1`$, where the discrete update may have slope zero.

It also identifies when greedy earns its value on a nearly tight sequence. If $`h(S)/h(O)\to r/M`$ with $`r>0`$, the inequality $`r h(O)\le M H_k\le M h(S_k)\le M h(S)`$ forces $`[h(S)-h(S_k)]/h(S)\to0`$.

### 1.2. Matching instances with equal capacities

Suppose first that $`\alpha>0`$ and $`\beta<1`$. Fix a maximizing $`\theta`$ in $`M`$. Use $`k`$ pairs of elements $`u_i,v_i`$, and designate $`b_i'=(u_i,1)`$ as greedy actions and $`a_i'=(u_i,2),c_i'=(v_i,1)`$ as comparison actions. For $`k\ge2`$ choose an integer $`1\le p<k`$ with $`|p/k-\theta|\le1/k`$. Define $`l_1=1`$ and $`l_{i+1}=l_i(1-\alpha/(2k-i))`$ for $`i\le p`$. In a weighted coverage function $`f`$, for each $`i\le p`$ let $`b_i'`$ share a separate resource of weight $`\alpha l_i/(2k-i)`$ with each $`a_j'`$ for $`j>i`$ and each $`c_j'`$. Give $`b_i'`$ private weight $`q l_i+1/k`$ for $`i\le p`$, and private weight $`l_{p+1}+1/k`$ for $`i>p`$. If comparison action $`o`$ receives shared weight $`B_o`$, give it private weight $`qB_o/\alpha`$ and complementarity weight $`v_o=1-B_o/\alpha`$. The latter is positive because $`B_o/\alpha\le \sum_{i=1}^{k-1}(2k-i)^{-1}<1`$.

For all actions use

```math
g(X)=\frac{\sum_{o\in X}v_o-\beta\max_{o\in X}v_o}{r},
\qquad \max\varnothing=0,
```

where unspecified weights and resources are zero. The marginal for weight $`v`$ if the current maximum is $`b`$ is $`[v-\beta(v-b)_+]/r`$. This is nondecreasing as $`b`$ grows, lies in $`[v,v/r]`$, and attains its upper bound for $`c_j'`$ in the compatible background $`\{a_1'\}`$, whose weight is $`1`$. The actual $`g`$-curvature is $`\beta`$. The fraction of any $`f`$-singleton that can be lost is at most $`\alpha`$. For any $`c_j'`$, choosing the $`p`$ early greedy actions covers all its shared resources, so the actual $`f`$-curvature is $`\alpha`$, including $`\alpha=1`$.

Until step $`p`$ completes, every still-feasible comparison action has marginal $`l_i`$ at step $`i`$, whereas the designated greedy action has marginal $`l_i+1/k`$. The later greedy actions have smaller singleton values during those steps. After step $`p`$, the remaining label-1 greedy actions all have marginal $`l_{p+1}+1/k`$ and every remaining comparison action has marginal $`l_{p+1}`$. Greedy thus fills label 1 with all $`b_i'`$. The $`a_i'`$ are then blocked by their elements and the $`c_i'`$ by their label, and all subsequent gains are zero. These comparisons are strict wherever the choice changes the value. The comparison assignment of all $`2k`$ designated actions is feasible, and its value $`V`$ and greedy value satisfy

```math
rV=2k-\beta\left(1+\sum_{i=1}^p l_i\right),\qquad
h(S)=\sum_{i=1}^p l_i+(k-p)l_{p+1}+1.
```

Taking logarithms of the defining product for $`l_i`$ and comparing the resulting sum with an integral gives $`l_i=w((i-1)/k)+O_\alpha(k^{-1})`$, uniformly up to $`p+1`$. The logarithmic error per factor and the integration error per mesh cell are each $`O_\alpha(k^{-2})`$. Thus $`rV/k=2-\beta I(\theta)+O_{\alpha,\beta}(k^{-1})`$ and $`h(S)/k=J(\theta)+O_\alpha(k^{-1})`$. Using $`h(O)\ge V`$ and the lower bound proves the asserted limit and convergence rate.

For $`\alpha=0`$ use $`f=0`$. In the same pairs of elements, give the two comparison actions per pair unit complementarity weight and give each $`b_i'`$ a private modular bonus $`1+1/k`$ in $`g`$. The compatible unit comparison pair still certifies the actual $`g`$-curvature. Greedy fills label 1 and receives zero further gain, while the feasible comparison of all unit-weight actions has value $`(2k-\beta)/r`$. This gives $`r/2+O_\beta(k^{-1})`$, and $`M=2`$.

For $`\beta=1`$, take two elements $`u,v`$, actions $`a=(u,1)`$, $`b=(u,2)`$, $`c=(v,1)`$, and let $`g(X)=\varepsilon\mathbf 1_{a\in X}+\mathbf 1_{\{b,c\}\subseteq X}`$. Give $`f`$ the values $`0,\varepsilon,(2-\alpha)\varepsilon`$ at assignment sizes $`0,1,2`$. This monotone concave count function has actual curvature $`\alpha`$. The marginal of $`b`$ in $`g`$ is zero at the empty assignment and one in the presence of $`c`$, giving actual curvature $`\beta=1`$. Greedy chooses $`a`$ first and gets value at most $`(3-\alpha)\varepsilon`$, while the compatible comparison $`\{b,c\}`$ fits any positive capacities and has value at least $`1`$. Taking $`\varepsilon\downarrow0`$ proves the boundary claim.

### 1.3. Values at the curvature boundary and at capacity one

For $`0\le\beta<\alpha\le1`$, the maximizing angle can be found by a scalar sign test. Set $`b(\theta)=\alpha(1-\theta)/(2-\theta)`$. Since $`J'=-bw`$, the derivative of the quotient has sign opposite to that of $`U=\beta J-b(2-\beta I)`$. Here $`U'=-b'(2-\beta I)>0`$, $`U(0)=\beta-\alpha<0`$ and $`U(1)=\beta I(1)`$. Thus there is one interior zero if $`\beta>0`$, and the maximum occurs at $`1`$ if $`\beta=0`$.

For $`0\le\alpha\le\beta<1`$, the function $`(2+\beta)I+2Q`$ starts at $`2`$ and has derivative $`w(\theta)[\beta-2\alpha(1-\theta)/(2-\theta)]\ge0`$. Hence $`M=2`$. For $`\alpha=1`$ and $`\beta<1`$, writing $`v=1-\theta`$ gives the quotient $`\beta+(8-6\beta+2\beta v)/(3+v^2)`$. Its maximum over the real line is attained in $`[0,1]`$, as seen from its derivative, and evaluating at that point yields

```math
M=\frac{4+\sqrt{16-24\beta+12\beta^2}}{3}.
```

For $`(\alpha,\beta)=(0.9,0.2)`$, the equal-capacity limit is approximately $`0.332987544759`$, whereas the two-label infimum over all positive capacities is approximately $`0.310748898120`$.

At the fixed capacities $`(1,1)`$ the exact ratio is $`r/(1+r)`$ for every $`\beta<1`$. In fact, if $`a`$ is the first greedy gain, an optimal assignment has at most two actions, the first with value at most $`a`$ and the second with marginal at most $`a/r`$ by the curvature bounds. The matching example has one greedy bonus action $`(u,1)`$ of value $`1+\varepsilon`$, and two compatible unit complementarity actions $`(u,2)`$ and $`(v,1)`$ worth $`1+1/r`$ together under the displayed formula for $`g`$. To attain any prescribed $`\alpha`$, use two new elements on label 1 with a shared coverage resource of relative weight $`\alpha`$ and two private resources of relative weights $`q`$. Scale all their coverage weights by a number in $`(0,\varepsilon)`$. The greedy action still wins the first comparison, blocks both comparison actions, and fills label 1. The two new actions certify the actual $`f`$-curvature on the full legal domain. Letting $`\varepsilon`$ tend to zero yields the claimed infimum.

## 2. Two exact formulas at finite capacities

### 2.1. Equal capacities and zero complementarity curvature

For $`\beta=0`$, the equal-capacity ratio has an exact finite formula. Set $`l_1=1`$ and define $`l_{i+1}=l_i(1-\alpha/(2k-i))`$ for $`1\le i\le k`$. Then

```math
\Gamma(k,k;\alpha,0)
=\frac{1}{2k}\sum_{i=1}^k l_i
=\frac{1-\tfrac12 l_{k+1}}{1+\alpha}
=\frac{1-\tfrac12\displaystyle\prod_{j=k}^{2k-1}(1-\alpha/j)}{1+\alpha}.
```

Use the equal-capacity prefix bound with $`C=f(O)+\sum_{o\in O}g_o=h(O)`$. The last equality holds because at curvature zero every positive $`g`$-marginal equals its singleton. Keep the inequality $`C\le(1+\alpha)H_t+(2k-t)b_{t+1}`$ for $`0\le t<k`$. With $`A_0=0`$, compare $`H_t`$ to the equality recursion

```math
A_{t+1}=A_t+\frac{C-(1+\alpha)A_t}{2k-t},\qquad 0\le t\lt k .
```

Each update is nondecreasing in $`A_t`$, because $`2k-t\ge k+1\ge 1+\alpha`$. Therefore $`H_t\ge A_t`$. For $`1\le i\le k`$ put $`a_i'=A_i-A_{i-1}`$. Then $`a_1'=C/(2k)`$. The residual $`C-(1+\alpha)A_i`$ equals $`(2k-i-\alpha)a_i'`$. Dividing it by the next divisor $`2k-i`$ gives $`a_{i+1}'=a_i'(1-\alpha/(2k-i))`$ through $`i=k-1`$. Hence $`A_k=(C/(2k))\sum_{i=1}^k l_i`$. The same residual identity at row $`i=k`$ gives $`C-(1+\alpha)A_k=k (C/(2k))l_{k+1}`$, yielding the product with final factor $`1-\alpha/k`$.

For $`\alpha>0`$ and $`k\ge2`$, use the equal-capacity zero-tail witness with cutoff $`p=k-1`$. Its designated greedy gains tend to $`l_1,\ldots,l_k`$ as its positive private bonuses tend to zero. The comparison assignment has value $`2k`$ because $`\beta=0`$. The lower bound applies for each bonus, so the limiting ratio equals the displayed formula. The same shared resources certify actual curvature $`\alpha`$ for every positive bonus. If $`\alpha=0`$, take $`f=0`$, give the $`2k`$ comparison actions unit modular weight in $`g`$, and give the $`k`$ greedy actions on the first label modular weight $`1+\varepsilon`$ in $`g`$. Letting $`\varepsilon`$ tend to zero gives $`1/2`$. For $`k=1`$ and $`\alpha>0`$, use the same one-pair witness and add two extra elements whose actions on label 1 have coverage on separate resources of total singleton $`\eta`$ each, composed of private weight $`(1-\alpha)\eta`$ and common weight $`\alpha\eta`$. No other label action of those two elements has positive value. For $`0<\eta<1`$, greedy first chooses the bonus action, fills label 1, and gains zero later. Either extra action can lose exactly an $`\alpha`$-fraction to the other in the full legal domain. Both curvatures are therefore exact even at capacity one.

For fixed $`\alpha\in[0,1]`$, expanding the product gives

```math
\Gamma(k,k;\alpha,0)
=\frac{1-2^{-(1+\alpha)}}{1+\alpha}
+\frac{\alpha\,2^{-(3+\alpha)}}{k}
+O_\alpha(k^{-2}).
```

Indeed, expand $`\log(1-\alpha/j)`$ through its quadratic term. The sums of $`j^{-1}`$ and $`j^{-2}`$ over $`k\le j<2k`$ are $`\log 2+1/(4k)+O(k^{-2})`$ and $`1/(2k)+O(k^{-2})`$, respectively. The product is therefore $`2^{-\alpha}[1-\alpha(1+\alpha)/(4k)+O_\alpha(k^{-2})]`$.

### 2.2. Any two capacities when the submodular curvature is no larger

Suppose $`0\le\alpha\le\beta<1`$ and write $`k=\min(c_1,c_2)`$. Then

```math
\Gamma(c_1,c_2;\alpha,\beta)=\frac{r}{2-\beta/k}.
```

Use the usual exchange that maintains a feasible assignment containing the greedy prefix, starting from $`O`$. If the current greedy action already belongs to the assignment, retain it and charge it if previously uncharged. Otherwise first remove any action on the same element, then delete one action from the target label if it is still full, and insert the greedy action. Only actions outside the prefix are removed. The final exchange assignment equals $`S`$ because $`S`$ is maximal. Each original comparison action is therefore charged once, on its first removal or on retention, and is individually feasible at its charge step. A step with two charges uses one comparison action from each label. Indeed, removing a conflict on the target label would already free capacity there. Thus at most $`k`$ steps have two charges. This argument also holds for any fixed greedy tie rule.

For $`o\in O`$ set $`v_o=r f_o+g_o`$, $`L=\max_{o\in O}v_o`$, $`G=\max_{o\in O}g_o`$, and $`U=\sum_{o\in O}v_o`$. The curvature bounds imply that a charged action has marginal at least $`qf_o+g_o\ge v_o`$, since $`q\ge r`$. It therefore has $`v_o`$ at most the greedy gain $`a_i`$ at that step. With $`H=h(S)`$ and $`D=2H-U`$, each per-step deficit is nonnegative. If a step charges two actions, their total $`v_o`$ is at most $`2\min(a_i,L)\le a_i+L`$. Every other step charges at most $`a_i`$. Hence $`D\ge H-kL`$. At the first step the action attaining $`L`$ is available and has singleton $`(L-\beta g_o)/r\ge(L-\beta G)/r`$. Consequently the first-step deficit alone gives $`D\ge2(a_1-L)\ge2\beta(L-G)/r`$.

Expand $`g(O)`$ in an order starting with an action attaining $`G`$. The first marginal is $`G`$, and the others are at most their singletons divided by $`r`$. Since $`f(O)\le\sum_{o\in O}f_o`$, this gives $`r h(O)\le U-\beta G`$. Using $`1-\beta/k\ge r`$ and $`L\ge G`$, we obtain $`(1-\beta/k)D\ge \beta(L-G)`$. Therefore

```math
2H-rh(O)\ \ge\ D+\beta G
\ \ge\ \beta L+(\beta/k)D
\ \ge\ (\beta/k)H.
```

For sharpness, put the smaller capacity $`k`$ on label 1 and use $`k`$ pairs $`(u_i,v_i)`$. Give $`(u_i,2)`$ and $`(v_i,1)`$ unit complementarity weight under the same function $`g_v`$ as above. Give $`(u_i,1)`$ an additional modular bonus $`1+\varepsilon`$ on the $`g`$ side. All other weights are zero. Let $`f`$ depend on the number of assigned elements from those pairs, with $`f(0)=0`$ and $`f(t)=\eta[1+q(t-1)]`$ for $`t\ge1`$. This count function has actual curvature $`\alpha`$ because its successive marginals are $`\eta`$ and $`q\eta`$, and there are at least two elements. Two compatible unit-weight actions attain the actual curvature $`\beta`$ in $`g`$. Greedy fills label 1 with all $`(u_i,1)`$ and then assigns all $`v_i`$ to label 2. Any extra places there contribute zero, and adding zero elements to fill them preserves the curvatures. The comparison selecting all $`2k`$ unit-weight actions fits in the prescribed capacities. Its value is $`f(2k)+(2k-\beta)/r`$ and the greedy value is $`f(2k)+k(1+\varepsilon)`$. For this fixed pair of capacities, taking $`\varepsilon,\eta\downarrow0`$ gives the asserted ratio under every tie rule.

## 3. Convergence for fixed capacity proportions

Let $`N\ge2`$, and let $`\Gamma(C;\alpha,\beta)`$ be the infimum of the greedy value divided by the positive optimal value for a prescribed positive integer capacity vector $`C`$. The two components are monotone on the full assignment domain and have actual curvatures $`\alpha,\beta`$. Greedy selects a feasible action of largest present marginal until no feasible action remains.

Fix $`(\alpha,\beta)\in[0,1]^2`$. For every $`u\in(0,\infty)^N`$ there is a common limit $`\gamma(u;\alpha,\beta)`$ for all positive integer capacity sequences $`C^{(k)}`$ satisfying $`C^{(k)}/k\to u`$. The limit is continuous on $`(0,\infty)^N`$ and unchanged by scaling $`u`$ by a positive constant. For a positive integer vector $`c`$, it satisfies

**(1)**

```math
\gamma(c;\alpha,\beta)=\lim_{k\to\infty}\Gamma(kc;\alpha,\beta)
=\inf_{\ell\ge1}\Gamma(\ell c;\alpha,\beta).
```

For every integer $`n\ge1`$ and $`C'\ge nC`$ componentwise,

**(2)**

```math
\Gamma(C';\alpha,\beta)\le
\Gamma(C;\alpha,\beta)
\left[1+\sum_{j=1}^N\left(\frac{C'_j}{nC_j}-1\right)\right].
```

### 3.1. Replicating a greedy trajectory

First take $`\beta<1`$ and write $`r=1-\beta`$. Use the fixed-capacity template result at $`C`$. It provides a finite instance with a specified greedy trajectory of value one that fills every capacity and a feasible comparison of value $`P=1/\Gamma(C;\alpha,\beta)`$. Both curvatures are bounded above by the specified values. Its diminishing component $`F`$ is weighted coverage with private resources and resources shared by pairs of actions. Its increasing component $`G`$ is a modular function with weights $`M_a`$ minus weighted coverage $`U`$. The interval representation of $`U`$ gives finitely many ordinary coverage resources by cutting at the action endpoints. In this representation $`U(\{a\})\le\beta M_a`$.

Replace each original element by $`n`$ distinct copies. On each copy allow the original label choices, with the original actions on a common element now conflicting separately on each copy. The replicated trajectory selects the $`n`$ copies of each original greedy action consecutively, in the original order of actions. A replicated comparison selects all $`n`$ copies of each comparison action. Both assignments fit capacities $`nC`$.

For $`F_n`$, give each copy of an action $`1/n`$ of its private coverage weight. Replace a resource of weight $`w`$ shared by two actions with $`n^2`$ resources, one for each pair of their copies, of weight $`w/n^2`$ each. For an original resource of $`U`$ with weight $`w`$ and holder set $`A`$, put

```math
U_{n,w,A}(X)
=w\min\left(1,\frac1n\sum_{a\in A}m_a(X)\right),
```

where $`m_a(X)`$ is the number of copies of $`a`$ selected in $`X`$. Let $`U_n`$ be the sum of these terms, and define $`G_n`$ by subtracting $`U_n`$ from the modular function with weight $`M_a/n`$ per copy of action $`a`$. Each term of $`U_n`$ is a concave nondecreasing function of a count of selected actions, so it has diminishing marginals. The $`U_n`$ marginal for a copy of $`a`$ lies in $`[0,U(\{a\})/n]`$. Hence $`G_n`$ has increasing marginals in $`[rM_a/n,M_a/n]`$, and its actual curvature is at most $`\beta`$. Each shared fraction in $`F_n`$ is the same as for the original action, which gives curvature at most $`\alpha`$.

At the start of a block the selected actions are complete groups of copies. Every $`U_n`$ resource for which they include a holder is then saturated. Any other resource contains no selected holder yet. During the current block it can receive fewer than $`n`$ holders before the last step, so each single additional holder still increases its value by exactly $`w/n`$. Thus the $`G_n`$ marginal of any available copy throughout the block equals $`1/n`$ times its original action's $`G`$ marginal at the start of the block. The $`F_n`$ marginal likewise agrees with $`1/n`$ of the original $`F`$ marginal at the start. During the block the copies of the prescribed action never cover one another's resources, so their margins stay constant. Others can only decrease. Any available copy in the block has its action type feasible at the start, where label usage is $`n`$ times the original prefix usage and every previously assigned element type has all its copies assigned. Therefore the specified block order is a greedy path. Each chosen marginal is $`1/n`$ of its original value, so the path has value one. The replicated comparison has value $`P`$, because complete groups of copies reproduce the original values of both components.

### 3.2. Expanding the capacities

For the replicated trajectory, let $`a_i`$ be its step gains, $`H=\sum_i a_i=1`$, and $`\tau_j`$ the step at which label $`j`$ fills. Set $`\Delta_j=C'_j-nC_j`$ and $`b_j=\min_{1\le i\le \tau_j}a_i`$. Add $`\Delta_j`$ independent elements with a modular weight $`b_j`$ on label $`j`$ and zero on every other label. Include these modular gains in $`F_n`$. Let $`i_j`$ be the first step through $`\tau_j`$ with $`a_{i_j}=b_j`$. In the enlarged trajectory, select all the new actions on label $`j`$ immediately before the designated replicated action at step $`i_j`$.

Before a replicated label fills, it has a slot for every replicated action whose element is free, even after all the new actions there have been chosen. When the replicated path fills label $`j`$, all $`\Delta_j`$ new actions there are already selected because $`i_j\le\tau_j`$. The expanded label then fills at the same replicated step. Thus the feasible replicated candidates at each step are exactly those of the projected replicated prefix. The new elements leave their marginals unchanged. At a prefix just before replicated step $`i`$, any new action still waiting to be selected has $`i\le i_j`$ and marginal at most $`a_i`$. All new actions scheduled at $`i`$ have marginal equal to $`a_i`$. Hence the interleaved trajectory is a valid greedy path, including when several labels schedule new actions at the same step or when $`b_j=0`$. Its gain is $`H+\sum_j\Delta_j b_j`$, and

```math
\sum_j\Delta_j b_j
\le H\sum_j\frac{\Delta_j}{\tau_j}
\le H\sum_j\frac{\Delta_j}{nC_j}.
```

The first inequality uses $`\tau_j b_j\le\sum_{i\le\tau_j}a_i\le H`$. The second uses $`\tau_j\ge nC_j`$. The replicated comparison remains feasible with value $`P`$.

Give the actions of the complete interleaved trajectory strictly decreasing positive modular bonuses of arbitrarily small total weight. At each step a later designated action has a smaller bonus, and other actions have zero bonus. This makes every designated choice strict and preserves the curvature upper bounds. To attain both actual curvatures, add two independent witness elements with one valued action each on the same existing label. Give each witness private coverage $`q=1-\alpha`$, a shared resource of weight $`\alpha`$, an increasing-component singleton of one, and a bonus $`\beta/r`$ when the pair is present. Scale the witness so that every combined marginal of either action is smaller than the smallest trajectory bonus. The two witnesses are compatible on the full domain, where they realize the stated curvatures. Letting all bonuses tend to zero gives (2) under every tie rule.

### 3.3. The limit and its dependence on the proportions

Let $`A^{(k)}/k\to u>0`$ and $`B^{(\ell)}/\ell\to v>0`$ for two capacity sequences. For fixed $`k`$, take $`C=A^{(k)}`$, $`C'=B^{(\ell)}`$ and $`n=\min_j\lfloor B_j^{(\ell)}/A_j^{(k)}\rfloor`$ in (2). Sending $`\ell`$ to infinity and then letting $`k`$ approach a subsequence realizing its limit inferior gives, with $`\lambda=\min_j v_j/u_j`$,

**(3)**

```math
\limsup_{\ell\to\infty}\Gamma(B^{(\ell)};\alpha,\beta)
\le \liminf_{k\to\infty}\Gamma(A^{(k)};\alpha,\beta)
\left[1+\sum_{j=1}^N\left(\frac{v_j}{\lambda u_j}-1\right)\right].
```

Indeed, for fixed $`k`$, $`n/\ell\to\min_j v_j/A_j^{(k)}`$, so the factor on the right of (2) tends to the corresponding expression for $`u=A^{(k)}/k`$. That expression is continuous for positive vectors. Taking the same sequence twice and then taking two sequences with $`v=u`$ proves existence and independence of the limit. When $`v`$ is a positive multiple of $`u`$, the factor in (3) is one in both directions. For $`v\to u`$, the factor and its counterpart with $`u,v`$ interchanged both tend to one. Since all ratios are bounded by one, (3) proves continuity.

For the integer ray, (2) with $`C=\ell c`$, $`C'=kc`$, and $`n=\lfloor k/\ell\rfloor`$ gives $`\gamma(c;\alpha,\beta)\le\Gamma(\ell c;\alpha,\beta)`$ for every $`\ell`$. The limit is at least the infimum along the ray, proving (1).

There is also an exact expression in terms of finite capacities for every positive real vector $`u`$. Let $`t_C=\min_j u_j/C_j`$. Then

```math
\gamma(u;\alpha,\beta)
=\inf_{C\in\mathbb Z_{>0}^N}
\left[1+\sum_{j=1}^N\left(\frac{u_j}{t_C C_j}-1\right)\right]
\Gamma(C;\alpha,\beta).
```

For each fixed $`C`$, apply (2) with $`C'=B^{(\ell)}`$, $`B^{(\ell)}/\ell\to u`$, and $`n=\min_j\lfloor B_j^{(\ell)}/C_j\rfloor`$. The limit gives $`\gamma(u;\alpha,\beta)`$ at most the corresponding term in the infimum. Conversely take $`C=C^{(k)}`$ along a sequence with $`C^{(k)}/k\to u`$. Then $`kt_C\to1`$, so the penalty factor tends to one and the ratios tend to $`\gamma(u;\alpha,\beta)`$. This gives the opposite inequality.

Write $`\Gamma_N(\alpha,\beta)=\inf_C\Gamma(C;\alpha,\beta)`$ for the sharp ratio over all positive integer capacities. Each direction limit is at least $`\Gamma_N(\alpha,\beta)`$, and (1) gives $`\gamma(C;\alpha,\beta)\le\Gamma(C;\alpha,\beta)`$ for every finite $`C`$. Therefore

```math
\inf_{u\in(0,\infty)^N}\gamma(u;\alpha,\beta)=\Gamma_N(\alpha,\beta).
```

When $`\beta=1`$, use two elements $`u,v`$. Give $`F`$ the respective values $`0,\varepsilon,(2-\alpha)\varepsilon`$ on assignments of sizes $`0,1,2`$. This monotone concave count has actual curvature $`\alpha`$. Put $`a=(u,1)`$, $`b=(u,2)`$, $`d=(v,1)`$, and set

```math
G(X)=\varepsilon\mathbf 1_{\{a\in X\}}+\mathbf 1_{\{\{b,d\}\subseteq X\}}.
```

This increasing-marginal function has a zero singleton for $`b`$ and a positive marginal for $`b`$ in background $`\{d\}`$, giving actual curvature one. For all positive capacities $`\{b,d\}`$ is feasible with value at least one, while greedy first selects $`a`$ and has value at most $`(3-\alpha)\varepsilon`$. As $`\varepsilon\downarrow0`$, this gives $`\Gamma(C;\alpha,1)=0`$. The limit and its continuity follow on this edge as well.

## 4. Positive-tail extremizers require unbounded label-capacity ratios

Assume $`0\le\beta<\alpha<1`$ and write $`q=1-\alpha`$, $`r=1-\beta`$, and $`c_\alpha=(1-e^{-\alpha})/\alpha`$. Let $`R_*=r/\Gamma_2`$ be the coefficient from the sharp two-label bound. For $`0\le\theta\le1`$ set

```math
w(\theta)=(1-\theta/2)^\alpha,\qquad
I(\theta)=\int_0^\theta w(x)\,dx,\qquad
Q(\theta)=(1-\theta)w(\theta),\qquad J=I+Q .
```

Write $`M=\max_\theta(2-\beta I)/J`$. We work in the positive-tail region $`r/q>M`$. The unrestricted variational formula has a unique maximizer $`(\theta_*,z_*)`$, with $`z_*>Q(\theta_*)>0`$. These are the properties of the published two-label formula used below.

Consider a sequence of finite instances whose greedy ratios approach $`\Gamma_2`$. Pad with zero elements if needed to fill the capacities, without changing the given greedy path or its value. Label 1 is the first full label, at step $`m`$, and label 2 has $`d`$ places left. Let $`H`$ be the gain through step $`m`$, and let $`T`$ be the subsequent gain. For an optimal assignment $`O`$, let $`D`$ contain as many label-2 comparison actions on elements unused at step $`m`$ as possible, up to $`d`$ actions. Put $`\ell=|D|`$, $`P=O\setminus D`$, and

```math
W=f(D),\qquad L=W-f(D\mid S_m),\qquad
G_D=\sum_{o\in D}g_o,\qquad
F=f(P\mid D),\qquad C=F+\sum_{o\in P}g_o .
```

The prefix argument chooses $`\theta`$ and $`\lambda>0`$ such that $`H=\lambda J`$, $`\min\{F,H-L/\alpha\}=\lambda I`$, $`C\le2\lambda`$, and $`0\le L\le\alpha\lambda Q`$. Put $`z=W/\lambda`$ and

```math
\Phi(W,L,G)=\int_0^1\max\{qW+G,(W-L+G)e^{-\alpha x}\}\,dx,\quad
\mathcal B(\theta,z)=J+\Phi(z,\alpha Q,0),\quad
\mathcal A(\theta,z)=2-\beta I+rz .
```

### 4.1. Quantities forced by proximity to the unrestricted bound

The prefix and tail estimates give

```math
r h(O)\le \lambda\mathcal A+G_D,\qquad
H+T\ge\lambda\mathcal B+c_\alpha G_D .
```

Indeed $`rF+\sum_{o\in P}g_o=C-\beta F\le\lambda(2-\beta I)`$, and $`r g(O)\le\sum_{o\in O}g_o`$. The tail lower bound is $`T\ge\Phi(W,L,G_D)`$. Increasing both the constant and the initial exponential terms by $`G_D`$ increases the integral by at least $`c_\alpha G_D`$.

For $`v=G_D/\lambda`$, the actual coefficient $`r h(O)/(H+T)`$ is bounded above by $`(\mathcal A+v)/(\mathcal B+c_\alpha v)`$ and hence by $`\max\{\mathcal A/\mathcal B,1/c_\alpha\}`$. Since $`R_*>2>1/c_\alpha`$, proximity to $`R_*`$ forces $`\mathcal A/\mathcal B\to R_*`$. The quotient tends uniformly to $`r/c_\alpha<R_*`$ as $`z\to\infty`$. Compactness in $`\theta`$ and uniqueness of the maximizer therefore give $`(\theta,z)\to(\theta_*,z_*)`$. In particular $`\mathcal B`$ stays bounded. The difference between $`R_*`$ and $`(\mathcal A+v)/(\mathcal B+c_\alpha v)`$ is at least $`(R_*c_\alpha-1)v/(\mathcal B+c_\alpha v)`$, so $`v\to0`$. The previous bounds then squeeze $`(H+T)/\lambda`$ to $`\mathcal B(\theta_*,z_*)`$, and

```math
\frac{T}{\lambda}\longrightarrow \tau_*=\Phi(z_*,\alpha Q_*,0).
```

Here $`Q_*=Q(\theta_*)`$. If some subsequence had $`L/\lambda`$ bounded away below $`\alpha Q_*`$, its limit would make the normalized initial exponential coefficient strictly larger than $`z_*-\alpha Q_*`$. The latter already exceeds $`qz_*`$. By continuity on an interval of positive length at $`x=0`$, this would make the normalized lower bound for $`T`$ strictly larger than $`\tau_*`$. Hence $`L/\lambda\to\alpha Q_*`$. Finally,

```math
\tau_*\lt z_*-\alpha Q_* .
```

This follows because the constant branch is strictly smaller than $`z_*-\alpha Q_*`$ and the exponential branch is strictly smaller at every $`x>0`$.

### 4.2. The number of remaining steps and of comparison actions

For $`\ell>0`$ the existing tail potential gives a stronger inequality,

```math
T\ge\Phi(W,L,G_D)+\frac{d-\ell}{\ell}\bigl(W-L+G_D-T\bigr)_+ .
```

To see this, apply the same potential proof to the first $`\ell`$ tail steps alone. After $`j`$ such steps and $`c`$ matches, the potential uses $`u=\ell-j`$ and $`K=\ell-c\ge u`$. Each unmatched action of $`D`$ stays feasible. The charge inequalities for the potential hold with this $`K`$, so the gain on these first $`\ell`$ steps is at least $`\Phi(W,L,G_D)`$. For any later step, let $`Z`$ be the gain so far in the tail and $`X`$ the part from matched actions. The marginal charge inequality gives $`\ell a\ge \max\{0,W-L+G_D-\alpha(Z-X)-X\}`$ for its gain $`a`$, since there are at most $`\ell`$ remaining comparison actions. The same inequality holds when all actions are matched, when the expression inside the maximum is nonpositive. Since $`Z\le T`$ and $`0<\alpha<1`$, each later step contributes at least $`(W-L+G_D-T)_+/\ell`$.

Along the sequence, $`\ell>0`$ eventually because $`W/\lambda\to z_*>0`$. The normalized first term of the strengthened inequality tends to $`\tau_*`$. The last positive part, divided by $`\lambda`$, tends to $`z_*-\alpha Q_*-\tau_*>0`$. Thus $`(d-\ell)/\ell\to0`$.

We next show $`\liminf(d-\ell)/m\ge1`$. Before prefix step $`t+1`$ with $`t<m`$, the number of unassigned actions of $`P`$ is at most both $`2m-t`$ and $`m+d-\ell`$. The latter holds because a comparison assignment uses at most the sum of both capacities. If $`(d-\ell)/m\le1-\delta`$ along a subsequence for a fixed $`\delta>0`$, write $`p=m-(d-\ell)\ge\delta m`$. The prefix recurrence on that subsequence becomes

```math
C\le H_t+\min\{2m-t,2m-p\}a_{t+1}
+\alpha\min\{H_t,\lambda I\}.
```

For $`m\ge2`$, compare it with $`y'=C-y-\alpha\min\{y,\lambda I\}`$, $`y(0)=0`$, using a time increment $`-\log(1-1/u)`$ for a denominator $`u`$. The right-hand side as a function of $`y`$ has slopes in $`[-(1+\alpha),-1]`$. The flow increment from a nonnegative derivative is at most the starting derivative divided by $`u`$, and the discrete update is increasing since $`u\ge2`$. Thus $`H`$ bounds the corresponding flow endpoint from above. The first $`p`$ increments have denominator $`2m-p`$. Their total is at least $`p/(2m-p)`$, while the original first $`p`$ increments sum to $`\log(2m/(2m-p))`$. The remaining increments are the same as in the original argument, so the total time is at least $`\log2+\phi(\delta)`$, where

```math
\phi(x)=x/(2-x)+\log(1-x/2)\gt 0\qquad(0\lt x\le1).
```

For $`C=2\lambda`$, the flow is $`H`$ at time $`\log2`$, with derivative $`\lambda w(\theta)`$. Beyond that time it has passed the cutoff $`\lambda I`$, so it increases by $`\lambda w(\theta)(1-e^{-s})`$ after an additional time $`s`$. At each fixed time the flow is Lipschitz with constant at most one in $`C`$. This follows by comparing the two ordered flows and using the upper slope $`-1`$ for their difference. Consequently

```math
C\le 2\lambda-\eta H,\qquad
\eta=2^{-\alpha}\bigl(1-e^{-\phi(\delta)}\bigr)>0,
```

where we used $`J\le1`$ and $`w\ge2^{-\alpha}`$. In the possible case $`m=1`$ on the subsequence, $`p=1`$ and the first-step comparison gives $`C\le H`$, so the same conclusion holds. This improvement lowers the upper bound for $`r h(O)`$ by $`\eta H`$. The variational comparison gives $`R_*(H+T)-r h(O)\ge\eta H`$. Since $`H/(H+T)`$ tends to $`J(\theta_*)/\mathcal B(\theta_*,z_*)>0`$, this contradicts proximity to $`R_*`$. It follows that $`\liminf(d-\ell)/m\ge1`$.

Together the two count estimates imply $`\ell/m\to\infty`$ and hence $`d/m\to\infty`$. The first label's capacity is at most $`m`$, and the second label's capacity is at least $`d`$. Thus the ratio of the second capacity to the first tends to infinity in every such sequence. In particular, for each fixed bound on the capacity ratio, the worst greedy ratio is uniformly strictly greater than $`\Gamma_2`$ throughout the positive-tail curvature region, with the positive gap allowed to depend on the ratio bound and the two curvatures.

With enough zero elements, choose an optimum filling both capacities $`c_1,c_2`$. If $`e`$ of the first $`m`$ greedy elements receive label 2 in that optimum, then $`\ell=\min\{c_2-e,d\}`$ and $`d-\ell=\max\{0,e-(m-c_1)\}\le c_1\le m`$. For this choice of optimum we also obtain

```math
\frac{d-\ell}{m}\longrightarrow1,\qquad
\frac{c_1}{m}\longrightarrow1,\qquad
\frac{e}{m}\longrightarrow1 .
```

### 4.3. Exact conditions on a prescribed sequence of capacities

The smaller capacity must also tend to infinity. First, the optimal angle satisfies $`\theta_*>0`$. In the published scalar equation, $`\theta_*`$ maximizes $`2-(\beta+R_*)I(\theta)-KQ(\theta)`$ with maximum zero. If $`\theta_*=0`$, its value zero forces $`K=2`$. Its derivative there would then be $`2+\alpha-\beta-R_*>0`$, by the strict two-label improvement over the universal coefficient. This is incompatible with a maximum at zero.

The limiting value of $`r h(O)/\lambda`$ is $`\mathcal A(\theta_*,z_*)`$. Since $`r h(O)\le C-\beta\lambda I+rW+G_D`$ and $`C\le2\lambda`$, it follows that $`C/\lambda\to2`$. The normalized cutoff $`I(\theta)`$ tends to the positive number $`I(\theta_*)`$. Suppose a subsequence has constant $`m`$. In the original prefix comparison the first denominator is $`2m`$, with time increment $`v=-\log(1-1/(2m))`$. For the limiting normalized flow the derivative starts at $`2`$ and decreases at rate $`1+\alpha`$ while the flow is strictly below the positive cutoff. Subsequently the rate is at least $`1`$. Its value at $`v`$ is therefore strictly less than $`2(1-e^{-v})=2/(2m)`$. In contrast, the normalized first greedy gain is at least $`(C/\lambda)/(2m)`$, which tends to $`2/(2m)`$. By continuous dependence of the flow on its two parameters, the first-step gap stays positive on the subsequence. Each subsequent discrete update, with denominator $`u=2m-t`$, has all secant slopes at least $`1-(1+\alpha)/u>0`$. The comparison with the flow propagates a fixed positive part of the gap to the endpoint. This contradicts $`H/\lambda=J(\theta)\to J(\theta_*)`$, which is also the limit of the normalized flow at time $`\log2`$. We conclude that $`m\to\infty`$ and hence $`c_1\to\infty`$.

Conversely, consider any prescribed sequence of capacity pairs $`(a_j,b_j)`$ with $`a_j\le b_j`$, $`a_j\to\infty`$ and $`b_j/a_j\to\infty`$. Use the published positive-tail matching construction at $`(\theta_*,z_*)`$. In each instance set the size of the prefix to $`n=a_j`$, the final label capacity to $`d=b_j`$, and the number of tail comparison elements to $`\ell=d-n`$. Choose a cutoff $`p`$ with $`1\le p<n`$ and $`p/n\to\theta_*`$. Write $`l`$ for the frozen prefix price of the construction, $`Q_n=(n-p)l/n`$, $`z_n=\max\{z_*,Q_n\}`$, and $`B_n=nz_n/\ell`$. Then $`Q_n\to Q_*`$, $`B_n\to0`$, and $`d/\ell\to1`$. The tail competition begins at $`y_0=B_n-\alpha nQ_n/\ell`$ and evolves by

```math
y_{i+1}=\max\{qB_n,(1-\alpha/\ell)y_i\},\qquad 0\le i\lt d .
```

Give each prescribed tail competitor $`i+1`$ singleton value $`y_i+\eta_n`$, with $`\eta_n=\min\{d^{-2},(B_n-y_0)/2\}>0`$. The prefix comparisons hold for large $`j`$, since all tail singleton values vanish and the frozen prefix price is bounded below. There are exactly $`d`$ tail competitors and the comparison solution fits exactly $`n+\ell=d`$ actions on the last label. The shared coverage still respects the curvature budgets, and the same compatible prefix comparison actions certify both actual curvatures. The tail bonus contributes at most $`1/(dn)`$ after dividing by $`n`$. Its tail gain divided by $`n`$ tends to $`\tau_*`$ by the original Riemann sum, since $`d/\ell\to1`$. The prefix and comparison values have the same normalized limits as in the original matching construction. Thus the greedy ratio tends to $`\Gamma_2`$ under all tie rules at these prescribed capacities.

Consequently, in the positive-tail region, the worst ratios at a prescribed sequence of capacity pairs converge to the unrestricted two-label ratio if and only if the smaller capacities and the larger-to-smaller capacity ratios both tend to infinity. For necessity, at each capacity pair one can choose an instance arbitrarily close to its capacity-specific infimum and apply the previous argument.

At $`(\alpha,\beta)=(0.9,0.2)`$, the positive-tail condition follows from $`J(\theta)\ge w(\theta)\ge2^{-\alpha}`$, giving $`M\le2^{1+\alpha}<4<8=r/q`$. The strict gap therefore applies to equal capacities at these curvatures.

### 4.4. Prescribed capacity sequences in the interior zero-tail region

Now let $`0\le\beta<\alpha<1`$ and $`r/q\le M`$, so that $`R_*=M>2`$. The smallest capacity tending to infinity is necessary and sufficient for the capacity-specific infima to converge to the unrestricted ratio.

The argument bounding $`(\mathcal A+v)/(\mathcal B+c_\alpha v)`$ still gives bounded $`z`$, vanishing $`v`$, and a positive lower bound on $`H/(H+T)`$ on any sequence approaching $`r/M`$. Uniqueness of the variational maximizer is unnecessary. At any limit point $`(\theta,z)`$ one has

```math
0=\mathcal A-M\mathcal B
\le (2-\beta I)-MJ+(r-Mq)z
\le 0 .
```

Thus each limiting angle maximizes $`(2-\beta I)/J`$. These angles are bounded away from zero, because the quotient takes value $`2`$ at zero and increases to its right. Along any convergent subsequence of parameters, the same squeeze as before gives $`C/\lambda\to2`$. If $`m`$ stayed bounded on a subsequence, its limiting angle would give a positive cutoff and the first-step discrete comparison would again have a fixed positive gap. Hence $`m\to\infty`$. The strengthened prefix argument for $`\liminf(d-\ell)/m\ge1`$ uses the positive lower bound on $`H/(H+T)`$ and applies unchanged. Padding so that the optimum fills the capacities gives $`d-\ell\le c_1\le m`$. Both $`c_1`$ and $`c_2\ge d`$ therefore tend to infinity.

For sufficiency, use the zero-tail equal-capacity witness with $`n=\min(c_1,c_2)`$ and a maximizing angle for $`M`$. Assign the smaller capacity to the prefix label. Increasing the other label's capacity does not change the prefix comparisons, and the main comparison actions on that label are all blocked by their elements once the prefix ends. Thus extra positions have zero gain, and the comparison assignment remains feasible.

## 5. Curvature boundaries and the capacity-ratio threshold

In the following capacity-sequence statements, both positive integer capacities tend to infinity.

- If $`\beta=1`$, the infimum is zero for every capacity pair. In the two-element construction from the unrestricted theorem, greedy gives $`u`$ label 1 and blocks the complementary action on $`u`$ that uses label 2. The comparison assignment uses one slot of each label, so changing either capacity preserves its feasibility and the ratio still tends to zero.
- If $`0\le\alpha\le\beta<1`$, the unrestricted coefficient $`r/2`$ is attained in the limit along every capacity sequence. Put the smaller capacity $`n`$ on label 1 and use the equal-capacity witness from the unrestricted theorem on $`n`$ pairs of elements. Greedy fills label 1 with the designated $`u_i`$ actions, then assigns the remaining $`v_i`$ to label 2. The comparison uses just $`n`$ slots of each label. Extra slots on label 2 can remain empty or be filled by dummy elements that both components ignore.
- If $`0\le\beta<\alpha<1`$ and $`r/q\le M`$, the unrestricted optimal coefficient is $`R_*=M`$, where $`M=\max_\theta(2-\beta I(\theta))/J(\theta)`$. The zero-tail witness in the unrestricted theorem works along every capacity sequence, using the smaller capacity $`n`$ on label 1 and any capacity at least $`n`$ on label 2. Before label 1 fills, label 2 had room at every step in the original witness, so increasing its capacity leaves all relevant comparisons the same. When label 1 fills, each comparison action on label 2 conflicts with an already assigned element, and each other comparison action uses the full label. All subsequent gains are zero, and the comparison needs only $`n`$ slots of each label. Dummy elements, if added, leave the actual curvatures unchanged.

Now suppose $`\alpha=1`$ and $`0\le\beta<1`$. The unrestricted ratio is $`r/(2+r)`$. For each $`\kappa_0<2`$, the infimum over finite instances with capacity ratio at most $`\kappa_0`$ is strictly larger, uniformly over capacities and tie rules. If the ratio has limit inferior at least 2, the unrestricted ratio is approached on that sequence of capacities.

### 5.1. Why a near-extremal sequence requires capacity ratio at least 2

Use the two-label prefix and tail notation. At the first saturation step $`m`$, the other label has $`d`$ slots left. The gains up to step $`t\le m`$ are $`H_t`$, and $`a_{t+1}=H_{t+1}-H_t`$. Put $`H=H_m`$, with $`T`$ the tail gain. Choose $`D`$ from the optimum on elements still unassigned at step $`m`$, using the remaining label and as many as possible up to $`d`$. Put $`P=O\setminus D`$ and $`\ell=|D|`$. Use $`W=f(D)`$, $`L_t=W-f(D\mid S_t)`$, $`L=L_m`$, $`F=f(P\mid D)`$, $`G_P=\sum_{o\in P}g_o`$, $`G_D=\sum_{o\in D}g_o`$, $`C=F+G_P`$, and $`k_0=\min(F,H-L)`$. Zero-value elements can complete the path to full capacities. In particular $`H>0`$ when the optimum is positive, since a zero initial greedy gain would force all singletons to be zero and then both components to vanish.

The prefix comparison from the unrestricted argument applies at $`\alpha=1`$. The counting inequality reads $`C\le H_t+(2m-t)a_{t+1}+\min(H_t,k_0)`$. Its continuous comparison uses the equation $`y'=C-y-\min(y,k_0)`$, starting at zero. The right hand side is Lipschitz, with slopes $`-2`$ and $`-1`$. For $`u=2m-t\ge2`$, the discrete update $`y+[C-y-\min(y,k_0)]/u`$ is nondecreasing, including $`u=2`$. Over an interval of length $`-\log(1-1/u)`$ the flow gain is at most the initial derivative divided by $`u`$, since along the increasing flow the derivative decays at least as fast as $`e^{-s}`$. The interval lengths sum to $`\log 2`$. At this time the endpoint is strictly increasing in $`C`$. For two values of $`C`$ differing by $`\Delta>0`$, the two solutions differ by at least $`(\Delta/2)(1-e^{-2s})`$ at time $`s`$, by scalar comparison and the slope bound $`-2`$.

In the endpoint notation $`I=\theta-\theta^2/4`$, $`Q=(1-\theta)(1-\theta/2)`$, $`J=I+Q`$, choose $`k_0/H=I/J`$ and $`\lambda=H/J`$. For $`C=2\lambda`$, use $`x=2(1-e^{-s})`$. The solution is $`\lambda I(x)`$ before $`x=\theta`$ and continues at constant slope $`\lambda(1-\theta/2)`$ in $`x`$ up to $`x=1`$. If $`k_0=0`$, then $`\theta=0`$ and only the constant-slope part is present. If $`k_0=H`$, then $`\theta=1`$ and only the first part is present. In either case the endpoint is $`H`$. This proves $`C\le2\lambda`$, hence $`rF+G_P\le\lambda(2-\beta I)`$ and $`L\le\lambda Q`$, the bounds in (7) of the two-label paper. Its tail bound (8) also applies at $`\alpha=1`$. Its potential treats a single remaining step directly and any logarithm in the remaining cases has positive argument $`1-1/K`$ for $`K>1`$. In particular $`W-L+G_D\le T/c`$ where $`c=1-e^{-1}`$.

Write $`B=2+r`$. Since only one label remains in the tail, comparison actions can be charged at most once per tail step in the exchange argument. It gives $`r h(O)\le B(H+T)-T`$. Suppose a sequence approaches $`r/B`$, so $`r h(O)/(H+T)\to B`$. Then $`T/H\to0`$. The prefix and tail bounds give

```math
\begin{aligned}
r h(O)&\le rF+G_P+rW+G_D\\
&\le \lambda(2-\beta I+rQ)+T/c
= B H-\lambda\,\theta^2/4+T/c.
\end{aligned}
```

Thus $`\theta\to0`$, $`\lambda/H\to1`$, and $`k_0/H\to0`$. The bound $`L\le H`$ gives $`r h(O)\le C+r H+T/c`$, so $`C/H\to2`$ by $`C\le2\lambda`$. Also $`W\le H+T/c`$, $`G_D\le T/c`$ and $`r h(O)\le C+rW+G_D`$, giving $`W/H\to1`$.

Put $`A=C-k_0`$. The prefix inequality implies $`a_{t+1}\ge(A-H_t)/(2m-t)`$. Iteration from any $`t`$ to $`m`$ multiplies the remaining deficit $`A-H_t`$ by $`m/(2m-t)`$. Thus

```math
H_t/H\le t/m+(1-t/m)\varepsilon,\qquad
\varepsilon=2-A/H\ge0.
```

Along the sequence $`\varepsilon\to0`$. Each action in $`D`$ is feasible at every prefix step, and diminishing marginals give $`W\le L_t+\ell a_{t+1}\le H_t+\ell a_{t+1}`$. Averaging the first $`j`$ inequalities and using the bound on $`H_t/H`$ gives

```math
W/H\le\frac{j-1}{2m}+\varepsilon+\frac{\ell}{m}(1+\varepsilon m/j).
```

Choose $`j=\lceil\eta m\rceil`$ for any fixed $`\eta\in(0,1)`$. Then $`(j-1)/m<\eta`$ and $`m/j\le1/\eta`$, including $`j=1`$. Since $`W/H\to1`$, letting $`\eta\downarrow0`$ after taking the limit inferior gives $`\liminf\ell/m\ge1`$.

The number of unassigned $`P`$ actions is at most $`2m-t`$ as before and at most $`|P|\le m+d-\ell`$. Set $`e=\max(0,m-d+\ell)\in[0,m]`$. Replace the prefix divisor by $`\min(2m-t,2m-e)`$ and iterate the linear deficit inequality. This gives

```math
H\ge A(1-p),\qquad
p=\left(1-\frac{1}{2m-e}\right)^e\frac{m}{2m-e}.
```

For $`e=0`$ the first factor is the empty product. If the divisor is 1, then $`e=m=1`$ and the corresponding product is zero. In all cases, with $`x=e/m`$,

```math
p\le \frac{\exp[-x/(2-x)]}{2-x}.
```

The expression on the right starts at $`1/2`$ and strictly decreases for $`x>0`$, as its logarithmic derivative is $`-x/(2-x)^2`$. Since $`A/H\to2`$, the inequality forces $`e/m\to0`$. Together with $`\liminf\ell/m\ge1`$ this yields $`\liminf d/m\ge2`$. The first saturated label has capacity at most $`m`$ and the second has total capacity at least $`d`$. Their capacity ratio in this order therefore has limit inferior at least 2. This rules out a near-extremal sequence with capacity ratio bounded above by any fixed $`\kappa_0<2`$, and proves the uniform strict gap.

### 5.2. Matching instances at and above the threshold

Write $`a\le b`$ for the two capacities and set $`p=\min(a,b-a)`$. When $`a,b\to\infty`$ and $`\liminf b/a\ge2`$, we have $`p/a\to1`$. Put the smaller capacity on label 1. For each $`1\le i\le a`$, the greedy action $`(u_i,1)`$ covers a unit resource with private bonus $`\varepsilon_a>0`$. For $`i\le p`$, the same resource is also covered by $`(v_i,2)`$, with all these elements distinct. Use unit complementarity weights for $`(u_i,2)`$ and $`(w_i,1)`$, where the $`w_i`$ are further distinct elements. Use the unrestricted witness's complementarity function $`g_v(X)=(\sum_{o\in X}v_o-\beta\max_{o\in X}v_o)/r`$ with other weights zero and $`\max\varnothing=0`$.

All $`(u_i,1)`$ have gain $`1+\varepsilon_a`$ and strictly beat every other available action until label 1 fills. Then every feasible gain is zero. The comparison assignment can choose all $`a`$ actions $`(w_i,1)`$, all $`a`$ actions $`(u_i,2)`$, and the $`p`$ actions $`(v_i,2)`$ because $`a+p\le b`$. Its value is $`(2a-\beta)/r+p`$. The actual submodular curvature is 1 as witnessed by any $`(v_i,2)`$ after covering its resource. Two compatible unit-weight actions certify the actual supermodular curvature $`\beta`$. As $`\varepsilon_a\to0`$ the ratio of greedy's $`a(1+\varepsilon_a)`$ to the comparison value tends to $`r/(2+r)`$, and the unrestricted guarantee gives the matching limit for the true optimum. Any unused capacity can be filled with zero-value elements.

## 6. A light tail at every unequal capacity ratio

Write $`\gamma_\rho`$ for the limiting worst ratio with capacities $`(a,b)`$ satisfying $`a\le b`$ and $`b/a\to\rho`$, where $`a\to\infty`$ and $`\rho\ge1`$. Put $`q=1-\alpha`$, $`r=1-\beta`$, and use the equal-capacity functions

```math
w(\theta)=(1-\theta/2)^\alpha,\quad
I(\theta)=\int_0^\theta w(t)\,dt,\quad Q(\theta)=(1-\theta)w(\theta),\quad
J(\theta)=I(\theta)+Q(\theta),\quad M=\max_\theta\frac{2-\beta I(\theta)}{J(\theta)}.
```

Suppose $`0\le\beta<\alpha\le1`$ and $`r>qM`$. This includes the positive-tail curvature region and the boundary $`\alpha=1>\beta`$. Then $`\gamma_\rho<\gamma_1=r/M`$ for every $`\rho>1`$. For each fixed pair of curvatures in this range,

```math
\gamma_1-\gamma_\rho=\Theta_{\alpha,\beta}(\rho-1)
\qquad(\rho\downarrow1).
```

To construct the instances, choose $`\theta<1`$ and $`0<z<Q(\theta)`$ with $`z/(\rho-1)<w(\theta)`$. Use the zero-tail equal-capacity construction on $`a`$ pairs. Its first $`p`$ greedy steps share resources with its main comparison actions, where $`p/a\to\theta`$. After step $`p`$, the remaining $`a-p`$ designated greedy actions all have the same unperturbed gain $`l_{p+1}`$, which tends to $`w(\theta)`$. Replace private coverage of total weight $`\alpha az`$ in those $`a-p`$ actions by shared coverage of the same total weight. Divide it equally over all pairs of one of those actions and a new comparison action. There are $`\ell=b-a`$ such new actions, all on label 2 and on distinct new elements. Add private coverage $`qaz/\ell`$ to each new action. Thus each new action starts with singleton gain $`az/\ell`$ and has residual gain $`qaz/\ell`$ once label 1 fills. Its shared fraction is $`\alpha`$. Each of the $`a-p`$ designated greedy actions shares at most an $`\alpha`$ fraction of its coverage for sufficiently large $`a`$, by $`z<Q(\theta)`$.

The new singleton gains are strictly below the designated prefix gains for all sufficiently large $`a`$, since $`az/\ell\to z/(\rho-1)<w(\theta)`$. Greedy therefore fills label 1 as in the equal-capacity construction. The remaining positive gains can only come from the new comparison actions, whose total residual gain is $`qaz`$. Those actions have disjoint resources from each other, and label 2 can accept them all. The retained main comparison actions certify both actual curvatures as in the equal-capacity construction. The comparison assignment can take all $`2a`$ main actions and all $`\ell`$ new actions, using its $`b`$ slots on label 2. Its value increases by $`az`$. Dividing by $`a`$ and taking the limit gives

```math
\gamma_\rho\le\frac{r}{R(\theta,z)},\qquad
R(\theta,z)=\frac{2-\beta I(\theta)+rz}{J(\theta)+qz},\qquad
(J+qz)(R(\theta,z)-M)=2-\beta I-MJ+(r-qM)z.
```

If $`\beta>0`$, choose a maximizing angle for $`M`$. It lies below $`1`$ because $`J'(1)=0`$ and the numerator has strictly negative derivative there. For this angle the first three terms on the right sum to zero, and any sufficiently small $`z>0`$ gives $`R(\theta,z)>M`$. If $`\beta=0`$, the maximizing angle is $`1`$. Choose $`\theta=1-t`$ and $`z=Q(\theta)/2`$ for small $`t>0`$. Here the prefix shortfall $`MJ(\theta)-2`$ is $`O_\alpha(t^2)`$ because $`J'(1)=0`$, while $`(r-qM)z`$ is positive and of order $`t`$. This again gives $`R(\theta,z)>M`$.

For the quantitative statement put $`d=\rho-1`$. For $`\beta>0`$, keep the maximizing angle and set $`z=d\,w(\theta)/2`$. For $`\beta=0`$, set $`\theta=1-d`$ and $`z=Q(\theta)/2`$. For sufficiently small $`d>0`$ the strict constraints on $`z`$ hold in both cases, and $`R(\theta,z)-M`$ is bounded below by a positive constant times $`d`$. The displayed construction then bounds $`\gamma_1-\gamma_\rho`$ below by a positive constant times $`d`$. In the reverse direction the capacity expansion inequality, applied from direction $`(1,\rho)`$ to $`(1,1)`$, gives $`\gamma_1\le(1+d)\gamma_\rho`$. This bounds the same difference above by $`\gamma_1d`$.

## 7. The leading term as the capacity-ratio bound grows

Assume $`0\le\beta<\alpha<1`$ and $`r/q>M`$. Let $`R_*`$ be the unrestricted two-label coefficient, $`(\theta_*,z_*)`$ its unique maximizing parameters, and $`\Gamma_*=r/R_*`$. Write

```math
\tau(\theta,z)=\int_0^1\max\{qz,(z-\alpha Q(\theta))e^{-\alpha x}\}\,dx,\qquad
D_*=J(\theta_*)+\tau(\theta_*,z_*).
```

Let $`\Gamma_{\le K}`$ be the infimum over all finite instances with capacity ratio at most $`K`$, and let $`\gamma_K`$ be the limiting worst ratio in the capacity direction $`(1,K)`$. Then

```math
\lim_{K\to\infty}K(\Gamma_{\le K}-\Gamma_*)
=\lim_{K\to\infty}K(\gamma_K-\Gamma_*)
=\Gamma_*\,\frac{qz_*}{D_*}.
```

### 7.1. A longer tail estimate for sequences approaching the unrestricted bound

Use the two-label prefix and tail quantities with $`\lambda=H/J(\theta)`$, $`d`$ tail steps, and $`\ell=|D|\le d`$ tail comparison actions. For a sequence approaching $`\Gamma_*`$, prefix and tail stability give

```math
\liminf\frac{d-\ell}{m}\ge1,\qquad
\frac{\ell}{d}\to1,\qquad
\frac{W-L+G_D}{\lambda}\to s_*z_*,\qquad
\frac{qW+G_D}{\lambda}\to qz_*,\qquad
\frac{T}{\lambda}\to\tau(\theta_*,z_*),
```

where $`s_*=1-\alpha Q(\theta_*)/z_*`$ lies in $`(q,qe^\alpha)`$. In particular $`\ell\to\infty`$. Set $`A_0=W-L+G_D`$ and $`B_0=qW+G_D`$. Since the exponential branch starts above the floor and decreases, $`\tau(\theta_*,z_*)<s_*z_*`$. Thus $`A_0-T`$ is bounded below by a positive constant times $`\lambda`$ along the sequence.

After $`j`$ tail steps and $`c`$ matches in $`D`$, let $`u=d-j`$, $`v=\ell-c`$, and use the finite tail states

```math
A=A_0-\alpha(Z-X)-X,\qquad B=B_0-X,
```

where $`Z`$ is the gain of those $`j`$ steps and $`X`$ is the gain from matches. The candidate bound gives $`v a\ge\max\{0,A,B\}`$ for the next gain $`a`$ if $`u>0`$. At every such step $`A\ge A_0-T`$, so $`v>0`$. Define $`\mathcal P(A,B,t)=\int_0^t\max\{0,B,Ae^{-\alpha x}\}\,dx`$. As long as $`u>v`$, use the truncated horizon $`1`$. A matched step reduces both $`A`$ and $`B`$ by $`a`$ and lowers this potential by at most $`a`$. An unmatched step reduces only $`A`$, by $`\alpha a`$, and lowers the potential by at most $`(1-e^{-\alpha})a`$. After $`d-\ell`$ unmatched steps the horizons agree, since $`u-v`$ equals $`d-\ell`$ minus the number of unmatched steps so far. The ordinary finite tail bound applies to all later steps. Because
$`(T-\mathcal P(A_0,B_0,1))/\lambda\to0`$, the total gain of the unmatched steps while $`u>v`$ is $`o(\lambda)`$.

Throughout those initial steps $`A-B`$ equals $`A_0-B_0`$ less $`\alpha`$ times the cumulative unmatched gain. Hence it remains bounded below by a positive constant times $`\lambda`$. As $`0<A\le A_0=O(\lambda)`$, the exponential branch dominates throughout $`[0,x_0]`$ for some fixed $`x_0\in(0,1)`$ and all those steps. At a matched step, the potential drop on that interval is at most $`ae^{-\alpha x}`$ pointwise, and its integrand drops by at most $`a`$ elsewhere. Its total drop at horizon $`1`$ is therefore at most $`(1-\eta)a`$, where $`\eta=\int_0^{x_0}(1-e^{-\alpha x})\,dx>0`$. The same telescoping slack shows that the total matched gain while $`u>v`$ is $`o(\lambda)`$ as well. Each of these initial steps costs at least $`(A_0-T)/\ell`$, so their number is $`o(\ell)`$. It follows that $`u/v=1+o(1)`$ uniformly in this part of the path.

Now use the full horizon $`t=u/v`$. While $`u>v`$, a matched step increases $`t`$, and its potential drop is at most $`(t-\eta)a\le a`$ for all sufficiently late instances in the sequence. For an unmatched step put $`\epsilon=1/v`$. Increasing $`a`$ can lower the new potential by at most $`1-e^{-\alpha(t-\epsilon)}`$ times the increase. It thus suffices to use $`a=\epsilon A`$ when $`A>\max(0,B)`$. Writing $`B_+=\max(0,B)`$, the new exponential starts at $`A(1-\alpha\epsilon)`$, which shifts the integrand by $`\sigma=-\log(1-\alpha\epsilon)/\alpha\ge\epsilon`$. With $`p(x)=\max\{B_+,Ae^{-\alpha x}\}`$, its old potential minus its new potential is

```math
\int_0^\sigma p(x)\,dx-\int_t^{t+\sigma-\epsilon}p(x)\,dx
\le A\epsilon .
```

The estimate uses $`B_+\le p(x)\le B_++(A-B_+)e^{-\alpha x}`$. If $`A\le B_+`$, both integrands equal $`B_+`$ and the drop is $`\epsilon B_+\le a`$. Once $`u=v`$, the ordinary potential argument handles the remaining steps. Telescoping on the full horizon, and using $`A_0/B_0\to s_*/q<e^\alpha`$, gives

```math
T\ge\mathcal P(A_0,B_0,d/\ell)
=\mathcal P(A_0,B_0,1)+B_0\frac{d-\ell}{\ell}
```

for all sufficiently late instances of the sequence.

### 7.2. Matching the leading constant

The unrestricted comparison of the prefix and tail bounds uses $`\mathcal P(A_0,B_0,1)`$ as the lower bound for $`T`$. The extra tail gain just proved therefore gives

```math
R_*h(S)-r h(O)\ge R_* B_0\frac{d-\ell}{\ell}.
```

For an instance of capacity ratio at most $`K`$ we have $`\ell\le d\le K m`$. Select instances with ratios within $`o(1/K)`$ of $`\Gamma_{\le K}`$ as $`K\to\infty`$. The construction below gives $`\Gamma_{\le K}\to\Gamma_*`$, so the longer tail estimate and the stability limits apply. We have $`K(d-\ell)/\ell\ge(d-\ell)/m`$ and $`h(O)/\lambda\to R_*D_*/r`$. Dividing the preceding inequality by $`R_*h(O)`$ gives the required lower bound on the scaled gap.

For each sufficiently large fixed $`K`$, use the unrestricted matching construction at $`(\theta_*,z_*)`$, with first capacity $`n`$, second capacity $`\lfloor Kn\rfloor`$, and $`\ell=\lfloor Kn\rfloor-n`$ tail comparison elements. Use $`\lfloor Kn\rfloor`$ tail competitors. The largest new singleton tends to at most $`z_* /(K-1)`$, below the smallest prefix gain for sufficiently large $`K`$. The same recurrence and curvature verification therefore apply. As $`n\to\infty`$, the normalized tail gain is a Riemann integral up to $`K/(K-1)`$. The floor is already active before time $`1`$, so its extra cost over $`\tau(\theta_*,z_*)`$ is $`qz_* /(K-1)`$. The normalized comparison value is unchanged. Thus

```math
\Gamma_{\le K}\le\gamma_K
\le\Gamma_*\left(1+\frac{qz_*}{(K-1)D_*}\right).
```

This proves both limits.

## 8. Fixed capacity proportions with three or more labels

Fix $`N\ge3`$ and $`0\le\beta<\alpha<1`$, and write $`q=1-\alpha`$ and $`r=1-\beta`$. Let $`\Gamma_N=r/R_N`$ be the sharp guarantee when the positive integer capacity vector can vary freely. For prescribed positive proportions $`\nu=(\nu_1,\ldots,\nu_N)`$, set $`\xi=\max_i\nu_i/\sum_i\nu_i`$. Along any sequence of capacity vectors with $`C_i^{(k)}/k\to\nu_i`$, the worst ratio approaches $`\Gamma_N`$ exactly when

```math
r/q\le R_N \qquad\text{and}\qquad \xi\ge\tfrac12 .
```

If either condition fails, the limiting ratio is strictly larger than $`\Gamma_N`$. In particular, equal capacities give a strict improvement for all $`N\ge3`$ in this curvature region. If $`r/q>R_N`$, any sequence of instances approaching $`\Gamma_N`$ must have one label whose capacity, divided by the sum of the other capacities, tends to infinity. This is the last label that greedy fills in each instance.

The proof uses the stepwise extraction and the finite-stage variational maximum (F1)–(F2) of the fixed-label theorem. Use the functions $`w,I,Q,J`$ from that theorem, and set $`c_\alpha=\int_0^1e^{-\alpha x}\,dx>1/2`$. Sections 3.2–3.3 of the fixed-label theorem give the final stage bound and the comparison action extraction. Sections 5–7 give strict increase of $`R_N`$, compactness of (F2) after normalization, and the construction with transfers only to the next stage.

### 8.1. Comparison action counts in nearly tight instances

Add zero-valued elements to fill all capacities along the given greedy path. Cut the path at the steps where the first $`K=N-1`$ labels fill, and let $`m_j`$ be the number of steps in early stage $`j`$. Only the last label is available during the remaining $`d`$ steps. Let $`P_j`$ be the set of real comparison actions in the two types of columns of stage $`j`$, omitting the artificial zero columns. The set $`D`$ consists of the $`\ell`$ real comparison actions remaining at the start of the last stage. Each comparison action occurs at most once, and $`\ell\le d`$. Since an optimal assignment contains at most the sum of the capacities,

**(P1)**

```math
|P_j|\le2m_j,\qquad
\ell+\sum_{j=1}^K|P_j|\le d+\sum_{j=1}^K m_j .
```

For one stage write $`m=m_j`$, $`P=|P_j|`$, and let $`V`$ be the total price of these $`P`$ actions at the start of the stage. A comparison price is the remaining coverage singleton plus the $`g`$-singleton in the stepwise representation. Let $`D'`$ be their total shared coverage from greedy steps in their own stage, and $`H_t`$ the sum of the nonincreasing greedy prices $`b_i`$ over the first $`t`$ steps of the stage, using local step indices. These $`b_i`$ are the running minima of the actual greedy gains from the start of the full path. For $`t<m`$, take $`E_t`$ to be the steps up to $`t`$ at which a real comparison action reaches its same-element cutoff. Record each of those price values at its cutoff, and record the other prices just before step $`t+1`$. The total recorded price is at most $`\sum_{i\in E_t}b_i+(P-|E_t|)b_{t+1}\le H_t+(P-t)b_{t+1}`$. The total price decrease from the start of the stage is at most $`\min\{\alpha H_t,D'\}`$. Thus

**(P2)**

```math
V\le H_t+(P-t)b_{t+1}+\min\{\alpha H_t,D'\}\qquad(0\le t\lt m).
```

Suppose $`P/m\le2-\eta`$ for some $`\eta>0`$, and put $`\eta'=\min\{\eta,q/2\}`$. We can replace $`P-t`$ in (P2) by $`u_t=(2-\eta')m-t`$. For every $`t<m`$ we have $`u_t\ge2-\eta'>1+\alpha`$, including the case $`m=1`$. If $`H_m=0`$, then $`V=D'=0`$ and the stage has scale zero. Otherwise set $`k_0=D'/\alpha`$ and choose $`\theta`$ and $`\lambda`$ as in (F2), so $`k_0=\lambda I(\theta)`$ and $`H_m=\lambda J(\theta)`$. Let $`y_V(s)`$ solve

```math
y_V'=V-y_V-\alpha\min\{y_V,k_0\},\qquad y_V(0)=0.
```

The flow is nondecreasing and its derivative on a time interval of length $`v`$ is at most $`e^{-v}`$ times the starting derivative. Thus its increment over the time step $`-\log(1-1/u_t)`$ is at most its starting derivative divided by $`u_t`$. The discrete update is nondecreasing in its input by the lower bound on $`u_t`$. Comparing (P2) step by step gives $`H_m\ge y_V(s_*)`$ at $`s_*=\log((2-\eta')/(1-\eta'))>\log2`$. The usual stage with coefficient $`2m-t`$ gives $`V\le2\lambda`$ and $`y_{2\lambda}(\log2)=H_m`$.

As the slopes of the flow's right-hand side in $`y`$ lie in $`[-1-\alpha,-1]`$, we also have $`y'_V(s)\ge V e^{-(1+\alpha)s}`$. The difference $`z=y_{2\lambda}-y_V`$ satisfies $`z\ge0`$ and $`z'\le(2\lambda-V)-z`$, so $`z(\log2)\le(2\lambda-V)/2`$. It is at least $`y_V(s_*)-y_V(\log2)`$ because $`y_{2\lambda}(\log2)=H_m\ge y_V(s_*)`$. Integrating the derivative lower bound yields

**(P3)**

```math
2\lambda-V\ge\omega_\eta V,\qquad
\omega_\eta=2(s_*-\log2)e^{-(1+\alpha)s_*},\qquad
2\lambda-V\ge c_\eta\lambda,\qquad
c_\eta=\frac{2\omega_\eta}{1+\omega_\eta}>0 .
```

Normalize the actual greedy value to one. Write $`\mathcal A,\mathcal B`$ for the numerator and denominator in (F2) at the extracted feasible point. In particular $`\mathcal B=\sum_j H_{m_j}+\tau_0`$, with $`\tau_0=\int_0^1\max\{qW,(W-L)e^{-\alpha x}\}\,dx`$. Write $`G=\sum_{o\in D}g(\{o\})`$ and let $`T`$ be the actual final stage gain. The final stage estimate gives $`T\ge\tau_G`$, where

```math
\tau_G=\int_0^1\max\{qW+G,(W-L+G)e^{-\alpha x}\}\,dx
\ge\tau_0+c_\alpha G.
```

In the ordinary stage comparison (F2), the term $`2\lambda_j`$ bounds the initial total price $`V_j`$. Using $`V_j`$ instead preserves the bound on the comparison objective. It gives $`r h(O)\le\mathcal A+G-\sum_j(2\lambda_j-V_j)`$. Also $`\mathcal B+c_\alpha G\le1`$. Consequently

**(P4)**

```math
\begin{aligned}
R_N-rh(O)\ \ge{}&
(R_N\mathcal B-\mathcal A)+\sum_j(2\lambda_j-V_j)\\
&+(R_Nc_\alpha-1)G+R_N(1-\mathcal B-c_\alpha G).
\end{aligned}
```

The four terms on the right are nonnegative and $`R_Nc_\alpha>1`$. Along any sequence approaching $`\Gamma_N`$, (P4) gives $`G\to0`$, $`\mathcal B\to1`$, and $`2\lambda_j-V_j\to0`$ for every early stage. It also gives $`T-\tau_G\to0`$, since $`0\le T-\tau_G\le1-\mathcal B-c_\alpha G`$. The extracted parameters are bounded by (F1), $`J\ge2^{-\alpha}`$, and $`\tau_0\ge qW`$. Every accumulation point is a maximizer of (F2) with denominator one. At such a point all $`\lambda_j>0`$. A zero-scale stage has no incident transfers, and deleting it preserves the quotient for $`N-1`$ labels, contrary to $`R_{N-1}<R_N`$. Compactness therefore keeps all $`\lambda_j`$ uniformly above zero along the sequence. Equation (P3) now implies $`|P_j|/m_j\to2`$ for every early stage. Writing $`m=\sum_{j=1}^K m_j`$ and applying (P1) gives

**(P5)**

```math
d-\ell\ge(1-o(1))m.
```

The last label has capacity at least $`d`$, and the total capacity is $`m+d`$. Its share is therefore at least $`1/2-o(1)`$ along every nearly tight sequence.

We can quantify the separation when the maximum capacity share is at most $`1/2-\epsilon`$ for a fixed $`\epsilon>0`$. Equation (P1) shows that the sum of the deficits $`2m_j-|P_j|`$ is at least $`m-d\ge2\epsilon(m+d)`$. Some stage therefore has $`|P_j|\le(2-2\epsilon)m_j`$. Let $`\lambda`$ be its scale and put $`C=2+(\alpha-\beta)(2/q+1)`$. After deleting this stage and its incident transfers from the extracted parameter vector, the tail cost increases by at most $`c_\alpha l_j\le\alpha c_\alpha\lambda Q_j`$, which is at most the removed stage cost $`\lambda J_j`$. The lost numerator is at most $`C\lambda`$, by the incoming and outgoing bounds in (F1). The remaining parameters satisfy (F1) for $`N-1`$ labels. If their denominator is zero, their numerator is zero as well. Thus $`\mathcal A\le R_{N-1}\mathcal B+C\lambda`$, and (P4) and $`R_{N-1}c_\alpha>1`$ imply

**(P6)**

```math
R_N-\frac{r h(O)}{h(S)}
\ge\frac{c_{2\epsilon}}{c_{2\epsilon}+C}\,(R_N-R_{N-1}).
```

Indeed, the normalized deficit is at least both $`c_{2\epsilon}\lambda`$ and $`R_N-R_{N-1}-C\lambda`$.

### 8.2. When a positive final stage is required

Suppose $`r/q>R_N`$. The restricted maximum in (F2) with $`W=L=0`$ is strictly below $`R_N`$. Therefore every maximizer has $`W>0`$. It also has $`L>0`$. If $`L=0`$, its tail surplus is $`(r-R_Nc_\alpha)W<0`$ and removing $`W`$ strictly improves the surplus. At any maximizer, fix its $`L>0`$ and vary $`W`$. The final stage optimization in the fixed-label theorem gives the unique maximum at $`s=(W-L)/W\in(q,qe^\alpha)`$. Hence $`W-L>qW`$ and $`W-L>\tau_0`$. Since the maximizing set with denominator one is compact, these strict inequalities keep $`A_0-\tau_G`$ uniformly positive along a nearly tight sequence, where $`A_0=W-L+G`$. Along such a sequence one also has $`\ell>0`$ eventually, by positivity of $`W`$.

The first $`\ell`$ steps of the final stage already earn at least $`\tau_G`$. Indeed, apply the final stage potential on just those $`\ell`$ steps with comparison set $`D`$. A comparison action remains feasible until greedy selects it, and after $`s<\ell`$ steps the number of remaining comparison actions is at least $`\ell-s`$. Before any additional step, let $`Z\le T`$ be the gain so far and $`X\le Z`$ the part earned from selecting members of $`D`$. The final stage marginal certificate gives a lower bound $`A_0-\alpha(Z-X)-X\ge A_0-T`$ on the total remaining comparison marginals. If all comparison actions have been selected, this lower bound is nonpositive. At every additional step the greedy gain is therefore at least $`(A_0-T)_+/\ell`$. It follows that

**(P7)**

```math
T\ge\tau_G+\frac{d-\ell}{\ell}(A_0-T)_+,\qquad
T-\tau_G\ge\left(1-\frac{\ell}{d}\right)(A_0-\tau_G).
```

The second inequality follows by rearranging the first when $`T<A_0`$, and directly when $`T\ge A_0`$. Since $`T-\tau_G\to0`$ and $`A_0-\tau_G`$ stays positive, $`\ell/d\to1`$. Equation (P5) then forces $`d/m\to\infty`$. The last label has capacity at least $`d`$, and the other label capacities sum to at most $`m`$. This proves the necessary unbounded imbalance.

### 8.3. Attaining the one-half threshold with a zero-gain final stage

Assume $`r/q\le R_N`$ and $`\xi\ge1/2`$. Choose an optimal point in (F2) with $`W=L=0`$ and all early transfers directed to the next stage, as in the backward recursion. Each receiving stage uses its incoming bound with equality. The scales are positive by strict increase in the label count. Thus

**(P8)**

```math
\frac{\lambda_{j+1}}{\lambda_j}
=\frac{qQ(\theta_j)}{2-I(\theta_{j+1})}\le q\qquad(1\le j\lt K).
```

In particular $`\theta_j<1`$ for $`j<K`$. Put a label of maximum limiting proportion last and order the others by nondecreasing limiting proportion. For a given capacity vector in the sequence, use $`m_j=C_j^{(k)}`$ steps on early label $`j`$. Use the within-stage and adjacent-stage coverage construction of (F2), with $`p_j/m_j\to\theta_j`$. Multiply each prescribed transfer by $`1-\delta`$, with $`\delta>0`$ fixed while taking $`k\to\infty`$. This leaves strict slack for discretization on every positive row and column budget. If $`\theta_K=1`$, we may still take $`p_K<m_K`$ tending to that fraction, since the final early stage has no transfer out.

In stage $`j`$, the minimum designated gain before the tie bonuses is $`(\lambda_j/m_j)[w(\theta_j)+o(1)]`$. Through the greedy path the $`g`$ comparison price is its singleton, since the designated greedy actions carry no complementarity weights. A candidate of stage $`j+1`$ before it receives coverage has singleton value at most $`\lambda_{j+1}/(q m_{j+1})`$. This follows from the incoming shared weight bound in the finite construction. By (P8) and $`m_j/m_{j+1}\le1+o(1)`$,

**(P9)**

```math
\frac{\lambda_{j+1}}{q m_{j+1}}
\le (1+o(1))\frac{\lambda_j}{m_j}
\frac{Q(\theta_j)}{2-I(\theta_{j+1})}
\le (1+o(1))\frac{\lambda_j}{m_j}
\frac{w(\theta_j)}{2-I(1)} .
```

The denominator $`2-I(1)`$ exceeds one. Thus future candidates are strictly below the current greedy prices for large $`k`$. For stages later than $`j+1`$ their bound only improves, by the factors at most $`q`$ for the scales and the nondecreasing limiting stage sizes. Earlier comparison actions have already been blocked by their element or their label. Current-stage comparisons are those of the finite-stage construction, with diminishing local coverage after the incoming shares have been covered. Vanishing, strictly ordered private bonuses force the early greedy path. Two independent small actions on the first label can witness both actual curvatures, as in the construction of (F2).

Only the same-element comparison actions from early stages use the last label. Their number is $`\sum_j m_j`$. By $`\xi\ge1/2`$ the last label has at least $`\sum_j m_j-o(k)`$ places. Drop any surplus actions from the designated comparison assignment, keeping their definitions and elements in the instance. Their number is $`o(k)`$ and each has marginal $`O(1/k)`$ on the entire legal domain, by the singleton coverage bound and the $`1/r`$ bound on complementary marginals. Thus the comparison loses only $`o(1)`$ in value. The last label stays unused until all early stages finish, after which these comparison actions all have assigned elements. The remaining steps can earn zero, using zero-valued elements to fill unused places. Letting $`k\to\infty`$ and then $`\delta\downarrow0`$ gives the target quotient of (F2), with two types of actual curvature and the prescribed proportions.

## 9. Curvature boundaries for $`N\ge3`$

Write $`r=1-\beta`$. For $`N\ge3`$, the unrestricted fixed-$`N`$ theorem's boundary ratios are sharp along every capacity sequence with $`\min_j C_j\to\infty`$. This includes equal capacities. Use the smallest capacity $`m`$ on label 1. For $`\beta<1`$, give each indicated comparison action unit weight in the complementarity function

```math
g_w(X)=\frac{\sum_{o\in X}w_o-\beta\max_{o\in X}w_o}{r},
\qquad \max\varnothing=0 .
```

An action of weight $`w`$ has marginal between $`w`$ and $`w/r`$, nondecreasing in the largest background weight. Two compatible unit-weight actions with no extra bonus certify the actual curvature $`\beta`$. Unspecified resources and weights are zero. Add as many zero-value elements as needed to fill spare slots, so the construction uses the prescribed $`N`$ labels and capacities.

- **$`0\le\alpha\le\beta<1`$.** Use $`m`$ pairs of distinct elements $`u_i,v_i`$. Give $`(u_i,1)`$ modular gain $`1+\varepsilon`$ in $`g`$ and give $`(u_i,2),(v_i,1)`$ unit complementarity weight. Both comparison groups fit because label 2 has capacity at least $`m`$. Let $`f`$ be the concave count of assigned original elements with first increment $`\eta>0`$ and later increments $`(1-\alpha)\eta`$. Counting two distinct elements in compatible backgrounds certifies actual curvature $`\alpha`$. Greedy fills label 1 with the $`u_i`$ and blocks every unit-weight action. Its value is $`m(1+\varepsilon)+O(m\eta)`$. The comparison gains at least $`(2m-\beta)/r`$. Letting $`m\to\infty`$ and $`\varepsilon,\eta\downarrow0`$ matches the unrestricted guarantee $`r/2`$.

- **$`\alpha=1,\ \beta<1`$.** Use $`m`$ disjoint triples $`u_i,v_i,z_i`$. The action $`(u_i,1)`$ covers a unit resource $`W_i`$ and private weight $`\varepsilon>0`$. Give $`(u_i,2),(v_i,1)`$ unit complementarity weight, and let $`(z_i,3)`$ cover only $`W_i`$. The $`2m`$ comparison actions outside label 1 fit with $`m`$ on label 2 and $`m`$ on label 3. All $`3m`$ comparison actions use distinct elements and fit simultaneously. Greedy first fills label 1 at gain $`1+\varepsilon`$ per step. The $`u_i`$ alternatives then conflict with assigned elements, the $`v_i`$ actions use the full label, and the $`z_i`$ actions have zero residual gain. The zero residual marginal of $`(z_i,3)`$ against the compatible action $`(u_i,1)`$ certifies actual submodular curvature 1. The comparison value is $`m+(2m-\beta)/r`$. Letting $`m\to\infty`$ and $`\varepsilon\downarrow0`$ matches $`r/(3-\beta)`$.

- **$`\beta=1`$.** This branch has infimum zero at each positive capacity vector. For two distinct elements $`u,v`$, give $`(u,1)`$ modular gain $`\varepsilon`$ and give the pair $`\{(u,2),(v,1)\}`$ a unit complementarity bonus. The marginal of $`(u,2)`$ rises from zero to one when $`(v,1)`$ is present, giving actual curvature 1. Let $`f`$ count assigned original elements with increments $`\varepsilon,(1-\alpha)\varepsilon`$, giving actual curvature $`\alpha`$. Greedy uniquely starts with $`(u,1)`$, blocks the unit bonus, and has total value at most $`3\varepsilon`$. The pair giving the bonus needs just one slot per label and has value at least one.
