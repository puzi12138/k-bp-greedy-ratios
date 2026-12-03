# The sharp greedy approximation ratio for every fixed number of labels

**English** · [简体中文](k-bp-fixed-labels.zh-CN.md)

**Sections 1–3** · [Sections 4–6](k-bp-fixed-labels-sections-4-6.md) · [Sections 7–9](k-bp-fixed-labels-sections-7-9.md)

[Evaluator and reproduction instructions](../code/k-bp-fixed-labels/README.md) · [Two-label proof](k-bp-two-label-exact.md) · [General curvature bounds](k-bp-greedy.md)

Greedy assigns one element at a time to the available label that gives the largest marginal gain, subject to a separate capacity for each label. This note determines its worst approximation ratio for every fixed label count and every pair of actual curvatures. In the range where the label count matters, the exact ratio is the root of a one-variable equation with one backward update for each label after the first two. Matching instances use precisely the prescribed number of labels.

## 1. Model and main theorem

Let $`N\ge2`$ and let $`E`$ be a finite set. An action $`(e,j)`$ assigns element $`e`$ to one of the labels $`j\in\{1,\ldots,N\}`$. A legal assignment contains at most one action on each element. Two assignments are compatible when their union is legal. Label $`j`$ has positive integer capacity $`C_j`$. The objective $`h=f+g`$ is defined on **all** legal assignments. Both components vanish at the empty assignment, are nonnegative, and are monotone under inclusion. For a legal background $`X`$ and an action $`a`$ on an unassigned element write $`\Delta_a f(X)=f(X\cup\{a\})-f(X)`$, and similarly for $`g`$.

The $`f`$ marginals decrease weakly under compatible extension, and the $`g`$ marginals increase weakly. The latter is orthant supermodularity. Under monotonicity the condition on $`f`$ is equivalent to $`N`$-submodularity. In the lattice inequality the meet keeps common actions and the join removes assignments on elements with conflicting labels. To deduce the inequality from diminishing marginals, delete these conflicts from both operands and telescope on their compatible union. Conversely one recovers diminishing marginals by applying the lattice inequality to a compatible pair differing by an added action and an extension.

Write $`f_a=f(\{a\})`$, $`g_a=g(\{a\})`$. The actual curvatures $`\alpha,\beta`$ use the full legal domain, including backgrounds beyond the capacities. Set

```math
q=1-\alpha=\min_{X,a:\,f_a\gt 0}\frac{\Delta_a f(X)}{f_a},
\qquad
r=1-\beta=\min_{X,a:\,\Delta_a g(X)\gt 0}\frac{g_a}{\Delta_a g(X)}.
```

The minima run over addable actions. An identically zero component has curvature zero. A greedy path starts at the empty assignment and repeatedly chooses a feasible action of maximum $`h`$-marginal until no feasible action remains. Write $`S`$ for its output and $`O`$ for an optimum of positive value. Define $`\Gamma_N(\alpha,\beta)`$ as the infimum of $`h(S)/h(O)`$ over all such finite instances with these actual curvatures, over all positive integer capacity vectors, and over all greedy tie choices.

**Theorem.** The sharp ratios on the curvature square are

```math
\Gamma_N(\alpha,\beta)=
\begin{cases}
0,&\beta=1,\\ r/2,&0\le\alpha\le\beta\lt 1,\\ r/(3-\beta),&\alpha=1,\quad \beta\lt 1,\\ r/R_N,&0\le\beta\lt \alpha\lt 1.
\end{cases}
```

In the last case let $`B=2+\alpha-\beta`$. Equations (7.1)–(7.3) specify $`R_N`$ as the unique zero in $`(2,B)`$ of a strictly decreasing scalar function. Its evaluation uses $`N-2`$ backward updates, each a maximization on $`[0,1]`$ with an endpoint or a unique stationary point. Section 6 gives an equivalent maximum over a compact normalized set with $`O(N^2)`$ real parameters. Every lower bound applies to **each finite capacity vector and every tie rule**. A sequence of finite instances with the prescribed number of labels and actual curvatures attains the bound in the limit under every tie rule. Section 2 separately characterizes the sharp ratio when the entire capacity vector is prescribed.

Here is the scalar equation in full. For $`\theta\in[0,1]`$ put $`w(\theta)=(1-\theta/2)^\alpha`$, $`I(\theta)=\int_0^\theta w(t)\,dt`$, $`Q(\theta)=(1-\theta)w(\theta)`$ and $`J=I+Q`$. For a trial $`R\in[2,B]`$, start at $`p_0=0`$ if $`r/R\le q`$. Otherwise set $`p_0=R(1-q/s)/\alpha`$, with the unique $`s\in(q,qe^\alpha)`$ satisfying $`q+[1-q/s-q\log(s/q)]/\alpha=r/R`$. With $`D_R(\theta,p)=2-(\beta+R)I(\theta)-(R-\alpha p)Q(\theta)`$, use

```math
p_{j+1}=\max\left\{p_j,\frac{\alpha-\beta}{\alpha}
   +\frac{q}{\alpha}\max_{0\le\theta\le1}
       \frac{D_R(\theta,p_j)}{2-I(\theta)}\right\}
\quad(0\le j\lt N-2),\qquad
\max_{0\le\theta\le1}D_R(\theta,p_{N-2})=0.
```

The last equality determines $`R=R_N`$. For two labels it uses $`p_0`$ directly. For every fixed $`0\le\beta\lt \alpha\lt 1`$, the ratios satisfy $`\Gamma_{N+1}\lt \Gamma_N`$ for every $`N\ge2`$. Write $`\rho=(1-\alpha)/2`$. There is a constant $`0\lt K_{\alpha,\beta}\lt \infty`$ for which

```math
\Gamma_N=\frac rB+K_{\alpha,\beta}\rho^N(1+o(1)).
```

Section 8 gives a convergent product for the constant. In particular the universal guarantee $`r/B`$ is strictly smaller than the guarantee at every finite $`N`$ in this curvature range. The boundary formulas in the theorem hold at every $`N\ge2`$.

For example, at $`(\alpha,\beta)=(0.9,0.2)`$ the following values are rounded evaluations of the scalar equation.

| Labels | Sharp greedy ratio |
|---|---:|
| 2 | 0.310748898120 |
| 3 | 0.297013173738 |
| 4 | 0.296332125583 |
| Limit as $`N\to\infty`$ | $`8/27=0.296296296296\ldots`$ |

Sections 2 and 3 reduce arbitrary instances to explicitly realizable resource weights. Sections 6 and 7 eliminate the integer stage lengths and then the flows between stages. Sections 4 and 5 give a separate exchange proof of the dependence on $`N`$. Section 9 gives the boundary witnesses. The proofs yield the stated ratios without numerical optimization over test instances.

## 2. Fixed capacities and a finite linear program

Throughout this section $`0\le\alpha\le1`$ and $`0\le\beta\lt 1`$. Write $`f(a)=f(\{a\})`$ and $`g(a)=g(\{a\})`$ for singleton values. For compatible assignments $`U,V`$, write $`f(U\mid V)=f(U\cup V)-f(V)`$, and use the same convention for the other functions below.

### 2.1. Templates for a capacity vector

Fix $`C=(C_1,\ldots,C_N)`$ and put $`T=\sum_j C_j`$. Choose a length-$`T`$ label sequence in which label $`j`$ occurs $`C_j`$ times. Number the elements selected by greedy in this order, write $`s_i`$ for the action at step $`i`$, and set $`S_i=\{s_1,\ldots,s_i\}`$. On each of these elements choose one comparison label or leave the element out of the comparison assignment. Discard any choice exceeding a label capacity and complete the comparison assignment $`O`$ to capacity using distinct new elements. This gives a finite set of templates $`\Pi(C)`$. A template specifies the greedy order and the element conflicts between greedy and comparison actions. Its active actions $`\mathcal A=S_T\cup O`$ number at most $`2T`$.

Write $`\Gamma(C;\alpha,\beta)`$ for the worst ratio with capacities fixed to $`C`$. Let $`P(\pi)`$ be the maximum of the linear program in §2.2 for template $`\pi`$. Then

**(LP)**

```math
\begin{aligned}
\Gamma(C;\alpha,\beta)
&=\frac{1}{\max_{\pi\in\Pi(C)}P(\pi)},\\ \Gamma_N(\alpha,\beta)
&=\lim_{K\to\infty}
  \frac{1}{\displaystyle
  \max_{\substack{C\in\mathbb Z_{\gt 0}^{N},\ \sum_j C_j\le K\\\pi\in\Pi(C)}}P(\pi)} .
\end{aligned}
```

For $`K\ge N`$ the second formula gives a nonincreasing sequence converging to the exact ratio. Each capacity cutoff gives a finite computation, and the formula itself gives no uniform bound on its truncation error.

### 2.2. The linear program for one template

For the submodular component, give each active action $`a`$ a private resource of weight $`p_a\ge0`$. Whenever $`s_i\notin O`$ and the element of $`o\in O`$ has yet to be selected after step $`i`$, allow a separate resource shared only by $`s_i`$ and $`o`$. Its weight is another nonnegative variable. Let $`F(X)`$ be the total weight of resources covered by at least one action in $`X`$, and let $`v_a`$ be the sum of the shared weights incident to $`a`$. Impose

**(2a)**

```math
qv_a\le\alpha p_a.
```

For any prescribed $`X`$, $`F(X)`$ is a linear expression in the resource weights. Coverage has nonnegative diminishing marginals on the full action set, so its restriction to legal assignments is monotone $`N`$-submodular. By (2a) its marginals lie between $`qF(a)`$ and $`F(a)`$.

For the supermodular component, give each action a modular weight $`M_a\ge0`$ and lengths $`e_a,x_{1a},\ldots,x_{Ta}\ge0`$ on $`T+1`$ disjoint intervals. The interval for $`e_a`$ lies outside the $`T`$ indexed intervals. Every action starts its coverage at the left endpoint of each interval. Set $`A_i=x_{i,s_i}`$ and impose

**(2b)**

```math
\begin{aligned}
&0\le x_{ia}\le A_i,\qquad x_{i,s_j}=0\quad(i\gt j),\\
&e_{s_j}=0,\qquad e_a+\sum_{i=1}^{T}x_{ia}\le\beta M_a.
\end{aligned}
```

Define the second component by

```math
G(X)=\sum_{a\in X}M_a-\max_{a\in X}e_a-\sum_{i=1}^{T}\max_{a\in X}x_{ia},
\qquad \max\varnothing=0.
```

The subtracted term is a coverage function. It has diminishing marginals, each between zero and $`\beta M_a`$, so the marginals of $`G`$ increase and lie in $`[rM_a,M_a]`$. In particular $`G`$ is monotone and has curvature at most $`\beta`$. Just before step $`t`$, $`S_{t-1}`$ covers the full lengths of intervals $`1,\ldots,t-1`$ and none of the other intervals. The $`G`$-marginal of a candidate $`a`$ is therefore the linear expression

```math
g_t(a)=M_a-e_a-\sum_{i=t}^{T}x_{ia}.
```

Write $`b_t(a)=F(S_{t-1}\cup\{a\})-F(S_{t-1})+g_t(a)`$. Impose $`\sum_t b_t(s_t)=1`$, and at step $`t`$ impose $`b_t(s_t)\ge b_t(a)`$ for each active action $`a`$ whose element is still free and whose label has room in $`S_{t-1}`$. Finally, introduce $`Z_0,Z_1,\ldots,Z_T\ge0`$ with $`Z_0\ge e_o`$ and $`Z_i\ge x_{io}`$ for every $`o\in O`$. Maximize

**(2c)**

```math
F(O)+\sum_{o\in O}M_o-Z_0-\sum_{i=1}^{T} Z_i.
```

The maximizing heights can be chosen as the respective maxima over $`O`$, so the objective is $`F(O)+G(O)`$. Each template has $`O(T^2)`$ variables and constraints. At the first step every active action is feasible, so its singleton value under $`F+G`$ is at most $`b_1(s_1)\le1`$. Thus all coverage weights are bounded and $`M_a\le1/r`$. The remaining length variables are bounded by (2b), and the heights can be bounded by $`\beta/r`$ without affecting the maximum. This bounds all variables on a closed feasible set. Taking equal positive modular weights on the active actions and rescaling gives a feasible point with comparison value one. In particular the maximum exists and $`P(\pi)\ge1`$.

### 2.3. The two-action coverage reduction

Take any instance with positive optimal value and any greedy trajectory. Add zero-value elements, if needed, to complete the trajectory and an optimal comparison assignment $`O`$ to full capacity. The extension preserves all original values and the actual curvatures. With positive label capacities, every original singleton is feasible at the first step. If every singleton had value zero, the curvature inequalities with $`r\gt 0`$ would make both components zero on all assignments. Hence the greedy value is positive and can be normalized to one. Write $`d(a)`$ for the step at which the element of action $`a`$ is selected by greedy, or $`T+1`$ if it is never selected.

Order $`O`$ by putting its actions in $`S_T`$ first, in greedy order, and the other actions next, in nonincreasing order of $`d(o)`$. Resolve any remaining ties arbitrarily, and let $`B_o`$ be the set preceding $`o`$. For $`0\le t\lt d(o)`$, define

```math
c_{o,t}=\Delta_o f(S_t\cup B_o).
```

The union is legal and $`o`$ can be added. The common actions in $`B_o`$ agree with the greedy actions on their elements. Any noncommon action in $`B_o`$ has an element selected no earlier than $`d(o)`$. Thus $`c_{o,t}`$ is nonincreasing in $`t`$ and lies between $`q c_{o,0}`$ and $`\Delta_o f(S_t)`$. Telescoping over the order on $`O`$ gives $`\sum_{o\in O}c_{o,0}=f(O)`$.

Set $`F_i=\Delta_{s_i}f(S_{i-1})`$ and $`O_i=\{o\in O:d(o)\gt i\}`$. If $`s_i\in O`$, it precedes every action in $`O_i`$, so $`c_{o,i}=c_{o,i-1}`$ for all $`o\in O_i`$. Its own predecessors already lie in $`S_{i-1}`$, giving $`c_{s_i,i-1}=F_i`$. If $`s_i\notin O`$, assign the resource shared by $`s_i,o\in O_i`$ the weight $`c_{o,i-1}-c_{o,i}`$. All such weights are nonnegative. When summing over $`O_i`$ in its inherited order, any predecessor omitted from $`O_i`$ is a common action already in $`S_{i-1}`$. The sum of the row's weights therefore telescopes to

```math
f(O_i\mid S_{i-1})-f(O_i\mid S_i)
=F_i-\Delta_{s_i}f(S_{i-1}\cup O_i)\le\alpha F_i.
```

Give each $`s_i\notin O`$ enough private weight to complete its singleton to $`F_i`$, and each $`o\in O`$ private weight $`c_{o,d(o)-1}`$. The shared weights in a comparison column telescope to $`c_{o,0}-c_{o,d(o)-1}\le\alpha c_{o,0}`$, so (2a) holds on both sides. The $`O`$-actions have pairwise disjoint resources and singleton values $`c_{o,0}`$, giving $`F(O)=f(O)`$. At a prefix $`S_t`$, a feasible comparison action has $`F`$-marginal $`c_{o,t}`$, while a future noncommon greedy action $`s_i`$ has constant $`F`$-marginal $`F_i`$. The former is at most its original marginal, and the latter is at most its original marginal there by diminishing returns. Each selected action retains its original marginal $`F_i`$.

The same reduction for $`f`$ also works with $`d(o)`$ set to the first step after which $`o`$ is infeasible, whether its element is selected or its label fills. A common action still has cutoff at its own step. Ordering the other actions by this cutoff still ensures all surviving noncommon predecessors have unselected elements. The predecessors omitted from the row sum are again common actions already in the prefix. The same legality and telescoping arguments apply, and the new coverage matches the corresponding $`c_{o,t}`$ at every feasible prefix. In §2.4 we continue to use the element selection time as $`d(a)`$.

### 2.4. The coverage reduction for the supermodular component

On the active actions take $`M_a=g(a)/r`$ and define $`u(X)=\sum_{a\in X}M_a-g(X)`$. The curvature bound makes $`u`$ monotone. Its marginals diminish because the marginals of $`g`$ increase, and $`u(a)=\beta M_a`$. Define $`A_i=\Delta_{s_i}u(S_{i-1})`$. For every active action $`a`$ with $`d(a)\gt i`$, assign

```math
x_{ia}=\Delta_a u(S_{i-1})-\Delta_a u(S_i)\in[0,A_i].
```

The upper bound follows by writing the difference as $`A_i-\Delta_{s_i}u(S_{i-1}\cup\{a\})`$ and using monotonicity. Set $`x_{i,s_i}=A_i`$ and give $`s_i`$ no coverage on later intervals or on the outside interval. The lengths assigned to $`s_i`$ in the earlier rows sum to $`u(s_i)-A_i`$, and so its total singleton coverage is $`u(s_i)`$.

For each $`o\in O\setminus S_T`$ we must place its remaining length $`\Delta_o u(S_{d(o)-1})`$ while controlling the union of the comparison actions' intervals. Put $`U_i=u(O_i\mid S_i)`$. If $`s_i\in O`$, put $`P_i=A_i,\ D_i=0`$. In this case $`U_{i-1}-U_i=A_i`$ because $`O_{i-1}=O_i\cup\{s_i\}`$. If $`s_i\notin O`$, put

```math
\begin{aligned}
D_i&=u(O_{i-1}\mid S_{i-1})-u(O_i\mid S_{i-1}),\\ P_i&=u(O_i\mid S_{i-1})-u(O_i\mid S_i).
\end{aligned}
```

Both lengths are nonnegative and $`P_i\le A_i`$ by diminishing marginals and monotonicity. For $`o\in O_i`$, diminishing marginals also give $`x_{io}\le P_i`$, since in the noncommon case

```math
x_{io}=A_i-\Delta_{s_i}u(S_{i-1}\cup\{o\})
\le A_i-\Delta_{s_i}u(S_{i-1}\cup O_i)=P_i.
```

Thus the lengths already assigned to $`O`$ in row $`i`$ fit in its initial segment of length $`P_i`$. In both cases $`D_i+P_i=U_{i-1}-U_i`$.

Let $`E=\sum_i D_i+U_T`$ be the length of the outside interval. For each $`o\in O\setminus S_T`$, allocate its remaining length among the initial segments of lengths $`P_i`$ with $`i\ge d(o)`$ and the outside interval. The total available length is at least

```math
\sum_{i\ge d(o)} (P_i+D_i)+U_T
=U_{d(o)-1}\ge\Delta_o u(S_{d(o)-1}).
```

Each action can independently use a segment starting from the left endpoint of any available interval. The newly assigned segments remain uncovered by greedy before the element of $`o`$ is selected. Consequently every action has singleton coverage $`u(a)`$, and at each prefix preceding its element selection the coverage marginal equals the corresponding $`u`$-marginal. The union covered by $`O`$ has total length at most $`\sum_i P_i+E=U_0=u(O)`$. Subtracting the new coverage from the modular function gives a $`G`$ satisfying (2b), with all the original greedy comparison marginals and $`G(O)\ge g(O)`$.

Together the two reductions retain the normalized greedy value and make the original trajectory feasible for the LP. The comparison value weakly increases. Therefore the template of any original trajectory has $`P(\pi)\ge h(O)/h(S_T)`$, which proves the lower bound in (LP) for every tie-breaking rule.

### 2.5. Realizing the linear program with the prescribed curvatures

Conversely, take an optimal solution for $`\pi`$ and construct $`F,G`$ from its resources and intervals. All actions outside the template contribute zero to both components. The intervals can be represented by finitely many resources by cutting them at all endpoints used by the actions. The specified greedy trajectory is allowed and has value one, while the feasible comparison assignment has value $`P(\pi)`$.

For $`\varepsilon\gt 0`$, add a modular bonus $`(T-i+1)\varepsilon`$ to each $`s_i`$ in $`G`$. This preserves the curvature upper bound. At step $`i`$ every other specified greedy action still feasible has a later index and hence a smaller bonus. All other old actions receive zero bonus, so the specified action now strictly wins at every step.

To attain the actual pair $`(\alpha,\beta)`$, add two new elements with one valued action each, using the same existing label. Give the two actions disjoint private coverage of weight $`q`$ each and a common resource of weight $`\alpha`$. In the supermodular component give each action a modular weight of one, and give the pair an extra $`\beta/r`$ when both actions are present. These components are independent of the old ones. On the full legal domain the witness actions may be used together on their distinct elements. In that background the second action has coverage marginal $`q`$ and supermodular marginal $`1/r`$, attaining the prescribed curvatures. Rescale the witness by a common positive constant so that all of its combined marginals are less than $`\varepsilon`$. The strict greedy trajectory then persists, since each chosen action has marginal at least $`\varepsilon`$. The old comparison assignment stays feasible with value at least $`P(\pi)`$, and greedy obtains $`1+\varepsilon T(T+1)/2`$.

This construction uses the original capacity vector and the same $`N`$ labels. Taking $`\varepsilon`$ to zero proves the upper bound for $`\Gamma(C;\alpha,\beta)`$ under every tie-breaking rule. Together with the earlier lower bound this gives the first formula in (LP). Taking the infimum over all positive integer capacity vectors gives the second.

## 3. An exact variational formula by label saturation stage

Let $`N\ge2`$ and $`0\le\beta\lt \alpha\lt 1`$. Write $`q=1-\alpha`$, $`r=1-\beta`$, and $`h=f+g`$. Each legal assignment contains at most one labeled action per element. The two components are normalized and monotone on all legal assignments, including those exceeding capacity. The marginals of $`f`$ decrease and those of $`g`$ increase under compatible extension. Their actual curvatures $`\alpha,\beta`$ give

```math
q f_a\le\Delta_a f(X)\le f_a,
\qquad
g_a\le\Delta_a g(X)\le g_a/r,
\qquad
f_a=f(\{a\}),\quad g_a=g(\{a\}).
```

Greedy repeatedly chooses an action of maximum $`h`$-marginal whose element is unassigned and whose label still has room. Write $`\Gamma_N(\alpha,\beta)`$ for its worst ratio over finite instances with positive optimal value, arbitrary positive integer capacities, and arbitrary tie rules.

### 3.1. The variational problem

Take positive integers $`m_1,\ldots,m_{N-1}`$, let $`t_0=0`$, $`t_j=\sum_{p=1}^j m_p`$, and put $`M=t_{N-1}`$. In the construction, each of the $`m_j`$ early greedy steps in stage $`j`$ uses label $`j`$. Choose nonnegative step gains $`b_1\ge\cdots\ge b_M`$. The early comparison actions, collected in $`\mathcal A`$, are of two types.

- For every early step $`i`$, the comparison action $`D_i`$ uses the same element under label $`N`$. Its last eligible step is $`d(D_i)=i`$.
- For every stage $`j`$, the $`m_j`$ comparison actions $`C_{j,k}`$ use independent elements under label $`j`$. Their last eligible step is $`d(C_{j,k})=t_j`$.

For $`a\in\mathcal A`$ let $`x_a,y_a\ge0`$ be its coverage and complementarity singleton values. For $`i\lt d(a)`$ let $`w_{ia}\ge0`$ be the weight shared between early greedy step $`i`$ and $`a`$. Set all other $`w_{ia}`$ to zero. Let $`W,G\ge0`$ be the total coverage and the sum of complementarity singleton values for the final-stage comparison actions. Let $`\ell_i\ge0`$ be the portion of $`W`$ covered at early step $`i`$ and set $`L=\sum_i\ell_i`$. The feasible region is

**(C1)**

```math
\begin{aligned}
&\sum_{a\in\mathcal A}w_{ia}+\ell_i\le\alpha b_i &&(1\le i\le M),\\ &\sum_i w_{ia}\le\alpha x_a &&(a\in\mathcal A),\\ &x_a+y_a-\sum_{i\lt k}w_{ia}\le b_k &&(a\in\mathcal A,\ 1\le k\le d(a)),\\ &L\le\alpha W .
\end{aligned}
```

Define

**(C2)**

```math
\mathcal T_\alpha(W,L,G)
=\int_0^1\max\{qW+G,\,(W-L+G)e^{-\alpha u}\}\,du.
```

Then

**(C3)**

```math
\Gamma_N(\alpha,\beta)=\frac{r}{R_N},
\qquad
R_N=\sup
\frac{r\sum_{a\in\mathcal A}x_a+\sum_{a\in\mathcal A}y_a+rW+G}
{\sum_i b_i+\mathcal T_\alpha(W,L,G)}.
```

The supremum ranges over the lengths and the feasible variables in (C1) with positive denominator. The guarantee holds for every finite instance and every tie rule. Conversely, every feasible value can be approached or exceeded in the ratio $`r h(O)/h(S)`$ by finite instances with exactly $`N`$ labels and the stipulated actual curvatures, under every tie rule. With the lengths fixed, homogeneity allows the denominator to be capped by one and the numerator maximized. This gives $`O(M^2)`$ variables and linear constraints plus one convex constraint for the denominator. The unrestricted formula still takes a supremum over the integer lengths.

In (C3) one may set $`G=0`$. Write $`c_\alpha=(1-e^{-\alpha})/\alpha\gt 1/2`$. Adding $`G`$ to the tail variables increases the integrand in (C2) by at least $`G e^{-\alpha u}`$. Thus $`\mathcal T_\alpha(W,L,G)\ge \mathcal T_\alpha(W,L,0)+c_\alpha G`$. The supremum $`R_{G=0}`$ with $`G=0`$ is at least $`2`$, as witnessed by $`b_i=1`$, $`x_a=0`$, $`y_a=1`$, and $`W=L=0`$. It is finite because summing the price constraints at $`k=d(a)`$ gives $`\sum_a(x_a+y_a)\le (2+\alpha)\sum_i b_i`$, and the tail cost is at least $`qW`$. These bounds also show that the numerator vanishes when the denominator at $`G=0`$ is zero. The full numerator is therefore at most $`R_{G=0}[\sum_i b_i+\mathcal T_\alpha(W,L,0)]+G`$. Since $`R_{G=0}c_\alpha\gt 1`$, it is at most $`R_{G=0}`$ times the full denominator.

### 3.2. A finite lower bound for the final label

Suppose the greedy assignment reaches $`U`$ with just one label open and takes $`d`$ further steps on that label. Let $`D`$ consist of at most $`d`$ actions of that label on elements unassigned at $`U`$. The actions in $`D`$ are mutually compatible and compatible with the greedy trajectory. A greedy tail step can select a member of $`D`$. Write $`f(D\mid U)=f(U\cup D)-f(U)`$, $`W=f(D)`$, $`L=W-f(D\mid U)`$, and $`G=\sum_{o\in D}g_o`$. We prove that the total tail gain is at least (C2). When $`d=0`$, $`D`$ is empty and both sides are zero.

At a tail prefix $`S'`$, let $`Z`$ be the gain after $`U`$ and $`X`$ the sum of the gains of the $`c`$ steps that chose a member of $`D`$. Let $`u`$ be the number of steps left and $`K=d-c\ge u`$. Set

```math
A=W-L+G-\alpha(Z-X)-X,
\qquad
B=qW+G-X.
```

If $`u\gt 0`$, the next greedy gain $`a`$ satisfies $`Ka\ge\max\{0,A,B\}`$. To see the bound for $`A`$, let $`F_{\rm m}`$ and $`F_{\rm u}`$ be the $`f`$-gains after $`U`$ from steps that chose members of $`D`$ and from all other steps. Add those other actions, in their greedy order, to $`U\cup D`$. Each insertion gives at least $`q`$ times its $`f`$-gain on the greedy trajectory by the singleton curvature bound. The resulting assignment is $`S'\cup D`$. In the alternative order, its gain over $`S'`$ is at most $`\sum_{o\in D\setminus S'}\Delta_o f(S')`$. It follows that $`W-L`$ is at most $`F_{\rm m}+\alpha F_{\rm u}`$ plus this sum. Each term of $`G`$ is bounded by the corresponding $`g`$-gain of a matched step or the current $`g`$-marginal of an unselected member of $`D`$. This gives $`A\le\sum_{o\in D\setminus S'}\Delta_o h(S')`$. For $`B`$, use $`qW+G\le\sum_{o\in D}(qf_o+g_o)`$ and bound each term by the matched gain or current marginal. Every unselected member of $`D`$ is feasible when $`u\gt 0`$, and there are at most $`K`$ of them. Greedy gives the claimed bounds.

Use the potential

```math
\mathcal P(A,B,t)=\int_0^t\max\{0,B,Ae^{-\alpha x}\}\,dx,
\qquad
t=u/K .
```

The potential is zero at termination. We show that its drop at a step is at most $`a`$. If $`K=1`$, exactly one step remains, and the potential is at most $`\max\{0,A,B\}\le a`$. For $`K\gt 1`$, put $`\epsilon=1/K`$ and $`D_0=\max\{0,A,B\}`$, so $`a\ge\epsilon D_0`$.

If the step selects a member of $`D`$, the parameters become $`A-a,B-a`$ and $`t'=(t-\epsilon)/(1-\epsilon)`$. The integrand decreases by at most $`a`$ at each $`x`$. Using $`t-t'=\epsilon(1-t')`$, the potential drop is at most

```math
at'+D_0(t-t')\le a .
```

If the step selects another action, the parameters become $`A-\alpha a,B`$ and $`t-\epsilon`$. Let $`B_+=\max\{0,B\}`$. When $`A\le B_+`$, the integrand is constant at $`B_+`$ and the drop is at most $`\epsilon B_+\le a`$. When $`A\gt B_+`$, the sum of the gain and the new potential is nondecreasing in $`a`$ because the potential can decrease by at most $`\alpha(t-\epsilon)`$ times an increase in $`a`$. It suffices to use $`a=\epsilon A`$. Set

```math
\sigma=-\frac{\log(1-\alpha\epsilon)}{\alpha}\ge\epsilon,
\qquad
p(x)=\max\{B_+,Ae^{-\alpha x}\}.
```

The new potential is the integral of $`p`$ from $`\sigma`$ to $`t+\sigma-\epsilon`$. For $`x\ge0`$, $`p(x)\le B_++(A-B_+)e^{-\alpha x}`$, so

```math
\int_0^\sigma p(x)\,dx\le \epsilon A+B_+(\sigma-\epsilon),
\qquad
\int_t^{t+\sigma-\epsilon}p(x)\,dx\ge B_+(\sigma-\epsilon).
```

The difference of these integrals is the potential drop and is at most $`\epsilon A`$. Summing all step bounds proves the claim because the initial potential is (C2), with $`t=1`$ and $`B=qW+G\ge0`$.

### 3.3. Extracting a feasible point from an arbitrary instance

Add elements with zero-value actions so that greedy can fill all capacities without changing the original trajectory or its value. Denote its steps by $`s_i`$ and its prefixes by $`S_i`$. Fix an optimum $`O`$. The following reduction of $`f`$ to weighted coverage will preserve $`f(O)`$ and the $`f`$-gain of each greedy step and weakly decrease the $`f`$-marginal of every other feasible candidate along the trajectory.

Let $`\tau(o)`$ be the first step by which the element of $`o\in O`$ has been assigned or its label has filled. Order $`O`$ by putting actions common to $`O`$ and greedy first in increasing greedy step order, then the remaining actions in decreasing order of $`\tau(o)`$. For each $`o`$, let $`P_o`$ be its predecessors. The predecessors and $`S_t`$ are compatible when $`t\lt \tau(o)`$. A noncommon predecessor cannot have its element assigned before $`\tau(o)`$, and a common predecessor can coincide with a greedy action on its element. Define

```math
c_{o,t}=\Delta_o f(S_t\cup P_o)\quad (0\le t\lt \tau(o)),
\qquad
F_i=\Delta_{s_i}f(S_{i-1}).
```

The values $`c_{o,t}`$ are nonincreasing in $`t`$, lie in $`[q c_{o,0},\Delta_o f(S_t)]`$, and have $`\sum_{o\in O}c_{o,0}=f(O)`$. If $`s_i\in O`$, then $`c_{s_i,i-1}=F_i`$, and $`c_{o,i}=c_{o,i-1}`$ for all $`o`$ with $`\tau(o)\gt i`$ because their predecessors include $`s_i`$. For $`s_i\notin O`$, give $`s_i`$ and each $`o`$ with $`\tau(o)\gt i`$ a resource of weight $`c_{o,i-1}-c_{o,i}`$ shared only by those two actions. With $`O_i=\{o\in O:\tau(o)\gt i\}`$, telescoping in the chosen order gives

```math
\sum_{o\in O_i}(c_{o,i-1}-c_{o,i})
=f(O_i\mid S_{i-1})-f(O_i\mid S_i)
=F_i-\Delta_{s_i}f(S_{i-1}\cup O_i)
\le\alpha F_i .
```

Indeed, a predecessor excluded from $`O_i`$ when $`s_i\notin O`$ can only be a common action already in $`S_{i-1}`$. Give each noncommon $`s_i`$ enough private weight to make its singleton $`F_i`$. Give each $`o\in O`$ private weight $`c_{o,\tau(o)-1}`$ so that its total coverage singleton is $`c_{o,0}`$. The actions in $`O`$ cover disjoint resources. Each loses at most an $`\alpha`$ fraction of its singleton, and the same is true of each noncommon $`s_i`$ by the row bound. The greedy $`f`$-marginal of a noncommon action is $`F_i`$, while for a common action it is $`c_{s_i,i-1}=F_i`$. For an unselected feasible $`o\in O`$, its reduced $`f`$-marginal at $`S_t`$ is $`c_{o,t}`$. For any future noncommon greedy step $`i`$, its reduced marginal is $`F_i\le\Delta_{s_i}f(S_t)`$. All unspecified actions can have zero coverage. This proves the reduction. Keep $`g`$ as before.

Number the stages of the original path between successive label saturations. Each stage may use several labels. Let $`m_j`$ be the number of steps in stage $`j`$ for $`j\lt N`$, so the first $`N-1`$ stages end at $`M`$. Only the last label is open after that. Maintain a feasible hybrid initially equal to $`O`$ and containing the greedy prefix at every step. If $`s_i`$ is already in the hybrid, retain it and record it. Otherwise remove an action conflicting on the same element if present, remove one further prefix-external action of the new label if necessary to free a place, and insert $`s_i`$. Record each action of $`O`$ when it is deleted or retained. In capacity deletions, protect every unselected common action. If a deletion is needed, the current noncommon greedy action uses one of the remaining places of its label, so the still unselected common actions of that label use at most the number of remaining places minus one. At least one unprotected action can be deleted. A same-element deletion cannot delete an unselected common action, since the greedy path uses each element only once.

Record an action deleted for an element conflict or retained at step $`i\le M`$ as $`D_i`$. If a capacity deletion occurs in stage $`j\lt N`$ and the deleted action's element will be chosen at a later step $`i`$ of the same stage, also record it as $`D_i`$. Put every other capacity deletion of stage $`j\lt N`$ in a distinct column $`C_{j,k}`$. An element can give at most one $`D_i`$, and at most $`m_j`$ capacity deletions give columns $`C_{j,k}`$. Fill unused columns by zeros. The original comparison actions remain eligible at least until their new last eligible step. For the first type of $`D_i`$ their original last eligible step is $`i`$. For a capacity deletion, its element is still unassigned at that step and its label cannot fill before the end of the current stage. If the element is chosen later in that stage, the action remains eligible until that choice. Otherwise it remains eligible to the end of the stage. This verifies all the reassigned cutoffs.

Let $`D`$ be the set of as yet unrecorded actions of $`O`$ in the hybrid after step $`M`$. These actions are outside $`S_M`$ and use the last label. Their number is at most its remaining capacity. They satisfy the hypotheses of the final-label bound. Use the reduced coverage to set $`x_a=f_a`$, $`y_a=g_a`$ for the early comparison columns, and keep their original shared weights only in rows $`i\lt d(a)`$. The removed weights count toward private coverage of the comparison columns to preserve their singletons. If a common action is represented as a separate early comparison column, that column keeps its incoming weights. Its greedy copy can use $`F_i`$ as private weight because all its incoming resources were already covered at its step and it had no outgoing share. For the tail, set $`W=f(D)`$, $`G=\sum_{o\in D}g_o`$, and let $`\ell_i`$ be the weight shared between early row $`i`$ and $`D`$. Thus $`L=f(D)-f(D\mid S_M)`$, and $`L\le\alpha W`$ by the comparison columns' curvature budget.

Write $`a_i=\Delta_{s_i}h(S_{i-1})`$ and set $`b_i=\min_{1\le k\le i}a_k`$ for early steps. Since $`s_i`$ was feasible at each earlier step and its $`f`$-marginal can only decrease, $`F_i\le b_i`$. The row budget of the coverage reduction gives the first constraint of (C1), and the per-action budget gives the second. For any early comparison action through its new cutoff, its reduced coverage marginal plus $`y_a`$ can only decrease over time. At any eligible step $`k`$ it is bounded by the original greedy gain $`a_k`$, and it was also eligible at every earlier step. Hence at step $`k`$ its reduced price is bounded by $`b_k`$. This proves the remaining price constraints.

Greedy's value is at least $`\sum_i b_i+\mathcal T_\alpha(W,L,G)`$ by the final-label bound. The denominator is positive because all original singletons are initially feasible and a positive optimum with $`r\gt 0`$ forces at least one positive singleton. The numerator bounds $`r h(O)`$, since the coverage reduction preserved $`f(O)`$ and $`r g(O)\le\sum_{o\in O}g_o`$. This proves the guarantee in (C3).

### 3.4. Realizing every feasible point with the same number of labels

Fix a feasible point of (C1). For an integer $`n`$, take $`n`$ copies of each early element and give label $`j\lt N`$ capacity $`nm_j`$. Keep the indicated greedy or comparison labels. Divide every early comparison singleton by $`n`$. For each $`w_{ia}`$, give every pair of a copy of greedy action $`i`$ and a copy of $`a`$ its own shared resource of weight $`w_{ia}/n^2`$. The total singleton of each greedy copy in group $`i`$ is $`b_i/n+(M-i+1)/n^2`$, with private weight filling out its singleton. The early comparison columns also fill out their coverage singletons with private weight.

Put $`K_n=n^3`$ independent tail comparison elements and $`d_n=K_n+nM`$ independent competing elements on label $`N`$, of capacity $`d_n`$. Each designated tail comparison action has coverage singleton $`W/K_n`$ and complementarity weight $`G/K_n`$. Allocate $`\ell_i/(nK_n)`$ to each pair of a greedy copy in group $`i`$ and a tail comparison action. All greedy actions have complementarity weight zero. Given the comparison weights $`v_o=y_a/n`$ or $`G/K_n`$, and zero weight for all other actions, set

```math
g_v(X)=\frac{\sum_{o\in X}v_o-\beta\max_{o\in X}v_o}{r},
\qquad
\max\varnothing=0 .
```

For current maximum $`b`$, adding an action of weight $`v`$ contributes $`[v-\beta(v-b)_+]/r`$. This is nondecreasing in $`b`$ and belongs to $`[v,v/r]`$. Along the chosen greedy path the current maximum is zero, so all comparison $`g_v`$-marginals are their singleton weights.

At the start of early group $`i`$, every feasible early comparison action satisfies the price constraint in (C1) divided by $`n`$. Within the group its price can only fall or it can become ineligible. In group $`i`$, the remaining greedy copies have strictly higher gain than the later groups and the early comparison actions. For sufficiently large $`n`$, the tail actions' singletons are $`O(1/K_n)`$ and fall below the smallest early private bonus. Thus greedy fills labels $`1,\ldots,N-1`$ in order, one group at a time. Copies within a group are symmetric.

Set the initial tail price and the floor to

```math
p_0=\frac{W-L+G}{K_n},
\qquad
p_{\min}=\frac{qW+G}{K_n}.
```

For $`0\le j\lt d_n`$ define $`p_{j+1}=\max\{p_{\min},(1-\alpha/K_n)p_j\}`$. The competing action for step $`j+1`$ shares a different resource of weight $`p_j-p_{j+1}`$ with each of the $`K_n`$ tail comparison actions. Give it enough private weight to make its singleton $`p_j+K_n^{-2}`$. Its total shared weight is at most $`\alpha p_j`$. The tail comparison action's total shared weight is at most $`\alpha W/K_n`$, since $`L/K_n+p_0-p_{d_n}\le\alpha W/K_n`$. Give it private coverage to make up the rest of its stated singleton. The same curvature budgets for the early actions follow from (C1). With all early comparison actions blocked, greedy chooses the competing actions in decreasing price order for the last label. Any tie within this competing list occurs at the floor, where its members have zero shared weight. Each step strictly beats the available tail comparison actions. The formula $`p_j=\max\{p_{\min},(1-\alpha/K_n)^j p_0\}`$ and $`d_n/K_n\to1`$ show by a Riemann sum that the total tail gain converges to (C2).

All the comparison actions together are feasible, with $`nM+K_n`$ of them using label $`N`$, and they cover disjoint resources. Their $`r h`$ value tends to the numerator of (C3) because $`\beta\max v_o\to0`$. The total greedy gain tends to its denominator, since both the early and tail private bonuses have vanishing total weight.

The weights so far give curvature at most $`\alpha,\beta`$. To attain both actual curvatures, add two new elements, each with one distinguished action on the same existing label. Each action has private coverage $`q`$ and shares a single coverage resource of weight $`\alpha`$ with the other. Assign each a modular $`g`$-value $`1`$ and give their conjunction the additional $`g`$-value $`\beta/r`$. This is a separate summand in each component. Scale the added functions by a positive factor so that every marginal of the added actions is below $`\min\{n^{-2},K_n^{-2}\}`$. Their two actions can coexist in a legal background because curvature is measured on the full domain. With one present, the other's $`f`$-marginal is $`q`$ times its singleton and its $`g`$-marginal is $`1/r`$ times its singleton. Scaling preserves these ratios and keeps the specified greedy choices and the feasible comparison. Weighted coverage is a monotone submodular function on action sets, and its restriction to legal assignments is $`N`$-submodular since the join only deletes conflicts from the union. The resulting components meet all assumptions. The true optimum is at least the constructed comparison value, which proves tightness of (C3).

### 3.5. Recovering the two-label formula

When $`N=2`$, write $`m=M`$, $`H_t=\sum_{i\le t}b_i`$, $`L_t=\sum_{i\le t}\ell_i`$, $`H=H_m`$, $`F=\sum_a x_a`$, and $`Y=\sum_a y_a`$. Use $`G=0`$. For $`t\lt m`$, let $`X_t`$ be the sum of comparison coverage marginals, frozen just before the cutoff for $`D_1,\ldots,D_t`$, and evaluated just before step $`t+1`$ for all other columns. The price and resource constraints give

```math
X_t+Y\le H_t+(2m-t)b_{t+1},
\qquad
F-X_t=\sum_{i\le t,a}w_{ia}\le\min\{\alpha F,\alpha H_t-L_t\}.
```

The quantity $`\alpha H_t-L_t`$ is nondecreasing. With $`k_0=\min\{F,H-L/\alpha\}`$ and $`C_0=F+Y`$, this gives

**(C4)**

```math
C_0\le H_t+(2m-t)b_{t+1}+\alpha\min\{H_t,k_0\}.
```

If $`H=0`$, (C1) forces $`F=Y=L=0`$ and a positive denominator gives value $`r/c_\alpha\lt 2`$. Assume $`H\gt 0`$ and define

```math
w(\theta)=(1-\theta/2)^\alpha,\qquad
I(\theta)=\int_0^\theta w(x)\,dx,\qquad
Q(\theta)=(1-\theta)w(\theta),\qquad
J(\theta)=I(\theta)+Q(\theta).
```

The function $`I/J`$ strictly increases from $`0`$ to $`1`$ on $`[0,1]`$. Choose $`\theta`$ by $`I(\theta)/J(\theta)=k_0/H`$ and set $`\Lambda=H/J(\theta)`$. To bound $`C_0`$, compare (C4) with the scalar differential equation

```math
\frac{dy}{ds}= C_0-y-\alpha\min\{y,k_0\},
\qquad
y(0)=0,
\qquad
s=-\log(1-t/(2m)).
```

The solution is nondecreasing. Over a time interval of length $`v`$, its derivative is at most $`e^{-v}`$ times the derivative at the start, since the right-hand side has slopes $`-1-\alpha`$ and $`-1`$ as a function of $`y`$. On a grid step with $`u=2m-t`$, the time increment is $`-\log(1-1/u)`$, so the growth is at most the initial derivative divided by $`u`$. The map $`y\mapsto y+[C_0-y-\alpha\min\{y,k_0\}]/u`$ is nondecreasing for $`u\ge2`$. Iterating (C4) gives $`H\ge y(\log 2)`$.

For $`C_0=2\Lambda`$, the solution in coordinate $`x=t/m`$ is $`\Lambda I(x)`$ up to $`x=\theta`$, then continues linearly with slope $`\Lambda w(\theta)`$. Its last value is $`\Lambda J(\theta)=H`$. At a common value of the two solutions, the one with larger $`C_0`$ has strictly larger derivative. This gives a strict comparison of their endpoints and implies $`C_0\le2\Lambda`$. Since $`F\ge k_0=\Lambda I(\theta)`$ and $`L\le\alpha(H-k_0)`$,

```math
rF+Y\le\Lambda[2-\beta I(\theta)],
\qquad
L\le\alpha\Lambda Q(\theta).
```

Writing $`z=W/\Lambda`$ gives the following upper bound on the supremum in (C3).

**(C5)**

```math
R_2\le
\max_{\substack{0\le\theta\le1\\z\ge0}}
\frac{2-\beta I(\theta)+rz}
{J(\theta)+\displaystyle\int_0^1\max\{qz,(z-\alpha Q(\theta))e^{-\alpha u}\}\,du}.
```

The fraction equals $`2`$ at $`\theta=z=0`$. Since $`q\lt e^{-\alpha}`$ and $`Q`$ is bounded, the exponential term eventually dominates for large $`z`$ uniformly in $`\theta,u`$. The fraction tends uniformly to $`r/c_\alpha\lt 2`$, so the maximum exists. For $`0\le z\le Q(\theta)`$ the integral is $`qz`$ and the fraction is linear fractional in $`z`$. Thus it suffices to reach $`z=0`$ and $`z\ge Q(\theta)`$.

Fix such a pair $`(\theta,z)`$. Choose integers $`1\le p\lt m`$ with $`p/m\to\theta`$. Write $`v_1=1`$, $`v_{i+1}=v_i(1-\alpha/(2m-i))`$ for $`1\le i\le p`$, and set $`b_i=v_i`$ for $`i\le p`$, $`b_i=v_{p+1}`$ thereafter. For $`i\le p`$, give weight $`\alpha v_i/(2m-i)`$ to each shared entry with $`D_j`$ for $`j\gt i`$ or any of the $`m`$ columns $`C_{1,k}`$. For every column set $`x_a=\sum_i w_{ia}/\alpha`$ and $`y_a=1-x_a`$. These are nonnegative since $`\sum_{i=1}^{m-1}(2m-i)^{-1}\lt 1`$. At each eligible step the price is exactly $`b_i`$, by the recurrence. If $`z=0`$, set $`W=L=0`$. If $`z\gt 0`$, set

```math
Q_m=\frac{(m-p)v_{p+1}}{m},\qquad
\ell_i=
\begin{cases}
0,&i\le p,\\ \alpha v_{p+1},&i\gt p ,
\end{cases}
\qquad W=m\max\{z,Q_m\}.
```

These choices satisfy (C1). Summing logarithms of the recurrence gives $`v_i=(1-(i-1)/(2m))^\alpha+O(1/m)`$ uniformly for $`1\le i\le p+1`$. Thus $`\sum_{i=1}^p v_i/m\to I(\theta)`$ and $`Q_m\to Q(\theta)`$. The total early comparison coverage is $`\sum_{i=1}^p v_i`$, since each of the first $`p`$ rows spends $`\alpha v_i`$ on its comparison columns. Dividing the numerator and denominator of (C3) by $`m`$ and taking the limit gives the indicated fraction in (C5). The reverse inequality follows, so (C5) is an equality and $`\Gamma_2=r/R_2`$ recovers the two-label ratio in this curvature range.

## Further sections

- <a name="4-the-rate-of-convergence-as-the-number-of-labels-grows"></a>[4. The rate of convergence as the number of labels grows](k-bp-fixed-labels-sections-4-6.md#4-the-rate-of-convergence-as-the-number-of-labels-grows)
  - <a name="41-coverage-and-exchange-accounting"></a>[4.1. Coverage and exchange accounting](k-bp-fixed-labels-sections-4-6.md#41-coverage-and-exchange-accounting)
  - <a name="42-variation-of-greedy-gains-within-a-phase"></a>[4.2. Variation of greedy gains within a phase](k-bp-fixed-labels-sections-4-6.md#42-variation-of-greedy-gains-within-a-phase)
  - <a name="43-shared-weight-generated-and-spent-within-a-phase"></a>[4.3. Shared weight generated and spent within a phase](k-bp-fixed-labels-sections-4-6.md#43-shared-weight-generated-and-spent-within-a-phase)
  - <a name="44-transfer-of-shared-weight-across-phases"></a>[4.4. Transfer of shared weight across phases](k-bp-fixed-labels-sections-4-6.md#44-transfer-of-shared-weight-across-phases)
  - <a name="45-a-matching-construction-with-halving-capacities"></a>[4.5. A matching construction with halving capacities](k-bp-fixed-labels-sections-4-6.md#45-a-matching-construction-with-halving-capacities)
- <a name="5-strict-label-hierarchy-and-the-limiting-constant"></a>[5. Strict label hierarchy and the limiting constant](k-bp-fixed-labels-sections-4-6.md#5-strict-label-hierarchy-and-the-limiting-constant)
  - <a name="positive-complementarity-mass-near-the-supremum"></a>[Positive complementarity mass near the supremum](k-bp-fixed-labels-sections-4-6.md#positive-complementarity-mass-near-the-supremum)
  - <a name="replicating-an-admissible-array"></a>[Replicating an admissible array](k-bp-fixed-labels-sections-4-6.md#replicating-an-admissible-array)
  - <a name="adding-one-label"></a>[Adding one label](k-bp-fixed-labels-sections-4-6.md#adding-one-label)
  - <a name="convergence-of-the-scaled-deficit"></a>[Convergence of the scaled deficit](k-bp-fixed-labels-sections-4-6.md#convergence-of-the-scaled-deficit)
- <a name="6-a-finite-stage-variational-formula"></a>[6. A finite-stage variational formula](k-bp-fixed-labels-sections-4-6.md#6-a-finite-stage-variational-formula)
  - <a name="the-upper-bound-on-the-comparison-coefficient"></a>[The upper bound on the comparison coefficient](k-bp-fixed-labels-sections-4-6.md#the-upper-bound-on-the-comparison-coefficient)
  - <a name="matching-finite-instances"></a>[Matching finite instances](k-bp-fixed-labels-sections-4-6.md#matching-finite-instances)
  - <a name="the-two-label-reduction"></a>[The two-label reduction](k-bp-fixed-labels-sections-4-6.md#the-two-label-reduction)
- <a name="7-a-scalar-recursion-for-the-exact-coefficient"></a>[7. A scalar recursion for the exact coefficient](k-bp-fixed-labels-sections-7-9.md#7-a-scalar-recursion-for-the-exact-coefficient)
  - <a name="71-tail-price"></a>[7.1. Tail price](k-bp-fixed-labels-sections-7-9.md#71-tail-price)
  - <a name="72-backward-elimination-and-the-sign-test"></a>[7.2. Backward elimination and the sign test](k-bp-fixed-labels-sections-7-9.md#72-backward-elimination-and-the-sign-test)
  - <a name="73-evaluating-the-angle-optimizations"></a>[7.3. Evaluating the angle optimizations](k-bp-fixed-labels-sections-7-9.md#73-evaluating-the-angle-optimizations)
  - <a name="74-maximizers-and-the-two-label-case"></a>[7.4. Maximizers and the two-label case](k-bp-fixed-labels-sections-7-9.md#74-maximizers-and-the-two-label-case)
  - <a name="75-when-a-positive-tail-is-necessary"></a>[7.5 When a positive tail is necessary](k-bp-fixed-labels-sections-7-9.md#75-when-a-positive-tail-is-necessary)
- <a name="8-a-product-for-the-leading-asymptotic-constant"></a>[8. A product for the leading asymptotic constant](k-bp-fixed-labels-sections-7-9.md#8-a-product-for-the-leading-asymptotic-constant)
  - <a name="81-the-recursion-at-the-universal-coefficient"></a>[8.1. The recursion at the universal coefficient](k-bp-fixed-labels-sections-7-9.md#81-the-recursion-at-the-universal-coefficient)
  - <a name="82-comparing-the-finite-label-root-with-b"></a>[8.2. Comparing the finite-label root with B](k-bp-fixed-labels-sections-7-9.md#82-comparing-the-finite-label-root-with-b)
- <a name="9-the-curvature-boundary"></a>[9. The curvature boundary](k-bp-fixed-labels-sections-7-9.md#9-the-curvature-boundary)
