# The exact conditional value of a single-label tail

[Main results](fixed-ratio.md) · [简体中文](conditional-tail.zh-CN.md) · [An exact two-label formula for sufficiently unequal capacities](large-ratio.md) · [An explicit threshold for the large-ratio formula](threshold.md)

Fix $0<\alpha<1$ and $0\le\beta<1$, and write $q=1-\alpha$ and $r=1-\beta$. The objective is $h=f+g$ on legal two-label assignments. The components are normalized and monotone with diminishing $f$-marginals and increasing $g$-marginals under compatible extension. Their actual curvatures on the full legal domain are $\alpha,\beta$, so an addable action $o$ has $f$-marginal in $[qf_o,f_o]$ and $g$-marginal in $[g_o,g_o/r]$, where $f_o,g_o$ are its singleton values.

Let $S$ be a greedy prefix at which label 1 first fills. Suppose label 2 has $d$ vacant places. Let $D$ consist of $\ell$ actions on that label whose elements are still unassigned, with $1\le\ell\le d$. These may be the remaining comparison actions of an optimum. Put $W=f(D)$, $L=W-f(D\mid S)$, $G=\sum_{o\in D}g_o$, $A=W-L+G$, and $B=qW+G$. In particular $0\le L\le\alpha W$ and $0\le B\le A$. Write $T$ for the gain from the last $d$ greedy steps, appending zero-value elements and steps if necessary.

For $t=d/\ell$, consider

**(1)**

```math
\Phi_t(a,b)=\int_0^t\max\{0,b,ae^{-\alpha x}\}\,dx,
\qquad
V_t(A,B)=\min_{0\le X\le A}\{X+\Phi_t(A-X,B-X)\}.
```

Every finite instance and every greedy tie rule satisfy $T\ge V_t(A,B)$. Conversely, fix $W,G\ge0$ and $0\le L\le\alpha W$. For every integer sequence $\ell\to\infty$, $d\ge\ell$, $d/\ell\to t<\infty$, there are two-label instances with these same $W,L,G$ and with the prescribed actual curvatures whose tail gains tend to $V_t(A,B)$. The construction can make $D$ exactly the set of label-2 actions of an optimum whose elements are still unassigned at the first saturation. It uses a suitable tie rule. Its prefix gain is free, so this conditional theorem is independent of joint tightness with a prescribed prefix gain.

## Finite lower bound

After $j$ tail steps let $c$ be the number of selected actions in $D$, let $K=\ell-c$ and $u=d-j$, and let $Z$ be the total gain so far. Let $M$ be the part from selected actions in $D$. Define

**(2)**

$$
A_j=A-\alpha(Z-M)-M,\qquad B_j=B-M.
$$

If $u>0$, the next greedy gain $a$ satisfies $Ka\ge\max(0,A_j,B_j)$. To obtain the bound involving $A_j$, add the already selected actions outside $D$ in greedy order to $S\cup D$. Each $f$-marginal is at least $q$ times its $f$-marginal on the greedy path. Counting the same assignment by first using the greedy prefix through step $j$ and then adding the remaining $D$-actions bounds $W-L$ by the matched $f$-gain, plus $\alpha$ times the unmatched $f$-gain, plus the sum of the remaining $D$-actions' current $f$-marginals. Increasing $g$-marginals bound $G$ by the matched $g$-gain plus the remaining current $g$-marginals. For $B_j$, sum the floors $qf_o+g_o$ over $D$ and charge the selected $D$-actions their actual gains. In either case, all remaining $D$-actions are feasible and have marginal at most $a$. The same arguments give $A_j,B_j\le0$ when $K=0<u$.

We use two step estimates for the potential $\Phi_{u/K}$. For an unmatched step put $\epsilon=1/K$ when $K>0$. With arguments $\widehat A,\widehat B$ and current time $t'=u/K$, the new potential is $\Phi_{t'-\epsilon}(\widehat A-\alpha a,\widehat B)$, and the drop is at most $a$ whenever $a\ge\epsilon\max(0,\widehat A,\widehat B)$. This holds for every $t'\ge\epsilon$. If $\widehat A\le b_+=\max(0,\widehat B)$, the drop is $\epsilon b_+$. Otherwise, adding to $a$ lowers the new potential by at most that increment times $1-e^{-\alpha(t'-\epsilon)}$. It suffices to use $a=\epsilon\widehat A$. Put $\sigma=-\log(1-\alpha\epsilon)/\alpha\ge\epsilon$ and $p(x)=\max(b_+,\widehat A e^{-\alpha x})$. The drop is

**(3)**

```math
\int_0^\sigma p(x)\,dx-\int_{t'}^{t'+\sigma-\epsilon}p(x)\,dx
\le \widehat A\epsilon .
```

Here $p(x)\le b_++(\widehat A-b_+)e^{-\alpha x}$, $p(x)\ge b_+$, and $1-e^{-\alpha\sigma}=\alpha\epsilon$.

For a matched step with $u/K\le1$, the new arguments are $A_j-a,B_j-a$. For $K>1$, the new time $t''=(u-1)/(K-1)$ satisfies $t'-t''=(1-t'')/K$. On the unchanged integration interval the integrand falls by at most $a$, and on the removed interval the old integrand is at most $Ka$. Thus the drop is at most $at''+Ka(t'-t'')=a$. If $K=u=1$, the old potential is at most $a$ and the final potential is zero.

Put $\Delta=d-\ell$. An unmatched step reduces $u-K$ by one, and a matched step leaves $u-K$ unchanged. There are at least $\Delta$ unmatched steps. Let $X$ be the total matched gain through the $\Delta$-th unmatched step. The corresponding initial interval is empty if $\Delta=0$. Before the interval ends, write $Y=X-M$ for the planned matched gain still to be paid, and use the potential

**(4)**

$$
Y+\Phi_{u/K}(A_j-Y,B_j-Y).
$$

With $K=0$ use zero potential. In this case there are no further matches and $Y=0$. At a match, $Y,A_j,B_j$ all decrease by $a$, so the adjusted arguments stay the same. With $u>K>1$, the ratio $u/K$ weakly increases, and the potential drops by at most $a$. At the last possible match $K=1$, $Y=a$ and $A_j,B_j\le a$, so (4) drops from $a$ to zero. Throughout this initial interval, an unmatched step keeps $Y$ fixed and the argument of (3) applies because $a\ge\max(0,A_j-Y,B_j-Y)/K$.

At the $\Delta$-th unmatched step $u=K$ and $Y=0$. For all later steps $u\le K$, and the two step estimates for the unadjusted potential prove that each drop is at most its gain. The terminal potential is zero. Consequently $T\ge X+\Phi_{d/\ell}(A-X,B-X)$. When $X>A$ this already exceeds $A$, which is a feasible value of the minimum in (1). This proves the finite bound.

## Solving the scalar minimum

Write $c_\alpha(t)=(1-e^{-\alpha t})/\alpha$ and $t_0=-\log(q)/\alpha$. If $t\ge t_0$, then $\Phi_t(A-X,B-X)\ge c_\alpha(t)(A-X)$ for $0\le X\le A$, and $X=A$ gives $V_t=A$. For $t=1$, the integral can drop by at most $X$ when both arguments decrease by $X$, so $X=0$ minimizes (1). If $A=0$, then also $B=0$ and $V_t=0$.

For $`1\lt t\lt t_0`$ and $`A\gt 0`$, let $`\tau_t\in(0,t)`$ be the unique root of $`\tau_t-c_\alpha(\tau_t)=t-1`$, and put $`b_t=e^{-\alpha\tau_t}`$. The function on the left is strictly increasing for positive $`\tau_t`$, and its value at $`t`$ is greater than $`t-1`$. For $`B\lt A`$ and $`0\le X\lt A`$, take $`\tau(X)=t`$ if $`B-X\le0`$. Otherwise take $`\tau(X)=\min\{t,\log((A-X)/(B-X))/\alpha\}`$. This is the length of the exponential part of the integrand. The derivative of the minimized expression in (1) is $`1-t+\tau(X)-c_\alpha(\tau(X))`$, which is nondecreasing in $`X`$. It follows that

**(5)**

```math
V_t(A,B)=
\begin{cases}
\Phi_t(A,B),&B\le b_t A,\\[2pt]
A-(A-B)(b_t-q)/\alpha,&B\gt b_t A .
\end{cases}
```

In the second case the optimal $X$ is $(B-b_t A)/(1-b_t)$. This includes $B=A$, when the objective in (1) is $X+t(A-X)$ and the minimum takes $X=A$.

## Matching constructions with a free prefix

If $t\ge t_0$, give the $D$-actions disjoint coverage with total singleton coverage $W$, share total $L$ with the prefix, and give them total modular $g$-weight $G$. Use the same weights on each $D$-action. Greedy can select all of $D$ in the tail, for gain $A=V_t(A,B)$, and complete the other places with zeros.

For $1\le t<t_0$, a minimizing $X$ can be chosen with $0\le X\le X_0=(B-qA)/\alpha=G+qL/\alpha$. Indeed, for $X_0\le X\le A$, the floor $B-X$ is at most $q(A-X)$. The exponential then dominates through time $t$, making the objective $X+c_\alpha(t)(A-X)$ increasing in $X$. If $X>0$, reserve one of the $\ell$ comparison actions for an initial greedy match. Give it modular weight $g_1=\min(G,X)$, coverage singleton $f_1=(X-g_1)/q$, and coverage loss $\alpha f_1$ from the prefix. This loss is at most $L$. Its marginal when the tail begins is $q f_1+g_1=X$, so matching it removes the same amount $X$ from both the initial total marginal and the true sum of floors. With $X=0$, omit this reserved action.

Distribute the remaining coverage singleton mass, prefix coverage loss, and modular $g$-weight equally among the $n$ remaining comparison actions, with $n=\ell-1$ when $X>0$ and $n=\ell$ otherwise. The remaining loss is nonnegative and at most $\alpha$ times their coverage singleton mass, since $L\le\alpha W$. After the reserved match, the remaining actions have equal marginal $y_0=(A-X)/n$ and floor $(B-X)/n$. For $j$ in order through the remaining tail steps set

**(6)**

```math
y_{j+1}=\max\{(B-X)/n,\,(1-\alpha/n)y_j\}.
```

Give each $j$-th competing tail action a different resource of weight $y_j-y_{j+1}$ shared with each remaining comparison action, and private weight to bring its singleton to $y_j$. Its total shared weight is at most $\alpha y_j$. Each remaining comparison action reaches at least its floor, so its pre-prefix and tail shares together have weight at most $\alpha$ times its coverage singleton. The reserved action already uses exactly its allowed coverage share. The competing actions have disjoint resources from each other. When $X>0$ is fixed, the reserved action wins the first tail step for sufficiently large $\ell$, since all competing tail values are $O(1/\ell)$. At every later step the desired competing action is a maximum. Greedy can follow the specified order and receives tail gain $X+\sum_j y_j$. The number of summands divided by $n$ tends to $t$, so (6) gives the limit $X+\Phi_t(A-X,B-X)=V_t(A,B)$.

Here is a full two-label embedding of these constructions. For $d>\ell$, take $m=d-\ell$ greedy prefix elements with their label-1 actions intended to fill capacity $m$. The label-2 capacity is $d$. Share the required initial loss $L$ across the $m$ prefix actions, splitting each share into resources incident to exactly one $D$-action and one prefix action. Make the singleton of each prefix action a common $p$ with private coverage. Choose $p$ large enough that the per-action prefix share is at most $\alpha p$, that $p$ exceeds all $D$-singletons, and that $p>2\max_j y_j$. Give an independent label-1 comparison action for each prefix element and a label-2 alternative on each prefix element. Give both groups disjoint private modular weight $3p/4$. These $2m$ actions together with $D$ form a feasible comparison filling both labels. Each prefix action used by any assignment loses at least one action from each of the two groups. Each competing tail action costs a slot on label 2, whose comparison actions have singleton value at least the competing action's singleton. Pay for the lost label-2 slot first at this singleton cost. The remaining losses from the two groups per prefix action are at least $3p/2-\max_j y_j>p$. All comparison actions cover disjoint resources and have modular $g$ on the comparison, so this counting proves that the indicated comparison is an optimum. Greedy fills label 1 with the prescribed prefix actions, since they have strict singleton advantage, and all their mutual resources are disjoint.

If $d=\ell$, use one prefix action on label 1 with singleton $p$ large enough for the same greedy comparisons and share budget. Include an independent label-1 comparison with value $p-L/2$. For either label-1 choice, the full set $D$ maximizes the value on label 2. Each $D$-action's conditional marginal with the selected label-1 action is at least the greatest singleton of a competing tail action, and these $D$-marginals are additive. In this case we may take $X=0$ for the $t=1$ limit. With $D$ present, the prefix action contributes $p-L$, so the independent label-1 comparison is optimal. If $L=0$, a tie may be resolved in favor of the prefix. A sequence with $d=\ell$ on a subsequence can only have $t=1$, where $X=0$ works throughout.

To ensure actual curvatures, add two independent new elements with one positive action per element on label 1. Give each private coverage $q$ and the pair a shared resource of weight $\alpha$. In the $g$-component give each witness singleton one and give their joint selection a bonus $\beta/r$. Scale this independent pair down so that its greatest total marginal is smaller than the prefix and comparison singleton margins available on label 1. The witnesses certify both curvatures on the full domain and give no tail gain. They cannot improve a comparison assignment because any witness that uses a label-1 slot can be replaced by an unused label-1 comparison with greater marginal. The realization of (1) generally uses one $D$-action of positive limiting marginal before the remaining diffuse tail. The first-label prefix in this embedding can support that action without imposing a budget on the prefix gain.

## Two strict counterexamples to the minimum of the pure options

Take $\alpha=9/10$, $\beta=0$, $W=3$, $L=2$, $G=0$, and $d=2\ell$. Thus $A=1$, $B=3/10$, and $t=2$. The pure unmatched integral and the all-matched gain are

**(7)**

$$
\Phi_2(1,3/10)=\frac{62}{45}+\frac13\log(3/10)
\approx0.97645351,\qquad A=1.
$$

First let $\ell$ be divisible by ten. Give the $\ell/10$ intended matched actions coverage singleton $10/\ell$ and prefix loss $9/\ell$, so each is exactly at its floor $1/\ell$ when the tail begins. The remaining $9\ell/10$ actions have coverage singleton $20/(9\ell)$ and prefix loss $11/(9\ell)$, so they start with the same marginal $1/\ell$ and have floor $2/(9\ell)$. Hence the coverage singleton and loss totals are exactly $W=3,L=2$. Select the designated matched actions first, then run (6) on the remaining actions. Matching now removes $1/10$ from both totals $A,B$ and uses $1/10$ of the comparison actions. The gain tends to

**(8)**

$$
\frac1{10}+\Phi_{19/9}(9/10,1/5)
=\frac{13}{10}+\frac29\log(2/9)\approx0.96576058 .
$$

This example can use capacities $(\ell,2\ell)$, prefix singletons $12/\ell$, and two groups of comparison weights $11/\ell$ in the full embedding. The largest $D$-singleton is $10/\ell$, so the intended prefix wins. Instead of distributing the first matched gain over $\ell/10$ actions, put it on a single action with coverage singleton $1$ and initial coverage loss $9/10$. Distribute the remaining singleton mass $2$ and loss $11/10$ over $\ell-1$ actions and run (6) after that match. The normalized length now tends to $2$, and the tail gain tends to

**(9)**

$$
\frac1{10}+\Phi_{2}(9/10,1/5)
=\frac{23}{18}+\frac29\log(2/9)\approx0.94353836 .
$$

This example uses the same capacity ratio and can take prefix singletons $`2`$ and comparison weights $`3/2`$. Both examples have actual curvature $`\alpha=9/10`$ already witnessed by the intended matched actions, and $`g`$ may be identically zero. The split points in (7)–(9) precede the upper integration limits. The first value is less than $`1`$ since $`\log(10/3)\gt 2(7/13+(7/13)^3/3)\gt 17/15`$. Subtracting (8) from (7) and multiplying by $`90`$ gives $`7+10\log(2187/4000)\gt 0`$, using $`e^{7/10}\gt 1+7/10+(7/10)^2/2\gt 4000/2187`$. Formula (9) is lower than (8) by $`1/45`$. Thus two genuine types of matching give strictly smaller gain than $`\min\{A,\Phi_t(A,B)\}`$ at a fixed finite capacity ratio. Tiny modular bonuses can make all consequential choices strict in these examples. Their total tends to zero, and the strict inequalities persist.
