# The sharp greedy approximation ratio for every fixed number of labels

**English** · [简体中文](k-bp-fixed-labels.zh-CN.md)

[Evaluator and reproduction instructions](../code/k-bp-fixed-labels/README.md) · [Two-label proof](k-bp-two-label-exact.md) · [General curvature bounds](k-bp-greedy.md)

Greedy assigns one element at a time to the available label that gives the largest marginal gain, subject to a separate capacity for each label. This note determines its worst approximation ratio for every fixed label count and every pair of actual curvatures. In the range where the label count matters, the exact ratio is the root of a one-variable equation with one backward update for each label after the first two. Matching instances use precisely the prescribed number of labels.

## 1. Model and main theorem

Let $N\ge2$ and let $E$ be a finite set. An action $(e,j)$ assigns element $e$ to one of the labels $j\in\{1,\ldots,N\}$. A legal assignment contains at most one action on each element. Two assignments are compatible when their union is legal. Label $j$ has positive integer capacity $C_j$. The objective $h=f+g$ is defined on **all** legal assignments. Both components vanish at the empty assignment, are nonnegative, and are monotone under inclusion. For a legal background $X$ and an action $a$ on an unassigned element write $\Delta_a f(X)=f(X\cup\{a\})-f(X)$, and similarly for $g$.

The $f$ marginals decrease weakly under compatible extension, and the $g$ marginals increase weakly. The latter is orthant supermodularity. Under monotonicity the condition on $f$ is equivalent to $N$-submodularity. In the lattice inequality the meet keeps common actions and the join removes assignments on elements with conflicting labels. To deduce the inequality from diminishing marginals, delete these conflicts from both operands and telescope on their compatible union. Conversely one recovers diminishing marginals by applying the lattice inequality to a compatible pair differing by an added action and an extension.

Write $f_a=f(\{a\})$, $g_a=g(\{a\})$. The actual curvatures $\alpha,\beta$ use the full legal domain, including backgrounds beyond the capacities. Set

$$
q=1-\alpha=\min_{X,a:\,f_a>0}\frac{\Delta_a f(X)}{f_a},
\qquad
r=1-\beta=\min_{X,a:\,\Delta_a g(X)>0}\frac{g_a}{\Delta_a g(X)}.
$$

The minima run over addable actions. An identically zero component has curvature zero. A greedy path starts at the empty assignment and repeatedly chooses a feasible action of maximum $h$-marginal until no feasible action remains. Write $S$ for its output and $O$ for an optimum of positive value. Define $\Gamma_N(\alpha,\beta)$ as the infimum of $h(S)/h(O)$ over all such finite instances with these actual curvatures, over all positive integer capacity vectors, and over all greedy tie choices.

**Theorem.** The sharp ratios on the curvature square are

$$
\Gamma_N(\alpha,\beta)=
\begin{cases}
0,&\beta=1,\\
r/2,&0\le\alpha\le\beta<1,\\
r/(3-\beta),&\alpha=1,\quad \beta<1,\\
r/R_N,&0\le\beta<\alpha<1.
\end{cases}
$$

In the last case let $B=2+\alpha-\beta$. Equations (7.1)–(7.3) specify $R_N$ as the unique zero in $(2,B)$ of a strictly decreasing scalar function. Its evaluation uses $N-2$ backward updates, each a maximization on $[0,1]$ with an endpoint or a unique stationary point. Section 6 gives an equivalent maximum over a compact normalized set with $O(N^2)$ real parameters. Every lower bound applies to **each finite capacity vector and every tie rule**. A sequence of finite instances with the prescribed number of labels and actual curvatures attains the bound in the limit under every tie rule. Section 2 separately characterizes the sharp ratio when the entire capacity vector is prescribed.

Here is the scalar equation in full. For $\theta\in[0,1]$ put $w(\theta)=(1-\theta/2)^\alpha$, $I(\theta)=\int_0^\theta w(t)\,dt$, $Q(\theta)=(1-\theta)w(\theta)$ and $J=I+Q$. For a trial $R\in[2,B]$, start at $p_0=0$ if $r/R\le q$. Otherwise set $p_0=R(1-q/s)/\alpha$, with the unique $s\in(q,qe^\alpha)$ satisfying $q+[1-q/s-q\log(s/q)]/\alpha=r/R$. With $D_R(\theta,p)=2-(\beta+R)I(\theta)-(R-\alpha p)Q(\theta)$, use

$$
p_{j+1}=\max\left\{p_j,\frac{\alpha-\beta}{\alpha}
   +\frac{q}{\alpha}\max_{0\le\theta\le1}
       \frac{D_R(\theta,p_j)}{2-I(\theta)}\right\}
\quad(0\le j<N-2),\qquad
\max_{0\le\theta\le1}D_R(\theta,p_{N-2})=0.
$$

The last equality determines $R=R_N$. For two labels it uses $p_0$ directly. For every fixed $0\le\beta<\alpha<1$, the ratios satisfy $\Gamma_{N+1}<\Gamma_N$ for every $N\ge2$. Write $\rho=(1-\alpha)/2$. There is a constant $0<K_{\alpha,\beta}<\infty$ for which

$$
\Gamma_N=\frac rB+K_{\alpha,\beta}\rho^N(1+o(1)).
$$

Section 8 gives a convergent product for the constant. In particular the universal guarantee $r/B$ is strictly smaller than the guarantee at every finite $N$ in this curvature range. The boundary formulas in the theorem hold at every $N\ge2$.

For example, at $(\alpha,\beta)=(0.9,0.2)$ the following values are rounded evaluations of the scalar equation.

| Labels | Sharp greedy ratio |
|---|---:|
| 2 | 0.310748898120 |
| 3 | 0.297013173738 |
| 4 | 0.296332125583 |
| Limit as $N\to\infty$ | $8/27=0.296296296296\ldots$ |

Sections 2 and 3 reduce arbitrary instances to explicitly realizable resource weights. Sections 6 and 7 eliminate the integer stage lengths and then the flows between stages. Sections 4 and 5 give a separate exchange proof of the dependence on $N$. Section 9 gives the boundary witnesses. The proofs yield the stated ratios without numerical optimization over test instances.

## 2. Fixed capacities and a finite linear program

Throughout this section $0\le\alpha\le1$ and $0\le\beta<1$. Write $f(a)=f(\{a\})$ and $g(a)=g(\{a\})$ for singleton values. For compatible assignments $U,V$, write $f(U\mid V)=f(U\cup V)-f(V)$, and use the same convention for the other functions below.

### 2.1. Templates for a capacity vector

Fix $C=(C_1,\ldots,C_N)$ and put $T=\sum_j C_j$. Choose a length-$T$ label sequence in which label $j$ occurs $C_j$ times. Number the elements selected by greedy in this order, write $s_i$ for the action at step $i$, and set $S_i=\{s_1,\ldots,s_i\}$. On each of these elements choose one comparison label or leave the element out of the comparison assignment. Discard any choice exceeding a label capacity and complete the comparison assignment $O$ to capacity using distinct new elements. This gives a finite set of templates $\Pi(C)$. A template specifies the greedy order and the element conflicts between greedy and comparison actions. Its active actions $\mathcal A=S_T\cup O$ number at most $2T$.

Write $\Gamma(C;\alpha,\beta)$ for the worst ratio with capacities fixed to $C$. Let $P(\pi)$ be the maximum of the linear program in §2.2 for template $\pi$. Then

$$
\begin{aligned}
\Gamma(C;\alpha,\beta)
&=\frac{1}{\max_{\pi\in\Pi(C)}P(\pi)},\\
\Gamma_N(\alpha,\beta)
&=\lim_{K\to\infty}
  \frac{1}{\displaystyle
  \max_{\substack{C\in\mathbb Z_{>0}^{N},\ \sum_j C_j\le K\\\pi\in\Pi(C)}}P(\pi)} .
\end{aligned}
\tag{LP}
$$

For $K\ge N$ the second formula gives a nonincreasing sequence converging to the exact ratio. Each capacity cutoff gives a finite computation, and the formula itself gives no uniform bound on its truncation error.

### 2.2. The linear program for one template

For the submodular component, give each active action $a$ a private resource of weight $p_a\ge0$. Whenever $s_i\notin O$ and the element of $o\in O$ has yet to be selected after step $i$, allow a separate resource shared only by $s_i$ and $o$. Its weight is another nonnegative variable. Let $F(X)$ be the total weight of resources covered by at least one action in $X$, and let $v_a$ be the sum of the shared weights incident to $a$. Impose

$$
qv_a\le\alpha p_a.
\tag{2a}
$$

For any prescribed $X$, $F(X)$ is a linear expression in the resource weights. Coverage has nonnegative diminishing marginals on the full action set, so its restriction to legal assignments is monotone $N$-submodular. By (2a) its marginals lie between $qF(a)$ and $F(a)$.

For the supermodular component, give each action a modular weight $M_a\ge0$ and lengths $e_a,x_{1a},\ldots,x_{Ta}\ge0$ on $T+1$ disjoint intervals. The interval for $e_a$ lies outside the $T$ indexed intervals. Every action starts its coverage at the left endpoint of each interval. Set $A_i=x_{i,s_i}$ and impose

$$
0\le x_{ia}\le A_i,\qquad x_{i,s_j}=0\quad(i>j),\qquad
e_{s_j}=0,\qquad e_a+\sum_{i=1}^{T}x_{ia}\le\beta M_a.
\tag{2b}
$$

Define the second component by

$$
G(X)=\sum_{a\in X}M_a-\max_{a\in X}e_a-\sum_{i=1}^{T}\max_{a\in X}x_{ia},
\qquad \max\varnothing=0.
$$

The subtracted term is a coverage function. It has diminishing marginals, each between zero and $\beta M_a$, so the marginals of $G$ increase and lie in $[rM_a,M_a]$. In particular $G$ is monotone and has curvature at most $\beta$. Just before step $t$, $S_{t-1}$ covers the full lengths of intervals $1,\ldots,t-1$ and none of the other intervals. The $G$-marginal of a candidate $a$ is therefore the linear expression

$$
g_t(a)=M_a-e_a-\sum_{i=t}^{T}x_{ia}.
$$

Write $b_t(a)=F(S_{t-1}\cup\{a\})-F(S_{t-1})+g_t(a)$. Impose $\sum_t b_t(s_t)=1$, and at step $t$ impose $b_t(s_t)\ge b_t(a)$ for each active action $a$ whose element is still free and whose label has room in $S_{t-1}$. Finally, introduce $Z_0,Z_1,\ldots,Z_T\ge0$ with $Z_0\ge e_o$ and $Z_i\ge x_{io}$ for every $o\in O$. Maximize

$$
F(O)+\sum_{o\in O}M_o-Z_0-\sum_{i=1}^{T} Z_i.
\tag{2c}
$$

The maximizing heights can be chosen as the respective maxima over $O$, so the objective is $F(O)+G(O)$. Each template has $O(T^2)$ variables and constraints. At the first step every active action is feasible, so its singleton value under $F+G$ is at most $b_1(s_1)\le1$. Thus all coverage weights are bounded and $M_a\le1/r$. The remaining length variables are bounded by (2b), and the heights can be bounded by $\beta/r$ without affecting the maximum. This bounds all variables on a closed feasible set. Taking equal positive modular weights on the active actions and rescaling gives a feasible point with comparison value one. In particular the maximum exists and $P(\pi)\ge1$.

### 2.3. The two-action coverage reduction

Take any instance with positive optimal value and any greedy trajectory. Add zero-value elements, if needed, to complete the trajectory and an optimal comparison assignment $O$ to full capacity. The extension preserves all original values and the actual curvatures. With positive label capacities, every original singleton is feasible at the first step. If every singleton had value zero, the curvature inequalities with $r>0$ would make both components zero on all assignments. Hence the greedy value is positive and can be normalized to one. Write $d(a)$ for the step at which the element of action $a$ is selected by greedy, or $T+1$ if it is never selected.

Order $O$ by putting its actions in $S_T$ first, in greedy order, and the other actions next, in nonincreasing order of $d(o)$. Resolve any remaining ties arbitrarily, and let $B_o$ be the set preceding $o$. For $0\le t<d(o)$, define

$$
c_{o,t}=\Delta_o f(S_t\cup B_o).
$$

The union is legal and $o$ can be added. The common actions in $B_o$ agree with the greedy actions on their elements. Any noncommon action in $B_o$ has an element selected no earlier than $d(o)$. Thus $c_{o,t}$ is nonincreasing in $t$ and lies between $q c_{o,0}$ and $\Delta_o f(S_t)$. Telescoping over the order on $O$ gives $\sum_{o\in O}c_{o,0}=f(O)$.

Set $F_i=\Delta_{s_i}f(S_{i-1})$ and $O_i=\{o\in O:d(o)>i\}$. If $s_i\in O$, it precedes every action in $O_i$, so $c_{o,i}=c_{o,i-1}$ for all $o\in O_i$. Its own predecessors already lie in $S_{i-1}$, giving $c_{s_i,i-1}=F_i$. If $s_i\notin O$, assign the resource shared by $s_i,o\in O_i$ the weight $c_{o,i-1}-c_{o,i}$. All such weights are nonnegative. When summing over $O_i$ in its inherited order, any predecessor omitted from $O_i$ is a common action already in $S_{i-1}$. The sum of the row's weights therefore telescopes to

$$
f(O_i\mid S_{i-1})-f(O_i\mid S_i)
=F_i-\Delta_{s_i}f(S_{i-1}\cup O_i)\le\alpha F_i.
$$

Give each $s_i\notin O$ enough private weight to complete its singleton to $F_i$, and each $o\in O$ private weight $c_{o,d(o)-1}$. The shared weights in a comparison column telescope to $c_{o,0}-c_{o,d(o)-1}\le\alpha c_{o,0}$, so (2a) holds on both sides. The $O$-actions have pairwise disjoint resources and singleton values $c_{o,0}$, giving $F(O)=f(O)$. At a prefix $S_t$, a feasible comparison action has $F$-marginal $c_{o,t}$, while a future noncommon greedy action $s_i$ has constant $F$-marginal $F_i$. The former is at most its original marginal, and the latter is at most its original marginal there by diminishing returns. Each selected action retains its original marginal $F_i$.

The same reduction for $f$ also works with $d(o)$ set to the first step after which $o$ is infeasible, whether its element is selected or its label fills. A common action still has cutoff at its own step. Ordering the other actions by this cutoff still ensures all surviving noncommon predecessors have unselected elements. The predecessors omitted from the row sum are again common actions already in the prefix. The same legality and telescoping arguments apply, and the new coverage matches the corresponding $c_{o,t}$ at every feasible prefix. In §2.4 we continue to use the element selection time as $d(a)$.

### 2.4. The coverage reduction for the supermodular component

On the active actions take $M_a=g(a)/r$ and define $u(X)=\sum_{a\in X}M_a-g(X)$. The curvature bound makes $u$ monotone. Its marginals diminish because the marginals of $g$ increase, and $u(a)=\beta M_a$. Define $A_i=\Delta_{s_i}u(S_{i-1})$. For every active action $a$ with $d(a)>i$, assign

$$
x_{ia}=\Delta_a u(S_{i-1})-\Delta_a u(S_i)\in[0,A_i].
$$

The upper bound follows by writing the difference as $A_i-\Delta_{s_i}u(S_{i-1}\cup\{a\})$ and using monotonicity. Set $x_{i,s_i}=A_i$ and give $s_i$ no coverage on later intervals or on the outside interval. The lengths assigned to $s_i$ in the earlier rows sum to $u(s_i)-A_i$, and so its total singleton coverage is $u(s_i)$.

For each $o\in O\setminus S_T$ we must place its remaining length $\Delta_o u(S_{d(o)-1})$ while controlling the union of the comparison actions' intervals. Put $U_i=u(O_i\mid S_i)$. If $s_i\in O$, put $P_i=A_i,\ D_i=0$. In this case $U_{i-1}-U_i=A_i$ because $O_{i-1}=O_i\cup\{s_i\}$. If $s_i\notin O$, put

$$
\begin{aligned}
D_i&=u(O_{i-1}\mid S_{i-1})-u(O_i\mid S_{i-1}),\\
P_i&=u(O_i\mid S_{i-1})-u(O_i\mid S_i).
\end{aligned}
$$

Both lengths are nonnegative and $P_i\le A_i$ by diminishing marginals and monotonicity. For $o\in O_i$, diminishing marginals also give $x_{io}\le P_i$, since in the noncommon case

$$
x_{io}=A_i-\Delta_{s_i}u(S_{i-1}\cup\{o\})
\le A_i-\Delta_{s_i}u(S_{i-1}\cup O_i)=P_i.
$$

Thus the lengths already assigned to $O$ in row $i$ fit in its initial segment of length $P_i$. In both cases $D_i+P_i=U_{i-1}-U_i$.

Let $E=\sum_i D_i+U_T$ be the length of the outside interval. For each $o\in O\setminus S_T$, allocate its remaining length among the initial segments of lengths $P_i$ with $i\ge d(o)$ and the outside interval. The total available length is at least

$$
\sum_{i\ge d(o)} (P_i+D_i)+U_T
=U_{d(o)-1}\ge\Delta_o u(S_{d(o)-1}).
$$

Each action can independently use a segment starting from the left endpoint of any available interval. The newly assigned segments remain uncovered by greedy before the element of $o$ is selected. Consequently every action has singleton coverage $u(a)$, and at each prefix preceding its element selection the coverage marginal equals the corresponding $u$-marginal. The union covered by $O$ has total length at most $\sum_i P_i+E=U_0=u(O)$. Subtracting the new coverage from the modular function gives a $G$ satisfying (2b), with all the original greedy comparison marginals and $G(O)\ge g(O)$.

Together the two reductions retain the normalized greedy value and make the original trajectory feasible for the LP. The comparison value weakly increases. Therefore the template of any original trajectory has $P(\pi)\ge h(O)/h(S_T)$, which proves the lower bound in (LP) for every tie-breaking rule.

### 2.5. Realizing the linear program with the prescribed curvatures

Conversely, take an optimal solution for $\pi$ and construct $F,G$ from its resources and intervals. All actions outside the template contribute zero to both components. The intervals can be represented by finitely many resources by cutting them at all endpoints used by the actions. The specified greedy trajectory is allowed and has value one, while the feasible comparison assignment has value $P(\pi)$.

For $\varepsilon>0$, add a modular bonus $(T-i+1)\varepsilon$ to each $s_i$ in $G$. This preserves the curvature upper bound. At step $i$ every other specified greedy action still feasible has a later index and hence a smaller bonus. All other old actions receive zero bonus, so the specified action now strictly wins at every step.

To attain the actual pair $(\alpha,\beta)$, add two new elements with one valued action each, using the same existing label. Give the two actions disjoint private coverage of weight $q$ each and a common resource of weight $\alpha$. In the supermodular component give each action a modular weight of one, and give the pair an extra $\beta/r$ when both actions are present. These components are independent of the old ones. On the full legal domain the witness actions may be used together on their distinct elements. In that background the second action has coverage marginal $q$ and supermodular marginal $1/r$, attaining the prescribed curvatures. Rescale the witness by a common positive constant so that all of its combined marginals are less than $\varepsilon$. The strict greedy trajectory then persists, since each chosen action has marginal at least $\varepsilon$. The old comparison assignment stays feasible with value at least $P(\pi)$, and greedy obtains $1+\varepsilon T(T+1)/2$.

This construction uses the original capacity vector and the same $N$ labels. Taking $\varepsilon$ to zero proves the upper bound for $\Gamma(C;\alpha,\beta)$ under every tie-breaking rule. Together with the earlier lower bound this gives the first formula in (LP). Taking the infimum over all positive integer capacity vectors gives the second.

## 3. An exact variational formula by label saturation stage

Let $N\ge2$ and $0\le\beta<\alpha<1$. Write $q=1-\alpha$, $r=1-\beta$, and $h=f+g$. Each legal assignment contains at most one labeled action per element. The two components are normalized and monotone on all legal assignments, including those exceeding capacity. The marginals of $f$ decrease and those of $g$ increase under compatible extension. Their actual curvatures $\alpha,\beta$ give

$$
q f_a\le\Delta_a f(X)\le f_a,
\qquad
g_a\le\Delta_a g(X)\le g_a/r,
\qquad
f_a=f(\{a\}),\quad g_a=g(\{a\}).
$$

Greedy repeatedly chooses an action of maximum $h$-marginal whose element is unassigned and whose label still has room. Write $\Gamma_N(\alpha,\beta)$ for its worst ratio over finite instances with positive optimal value, arbitrary positive integer capacities, and arbitrary tie rules.

### 3.1. The variational problem

Take positive integers $m_1,\ldots,m_{N-1}$, let $t_0=0$, $t_j=\sum_{p=1}^j m_p$, and put $M=t_{N-1}$. In the construction, each of the $m_j$ early greedy steps in stage $j$ uses label $j$. Choose nonnegative step gains $b_1\ge\cdots\ge b_M$. The early comparison actions, collected in $\mathcal A$, are of two types.

- For every early step $i$, the comparison action $D_i$ uses the same element under label $N$. Its last eligible step is $d(D_i)=i$.
- For every stage $j$, the $m_j$ comparison actions $C_{j,k}$ use independent elements under label $j$. Their last eligible step is $d(C_{j,k})=t_j$.

For $a\in\mathcal A$ let $x_a,y_a\ge0$ be its coverage and complementarity singleton values. For $i<d(a)$ let $w_{ia}\ge0$ be the weight shared between early greedy step $i$ and $a$. Set all other $w_{ia}$ to zero. Let $W,G\ge0$ be the total coverage and the sum of complementarity singleton values for the final-stage comparison actions. Let $\ell_i\ge0$ be the portion of $W$ covered at early step $i$ and set $L=\sum_i\ell_i$. The feasible region is

$$
\begin{aligned}
&\sum_{a\in\mathcal A}w_{ia}+\ell_i\le\alpha b_i &&(1\le i\le M),\\
&\sum_i w_{ia}\le\alpha x_a &&(a\in\mathcal A),\\
&x_a+y_a-\sum_{i<k}w_{ia}\le b_k &&(a\in\mathcal A,\ 1\le k\le d(a)),\\
&L\le\alpha W .
\end{aligned}
\tag{C1}
$$

Define

$$
\mathcal T_\alpha(W,L,G)
=\int_0^1\max\{qW+G,\,(W-L+G)e^{-\alpha u}\}\,du.
\tag{C2}
$$

Then

$$
\Gamma_N(\alpha,\beta)=\frac{r}{R_N},
\qquad
R_N=\sup
\frac{r\sum_{a\in\mathcal A}x_a+\sum_{a\in\mathcal A}y_a+rW+G}
{\sum_i b_i+\mathcal T_\alpha(W,L,G)}.
\tag{C3}
$$

The supremum ranges over the lengths and the feasible variables in (C1) with positive denominator. The guarantee holds for every finite instance and every tie rule. Conversely, every feasible value can be approached or exceeded in the ratio $r h(O)/h(S)$ by finite instances with exactly $N$ labels and the stipulated actual curvatures, under every tie rule. With the lengths fixed, homogeneity allows the denominator to be capped by one and the numerator maximized. This gives $O(M^2)$ variables and linear constraints plus one convex constraint for the denominator. The unrestricted formula still takes a supremum over the integer lengths.

In (C3) one may set $G=0$. Write $c_\alpha=(1-e^{-\alpha})/\alpha>1/2$. Adding $G$ to the tail variables increases the integrand in (C2) by at least $G e^{-\alpha u}$. Thus $\mathcal T_\alpha(W,L,G)\ge \mathcal T_\alpha(W,L,0)+c_\alpha G$. The supremum $R_{G=0}$ with $G=0$ is at least $2$, as witnessed by $b_i=1$, $x_a=0$, $y_a=1$, and $W=L=0$. It is finite because summing the price constraints at $k=d(a)$ gives $\sum_a(x_a+y_a)\le (2+\alpha)\sum_i b_i$, and the tail cost is at least $qW$. These bounds also show that the numerator vanishes when the denominator at $G=0$ is zero. The full numerator is therefore at most $R_{G=0}[\sum_i b_i+\mathcal T_\alpha(W,L,0)]+G$. Since $R_{G=0}c_\alpha>1$, it is at most $R_{G=0}$ times the full denominator.

### 3.2. A finite lower bound for the final label

Suppose the greedy assignment reaches $U$ with just one label open and takes $d$ further steps on that label. Let $D$ consist of at most $d$ actions of that label on elements unassigned at $U$. The actions in $D$ are mutually compatible and compatible with the greedy trajectory. A greedy tail step can select a member of $D$. Write $f(D\mid U)=f(U\cup D)-f(U)$, $W=f(D)$, $L=W-f(D\mid U)$, and $G=\sum_{o\in D}g_o$. We prove that the total tail gain is at least (C2). When $d=0$, $D$ is empty and both sides are zero.

At a tail prefix $S'$, let $Z$ be the gain after $U$ and $X$ the sum of the gains of the $c$ steps that chose a member of $D$. Let $u$ be the number of steps left and $K=d-c\ge u$. Set

$$
A=W-L+G-\alpha(Z-X)-X,
\qquad
B=qW+G-X.
$$

If $u>0$, the next greedy gain $a$ satisfies $Ka\ge\max\{0,A,B\}$. To see the bound for $A$, let $F_{\rm m}$ and $F_{\rm u}$ be the $f$-gains after $U$ from steps that chose members of $D$ and from all other steps. Add those other actions, in their greedy order, to $U\cup D$. Each insertion gives at least $q$ times its $f$-gain on the greedy trajectory by the singleton curvature bound. The resulting assignment is $S'\cup D$. In the alternative order, its gain over $S'$ is at most $\sum_{o\in D\setminus S'}\Delta_o f(S')$. It follows that $W-L$ is at most $F_{\rm m}+\alpha F_{\rm u}$ plus this sum. Each term of $G$ is bounded by the corresponding $g$-gain of a matched step or the current $g$-marginal of an unselected member of $D$. This gives $A\le\sum_{o\in D\setminus S'}\Delta_o h(S')$. For $B$, use $qW+G\le\sum_{o\in D}(qf_o+g_o)$ and bound each term by the matched gain or current marginal. Every unselected member of $D$ is feasible when $u>0$, and there are at most $K$ of them. Greedy gives the claimed bounds.

Use the potential

$$
\mathcal P(A,B,t)=\int_0^t\max\{0,B,Ae^{-\alpha x}\}\,dx,
\qquad
t=u/K .
$$

The potential is zero at termination. We show that its drop at a step is at most $a$. If $K=1$, exactly one step remains, and the potential is at most $\max\{0,A,B\}\le a$. For $K>1$, put $\epsilon=1/K$ and $D_0=\max\{0,A,B\}$, so $a\ge\epsilon D_0$.

If the step selects a member of $D$, the parameters become $A-a,B-a$ and $t'=(t-\epsilon)/(1-\epsilon)$. The integrand decreases by at most $a$ at each $x$. Using $t-t'=\epsilon(1-t')$, the potential drop is at most

$$
at'+D_0(t-t')\le a .
$$

If the step selects another action, the parameters become $A-\alpha a,B$ and $t-\epsilon$. Let $B_+=\max\{0,B\}$. When $A\le B_+$, the integrand is constant at $B_+$ and the drop is at most $\epsilon B_+\le a$. When $A>B_+$, the sum of the gain and the new potential is nondecreasing in $a$ because the potential can decrease by at most $\alpha(t-\epsilon)$ times an increase in $a$. It suffices to use $a=\epsilon A$. Set

$$
\sigma=-\frac{\log(1-\alpha\epsilon)}{\alpha}\ge\epsilon,
\qquad
p(x)=\max\{B_+,Ae^{-\alpha x}\}.
$$

The new potential is the integral of $p$ from $\sigma$ to $t+\sigma-\epsilon$. For $x\ge0$, $p(x)\le B_++(A-B_+)e^{-\alpha x}$, so

$$
\int_0^\sigma p(x)\,dx\le \epsilon A+B_+(\sigma-\epsilon),
\qquad
\int_t^{t+\sigma-\epsilon}p(x)\,dx\ge B_+(\sigma-\epsilon).
$$

The difference of these integrals is the potential drop and is at most $\epsilon A$. Summing all step bounds proves the claim because the initial potential is (C2), with $t=1$ and $B=qW+G\ge0$.

### 3.3. Extracting a feasible point from an arbitrary instance

Add elements with zero-value actions so that greedy can fill all capacities without changing the original trajectory or its value. Denote its steps by $s_i$ and its prefixes by $S_i$. Fix an optimum $O$. The following reduction of $f$ to weighted coverage will preserve $f(O)$ and the $f$-gain of each greedy step and weakly decrease the $f$-marginal of every other feasible candidate along the trajectory.

Let $\tau(o)$ be the first step by which the element of $o\in O$ has been assigned or its label has filled. Order $O$ by putting actions common to $O$ and greedy first in increasing greedy step order, then the remaining actions in decreasing order of $\tau(o)$. For each $o$, let $P_o$ be its predecessors. The predecessors and $S_t$ are compatible when $t<\tau(o)$. A noncommon predecessor cannot have its element assigned before $\tau(o)$, and a common predecessor can coincide with a greedy action on its element. Define

$$
c_{o,t}=\Delta_o f(S_t\cup P_o)\quad (0\le t<\tau(o)),
\qquad
F_i=\Delta_{s_i}f(S_{i-1}).
$$

The values $c_{o,t}$ are nonincreasing in $t$, lie in $[q c_{o,0},\Delta_o f(S_t)]$, and have $\sum_{o\in O}c_{o,0}=f(O)$. If $s_i\in O$, then $c_{s_i,i-1}=F_i$, and $c_{o,i}=c_{o,i-1}$ for all $o$ with $\tau(o)>i$ because their predecessors include $s_i$. For $s_i\notin O$, give $s_i$ and each $o$ with $\tau(o)>i$ a resource of weight $c_{o,i-1}-c_{o,i}$ shared only by those two actions. With $O_i=\{o\in O:\tau(o)>i\}$, telescoping in the chosen order gives

$$
\sum_{o\in O_i}(c_{o,i-1}-c_{o,i})
=f(O_i\mid S_{i-1})-f(O_i\mid S_i)
=F_i-\Delta_{s_i}f(S_{i-1}\cup O_i)
\le\alpha F_i .
$$

Indeed, a predecessor excluded from $O_i$ when $s_i\notin O$ can only be a common action already in $S_{i-1}$. Give each noncommon $s_i$ enough private weight to make its singleton $F_i$. Give each $o\in O$ private weight $c_{o,\tau(o)-1}$ so that its total coverage singleton is $c_{o,0}$. The actions in $O$ cover disjoint resources. Each loses at most an $\alpha$ fraction of its singleton, and the same is true of each noncommon $s_i$ by the row bound. The greedy $f$-marginal of a noncommon action is $F_i$, while for a common action it is $c_{s_i,i-1}=F_i$. For an unselected feasible $o\in O$, its reduced $f$-marginal at $S_t$ is $c_{o,t}$. For any future noncommon greedy step $i$, its reduced marginal is $F_i\le\Delta_{s_i}f(S_t)$. All unspecified actions can have zero coverage. This proves the reduction. Keep $g$ as before.

Number the stages of the original path between successive label saturations. Each stage may use several labels. Let $m_j$ be the number of steps in stage $j$ for $j<N$, so the first $N-1$ stages end at $M$. Only the last label is open after that. Maintain a feasible hybrid initially equal to $O$ and containing the greedy prefix at every step. If $s_i$ is already in the hybrid, retain it and record it. Otherwise remove an action conflicting on the same element if present, remove one further prefix-external action of the new label if necessary to free a place, and insert $s_i$. Record each action of $O$ when it is deleted or retained. In capacity deletions, protect every unselected common action. If a deletion is needed, the current noncommon greedy action uses one of the remaining places of its label, so the still unselected common actions of that label use at most the number of remaining places minus one. At least one unprotected action can be deleted. A same-element deletion cannot delete an unselected common action, since the greedy path uses each element only once.

Record an action deleted for an element conflict or retained at step $i\le M$ as $D_i$. If a capacity deletion occurs in stage $j<N$ and the deleted action's element will be chosen at a later step $i$ of the same stage, also record it as $D_i$. Put every other capacity deletion of stage $j<N$ in a distinct column $C_{j,k}$. An element can give at most one $D_i$, and at most $m_j$ capacity deletions give columns $C_{j,k}$. Fill unused columns by zeros. The original comparison actions remain eligible at least until their new last eligible step. For the first type of $D_i$ their original last eligible step is $i$. For a capacity deletion, its element is still unassigned at that step and its label cannot fill before the end of the current stage. If the element is chosen later in that stage, the action remains eligible until that choice. Otherwise it remains eligible to the end of the stage. This verifies all the reassigned cutoffs.

Let $D$ be the set of as yet unrecorded actions of $O$ in the hybrid after step $M$. These actions are outside $S_M$ and use the last label. Their number is at most its remaining capacity. They satisfy the hypotheses of the final-label bound. Use the reduced coverage to set $x_a=f_a$, $y_a=g_a$ for the early comparison columns, and keep their original shared weights only in rows $i<d(a)$. The removed weights count toward private coverage of the comparison columns to preserve their singletons. If a common action is represented as a separate early comparison column, that column keeps its incoming weights. Its greedy copy can use $F_i$ as private weight because all its incoming resources were already covered at its step and it had no outgoing share. For the tail, set $W=f(D)$, $G=\sum_{o\in D}g_o$, and let $\ell_i$ be the weight shared between early row $i$ and $D$. Thus $L=f(D)-f(D\mid S_M)$, and $L\le\alpha W$ by the comparison columns' curvature budget.

Write $a_i=\Delta_{s_i}h(S_{i-1})$ and set $b_i=\min_{1\le k\le i}a_k$ for early steps. Since $s_i$ was feasible at each earlier step and its $f$-marginal can only decrease, $F_i\le b_i$. The row budget of the coverage reduction gives the first constraint of (C1), and the per-action budget gives the second. For any early comparison action through its new cutoff, its reduced coverage marginal plus $y_a$ can only decrease over time. At any eligible step $k$ it is bounded by the original greedy gain $a_k$, and it was also eligible at every earlier step. Hence at step $k$ its reduced price is bounded by $b_k$. This proves the remaining price constraints.

Greedy's value is at least $\sum_i b_i+\mathcal T_\alpha(W,L,G)$ by the final-label bound. The denominator is positive because all original singletons are initially feasible and a positive optimum with $r>0$ forces at least one positive singleton. The numerator bounds $r h(O)$, since the coverage reduction preserved $f(O)$ and $r g(O)\le\sum_{o\in O}g_o$. This proves the guarantee in (C3).

### 3.4. Realizing every feasible point with the same number of labels

Fix a feasible point of (C1). For an integer $n$, take $n$ copies of each early element and give label $j<N$ capacity $nm_j$. Keep the indicated greedy or comparison labels. Divide every early comparison singleton by $n$. For each $w_{ia}$, give every pair of a copy of greedy action $i$ and a copy of $a$ its own shared resource of weight $w_{ia}/n^2$. The total singleton of each greedy copy in group $i$ is $b_i/n+(M-i+1)/n^2$, with private weight filling out its singleton. The early comparison columns also fill out their coverage singletons with private weight.

Put $K_n=n^3$ independent tail comparison elements and $d_n=K_n+nM$ independent competing elements on label $N$, of capacity $d_n$. Each designated tail comparison action has coverage singleton $W/K_n$ and complementarity weight $G/K_n$. Allocate $\ell_i/(nK_n)$ to each pair of a greedy copy in group $i$ and a tail comparison action. All greedy actions have complementarity weight zero. Given the comparison weights $v_o=y_a/n$ or $G/K_n$, and zero weight for all other actions, set

$$
g_v(X)=\frac{\sum_{o\in X}v_o-\beta\max_{o\in X}v_o}{r},
\qquad
\max\varnothing=0 .
$$

For current maximum $b$, adding an action of weight $v$ contributes $[v-\beta(v-b)_+]/r$. This is nondecreasing in $b$ and belongs to $[v,v/r]$. Along the chosen greedy path the current maximum is zero, so all comparison $g_v$-marginals are their singleton weights.

At the start of early group $i$, every feasible early comparison action satisfies the price constraint in (C1) divided by $n$. Within the group its price can only fall or it can become ineligible. In group $i$, the remaining greedy copies have strictly higher gain than the later groups and the early comparison actions. For sufficiently large $n$, the tail actions' singletons are $O(1/K_n)$ and fall below the smallest early private bonus. Thus greedy fills labels $1,\ldots,N-1$ in order, one group at a time. Copies within a group are symmetric.

Set the initial tail price and the floor to

$$
p_0=\frac{W-L+G}{K_n},
\qquad
p_{\min}=\frac{qW+G}{K_n}.
$$

For $0\le j<d_n$ define $p_{j+1}=\max\{p_{\min},(1-\alpha/K_n)p_j\}$. The competing action for step $j+1$ shares a different resource of weight $p_j-p_{j+1}$ with each of the $K_n$ tail comparison actions. Give it enough private weight to make its singleton $p_j+K_n^{-2}$. Its total shared weight is at most $\alpha p_j$. The tail comparison action's total shared weight is at most $\alpha W/K_n$, since $L/K_n+p_0-p_{d_n}\le\alpha W/K_n$. Give it private coverage to make up the rest of its stated singleton. The same curvature budgets for the early actions follow from (C1). With all early comparison actions blocked, greedy chooses the competing actions in decreasing price order for the last label. Any tie within this competing list occurs at the floor, where its members have zero shared weight. Each step strictly beats the available tail comparison actions. The formula $p_j=\max\{p_{\min},(1-\alpha/K_n)^j p_0\}$ and $d_n/K_n\to1$ show by a Riemann sum that the total tail gain converges to (C2).

All the comparison actions together are feasible, with $nM+K_n$ of them using label $N$, and they cover disjoint resources. Their $r h$ value tends to the numerator of (C3) because $\beta\max v_o\to0$. The total greedy gain tends to its denominator, since both the early and tail private bonuses have vanishing total weight.

The weights so far give curvature at most $\alpha,\beta$. To attain both actual curvatures, add two new elements, each with one distinguished action on the same existing label. Each action has private coverage $q$ and shares a single coverage resource of weight $\alpha$ with the other. Assign each a modular $g$-value $1$ and give their conjunction the additional $g$-value $\beta/r$. This is a separate summand in each component. Scale the added functions by a positive factor so that every marginal of the added actions is below $\min\{n^{-2},K_n^{-2}\}$. Their two actions can coexist in a legal background because curvature is measured on the full domain. With one present, the other's $f$-marginal is $q$ times its singleton and its $g$-marginal is $1/r$ times its singleton. Scaling preserves these ratios and keeps the specified greedy choices and the feasible comparison. Weighted coverage is a monotone submodular function on action sets, and its restriction to legal assignments is $N$-submodular since the join only deletes conflicts from the union. The resulting components meet all assumptions. The true optimum is at least the constructed comparison value, which proves tightness of (C3).

### 3.5. Recovering the two-label formula

When $N=2$, write $m=M$, $H_t=\sum_{i\le t}b_i$, $L_t=\sum_{i\le t}\ell_i$, $H=H_m$, $F=\sum_a x_a$, and $Y=\sum_a y_a$. Use $G=0$. For $t<m$, let $X_t$ be the sum of comparison coverage marginals, frozen just before the cutoff for $D_1,\ldots,D_t$, and evaluated just before step $t+1$ for all other columns. The price and resource constraints give

$$
X_t+Y\le H_t+(2m-t)b_{t+1},
\qquad
F-X_t=\sum_{i\le t,a}w_{ia}\le\min\{\alpha F,\alpha H_t-L_t\}.
$$

The quantity $\alpha H_t-L_t$ is nondecreasing. With $k_0=\min\{F,H-L/\alpha\}$ and $C_0=F+Y$, this gives

$$
C_0\le H_t+(2m-t)b_{t+1}+\alpha\min\{H_t,k_0\}.
\tag{C4}
$$

If $H=0$, (C1) forces $F=Y=L=0$ and a positive denominator gives value $r/c_\alpha<2$. Assume $H>0$ and define

$$
w(\theta)=(1-\theta/2)^\alpha,\qquad
I(\theta)=\int_0^\theta w(x)\,dx,\qquad
Q(\theta)=(1-\theta)w(\theta),\qquad
J(\theta)=I(\theta)+Q(\theta).
$$

The function $I/J$ strictly increases from $0$ to $1$ on $[0,1]$. Choose $\theta$ by $I(\theta)/J(\theta)=k_0/H$ and set $\Lambda=H/J(\theta)$. To bound $C_0$, compare (C4) with the scalar differential equation

$$
\frac{dy}{ds}= C_0-y-\alpha\min\{y,k_0\},
\qquad
y(0)=0,
\qquad
s=-\log(1-t/(2m)).
$$

The solution is nondecreasing. Over a time interval of length $v$, its derivative is at most $e^{-v}$ times the derivative at the start, since the right-hand side has slopes $-1-\alpha$ and $-1$ as a function of $y$. On a grid step with $u=2m-t$, the time increment is $-\log(1-1/u)$, so the growth is at most the initial derivative divided by $u$. The map $y\mapsto y+[C_0-y-\alpha\min\{y,k_0\}]/u$ is nondecreasing for $u\ge2$. Iterating (C4) gives $H\ge y(\log 2)$.

For $C_0=2\Lambda$, the solution in coordinate $x=t/m$ is $\Lambda I(x)$ up to $x=\theta$, then continues linearly with slope $\Lambda w(\theta)$. Its last value is $\Lambda J(\theta)=H$. At a common value of the two solutions, the one with larger $C_0$ has strictly larger derivative. This gives a strict comparison of their endpoints and implies $C_0\le2\Lambda$. Since $F\ge k_0=\Lambda I(\theta)$ and $L\le\alpha(H-k_0)$,

$$
rF+Y\le\Lambda[2-\beta I(\theta)],
\qquad
L\le\alpha\Lambda Q(\theta).
$$

Writing $z=W/\Lambda$ gives the following upper bound on the supremum in (C3).

$$
R_2\le
\max_{\substack{0\le\theta\le1\\z\ge0}}
\frac{2-\beta I(\theta)+rz}
{J(\theta)+\displaystyle\int_0^1\max\{qz,(z-\alpha Q(\theta))e^{-\alpha u}\}\,du}.
\tag{C5}
$$

The fraction equals $2$ at $\theta=z=0$. Since $q<e^{-\alpha}$ and $Q$ is bounded, the exponential term eventually dominates for large $z$ uniformly in $\theta,u$. The fraction tends uniformly to $r/c_\alpha<2$, so the maximum exists. For $0\le z\le Q(\theta)$ the integral is $qz$ and the fraction is linear fractional in $z$. Thus it suffices to reach $z=0$ and $z\ge Q(\theta)$.

Fix such a pair $(\theta,z)$. Choose integers $1\le p<m$ with $p/m\to\theta$. Write $v_1=1$, $v_{i+1}=v_i(1-\alpha/(2m-i))$ for $1\le i\le p$, and set $b_i=v_i$ for $i\le p$, $b_i=v_{p+1}$ thereafter. For $i\le p$, give weight $\alpha v_i/(2m-i)$ to each shared entry with $D_j$ for $j>i$ or any of the $m$ columns $C_{1,k}$. For every column set $x_a=\sum_i w_{ia}/\alpha$ and $y_a=1-x_a$. These are nonnegative since $\sum_{i=1}^{m-1}(2m-i)^{-1}<1$. At each eligible step the price is exactly $b_i$, by the recurrence. If $z=0$, set $W=L=0$. If $z>0$, set

$$
Q_m=\frac{(m-p)v_{p+1}}{m},\qquad
\ell_i=
\begin{cases}
0,&i\le p,\\
\alpha v_{p+1},&i>p ,
\end{cases}
\qquad W=m\max\{z,Q_m\}.
$$

These choices satisfy (C1). Summing logarithms of the recurrence gives $v_i=(1-(i-1)/(2m))^\alpha+O(1/m)$ uniformly for $1\le i\le p+1$. Thus $\sum_{i=1}^p v_i/m\to I(\theta)$ and $Q_m\to Q(\theta)$. The total early comparison coverage is $\sum_{i=1}^p v_i$, since each of the first $p$ rows spends $\alpha v_i$ on its comparison columns. Dividing the numerator and denominator of (C3) by $m$ and taking the limit gives the indicated fraction in (C5). The reverse inequality follows, so (C5) is an equality and $\Gamma_2=r/R_2$ recovers the two-label ratio in this curvature range.

## 4. The rate of convergence as the number of labels grows

Fix $0\le\beta<\alpha<1$ and put

$$
q=1-\alpha,\qquad r=1-\beta,\qquad b=\alpha-\beta,\qquad
B=2+b,\qquad \lambda=2/q,\qquad \rho=q/2.
$$

Let

$$
C_0=\max\{1+q^{-1},b^{-1}\},\qquad
C=\max\left\{\frac{2(1+\alpha)}{\alpha}\sqrt{C_0},b^{-1}\right\},
\qquad
\gamma=\left(1+\frac{C+1}{\sqrt{\lambda}-1}\right)^{-2}.
$$

For every feasible comparison $O$ and every greedy output $S$ with $N$ labels, regardless of tie-breaking,

$$
B h(S)-r h(O)\ \ge\ \gamma\lambda^{-(N-1)}h(S).
\tag{4.1}
$$

Consequently $\Gamma_N(\alpha,\beta)\ge r/(B-\gamma\lambda^{-(N-1)})>r/B$ for each fixed $N\ge2$. The construction below gives

$$
\Gamma_N(\alpha,\beta)
\ \le\ \frac{r}{B-b\rho^{N-2}/\sum_{k=0}^{N-2}\rho^k}
\qquad (N\ge3).
$$

Together these inequalities give $\Gamma_N(\alpha,\beta)-r/B=\Theta_{\alpha,\beta}(\rho^N)$ as $N\to\infty$ for each fixed pair of curvatures in this range.

### 4.1. Coverage and exchange accounting

Pad with zero elements if needed so that the specified greedy trajectory fills every label. Let $s_i$ be the action selected at step $i$, $S_i$ the prefix through that step, and $S_0=\varnothing$. Write

$$
F_i=\Delta_{s_i}f(S_{i-1}),\qquad
G_i=\Delta_{s_i}g(S_{i-1}),\qquad
a_i=F_i+G_i,\qquad H=\sum_i a_i=h(S).
$$

Apply the preceding paired-coverage reduction to $f$, keeping $g$. It preserves $f(O)$, each greedy gain, and the validity of the chosen trajectory. In the resulting coverage function, each shared resource has exactly two holders, a greedy action $s_i\notin O$ and a comparison action $o\in O$ on a different element. Write $w_{io}\ge0$ for their shared weight, with zero for absent pairs. The row budget is $\sum_{o\in O}w_{io}\le\alpha F_i$. Different comparison actions cover disjoint resources.

In the general exchange, maintain a feasible assignment containing $S_{i-1}$, starting from $O$. If it already contains $s_i$, retain that action. Otherwise delete a conflicting action on the same element if present. If the chosen label is still full, delete an action on that label outside the prefix. Then insert $s_i$. The label has room in the prefix, which ensures such a deletion is possible. Charge each comparison action once, on first deletion or when retained. The final exchange assignment is $S$ because $S$ fills every capacity. At most two actions are charged at any step and each is individually feasible just before that step. For $o\in O$, let $\tau(o)$ be its charge step and set $u_o=\Delta_o h(S_{\tau(o)-1})$. Write

$$
\begin{aligned}
e_i&=2a_i-\sum_{\tau(o)=i}u_o\ge0,\\
X&=\sum_{o\in O}\Delta_o f(S_{\tau(o)-1}),\\
Y&=\sum_{o\in O}\Delta_o g(S_{\tau(o)-1}),\qquad
Y_0=\sum_{o\in O}g(o),
\end{aligned}
$$

where $g(o)=g(\{o\})$, and likewise $f(o)=f(\{o\})$.

Define the unused weight at step $i$ by

$$
E_i=\alpha F_i-\sum_{\tau(o)>i}w_{io}.
$$

The row budget implies $E_i\ge\sum_{\tau(o)\le i}w_{io}\ge0$. Each $f$-charge is its singleton value less the shared weight covered before its charge step. The comparison singletons sum to $f(O)$. Hence $\sum_i E_i=X+\alpha f(S)-f(O)$. The curvature inequalities give $qf(O)\le X$ and $r g(O)\le Y_0\le Y$. Expanding $D=BH-rh(O)$ yields

$$
\begin{aligned}
D&=\sum_i e_i+b\sum_i G_i
   +\frac b\alpha\sum_i E_i+\frac\beta\alpha[X-q f(O)]
   +Y-rg(O)\\
 &\ge \sum_i e_i+b\sum_i G_i+\frac b\alpha\sum_i E_i+(Y-Y_0).
\end{aligned}
\tag{4.2}
$$

Split the trajectory at the steps when labels first fill, including each such step in the phase it ends. There are $N$ phases. Use $i\in j$ to mean that step $i$ belongs to phase $j$. Write $m_j$ for the number of steps and $H_j=\sum_{i\in j}a_i$ for the gain in phase $j$. In phase $N$ only one label has room. Any same-element action in the exchange assignment must use that label, in which case it is $s_i$ and is retained. In the other case there is at most one capacity deletion. Thus $e_i\ge a_i$ in this phase and $H_N\le D$.

### 4.2. Variation of greedy gains within a phase

In phase $j$, let $p_j=\min_{i\in j}a_i$, choose a step $t_*$ with gain $p_j$, and define

$$
\mathcal V_j=\sum_{i\in j}(a_i-p_j).
$$

Consider a step $i<t_*$ in this phase. If there is at most one charge, then $a_i-p_j\le e_i$. If there are two charges, let $o_i$ be the action removed to free capacity. The other charge is at most $a_i$, so $u_{o_i}\ge a_i-e_i$. The label of $o_i$ still has capacity before every step of this phase. There are two cases.

- If its element remains unassigned before $t_*$, then $o_i$ is a candidate at $t_*$. Its $g$-marginal has not decreased since step $i$, and its $f$-marginal has fallen by $\sum_{i\le k<t_*}w_{k,o_i}$. Thus $a_i-p_j\le e_i+\sum_{i\le k<t_*}w_{k,o_i}$. These weights occur at or after the charge of $o_i$. Each pair $(k,o_i)$ is counted at most once, and the weights counted from row $k$ sum to at most $E_k$.
- If that element is assigned at an earlier step $k<t_*$, then $i<k$ and $o_i$ is still a candidate just before that step. By curvature and the increasing $g$-marginal, $a_k\ge q u_{o_i}$. The comparison action $o_i$ has already been removed, so there is no same-element charge at step $k$ and $e_k\ge a_k$. Hence $a_i-p_j\le e_i+e_k/q$. The comparison elements are distinct, so the second term charges each such $k$ at most once.

For $i>t_*$, the future greedy action $s_i$ is feasible already at $t_*$. Its $f$-marginal at selection is at most its earlier $f$-marginal, which is at most $p_j$. Consequently $a_i-p_j\le G_i$. Adding the bounds and applying (4.2) gives

$$
\mathcal V_j\le
(1+q^{-1})\sum_{i\in j} e_i+\sum_{i\in j}E_i+\sum_{i\in j}G_i
\le C_0 D.
\tag{4.3}
$$

### 4.3. Shared weight generated and spent within a phase

Let $I_j$ be the total shared weight from rows $i$ in phase $j$ to comparison actions with $\tau(o)$ in the same phase and $\tau(o)>i$. Also define

$$
V_j=\sum_{\tau(o)\in j}
       [\Delta_o g(S_{\tau(o)-1})-g(o)]\ge0,
\qquad \sum_j V_j=Y-Y_0.
$$

If $H_j=0$ then $I_j=0$ by the row budgets. For $H_j>0$ and $\mathcal V_j>0$, put $k=\lceil m_j\sqrt{\mathcal V_j/H_j}\rceil$. There is a step $t_0$ among the first $k$ with $a_{t_0}-p_j\le\mathcal V_j/k$, by averaging. If $\mathcal V_j=0$, take $k=1$ and the first step. The shared weight in the phase from rows before $t_0$ is bounded by $\alpha[(k-1)H_j/m_j+\mathcal V_j]$, because each step has gain $p_j$ plus its contribution to $\mathcal V_j$, $p_j\le H_j/m_j$, and every shared row has budget at most $\alpha a_i$.

Each comparison action charged in this phase at step $\tau(o)\ge t_0$ is also feasible at $t_0$. Since its $h$-marginal there is at most $a_{t_0}$ and its $g$-marginal is at least $g(o)$, its additional $f$-loss before being charged is bounded by

$$
\begin{aligned}
\Delta_o f(S_{t_0-1})-\Delta_o f(S_{\tau(o)-1})
 &\le (a_{t_0}-p_j)+(a_{\tau(o)}-u_o)\\
 &\quad +[\Delta_o g(S_{\tau(o)-1})-g(o)],
\end{aligned}
$$

using $a_{\tau(o)}\ge p_j$. At most $2m_j$ comparison actions are charged in the phase, and the sum of the terms $a_{\tau(o)}-u_o$ is at most $\sum_{i\in j}e_i$. Combining these estimates for rows before and from $t_0$ gives

$$
\begin{aligned}
I_j
 &\le \alpha[(k-1)H_j/m_j+\mathcal V_j]
        +2m_j\mathcal V_j/k+\sum_{i\in j}e_i+V_j\\
 &\le 2(1+\alpha)\sqrt{\mathcal V_j H_j}+\sum_{i\in j}e_i+V_j .
\end{aligned}
\tag{4.4}
$$

For the second inequality, use $\mathcal V_j\le H_j$, $(k-1)H_j/m_j\le\sqrt{\mathcal V_j H_j}$, and $m_j\mathcal V_j/k\le\sqrt{\mathcal V_j H_j}$. The last two bounds also hold when $\mathcal V_j=0$.

### 4.4. Transfer of shared weight across phases

Let $\mathcal B_j$ be the total available shared weight at the end of phase $j$, counting resources already covered by a greedy action but held by comparison actions yet to be charged. Let $K_j$ be the part of this weight covered in earlier phases whose holders are charged in phase $j$. Let $L_j$ be the weight newly covered in phase $j$ whose holders are charged later. Then

$$
\mathcal B_0=\mathcal B_N=0,\qquad
\mathcal B_j=\mathcal B_{j-1}+L_j-K_j,\qquad
\mathcal B_j\ge L_j .
$$

Set $E_j'=\sum_{i\in j}(E_i+\alpha G_i)$. The row identities give $I_j+L_j=\alpha H_j-E_j'$. The quantity $K_j+I_j$ is the $f$-loss already incurred by the phase's comparison actions at their charge steps. By curvature the loss for each such $o$ is at most $\alpha/q$ times its charged $f$-marginal. The sum of the charged $f$-marginals is at most $2H_j$ by the exchange. Consequently

$$
\mathcal B_{j-1}-\mathcal B_j
=K_j+I_j-\alpha H_j+E_j'
\le\alpha(\lambda-1)H_j+E_j'.
$$

Writing $T_j=\sum_{p\ge j}H_p$, with $T_{N+1}=0$, sum over phases greater than $j$ to obtain

$$
\mathcal B_j\le\alpha(\lambda-1)T_{j+1}+\sum_{p>j}E_p'.
$$

Since $\mathcal B_j\ge L_j=\alpha H_j-E_j'-I_j$, combine this with (4.3) and (4.4). The total of $\sum_{p\ge j} E_p' +\sum_{i\in j}e_i+V_j$ is at most $\alpha D/b$ by (4.2), using $b\le\alpha$. Also $H_j\le T_j$. Adding $T_{j+1}$ to both sides of the resulting bound on $H_j$ gives

$$
T_j\le \lambda T_{j+1}
 +\frac{2(1+\alpha)}{\alpha}\sqrt{C_0DT_j}+\frac{D}{b}
\le\lambda T_{j+1}+C\sqrt{DT_j}+CD.
\tag{4.5}
$$

When $D=0$, (4.5) and $T_{N+1}=0$ imply $H=0$. For $D>0$, put $x_j=\sqrt{T_j/D}$. Then $x_j^2-Cx_j-C-\lambda x_{j+1}^2\le0$. Substituting $x=\sqrt{\lambda}x_{j+1}+C+1$ into the quadratic on the left gives $(C+2)\sqrt{\lambda}x_{j+1}+1>0$. The quadratic has a unique positive root, so $x_j\le\sqrt{\lambda}x_{j+1}+C+1$. The last-phase bound gives $x_N\le1$. Iteration and the geometric sum give

$$
\sqrt{\frac H D}=x_1\le
\lambda^{(N-1)/2}+(C+1)\sum_{k=0}^{N-2}\lambda^{k/2}
\le\lambda^{(N-1)/2}\left(1+\frac{C+1}{\sqrt{\lambda}-1}\right).
$$

Squaring proves (4.1).

### 4.5. A matching construction with halving capacities

Fix $N\ge3$ and put $L=N-1$. For an integer $m\ge2$, use $m_i=2^{L-i}m$ pairs of distinct elements $(u_{i,k},v_{i,k})$ in layer $i$, with $1\le i\le L$ and $1\le k\le m_i$. Label $i\le L$ has capacity $m_i$, and label $N$ has capacity $\sum_{i=1}^L m_i$. Use three distinguished actions per pair,

$$
s_{i,k}=(u_{i,k},i),\qquad
d_{i,k}=(u_{i,k},N),\qquad
z_{i,k}=(v_{i,k},i).
$$

All other actions have zero weight. Set $A_i=q^{\,i-1}$, and choose $\varepsilon>0$. For $i<L$, give each $s_{i,k}$ private coverage weight $qA_i+\varepsilon$ and a distinct resource of weight $\alpha A_i/m_i$ shared with each of the $2m_{i+1}=m_i$ actions $d_{i+1,k'},z_{i+1,k'}$. Give each such next-layer action additional private weight $qA_i$. Its coverage singleton is then $A_i$, of which $\alpha A_i$ is shared. Each $s_{L,k}$ has private weight $A_L+\varepsilon$. The first-layer actions $d_{1,k},z_{1,k}$ have no coverage weight.

Let $f(X)$ be the total weight of resources covered by the actions in $X$. A coverage function is monotone and submodular on action subsets, and its restriction to legal assignments is monotone and orthant-submodular.

Assign complementarity weight $\omega_o=1$ to $d_{1,k},z_{1,k}$ and zero to all other actions. For a legal assignment $X$, take

$$
g(X)=\frac{\sum_{o\in X}\omega_o-\beta\max_{o\in X}\omega_o}{r},
\qquad \max\varnothing=0.
$$

Its marginal for weight $\omega$ on a background with maximum $M$ is $[\omega-\beta(\omega-M)_+]/r$, where $x_+=\max(x,0)$. This is nondecreasing in $M$ and lies between $\omega$ and $\omega/r$. Two compatible first-layer unit-weight actions attain the two endpoints for the same action, so the actual $g$-curvature is $\beta$. Every coverage action has at most an $\alpha$ fraction of its singleton shared. For a layer-2 comparison action all its shared resources are covered by the compatible assignment of layer-1 greedy actions. Its marginal drops by exactly that fraction, so the actual $f$-curvature is $\alpha$.

In layer $i$, a feasible $s_{i,k}$ has marginal $A_i+\varepsilon$. Each layer-$i$ comparison candidate has marginal $A_i$, from its complementarity singleton when $i=1$ and from its private coverage after the previous layer is selected when $i>1$. Later comparison candidates have singleton at most $A_i$, and later greedy actions have marginal below $A_i+\varepsilon$. Earlier $d$-actions are blocked by element conflicts, and earlier $z$-actions by full labels. Thus greedy fills layers in order and selects every $s_{i,k}$, independently of the order of ties within a layer. Only zero-gain actions are available on label $N$ after these selections.

The comparison assignment $O'$ of all $d_{i,k},z_{i,k}$ fits every capacity. Its coverage resources are disjoint across the actions. Put $c_i=m_i A_i$ and $V=h(O')$. Since $c_{i+1}=\rho c_i$, the values satisfy

$$
\begin{aligned}
H&=\sum_{i=1}^L c_i+\varepsilon\sum_{i=1}^L m_i,\\
rV&=2c_1-\beta+r\sum_{i=1}^{L-1}c_i
   =B\sum_{i=1}^L c_i-bc_L-\beta .
\end{aligned}
$$

The last identity follows from $B-r=2(1-\rho)$ and $(1-\rho)\sum_{i=1}^{L-1}c_i=c_1-c_L$. Since $V\le h(O^*)$ for an optimum $O^*$, letting $m\to\infty$ and $\varepsilon\downarrow0$ gives the stated upper bound. Its denominator differs from $B$ by $b\rho^{N-2}/\sum_{i=0}^{N-2}\rho^i=O_{\alpha,\beta}(\rho^N)$. The denominator in the ratio bound from (4.1) differs from $B$ by $\gamma\rho^{N-1}$. Using $r/(B-\delta)-r/B=r\delta/[B(B-\delta)]$ gives the claimed matching order for $\Gamma_N-r/B$.

## 5. Strict label hierarchy and the limiting constant

Fix $0\le\beta<\alpha<1$, and write $q=1-\alpha$, $r=1-\beta$, $b=\alpha-\beta$, $B=2+b$, and $c_\alpha=(1-e^{-\alpha})/\alpha$. The sharp stage variational formula gives $\Gamma_N=r/R_N$. The matching-order bounds give $d_N=B-R_N>0$ and $d_N=\Theta_{\alpha,\beta}((q/2)^N)$. For each $N\ge2$,

$$
R_{N+1}\ge R_N+
\frac{R_N-r/c_\alpha}{q+R_N-r/c_\alpha}(B-R_N)>R_N,
\qquad
\Gamma_{N+1}<\Gamma_N.
$$

There is also a constant $K_{\alpha,\beta}\in(0,\infty)$ such that

$$
\Gamma_N=\frac rB+K_{\alpha,\beta}(q/2)^N(1+o(1)).
$$

Use the notation of the stage variational formula. There are $M$ early steps in $N-1$ consecutive stages. In stage $j$ there are $m_j$ steps, with the last at $t_j$. Each step $i$ has a comparison action $D_i$ with deadline $i$, and each stage has $m_j$ comparison actions $C_{j,s}$ with deadline $t_j$. A comparison action can be considered up to and including its deadline. An admissible array has nonnegative entries and $b_1\ge\cdots\ge b_M$. With $w_{i,a}=0$ for $i\ge d(a)$ and $L=\sum_i l_i$, its constraints are

$$
\begin{aligned}
\sum_a w_{i,a}+l_i&\le\alpha b_i, &
\sum_i w_{i,a}&\le\alpha x_a,\\
x_a+y_a-\sum_{i<k}w_{i,a}&\le b_k &&(1\le k\le d(a)),\\
L&\le\alpha W.
\end{aligned}
\tag{5.1}
$$

Put $S=\sum_i b_i$, $X=\sum_a x_a$, and $Y=\sum_a y_a$. The quotient whose supremum is $R_N$ is

$$
\frac{rX+Y+rW+G}{S+\mathcal T(W,L,G)},\qquad
\mathcal T(W,L,G)=\int_0^1\max\{qW+G,(W-L+G)e^{-\alpha u}\}\,du.
$$

### Positive complementarity mass near the supremum

The supremum with $G=0$ is at least $2$. Set all $b_i=y_a=1$ and all remaining variables to zero, and use the two comparison actions per early step in the count. Also, $c_\alpha=\int_0^1 e^{-\alpha u}\,du>1/2$ since $e^{-\alpha u}\ge1-\alpha u$ and $\alpha<1$. Adding $G$ increases the numerator by $G$ and the denominator by at least $c_\alpha G$. Consequently the supremum at $G=0$, multiplied by the increase in the denominator, is at least the increase in the numerator. The same bound holds when $S+\mathcal T(W,L,0)=0$, since then $W=0$ and (5.1) forces $X=Y=0$. We may use $G=0$ throughout.

For each $a$, reduce $x_a$ to $\sum_i w_{i,a}/\alpha$ and add the difference to $y_a$. The sum $x_a+y_a$ stays fixed, the column constraint of (5.1) becomes equality, and the numerator increases by $\beta$ times the transferred amount. A sequence approaching $R_N$ can thus be chosen with all these equalities. Summing the row constraints gives $X\le S-L/\alpha$. Write $T=\mathcal T(W,L,0)$, $H=S+T>0$, and $\mathcal R=(rX+Y+rW)/H$. Since $T\ge c_\alpha(W-L)$, we get

$$
r(X+W)\le r(S+W-L)\le r(S+T/c_\alpha)\le (r/c_\alpha)H,
\qquad
Y/H\ge\mathcal R-r/c_\alpha.
\tag{5.2}
$$

Here $c_\alpha\le1$ and $R_N\ge2>r/c_\alpha$, so $Y>0$ for every array sufficiently close to the supremum.

### Replicating an admissible array

Let $k$ be a positive integer. Replace step $i$ by the $k$ consecutive copies $(i,p)$, in order of $p=1,\ldots,k$. Replace each comparison action $a$ by $a^{(v)}$, $v=1,\ldots,k$. Give $D_i^{(v)}$ deadline $(i,v)$, and give every copy of $C_{j,s}$ deadline $(t_j,k)$. The resulting array has stage lengths $km_j$. Each copied step has $b_i/k$ and $l_i/k$. Each copied comparison action has $x_a/k$ and $y_a/k$. Set

$$
w_{(i,p),a^{(v)}}=w_{i,a}/k^2.
$$

Every nonzero weight precedes every deadline of its recipient's copies, since its original step precedes the original deadline. Row and column sums scale by $1/k$. At an eligible step $(i,p)$ for $a^{(v)}$, all earlier blocks have already contributed their weights. The copied action's current value is therefore at most

$$
\frac{x_a+y_a-\sum_{h<i}w_{h,a}}{k}\le \frac{b_i}{k}.
$$

The copies of earlier steps within block $i$ can only decrease this value. Thus all constraints hold, and the totals $S,X,Y,W,L$ and $\mathcal R$ stay fixed. Choose $k$ with $b_1/k\le Y$. The initial comparison bound in (5.1) gives $x_a+y_a\le b_1$ before replication. Every copied comparison action now has $x+y\le Y$, and every copied step price is at most $Y$. In what follows $x,y$ denote the copied entries.

### Adding one label

Insert a new first stage of one step, with price $A=Y/q$ and zero tail loss. Its two comparison actions, one on the same element and one in the same label, each have $x=0$ and $y=A$. Both have deadline at the new step. Shift all old step indices and deadlines by one and use the corresponding $N-1$ old early labels and one final label. For each old comparison action replace $(x,y)$ by $(x+y/q,0)$. Add a weight $\alpha y/q$ from the new step to this action.

The new row sums to $\alpha Y/q=\alpha A$, and each affected column's budget rises by exactly its added weight. At the new first step, the old actions have singletons $x+y/q\le (x+y)/q\le A$, and the new comparison actions have singletons $A$. The old step prices are at most $Y\le A$. At every old eligible step, the new weight has already been subtracted from the old action's singleton. The identity $x+y/q-\alpha y/q=x+y$ restores each previous eligibility inequality. The tail variables are unchanged. This constructs an admissible array for $N+1$ labels.

The numerator gains $(r/q-1)Y+2A=BA$, and the denominator gains $A$. For $\mathcal R>r/c_\alpha$, (5.2) gives $A/H\ge (\mathcal R-r/c_\alpha)/q>0$. Since $\mathcal R\le R_N<B$, the new quotient satisfies

$$
\frac{\mathcal R H+BA}{H+A}
=\mathcal R+\frac{A}{H+A}(B-\mathcal R)
\ge \mathcal R+\frac{\mathcal R-r/c_\alpha}{q+\mathcal R-r/c_\alpha}(B-\mathcal R).
$$

Taking $\mathcal R\to R_N$ proves the assertion, even when the supremum over stage lengths is approached only in the limit. The tightness direction of the stage variational formula realizes the new array by finite instances with the prescribed actual curvatures and exactly $N+1$ labels.

### Convergence of the scaled deficit

For any array with $G=0$, the tail cost satisfies $T/H\le B-\mathcal R$. To see this, use the finite instances that realize the array in the limit. In one such instance, let $S_{\rm gre}$ be the greedy output and $O'$ the designated feasible comparison assignment. Write $H'=h(S_{\rm gre})$, $U'=f(S_{\rm gre})$, and $T'$ for the greedy gain after only the last label has capacity left. Maintain a feasible exchange assignment that starts at $O'$ and contains the current greedy prefix. If the new greedy action is already in the exchange assignment, retain it and record it as a comparison action. Otherwise remove the old action on the new greedy element if present, remove one more action in the target label if needed for capacity, and insert the greedy action. Record each removed action of $O'$ at this step. The prefix fills all label capacities at the end, so the exchange assignment ends at $S_{\rm gre}$ and every action of $O'$ is recorded exactly once.

Let $X_{\rm ex},Y_{\rm ex}$ be the sums of the $f$ and $g$ marginals of all recorded actions, measured at their respective greedy prefixes before the step. Every recorded action is individually feasible at that prefix. Before the tail there are at most two records per step. In the tail, every exchange action outside the greedy prefix belongs to the last label, since the prefix already fills the other labels. If the exchange assignment contains an action on the current greedy element, it is the same action and can be retained. In the other case a capacity conflict accounts for at most one record. Thus greedy comparisons give $X_{\rm ex}+Y_{\rm ex}\le 2H'-T'$.

Each removal in the exchange assignment costs at most the action's recorded $f$ marginal by diminishing returns. Each insertion earns at least $q$ times its greedy $f$ marginal by the full-domain curvature bound. A retained action can be removed and immediately reinserted for this accounting. Summing over the exchange from $O'$ to $S_{\rm gre}$ gives $f(O')\le X_{\rm ex}+\alpha U'$. Each recorded $f$ marginal is at least $q$ times its singleton, so $q f(O')\le X_{\rm ex}$. Each recorded $g$ marginal is at least its singleton, and summing upper curvature bounds for the additions of $O'$ gives $r g(O')\le Y_{\rm ex}$. The weights $b/\alpha$ and $\beta/\alpha$ are nonnegative and sum to one. Consequently,

$$
\begin{aligned}
r f(O')
&=\frac b\alpha f(O')+\frac\beta\alpha q f(O')
\le X_{\rm ex}+bU',\\
r h(O')
&\le X_{\rm ex}+Y_{\rm ex}+bU'
\le BH'-T'.
\end{aligned}
$$

The matching construction gives $H'\to H$, $T'\to T$, and $rh(O')\to\mathcal R H$. This proves the tail bound. After saturating the early column budgets as above, we have $X+W\le H+(c_\alpha^{-1}-1)T$. If $C=1+r(c_\alpha^{-1}-1)$, the tail bound now yields

$$
\frac YH
\ge \mathcal R-r-r(c_\alpha^{-1}-1)(B-\mathcal R)
=2-q-C(B-\mathcal R).
$$

For large $N$, $2-q-Cd_N>0$. In the added stage construction, $A/H=Y/(qH)$. Applying the stronger estimate and letting $\mathcal R\to R_N$ gives

$$
d_{N+1}\le\frac{q\,d_N}{2-Cd_N}
=\frac{(q/2)d_N}{1-Cd_N/2}.
$$

Set $u_N=d_N/(q/2)^N$ and take $N_0$ large enough that $0<Cd_N/2<1$ for $N\ge N_0$. Then

$$
u_N\prod_{j=N_0}^{N-1}(1-Cd_j/2)
$$

is nonincreasing. The geometric upper bound on $d_j$ gives $\sum_j d_j<\infty$. The product converges to a positive limit, since $-\log(1-x)\le2x$ for $0\le x\le1/2$. The matching lower bound on $d_N$ gives a uniform positive lower bound on $u_N$. The displayed sequence therefore has a positive finite limit, as does $u_N$. If $\ell_{\alpha,\beta}=\lim_N u_N$, then

$$
\Gamma_N-\frac rB=\frac{r d_N}{B R_N},
\qquad
K_{\alpha,\beta}=\frac{r\,\ell_{\alpha,\beta}}{B^2}\in(0,\infty).
$$

For $0\le\alpha\le\beta<1$ and for $\alpha=1$, $0\le\beta<1$, the two-label examples already approach the universal bounds $r/2$ and $r/(3-\beta)$, respectively. Extra labels can have positive capacities and zero-valued actions. The decisive greedy comparisons and the designated comparison value are preserved. Once every feasible marginal is zero, the diminishing $f$ marginals stay zero and the $g$ singleton and its upper curvature bound are both zero for every still feasible action. Thus the limiting ratios remain the same for every $N\ge2$ in these curvature regimes.

## 6. A finite-stage variational formula

Suppose $0\le\beta<\alpha<1$. Write $K=N-1$ for the number of stages before the last label is the only one with room. In each stage $j=1,\ldots,K$, choose $\theta_j\in[0,1]$ and a scale $\lambda_j\ge0$. Define

$$
w(x)=(1-x/2)^\alpha,\qquad
I(\theta)=\int_0^\theta w(x)\,dx,\qquad
Q(\theta)=(1-\theta)w(\theta),\qquad
J(\theta)=I(\theta)+Q(\theta).
$$

Use $I_j,Q_j,J_j$ for these functions at $\theta_j$. For $i<j$, let $F_{ij}\ge0$ be the shared coverage supplied by stage $i$ to the comparison actions whose last feasible step is in stage $j$. Let $l_i\ge0$ be the shared coverage supplied by stage $i$ to the final comparison actions, whose total coverage value is $W\ge0$. Set $L=\sum_i l_i$. The constraints are

$$
\begin{aligned}
\sum_{j>i}F_{ij}+l_i &\le \alpha\lambda_i Q_i
&& (1\le i\le K),\\
\sum_{i<j}F_{ij} &\le \frac{\alpha}{q}\lambda_j(2-I_j)
&& (1\le j\le K),\\
L &\le \alpha W .
\end{aligned}
\tag{F1}
$$

**Theorem.** The exact ratio is $\Gamma_N=r/R_N$, where

$$
R_N=
\max\frac{\displaystyle
 \sum_{j=1}^K \lambda_j(2-\beta I_j)
 +(1-\beta/\alpha)\sum_{i<j}F_{ij}+rW
}{
\displaystyle
 \sum_{j=1}^K \lambda_jJ_j+
 \int_0^1\max\{qW,(W-L)e^{-\alpha x}\}\,dx
}.
\tag{F2}
$$

The maximum ranges over (F1) and the parameters above with a positive denominator. The weights $\lambda_j,F_{ij},l_i,W$ scale together, so we may set the denominator to one. The normalized set is compact. Indeed, $J_j\ge w(\theta_j)\ge2^{-\alpha}$, the integral is at least $qW$, and (F1) bounds all shared weights using the $\lambda_j$. The objective is continuous. There are $O(N^2)$ variables. For fixed $\theta_j$, maximizing the numerator under the constraint that the denominator is at most one is a convex optimization problem. This formulation has the same optimum by homogeneity.

### The upper bound on the comparison coefficient

Start from the stepwise representation (C1)–(C3) with $G=0$. Fix stage $j$ and write $m=m_j$. The stage has $2m$ comparison actions whose last feasible step falls in it. One comparison action uses the same element as each greedy action, and $m$ independent comparison actions become infeasible when the stage label fills. These counts include the zero-weight actions in (C1). For a comparison action $o$ in this stage, let $u_o$ be the total shared coverage it receives from earlier stages and $d_o$ the shared coverage it receives in this stage before its last feasible step. Put $v_o=x_o+y_o-u_o$, its price at the start of the stage, and define

$$
V=\sum_o v_o,\qquad D=\sum_o d_o,\qquad
H_t=\sum_{a=1}^t b'_a,\qquad H=H_m,
$$

where $b'_a$ is the greedy price at step $a$ of this stage. For $0\le t<m$, record the price of each of the first $t$ same-element comparison actions at its own last feasible step. Its recorded price is at most the corresponding greedy price. The remaining $2m-t$ actions each have price at most $b'_{t+1}$ before step $t+1$. The total decrease from the initial prices to the recorded prices is at most $D$ by the definition of $D$, and at most $\alpha H_t$ by the row budgets of the first $t$ steps. It follows that

$$
V\le H_t+(2m-t)b'_{t+1}+\min\{\alpha H_t,D\},
\qquad 0\le t<m.
\tag{F3}
$$

The row budgets also give $0\le D\le\alpha H$. When $H=0$, (F3) gives $V=0$, and we set $\lambda_j=0$. Otherwise, put $k=D/\alpha$. Choose the unique $\theta\in[0,1]$ with

$$
\frac{k}{H}=\frac{I(\theta)}{J(\theta)},\qquad
\lambda=\frac{H}{J(\theta)} .
$$

The ratio $I/J$ is continuous and strictly increasing from zero to one since $I$ strictly increases and $Q$ strictly decreases. In particular, $k=\lambda I(\theta)$.

To see that $V\le2\lambda$, consider the scalar flow

$$
\frac{dy}{ds}=\phi_V(y),\qquad
\phi_V(y)=V-y-\alpha\min\{y,k\},\qquad y(0)=0 .
$$

Here $V\ge0$ since $u_o+d_o\le\alpha x_o$. The solution is nondecreasing. At the end of any interval of length $v$, its derivative is at most $e^{-v}$ times the derivative at the start. In fact, the slopes of $\phi_V$ are $-1-\alpha$ and $-1$, so wherever the derivative of $\phi_V(y(s))$ exists it is at most $-\phi_V(y(s))$. Compare this flow with (F3) on the grid $s_t=-\log(1-t/(2m))$. For $u=2m-t$, a grid step has $1-e^{-(s_{t+1}-s_t)}=1/u$. By integrating the derivative bound, the flow adds at most $\phi_V(y(s_t))/u$ on this step. The map $z\mapsto z+\phi_V(z)/u$ is nondecreasing since $u\ge2$. Equation (F3) gives $H_{t+1}\ge H_t+\phi_V(H_t)/u$. Induction yields $H_t\ge y(s_t)$.

For $V=2\lambda$, in the coordinate $x=2(1-e^{-s})$, the solution is

$$
y=\begin{cases}
\lambda I(x), &0\le x\le\theta,\\
\lambda[I(\theta)+(x-\theta)w(\theta)], &\theta\le x\le1 .
\end{cases}
$$

This follows from $2-(1+\alpha)I(x)=(2-x)w(x)$ and $k=\lambda I(\theta)$. The endpoint is $\lambda J(\theta)=H$. The endpoint strictly increases with $V$. For two values $V_2>V_1$, a first crossing is excluded by the positive derivative difference at equal heights, and the difference of the solutions then has derivative at least $V_2-V_1-(1+\alpha)(y_2-y_1)$. Thus $H\ge y(s_m)$ implies $V\le2\lambda$. Set $\theta_j=\theta$ and $\lambda_j=\lambda$.

The column bound $u_o+d_o\le\alpha x_o$ now gives

$$
v_o\ge(q u_o+d_o)/\alpha,\qquad
r x_o+y_o\le v_o+(1-\beta/\alpha)u_o-\beta d_o/\alpha .
$$

Sum over the stage and use $D=\alpha\lambda_j I_j$. Its total incoming shared weight is at most $\alpha\lambda_j(2-I_j)/q$, and its comparison contribution is at most $\lambda_j(2-\beta I_j)+(1-\beta/\alpha)\sum_o u_o$. Its outgoing shared weight is at most $\alpha H-D=\alpha\lambda_jQ_j$. These conclusions also hold when $H=0$, since the column bound then forces every $u_o=0$. Recording each transfer between stages as $F_{ij}$ and each transfer to the final comparison actions as $l_i$ gives (F1). The denominator in (C3) remains exactly the denominator in (F2). The numerator can only increase under the stage bounds, so the maximum in (F2) is an upper bound on $R_N$ in (C3).

### Matching finite instances

Fix feasible parameters with positive denominator. First multiply every shared weight $F_{ij},l_i$ by $1-\varepsilon$ for $0<\varepsilon<1$. The row and column inequalities with positive transferred weight then have strict slack. By continuity, we may move all $\theta_j$ into $(0,1)$ and all $\lambda_j$ into $(0,\infty)$ by sufficiently small amounts while keeping that slack. Rows and columns of zero transferred weight are feasible because their new right-hand sides are positive. The tail inequality $L\le\alpha W$ is preserved with $W$ fixed. These perturbations can tend to zero, so it suffices to construct an approaching family for the resulting parameters.

For an integer $n$ tending to infinity, give stage label $j$ capacity $m_j=n^j$. Create $m_j$ greedy elements with designated label-$j$ actions. Each also has a comparison action on the last label. Create $m_j$ further elements with comparison actions on label $j$. Fix integers $1\le p_j<m_j$ with $p_j/m_j\to\theta_j$. Inside this stage, start at $a_1=\lambda_j/m_j$, and for $1\le t\le p_j$ let greedy action $t$ share weight $\alpha a_t/(2m_j-t)$ with each of the $2m_j-t$ comparison actions whose last feasible step is after step $t$. These include all the independent comparison actions and the same-element comparison actions of later steps. Thus

$$
a_{t+1}=a_t\left(1-\frac{\alpha}{2m_j-t}\right).
$$

For steps after $p_j$, the greedy price stays at $a_{p_j+1}$ and there is no additional sharing with this stage's comparison actions. If $d_o$ is the shared weight for one comparison action within the stage, give that action private coverage so its coverage singleton is $d_o/\alpha$. Its initial complementary weight is $\nu_o^0=a_1-d_o/\alpha\ge0$. Indeed, $d_o/\alpha\le a_1\sum_{t=1}^{m_j-1}(2m_j-t)^{-1}<a_1$. After allocating the transfers below, use private coverage to make each greedy singleton equal to its price.

Taking logarithms in the product gives $a_t/a_1=w((t-1)/m_j)+O(m_j^{-1})$ uniformly for $t\le p_j+1$. The logarithmic error per factor is $O(m_j^{-2})$, and the sum of the first-order terms is a Riemann sum for $\log w$. Hence the greedy value in stage $j$ tends to $\lambda_j J_j$. The total within-stage shared weight tends to $\alpha\lambda_j I_j$, the available shared weight after step $p_j$ tends to $\alpha\lambda_jQ_j$, and

$$
\sum_{o\text{ in stage }j}\nu_o^0
=2\lambda_j-\alpha^{-1}\sum_{o\text{ in stage }j}d_o
\longrightarrow\lambda_j(2-I_j).
$$

For stage $j$, let $U_j=\sum_{i<j}F_{ij}$. Allocate each $F_{ij}$ across its destination comparison actions in proportion to their $\nu_o^0$, so action $o$ receives total $u_o=U_j\nu_o^0/\sum_{o'}\nu_{o'}^0$. Strict slack in the incoming budget ensures $q u_o/\alpha\le\nu_o^0$ for all sufficiently large $n$. Give this action additional shared coverage $u_o$ and private coverage $q u_o/\alpha$, reducing its complementary weight to $\nu_o=\nu_o^0-q u_o/\alpha$. Its total coverage singleton is now $(d_o+u_o)/\alpha$. Once all earlier stages finish, the shared weight $u_o$ is covered, so its starting price in stage $j$ is again $a_1$. Its contribution to $r f(O)+\sum_{o\in O}\nu_o$ increases by $(1-\beta/\alpha)u_o$.

Distribute each transfer $F_{ij}$ uniformly among the $m_i-p_i$ source greedy actions after step $p_i$, using the destination proportions just described. Use the same source actions to provide the shared weight $l_i$ to the final comparison actions. Every shared resource belongs to a single greedy action and a single comparison action. The slack in the outgoing budgets ensures for sufficiently large $n$ that each source action uses at most $\alpha$ times its coverage singleton as shared resources. The comparison actions satisfy the same bound by their singleton definition. Before any earlier sharing is covered, a comparison action in stage $j$ has price $a_1+u_o\le a_1/q$.

For the last label, take $\ell=n^{K+2}$ comparison elements with coverage singleton $W/\ell$ and divide the incoming weight $l_i$ equally among them. Let the last label have capacity $d=\ell+\sum_{j=1}^K m_j$. Create $d$ additional elements with competing actions on that label. Set

$$
p_0=(W-L)/\ell,\qquad
p_{t+1}=\max\{qW/\ell,(1-\alpha/\ell)p_t\},
\qquad 0\le t<d .
$$

Competing action $t+1$ shares a distinct resource of weight $p_t-p_{t+1}$ with each final comparison action. Give it private coverage so its singleton is $p_t+\ell^{-2}$. Its shared total is at most $\alpha p_t$. The last comparison actions have total shared weight $W/\ell-p_d\le\alpha W/\ell$ each, so their private coverage is $p_d$. This also defines a valid construction when $W=0$, with $p_t=0$ and singleton $\ell^{-2}$ for each competing action.

Let $f$ be the resulting weighted coverage function and define

$$
g(X)=\frac{\sum_{o\in X}\nu_o-\beta\max_{o\in X}\nu_o}{r},
\qquad \max\varnothing=0 .
$$

Only the early comparison actions have the weights $\nu_o$ above. All other weights and all undesignated coverage are zero. Each shared fraction is at most $\alpha$, so $f$ satisfies the required curvature bound. It is monotone $N$-submodular as a monotone coverage function on action subsets restricted to legal assignments. The marginal of a weight $\nu$ in a background of maximum weight $b$ is $[\nu-\beta(\nu-b)_+]/r$, which is nondecreasing in $b$ and belongs to $[\nu,\nu/r]$. Thus $g$ is monotone and orthant-supermodular with curvature at most $\beta$.

The prescribed greedy path first fills the stage labels in order. Before step $t$ in stage $j$, every still feasible comparison action from this stage has price $a_t$ for $t\le p_j$ and $a_{p_j+1}$ afterward. The coverage allocated locally from each previous step was the same for every comparison action still feasible at the current step, and the $g$ marginal remains its singleton weight since no previous greedy action has positive weight in $g$. The designated greedy action has this same price, and the later greedy actions of the stage have weakly smaller prices. Earlier stages' comparison actions are infeasible by an element conflict or their label capacity. Later stages' actions have singleton at most $\lambda_{j'}/(q m_{j'})$ for $j'>j$, which is $o(1/m_j)$ because $m_j=n^j$. The smallest greedy price of stage $j$ is bounded below by a positive constant times $1/m_j$ by the product estimate. The final-label comparison and competing actions have singleton $O(1/\ell)$, so they are also smaller. These bounds hold simultaneously for all stages when $n$ is large.

Only actions on the last label remain when all $K$ early stages have finished. The same-element comparison actions from those stages are now infeasible, and the final comparison actions have price $p_t$ after the first $t$ competing actions. Competing action $t+1$ has marginal $p_t+\ell^{-2}$ and is a maximum since the $p_t$ are nonincreasing and the competing actions share no resources with one another. Thus the prescribed path is a sequence of weak maxima. Strict choices can be enforced throughout this path. With $M_n=\sum_j m_j+d$ steps, give the action prescribed at step $t$ the additional private weight $(M_n-t+1)/M_n^3$. The total added weight tends to zero. At step $t$ each still feasible competing action either has a smaller bonus because it is prescribed later or has no bonus.

To attain the actual curvatures, add two independent elements, with one designated action per element on the same existing label. For their coverage, give each action private weight $q$ and the pair a shared resource of weight $\alpha$. In $g$ give each action singleton one, with additional value $\beta/r$ when both are chosen. Scale this independent pair so that the largest $h$ marginal from either action is less than $M_n^{-3}$. The witness actions then lose to every prescribed greedy choice. Against the background containing the other witness action, their marginal ratios are $q$ for $f$ and $r$ for $g$. The curvature definition includes this background regardless of capacity, so both actual curvatures are exact.

In the prescribed comparison assignment all comparison actions can be chosen. The last label has room for all the early same-element comparison actions and the $\ell$ final ones. Their coverage resources are mutually disjoint. Its $r h$ value tends to the numerator in (F2), since the maximum complementary weight is $O(1/n)$, each local baseline contribution tends to $\lambda_j(2-\beta I_j)$, and the transfers add $(1-\beta/\alpha)\sum_{i<j}F_{ij}$. The normalized form of the recurrence is

$$
\ell p_t=\max\{qW,(W-L)(1-\alpha/\ell)^t\}.
$$

As $d/\ell\to1$, Riemann summation gives the integral in (F2) as the limit of $\sum_{t<d}p_t$. Both sets of private bonuses tend to zero in total. Therefore greedy tends to the denominator in (F2). The actual optimum is at least the value of the prescribed comparison assignment. This proves the reverse inequality in (F2), with the original $N$ labels, exact curvatures, and strict greedy choices.

### The two-label reduction

For $N=2$ there are no $F_{ij}$. The integral decreases weakly with $L$, so one can set $L=\alpha\min\{\lambda_1Q_1,W\}$. If $\lambda_1=0$, the ratio in (F2) is $r/c_\alpha<2$, where $c_\alpha=(1-e^{-\alpha})/\alpha>1/2$. A value of $2$ is feasible using $\theta_1=0$, $\lambda_1>0$ and $W=0$. We may therefore set $z=W/\lambda_1$. If $z\le Q_1$, the integral equals $qW$ and $(z-\alpha Q_1)e^{-\alpha x}\le qz$ for $0\le x\le1$. If $z\ge Q_1$, the integral is $\lambda_1\int_0^1\max\{qz,(z-\alpha Q_1)e^{-\alpha x}\}\,dx$. In both cases (F2) reduces to

$$
R_2=\max_{\theta\in[0,1],\,z\ge0}
\frac{2-\beta I(\theta)+rz}
{J(\theta)+\int_0^1\max\{qz,(z-\alpha Q(\theta))e^{-\alpha x}\}\,dx}.
$$

## 7. A scalar recursion for the exact coefficient

Assume $0\le\beta<\alpha<1$ and write $b=\alpha-\beta$, $B=2+b$, and $\mu=b/\alpha$. Keep $q=1-\alpha$, $r=1-\beta$ and the functions $I,Q,J$ from Section 6. A trial coefficient $R$ lies in $[2,B]$. Subtract $R$ times the denominator of (F2) from its numerator and call the result the trial surplus. A feasible point with positive trial surplus exists exactly when $R<R_N$.

### 7.1. Tail price

Let $c_\alpha=(1-e^{-\alpha})/\alpha>1/2$. Given up to $u\ge0$ units of available incoming coverage, the tail has maximum surplus $p_0(R)u$, where

$$
p_0(R)=
\begin{cases}
0,&r/R\le q,\\[2pt]
R(1-q/s)/\alpha,&r/R>q.
\end{cases}
\tag{7.1}
$$

In the second case $s$ is the unique solution in $(q,qe^\alpha)$ of

$$
q+\frac{1-q/s-q\log(s/q)}{\alpha}=\frac rR.
\tag{7.2}
$$

Indeed, the tail uses some actual amount $L\in[0,u]$ and chooses $W\ge L/\alpha$. If $r/R\le q$, the cost $\mathcal T_\alpha(W,L,0)$ is at least $qW$ and the empty tail attains zero surplus. If $L=0$, its cost is $c_\alpha W$ and $r-Rc_\alpha<0$. Now suppose $r/R>q$ and $L>0$. Set $s=1-L/W\in[q,1)$ and let

$$
\Phi(s)=\int_0^1\max\{q,se^{-\alpha x}\}\,dx.
$$

The tail surplus is $W[r-R\Phi(s)]$. Its derivative in $W$ at fixed $L$ is $r-R\Psi(s)$, where $\Psi(s)=\Phi(s)+(1-s)\Phi'(s)$. On $[q,qe^\alpha]$, the two integrand branches meet at $x=\log(s/q)/\alpha$, so

$$
\Phi(s)=q+\frac{s-q-q\log(s/q)}{\alpha},\qquad
\Psi(s)=q+\frac{1-q/s-q\log(s/q)}{\alpha}.
$$

The interval has upper endpoint less than 1 because $\log q+\alpha<0$. Here $\Psi'(s)=q(1-s)/(\alpha s^2)>0$, and the endpoint values are $q$ and $c_\alpha$. For $s\ge qe^\alpha$, $\Phi(s)=c_\alpha s$ and $\Psi(s)=c_\alpha$. Since $r/R<c_\alpha$, the unique maximizer for $L>0$ has $W=L/(1-s)$ with $s$ from (7.2). Its surplus is $RL\Phi'(s)=p_0(R)L$. This price is positive, so the optimum uses $L=u$. Formula (7.1) is continuous at $r/R=q$ since $s\downarrow q$ there.

### 7.2. Backward elimination and the sign test

For an ordinary stage define its surplus per unit scale, maximum outgoing coverage per unit scale, and maximum incoming coverage per unit scale, respectively, by

$$
U_R(\theta)=2-\beta I(\theta)-RJ(\theta),\qquad
A(\theta)=\alpha Q(\theta),\qquad
C(\theta)=\frac{\alpha}{q}\bigl(2-I(\theta)\bigr).
$$

The function $C$ is strictly positive because $0\le I\le1$. Each unit actually sent into an ordinary stage contributes $\mu$ to the numerator of (F2). Starting from (7.1), make $N-2$ updates using

$$
\begin{aligned}
p_{j+1}(R)
 &=\max\left\{\,p_j(R),\
 \mu+\max_{0\le\theta\le1}\frac{U_R(\theta)+p_j(R)A(\theta)}{C(\theta)}\right\},\\
\Delta_N(R)&=\max_{0\le\theta\le1}
\bigl\{U_R(\theta)+p_{N-2}(R)A(\theta)\bigr\}.
\end{aligned}
\tag{7.3}
$$

Then $R_N$ is the unique zero of $\Delta_N$ on $[2,B]$, and $\Gamma_N=r/R_N$.

To justify the updates, consider a suffix consisting of $j$ ordinary stages and the tail. Give it a coverage budget $u$ from earlier stages. The flows in (F1) can send this budget to any stage in the suffix, with unused coverage allowed. At the start, the suffix is just the tail, whose optimum is $p_0u$. Inductively, assume the suffix has maximum surplus $p_j u$ for every $u\ge0$, attained also when $u=0$. Add one ordinary stage immediately before it. Allocate $z\in[0,u]$ to this stage, with $z\le\lambda C(\theta)$, and leave the rest available to the suffix. The stage produces at most $\lambda A(\theta)$ for later stages. Because $p_j\ge0$, providing the entire available budget $u-z+\lambda A(\theta)$ to the suffix gives the best possible surplus for fixed $\theta,\lambda,z$. The suffix can use any part of that budget. Its chosen incoming amounts can be split between the two sources in any proportions consistent with their budgets, since (F1) allows an edge from every earlier stage to every later stage. The full surplus for these choices is

$$
p_j u+(\mu-p_j)z+\lambda\bigl[U_R(\theta)+p_jA(\theta)\bigr].
\tag{7.4}
$$

If any bracket is positive, set $u=z=0$ and take a positive stage scale. This gives positive surplus with no external input and, by zeroing any earlier stages, proves $R<R_N$. Increasing the scale makes the unnormalized surplus arbitrarily large, so the price interpretation applies only up to this first failed sign test. If all brackets are nonpositive, the smallest allowed scale $\lambda=z/C(\theta)$ maximizes (7.4) for fixed $z,\theta$. Optimizing $\theta$ and then the affine expression in $z$ gives an optimum at $z=0$ or $z=u$. These choices correspond to sending the budget directly into the suffix or passing it through the new stage with its incoming budget saturated. They realize (7.3) and give zero maximum surplus at $u=0$, as required for the next induction.

For the full instance the first stage receives no external input. If no failed test occurs before it, positivity of the last test is exactly the condition for positive trial surplus. One may also run all the formal updates after a failed test to evaluate (7.3). The sequence of formal prices is nondecreasing in $j$, and $A(\theta)\ge0$, so every later maximum bracket is at least the first positive one. Thus $\Delta_N(R)>0$ exactly for $R<R_N$.

The function $\Delta_N$ is continuous since the tail price is continuous and all $\theta$-maxima use the compact interval $[0,1]$. The tail price is nonincreasing in $R$ because it maximizes the surplus at unit input over a feasible set independent of $R$. For trial values $R'>R$, (7.3) and $J(\theta)>0$ give $p_j(R')\le p_j(R)$ by induction. Consequently

$$
\Delta_N(R')\le
\Delta_N(R)-(R'-R)\min_{0\le\theta\le1}J(\theta).
$$

This is strict decrease. A single nonzero stage with no coverage flows and a small positive angle gives a coefficient greater than 2, since $\bigl[(2-\beta I)/J\bigr]'_{\theta=0}=\alpha-\beta>0$. The universal exchange bound gives $R_N\le B$. The sign characterization and continuity now give $\Delta_N(R_N)=0$, with negative sign above the root, so bisection on $[2,B]$ determines $R_N$.

### 7.3. Evaluating the angle optimizations

Set $k_j=R-\alpha p_j$ and $M_R=\beta+R$. For a trial angle write

$$
\begin{aligned}
h_R(k)&=2-\min_{0\le\theta\le1}
\{M_R I(\theta)+kQ(\theta)\},\\
d_R(k)&=\min_{0\le\theta\le1}
\frac{M_R I(\theta)+kQ(\theta)-2}{2-I(\theta)}.
\end{aligned}
\tag{7.5}
$$

The current maximum bracket is $h_R(k_j)$ and its maximum after division by $C(\theta)$ is $-q\,d_R(k_j)/\alpha$. Hence the update in (7.3) becomes

$$
k_{j+1}=\min\{k_j,\ R-b+q\,d_R(k_j)\}.
\tag{7.6}
$$

For each accepted test, $h_R(k_j)\le0$ gives $k_j\ge2$ by taking $\theta=0$. The same angle gives $d_R(k)\le(k-2)/2$, so whenever $k\ge2$,

$$
R-b+q\,d_R(k)-k\le R-B-(1-q/2)(k-2)\le0.
$$

Thus a version that checks $h_R(k_j)$ at every step can simply use $k_{j+1}=R-b+q\,d_R(k_j)$ after each accepted test. This simplified update can also run through every stage to compute the final sign. While $k_j\ge2$, the sequence is nonincreasing. If $k_j<2$, the bound $k_{j+1}\le 2+q(k_j-2)/2<2$ keeps all remaining tests positive. Since $h_R(k)$ is nonincreasing in $k$ and $h_R(k)\ge2-k$, a positive test remains positive up to the final stage in either case. All $k$ values used are positive. The initial value is $R$ or $Rq/s>0$, and for $k\ge0$ the fraction in $d_R(k)$ is at least $-1$, giving $R-b+q\,d_R(k)\ge R-r>0$.

The angle optimizations in (7.5) therefore use $k>0$. Put $w(\theta)=(1-\theta/2)^\alpha$ and $\eta(\theta)=\alpha(1-\theta)/(2-\theta)$. Then $I'=w$ and $Q'=-(1+\eta)w$. Dividing the derivative of $M_R I+kQ$ by $w>0$ gives $M_R-k(1+\eta)$, a strictly increasing function of $\theta$. Write $g=M_R/k-1$. The minimum is at $\theta=0$ if $g\ge\alpha/2$, at $\theta=1$ if $g\le0$, and at $\theta=(\alpha-2g)/(\alpha-g)$ otherwise.

For the quotient in $d_R(k)$, the derivative has the sign of $-E_{R,k}(\theta)$, where

$$
E_{R,k}(\theta)=k\bigl[(2-I(\theta))(1+\eta(\theta))-Q(\theta)\bigr]-2(M_R-1).
$$

In fact, the derivative is $-w(\theta)E_{R,k}(\theta)/(2-I(\theta))^2$. The identity $Q'=-(1+\eta)w$ gives

$$
E'_{R,k}(\theta)=k(2-I(\theta))\eta'(\theta)<0.
$$

Use $\theta=0$ if $E_{R,k}(0)\le0$ and $\theta=1$ if $E_{R,k}(1)\ge0$. Otherwise solve the unique monotone equation $E_{R,k}(\theta)=0$ on $(0,1)$. Each trial requires at most $N-2$ such angle solves, one direct angle evaluation for the final test, and the tail calculation (7.1)–(7.2).

### 7.4. Maximizers and the two-label case

At the root choose a first-stage angle attaining $\Delta_N(R_N)=0$ and any positive first-stage scale. The optimizing decisions in (7.4) then recover maximizing parameters for (F1)–(F2). Whenever coverage enters an ordinary stage, take its scale equal to the input divided by $C(\theta)$ and choose the angle giving the second term of the update. For an accepted trial (7.6) shows that the second term of the price update is at least the first. Thus a maximizing choice can send the outgoing coverage to the immediately following stage and saturate its incoming bound. If no outgoing coverage is available, zero later scales are allowed. When $p_0>0$ the tail uses all the coverage sent to it and $W=L/(1-s)$. When $p_0=0$ one may leave the last outgoing budget unused and take $L=W=0$. By the matching construction in Section 6, these maximizing parameters give instances using exactly $N$ labels that approach $r/R_N$.

For $N=2$ no ordinary stage is eliminated. The condition $\Delta_2(R)=0$ is

$$
\min_{0\le\theta\le1}
\bigl\{(\beta+R)I(\theta)+(R-\alpha p_0(R))Q(\theta)\bigr\}=2.
$$

This is the two-label scalar equation. In (F2) itself, with only one ordinary scale $\lambda>0$, the best tail loss at fixed $W$ is $L=\alpha\min\{W,\lambda Q(\theta)\}$ because increasing $L$ can only lower the tail cost. Writing $z=W/\lambda$ then gives the two-label denominator
$J(\theta)+\int_0^1\max\{qz,(z-\alpha Q(\theta))e^{-\alpha x}\}\,dx$
and numerator $2-\beta I(\theta)+rz$. The same expression holds for $z\le Q(\theta)$ because the integral then equals $qz$. Setting $\lambda=0$ permits only a tail with $L=0$, whose coefficient is $r/c_\alpha<2$ when $W>0$.

### 7.5 When a positive tail is necessary

Let $R_N^0$ be the maximum in (F2) subject to $W=L=0$. It is the root of the same recursion (7.3) with $p_0$ fixed at zero. The two roots satisfy

$$
R_N^0=R_N \quad\Longleftrightarrow\quad r/q\le R_N,\qquad
R_N^0<R_N \quad\Longleftrightarrow\quad r/q>R_N.
\tag{7.7}
$$

When $r/q\le R_N$, including equality, (7.1) already gives $p_0(R_N)=0$, so the restricted root is $R_N$. The matching family can have tail gain exactly zero in every finite instance. In the construction of Section 6, set $W=L=0$, give the final label capacity $\sum_j m_j$, and omit the final-label comparison and competing elements introduced for the positive tail. Keep the early comparison actions on the final label. Use strictly decreasing private bonuses only along the early greedy path, and put both small exact-curvature witness actions on the first label. They are too small to be selected before that label fills and are then infeasible. After the early stages, every remaining feasible action has zero marginal, so every tail tie rule gives zero further gain. The comparison assignment still fits its capacities.

Now take $r/q>R_N$ and work at $R=R_N$, where (7.1) gives $p_0(R)>0$. Write $V_p(\theta)=U_R(\theta)+pA(\theta)$, $M_R=\beta+R$, and $k=R-\alpha p$. Suppose first that $N>2$. The strict hierarchy gives $R_N>R_2$, and in the two-label formula the choice $\theta=1,W=0$ gives $R_2\ge 2/I(1)-\beta$. Hence $2-M_R I(1)<0$. For every $p\ge0$, the derivative of the intermediate quotient $V_p/C$ at $\theta=1$ has the sign of

$$
k(2-I(1))-2(M_R-1)\le 2-M_R I(1)<0.
$$

The inequality uses $k\le M_R$. Every maximizing angle is therefore less than $1$ and has $Q>0$. For $p'<p$ the maximum of $V_{p'}/C$ is strictly smaller than that of $V_p/C$, by comparing at any maximizing angle for $p'$. Both branches of the update in (7.3) are thus strictly increasing in $p$. Replacing $p_0(R_N)$ with zero strictly decreases the price in every subsequent update. The final test also strictly decreases. At a maximizing angle less than $1$ for the smaller price, the positive $Q$ gives a strict comparison with the larger price. At angle $1$ the value is already $2-M_R I(1)<0$, while the unrestricted final test is zero.

For $N=2$ the final test follows $p_0$ directly. Choose a maximizing angle for the zero price. An angle less than $1$ gives a strict increase at positive price. If the angle is $1$, its value does not depend on $p$, while the derivative of $V_p$ there is $-w(1)(\beta+\alpha p)<0$ for $p>0$. Angles slightly below $1$ then have strictly larger value. In both cases the restricted final test at $R_N$ is negative, proving $R_N^0<R_N$. Since $R_N^0\le R_N$, (7.7) also gives $r/q>R_N$ if and only if $r/q>R_N^0$.

For an original greedy trajectory, let $H$ be the gain through the step at which just one label is still open, and let $T$ be the remaining gain. Use zero elements to complete the trajectory if needed. In the extraction of (C3), discard the transfers to the tail and set $W=L=G=0$. The early comparison contribution is then bounded by $R_N^0\sum_i b_i\le R_N^0 H$. For the recorded tail comparison actions, (C2) gives $T\ge qW+G$, so $rW+G\le (r/q)T$. Thus for the actual optimum $O$,

$$
r h(O)\le R_N^0 H+(r/q)T.
$$

In particular, if $r/q>R_N$, every sequence approaching the worst ratio satisfies

$$
\liminf\frac{T}{H+T}\ge
\frac{R_N-R_N^0}{r/q-R_N^0}>0.
\tag{7.8}
$$

If $r/q<R_N$, the same inequality with $R_N^0=R_N$ implies $T/(H+T)\to0$ in every such sequence. At $r/q=R_N$, the family with identically zero tail still attains the infimum in the limit.

Since $R_N$ strictly increases to $B$ from below, every finite $N\ge2$ requires a positive tail fraction exactly when

$$
r/q\ge B \quad\Longleftrightarrow\quad \alpha(1+\alpha-\beta)\ge1.
$$

When $r/q<B$, zero-tail families suffice for all sufficiently large $N$. For $\beta=0$, the cutoff for requiring a positive tail at every finite $N$ is $\alpha=(\sqrt5-1)/2$. For example, $(\alpha,\beta)=(3/5,0)$ has $r/q=5/2$. The two-label zero-tail optimum is at $\theta=1$, with $R_2^0=(8/5)/(1-2^{-8/5})<5/2$ because $25^5<2^8\cdot9^5$. For three labels, the choice $\theta_1=\theta_2=0$, $(\lambda_1,\lambda_2)=(1,1/5)$, $F_{12}=3/5$, and $W=L=0$ gives $R_3^0\ge5/2$. Thus the two-label infimum needs positive tail gain, while three labels already admit a matching family with zero tail gain.

## 8. A product for the leading asymptotic constant

Fix $0\le\beta<\alpha<1$ and put $\rho=q/2$. Use the scalar recursion in Section 7, so $k_0(R)=R-\alpha p_0(R)$ and
$h_{R_N}(k_{N-2}(R_N))=0$ at the exact coefficient. Define

$$
u_0=k_0(B)-2,\qquad
\phi(x)=q\,d_B(2+x),\qquad
u_{j+1}=\phi(u_j)\quad(j\ge0).
$$

Then $u_j>0$ for all $j$. The leading constant in Section 5 is given by the convergent product

$$
\mathcal L_{\alpha,\beta}
=u_0\prod_{j=0}^{\infty}\frac{\phi(u_j)}{\rho u_j},
\qquad
K_{\alpha,\beta}
=\frac{r(1-\rho)}{B^2\rho^2}\,\mathcal L_{\alpha,\beta}.
\tag{8.1}
$$

Both quantities are strictly positive. Truncating the product at the first $m$ factors incurs relative error $O_{\alpha,\beta}(\rho^m)$. The approximation of the finite-label ratio has the expansion

$$
\Gamma_N-\frac rB
=K_{\alpha,\beta}\rho^N
\bigl[1+O_{\alpha,\beta}(N\rho^N)\bigr].
\tag{8.2}
$$

### 8.1. The recursion at the universal coefficient

The strict two-label gap in Section 4 gives $R_2<B$. By the sign test in Section 7, $h_B(k_0(B))<0$. Since $h_B(k)\ge2-k$ by taking $\theta=0$, this implies $u_0>0$. At $R=B$, we have $M_B=2+\alpha$. The function

$$
(2+\alpha)I(\theta)+2Q(\theta)-2
$$

is zero at $\theta=0$. Its derivative is $\alpha w(\theta)\theta/(2-\theta)$, which is positive for $\theta>0$. For $x>0$, adding $xQ(\theta)$ makes the expression positive at $\theta=0$ as well. Thus $d_B(2+x)>0$. Evaluating the quotient defining $d_B(2+x)$ at $\theta=0$ yields $\phi(x)\le \rho x$. It follows that $0<u_j\le u_0\rho^j$. The simplified update in Section 7 gives $k_j(B)=2+u_j$ at each step, and all its sign tests are strictly negative.

We will use the following estimates for both angle optimizations. For $\varepsilon,x\ge0$, let

$$
F_{\varepsilon,x}(\theta)
=(2+\alpha-\varepsilon)I(\theta)+(2+x)Q(\theta)-2.
$$

At $\theta=0$, the derivative of $F_{\varepsilon,x}$ divided by $w$ is $-\varepsilon-(1+\alpha/2)x$. This normalized derivative grows with slope $(2+x)\alpha/(2-\theta)^2\ge\alpha/2$. For the quotient $F_{\varepsilon,x}/(2-I)$, use the function $E_{B-\varepsilon,2+x}$ from Section 7. Its initial value is $(1+\alpha)x+2\varepsilon$ and its derivative is at most $-\alpha/2$, since $2-I\ge1$. These bounds put both minimizing angles at $O_\alpha(x+\varepsilon)$ as $x+\varepsilon\downarrow0$. Up to either minimizing angle, the corresponding derivative has magnitude $O_\alpha(x+\varepsilon)$, by monotonicity of the normalized derivative or of $E$. Integrating from $\theta=0$ gives

$$
\min_\theta F_{\varepsilon,x}(\theta)
=x+O_\alpha((x+\varepsilon)^2),\qquad
d_{B-\varepsilon}(2+x)
=x/2+O_\alpha((x+\varepsilon)^2).
\tag{8.3}
$$

In particular, $\phi(x)=\rho x+O_\alpha(x^2)$. Each product factor in (8.1) is positive and at most one, and its distance from one is $O_\alpha(u_j)$. Since $\sum_j u_j<\infty$, the product converges to a positive limit. The product through the first $m$ factors equals $u_m/\rho^m$ after multiplication by $u_0$. The sum of the omitted factor deviations is $O_{\alpha,\beta}(\rho^m)$, so

$$
u_m=\mathcal L_{\alpha,\beta}\rho^m
\bigl[1+O_{\alpha,\beta}(\rho^m)\bigr].
\tag{8.4}
$$

### 8.2. Comparing the finite-label root with $B$

The starting value $k_0(R)$ is locally Lipschitz near $B$. In fact, the unit-input tail price has the representation

$$
p_0(R)=
\max\left\{0,\ \sup_{W\ge1/\alpha}
\bigl[rW-R\mathcal T_\alpha(W,1,0)\bigr]\right\}.
$$

This follows by homogeneity in the amount of coverage the tail uses. The tail cost satisfies $\mathcal T_\alpha(W,1,0)\ge c_\alpha(W-1)$. Since $r-Bc_\alpha<0$, the supremum may be restricted to a common bounded $W$ interval for all $R$ sufficiently close to $B$. The objective on this interval is affine in $R$, with uniformly bounded slopes. Taking its maximum together with zero proves the Lipschitz claim.

Write $m=N-2$, $\varepsilon=B-R_N>0$, and $x_j=k_j(R_N)-2$ for $j\le m$. Every sign test along the root recursion is nonpositive because the formal prices $p_j(R_N)$ are nondecreasing in $j$ and the last sign test is zero. It follows that $x_j\ge0$ and that we can use the simplified update

$$
x_{j+1}=-\varepsilon+q\,d_{B-\varepsilon}(2+x_j).
$$

The tail price is nonincreasing in $R$, so $x_0\le u_0$. The function $d_R(k)$ is nondecreasing in both $R$ and $k$, by its definition as a minimum of functions with those monotonicities. Induction gives $x_j\le u_j$. At $\theta=0$ the quotient defining $d_{B-\varepsilon}(2+x_j)$ is $x_j/2$. For $m\ge1$ we therefore have $0\le x_m\le-\varepsilon+\rho u_{m-1}$ and $\varepsilon\le u_0\rho^m$. At the root, $\min_\theta F_{\varepsilon,x_m}(\theta)=0$. Applying (8.3) and absorbing the term $O(x_m^2)$ as $x_m\to0$ yields $x_m=O_{\alpha,\beta}(\varepsilon^2)$.

Set $v_j=(u_j-x_j)/\varepsilon$. The Lipschitz estimate for $k_0$ bounds $v_0$ uniformly as $N\to\infty$. To compare $d_B(2+u_j)$ and $d_{B-\varepsilon}(2+x_j)$, evaluate both objectives at a minimizing angle for the first objective for a lower bound on their difference, and at a minimizing angle for the second objective for an upper bound. At any common angle their objective difference, divided by $\varepsilon$, is

$$
\frac{I(\theta)}{2-I(\theta)}
+v_j\frac{Q(\theta)}{2-I(\theta)}.
\tag{8.5}
$$

Here $0\le I/(2-I)\le1$ and $0\le Q/(2-I)\le1/2$. The latter upper bound follows because $2Q+I$ starts at 2 and has derivative $-w(1+2\eta)<0$. It follows from the recurrence and (8.5) that $0\le v_{j+1}\le1+q+\rho v_j$, so the $v_j$ are bounded independently of $j\le m$ and large $N$. Both minimizing angles in (8.5) are $O_\alpha(u_j+\varepsilon)$ by the preceding angle estimates. Since the two coefficient functions in (8.5) have bounded derivatives and begin at 0 and $1/2$, respectively,

$$
v_{j+1}=1+\rho v_j+O_{\alpha,\beta}(u_j+\varepsilon),
$$

uniformly for $j<m$. Iterating and using $u_j\le u_0\rho^j$ gives

$$
v_m=\frac{1}{1-\rho}
+O_{\alpha,\beta}\!\left(
\rho^m+\sum_{j<m}\rho^{m-1-j}(\rho^j+\varepsilon)\right)
=\frac{1}{1-\rho}+O_{\alpha,\beta}((m+1)\rho^m).
$$

Now $u_m/\varepsilon=v_m+x_m/\varepsilon$ with $x_m/\varepsilon=O_{\alpha,\beta}(\varepsilon)$. Combining this estimate with (8.4) gives

$$
B-R_N=(1-\rho)\mathcal L_{\alpha,\beta}\rho^{N-2}
\bigl[1+O_{\alpha,\beta}(N\rho^N)\bigr].
$$

Using $\Gamma_N-r/B=r(B-R_N)/(BR_N)$ proves (8.2). All estimates in this section hold with the curvature pair fixed.

## 9. The curvature boundary

For $\beta<1$ the general exchange used in Section 4 gives

$$
r h(O)\le [2+(\alpha-\beta)_+]h(S),\qquad t_+=\max(t,0).
$$

Indeed, maintain a feasible hybrid assignment containing the greedy prefix. When inserting a greedy action, remove the same-element conflict and then, if needed, one action from the chosen label to free capacity. If the greedy action is already present, retain it. Write $X,Y$ for the sums of the $f,g$ marginals of the comparison actions at the greedy prefixes where they are removed or retained. Each is individually feasible there, so $X+Y\le2h(S)$. The singleton bounds give $qf(O)\le X$ and $rg(O)\le Y$. Telescoping over hybrid assignments also gives $f(O)\le X+\alpha F_{\rm ins}$, where $F_{\rm ins}$ is the sum of the greedy $f$ marginals over insertion steps. Each deletion loses at most its charged marginal, each insertion gains at least $q$ times its greedy $f$ marginal, and every retained action's greedy marginal is already included in $X$. If $r\le q$, use $rf(O)\le X$. If $r>q$, average the two $f$ inequalities with weights $\beta/\alpha$ and $(\alpha-\beta)/\alpha$, respectively. This yields $rf(O)\le X+(\alpha-\beta)F_{\rm ins}$. The displayed bound follows from $F_{\rm ins}\le h(S)$.

The following two-label constructions extend to any $N\ge2$ by giving other labels positive capacities and defining their actions to leave both components unchanged. Equivalently, evaluate each component on the projection to the first two labels. This preserves the full-domain curvatures. For $\beta<1$ use nonnegative complementarity weights $v_a$ and set

$$
g_v(X)=\frac{\sum_{a\in X}v_a-\beta\max_{a\in X}v_a}{r},\qquad
\max\varnothing=0.
$$

The marginal of an action of weight $v$ lies in $[v,v/r]$ and grows with the maximum weight in the background. A pair of compatible unit-weight actions witnesses actual curvature $\beta$ in the examples below. All resources and weights not specified have value zero.

**$0\le\alpha\le\beta<1$.** Take $n\ge2$ pairs of elements $(u_i,v_i)$ and capacities $(n,n)$ on the first two labels. The actions $(u_i,2),(v_i,1)$ have unit complementarity weight. Add modular gain $1+\varepsilon$ to $(u_i,1)$ in the $g$ component. On an assignment having $t$ elements on these two labels, set $f(0)=0$ and $f(t)=\eta[1+q(t-1)]$ for $t\ge1$, with $\eta,\varepsilon>0$. This monotone concave count function has actual curvature $\alpha$. Greedy first selects all $(u_i,1)$ and then all $(v_i,2)$ because their remaining $f$ marginals are positive. Its value is $f(2n)+n(1+\varepsilon)$. The $2n$ unit-weight actions form a feasible comparison with value $f(2n)+(2n-\beta)/r$. Taking $n\to\infty$ and $\eta,\varepsilon\to0$ gives $r/2$.

**$\alpha=1,\ \beta<1$.** Take $n\ge2$ triples $(u_i,v_i,w_i)$ and capacities $(n,2n)$. The action $(u_i,1)$ covers a unit resource and private weight $\varepsilon>0$. The action $(v_i,2)$ covers just that same unit resource, so its marginal can drop to zero. Give unit complementarity weight to $(u_i,2)$ and $(w_i,1)$. Greedy selects all $(u_i,1)$, after which every remaining gain is zero. The comparison using $(u_i,2),(v_i,2),(w_i,1)$ for all $i$ has value $n+(2n-\beta)/r$. The greedy value $n(1+\varepsilon)$ gives the limiting ratio $r/(3-\beta)$.

**$\beta=1$.** Use two elements $u,v$ and actions $a=(u,1)$, $b=(u,2)$, $c=(v,1)$. Let $g(X)=\varepsilon\mathbf1_{a\in X}+\mathbf1_{\{b,c\}\subseteq X}$ with $\varepsilon>0$. The marginal of $b$ increases from zero to one in the presence of $c$. Give $f$ the values $0,\varepsilon,(2-\alpha)\varepsilon$ on projected sizes $0,1,2$. Its actual curvature is $\alpha$. The first greedy choice is uniquely $a$. It blocks $b$ on the same element, so the final greedy value is at most $(3-\alpha)\varepsilon$. The pair $\{b,c\}$ is feasible for **any** positive capacity vector and gives value at least one. Letting $\varepsilon$ decrease to zero proves $\Gamma_N=0$, including with a prescribed positive capacity vector.
