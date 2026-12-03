# Sharp curvature bounds for greedy K-BP assignment

**English** · [简体中文](k-bp-greedy.zh-CN.md)

For separate capacities, a companion proof determines the exact ratio at each fixed label count $N\ge2$. [Fixed-label theorem and proof](k-bp-fixed-labels.md)

Consider a greedy assignment algorithm with a total capacity or with separate label capacities. Each element can receive at most one label. The objective is the sum of a component with diminishing marginal gains and a component with increasing marginal gains. Let their respective curvatures be $\alpha$ and $\beta$. For $\beta<1$, the sharp worst-case approximation ratio of greedy is

**(1)**

```math
\boxed{\displaystyle
\frac{1-\beta}{p+\max\{\alpha-\beta,0\}}},
\qquad
p=
\begin{cases}
1 & \text{for a total capacity},\\ 2 & \text{for separate label capacities}.
\end{cases}
```

The lower bound holds for every resolution of ties. Sharpness means an infimum over instances with the specified actual curvatures and with arbitrarily large ground sets. Two labels suffice for the total-capacity constructions. For separate capacities, the construction with $\beta<\alpha<1$ allows the number of labels to grow. The matching constructions for $\alpha\le\beta$ and $\alpha=1$ use two labels. At $(\alpha,\beta)=(3/5,1/5)$, the two ratios in (1) are $4/7$ and $1/3$.

## Model and curvatures

Let $`V`$ be a finite set of elements and let $`[k]=\{1,\ldots,k\}`$ be the label set. An action $`s=(e,i)`$ assigns label $`i`$ to element $`e`$. A legal assignment is a set of actions with at most one action per element. Assignments are compatible if they agree on every element they both assign. For a legal assignment $`A`$ and an action $`s`$ on an unassigned element, write $`\Delta_s f(A)=f(A\cup\{s\})-f(A)`$, and write $`f_s=\Delta_s f(\varnothing)`$. Use the same notation for other functions.

The objective $h=f+g$ is defined on all legal assignments, including assignments that exceed the capacities. Both components are normalized at the empty assignment, nonnegative and monotone. The component $f$ is $k$-submodular. The property used below is diminishing marginals under extension within the legal domain. For $A\subseteq B$ and $s$ addable to $B$, $\Delta_s f(A)\ge\Delta_s f(B)$. The component $g$ has increasing marginals under such extensions, so $\Delta_s g(A)\le\Delta_s g(B)$. Monotonicity also implies that the marginals of any two alternative labels on an unassigned element sum to a nonnegative value.

Use the following full-domain curvatures, with both minima taken over legal additions.

```math
\alpha=1-\min_{\substack{A,s\\ f_s\gt 0}}\frac{\Delta_s f(A)}{f_s},
\qquad
\beta=1-\min_{\substack{A,s\\ \Delta_s g(A)\gt 0}}\frac{g_s}{\Delta_s g(A)}.
```

An empty minimum in these definitions is taken to be $1$. Set $q=1-\alpha$ and $r=1-\beta>0$. For every legal addition,

**(2)**

$$
q f_s\le \Delta_s f(A)\le f_s,\qquad
g_s\le \Delta_s g(A)\le g_s/r.
$$

The $f$ marginal is zero everywhere if $f_s=0$. If $g_s=0$ and some legal background gives a positive $g$ marginal, the second curvature is $1$. Thus (2) covers zero singleton values as well.

A total capacity requires $|A|\le C$. Separate capacities require at most $C_i$ actions of label $i$ for every $i$. At step $t$, greedy chooses a feasible action $s_t$ of maximum $h$ marginal and adds it to the current prefix $S_{t-1}$. It continues until no feasible action remains, including feasible steps of zero gain. Let

$$
a_t=\Delta_{s_t}h(S_{t-1}),\qquad H=h(S)=\sum_t a_t,
\qquad \mathrm{OPT}=h(O),
$$

where $S$ is the final greedy assignment and $O$ is an optimal assignment. Ratios refer to instances with $\mathrm{OPT}>0$.

## Two elements and a conflict between labels

Take elements $`u,v`$, two labels and total capacity $`2`$. Let $`f`$ count the weight of covered resources. Action $`(u,1)`$ covers resources of weights $`10`$ and $`1`$. Action $`(u,2)`$ covers a separate resource of weight $`10`$. Either label on $`v`$ covers only the weight-$`10`$ resource used by $`(u,1)`$. Let $`g(A)=|A|`$.

| Status of $u$ | $v$ unassigned | $v$ labeled 1 | $v$ labeled 2 |
| --- | ---: | ---: | ---: |
| Unassigned | 0 | 11 | 11 |
| Label 1 | 12 | 13 | 13 |
| Label 2 | 11 | 22 | 22 |

Greedy starts with the unique best action $(u,1)$, leaving only one unit of gain from $v$. The optimum labels $u$ with $2$ and retains the full gain from $v$. The greedy ratio is $13/22$. Here $\alpha=1$, since the coverage marginal of $v$ can fall from $10$ to zero, and $\beta=0$, since $g$ is modular. Replacing both weights of $10$ by $W>1$ gives ratio $(W+3)/(2W+2)$, which approaches $1/2$ even at this fixed capacity.

## The exchange bound

Start with $Y_0=O$. At every step maintain a feasible assignment $Y_t$ containing $S_t$. If $s_t$ already belongs to $Y_{t-1}$, take $Y_t=Y_{t-1}$ and call the step a retention. Otherwise delete any action occupying the element of $s_t$. For a total capacity, delete one further action outside $S_{t-1}$ only if needed to make space. Such a further deletion can be needed only when there was no element conflict. For separate capacities, delete one action of the target label outside $S_{t-1}$ if that label is still full. There is room for $s_t$ in $S_{t-1}$, so any required capacity deletion can be made outside the prefix. Then insert $s_t$ to form $Y_t$. There are at most $p$ deletions per insertion. At termination $Y_T=S$, since any extra action in $Y_T$ would be addable to $S$.

Charge each action of $O$ once, at its first deletion or, if it is kept until selected by greedy, at the retention step. An action inserted by greedy stays in the prefix and is protected from subsequent deletion. If an optimal action was deleted and then reinserted, its charge remains at the deletion. At each step at most $p$ actions are charged, and each is separately feasible at the greedy prefix before that step.

Let $X,Y$ be the sums of the $f$ and $g$ marginals of the charged actions, evaluated at their charging prefixes. Let $F_I$ be the sum of the greedy $f$ gains on insertion steps. Greedy compares the sum of both component gains, so $X+Y\le pH$. The component bounds are

**(3)**

$$
f(O)\le X+\alpha F_I,\qquad qf(O)\le X,\qquad rg(O)\le Y.
$$

For the first bound, delete old actions one at a time. The background after each deletion contains the greedy prefix, so the $f$ loss is at most the charged marginal. On insertion, (2) gives an $f$ gain at least $q$ times the gain of the same action at the greedy prefix. If $X_D$ is the $f$ charge from deletions, summing changes from $Y_0$ to $Y_T$ gives $f(O)-f(S)\le X_D-qF_I$. Retention gains contribute $X-X_D$ to $f(S)$, so $f(S)=F_I+X-X_D$ and the first bound follows.

For the second bound, add the actions of $O$ in any order. Their $f$ gains are at most the corresponding singleton values. The charged gain for each action is at least $q$ times that value. For the third bound, (2) gives $rg(O)\le\sum_{s\in O}g_s$, and each charged $g$ gain is at least $g_s$.

Put $`b=\max\{r-q,0\}=\max\{\alpha-\beta,0\}`$. When $`r\le q`$, (3) gives $`rf(O)\le X`$. When $`r\gt q`$, combine the first two bounds in (3) with respective weights $`(r-q)/\alpha`$ and $`(1-r)/\alpha`$. Both are nonnegative and sum to $`1`$, giving $`rf(O)\le X+b F_I`$. Thus

**(4)**

```math
r\,\mathrm{OPT}\le pH+b F_I\le pH+b f(S)\le(p+b)H.
```

This proves the lower bound in (1). The term $pH+b f(S)$ also gives a bound using the component value $f(S)$ from the greedy run.

## Constructions approaching the bound

The examples use weighted coverage or a nondecreasing concave function of the number of chosen actions for $f$. Each is a monotone submodular set function on the action set. Its restriction is $k$-submodular because the meet of two assignments is their intersection and their $k$-submodular join is contained in their union. The join deletes both labels at elements with conflicting assignments, so monotonicity gives the required inequality.

For the increasing-marginal component, give actions nonnegative weights $w_s$ and set

**(5)**

$$
G_w(A)=\frac{\sum_{s\in A}w_s-\beta\max_{s\in A}w_s}{r},
\qquad \max\varnothing=0.
$$

If the current maximum weight is $`M`$, an action of weight $`w`$ gains $`[w-\beta(w-M)_+]/r`$, with $`(z)_+=\max\{z,0\}`$. This is nondecreasing in $`M`$, and lies between $`w`$ and $`w/r`$. When two compatible actions have unit weight and the first is present, the second gains $`1/r`$ from a singleton value of $`1`$. The constructions have such actions, so the actual curvature of $`G_w`$ is $`\beta`$.

### The case $\alpha>\beta$

Take $m\ge2$ disjoint chains of $L\ge2$ elements each. Within each chain, the element in layer $i$ has a greedy action $s_i$ and a comparison action $d_i$. Put $A_1=1$, $A_{i+1}=qA_i$ and $U_j=\sum_{i=1}^j A_i$. Take $\varepsilon>0$. Different chains use disjoint coverage resources.

| Action | Weight of its private resource | Additional resource |
| --- | ---: | --- |
| $s_i$ | $qA_i+\varepsilon$ | $W_i$ of weight $\alpha A_i$ |
| $d_1$ | 0 | None |
| $d_i$ for $i\ge2$ | $qA_{i-1}$ | $W_{i-1}$ of weight $\alpha A_{i-1}$ |

Each positive singleton can lose at most the fraction $\alpha$ of its value, because a background can already cover its shared resource but cannot cover its private resource. In a background containing $s_1$, the action $d_2$ has marginal $q$ times its singleton value, proving that the actual $f$ curvature is $\alpha$.

**Total capacity.** Give all $s_i$ label $1$, all $d_i$ label $2$ and set $C=mL$. Use $g=G_w$ with unit weight only on the $d_1$ actions. Greedy selects all $s_i$ in layer order. To see this, suppose it has chosen only $s$ actions and let $i$ be the first unfinished layer. The remaining $s_i$ each gain $A_i+\varepsilon$. At layer $1$, each available $d_1$ gains $1$. At layer $i\ge2$, the resource $W_{i-1}$ is already covered in each chain, so an available $d_i$ gains $qA_{i-1}=A_i$. Deeper $d$ actions have singleton gains at most $A_i$, and they carry no complementarity weight. Deeper $s$ actions have strictly smaller gains since $A_i$ is strictly decreasing when $0<\alpha<1$. When $\alpha=1$, take $L=2$, with gains $1+\varepsilon$ and $\varepsilon$ on the two layers. Greedy obtains $m(U_L+L\varepsilon)$. The feasible assignment consisting of the $d$ actions has value $mU_{L-1}+(m-\beta)/r$.

**Separate capacities.** Give the $s_i$ actions of layer $i$ label $i$ and capacity $m$. Give all $d_i$ label $L+1$ and capacity $mL$. For each chain and layer add a fresh element whose action $z_i$ at label $i$ has weight $A_i$ in $G_w$ and zero coverage value. The $d_1$ actions still have unit weight, and all unspecified actions have zero weight and zero coverage. In the first unfinished layer $i$, earlier labels are full. Every feasible $z$ action therefore has marginal at most $A_i$ while greedy has chosen only $s$ actions. The same comparison forces all $s_i$ in layer order. After that, only zero-gain steps are available. The comparison assignment uses every $d_i$ and every $z_i$, with no shared elements and enough slots for each label.

The resulting values, with $J$ denoting the value of the displayed feasible comparison assignment, are

| Constraint | Greedy value $H$ | Comparison value $J$ |
| --- | ---: | ---: |
| Total capacity | $m(U_L+L\varepsilon)$ | $mU_{L-1}+(m-\beta)/r$ |
| Separate capacities | $m(U_L+L\varepsilon)$ | $mU_{L-1}+[m(1+U_L)-\beta]/r$ |

If $0<\alpha<1$, let $m,L\to\infty$ with $L\varepsilon\to0$. Then both geometric sums tend to $1/\alpha$. If $\alpha=1$, keep $L=2$ and let $m\to\infty$ and $\varepsilon\to0$. The two ratios $H/J$ tend to $r/(1+\alpha-\beta)$ and $r/(2+\alpha-\beta)$ respectively.

For $\alpha=1$ the separate-capacity example can also use two labels. Use the same two-layer chains, let $s_1$ and $z_1$ use label $1$ with capacity $m$, and let both $d_1$ and $d_2$ use label $2$ with capacity $2m$. The only coverage resources of positive weight are the shared resource of $s_1$ and $d_2$ in each chain and the $\varepsilon$-weight private resource of $s_1$. The $d_1$ and $z_1$ actions have unit complementarity weight. Greedy fills label $1$ with $s_1$ actions, whose gains are $1+\varepsilon$. This blocks every $d_1$ by element and every $z_1$ by capacity. Each $d_2$ now has zero marginal, so the final value is $m(1+\varepsilon)$. The comparison uses all the $d_1,d_2,z_1$ actions. Its value is $m+(2m-\beta)/r$, giving the same limit.

### The case $\alpha\le\beta$

Let $f(A)=\phi(|A|)$, where $\phi(0)=0$ and $\phi(t)=\eta[1+q(t-1)]$ for $t\ge1$, with $\eta>0$. The first increment is $\eta$ and later increments are $\eta q$, so the actual curvature is $\alpha$. In $g$, give each designated good action unit weight in $G_w$ and add a modular gain of $1+\varepsilon$ to each designated bad action, with $\varepsilon>0$. The modular gain is on separate actions, so a good action can still realize the ratio $r$ in (2), and the actual $g$ curvature is $\beta$.

**Total capacity.** Take $m\ge2$ elements, two labels and capacity $m$. Label $1$ is bad and label $2$ is good on every element. Until a good action is chosen, its $g$ gain is $1$. Greedy chooses only bad actions because their $g$ gain is $1+\varepsilon$ and the $f$ increment is the same for all feasible actions at each step. Greedy has $g$ value $m(1+\varepsilon)$, and the all-good assignment has $g$ value $(m-\beta)/r$.

**Separate capacities.** Take $m\ge2$ pairs $(u_c,v_c)$ and two labels of capacity $m$ each. The bad actions are $(u_c,1)$. The good actions are $(u_c,2)$ and $(v_c,1)$. Greedy fills label $1$ with bad actions and then puts the $v_c$ in label $2$. Its $g$ value is again $m(1+\varepsilon)$. All good actions can be used together, giving $g$ value $(2m-\beta)/r$.

The two assignments compared in each construction use the same number of elements, and therefore have the same $f$ value. As $m\to\infty$ and $\varepsilon,\eta\to0$, the two ratios $H/J$ tend to $r$ and $r/2$. These constructions cover $\alpha=\beta$, including $(\alpha,\beta)=(0,0)$.

In each family the choices that determine the value have a strict gain gap from the competing actions. Ties within a layer or among the final zero-gain choices leave the value unchanged. Since $J\le\mathrm{OPT}$, every limit of $H/J$ above is an upper bound on the worst-case ratio, and (4) gives the matching lower bound. With separate capacities and exactly two labels, the guarantee improves strictly for every $0\le\beta<\alpha<1$. The companion proof gives the exact two-label ratio for every curvature pair, with capacities allowed to vary across instances. [Exact two-label theorem and proof](k-bp-two-label-exact.md)

At $`\beta=1`$ the sharp uniform ratio is zero for either capacity model. Take two elements and keep the same count-based $`f`$. Its second increment is $`q`$ times its first, so its actual curvature remains $`\alpha`$. With total capacity $`2`$, give each label-$`1`$ action a modular gain $`\varepsilon\gt 0`$ in $`g`$ and reward the two label-$`2`$ actions with a unit bonus only when both are present. With separate capacities of $`1`$, give $`(u,1)`$ gain $`\varepsilon`$ and grant the unit bonus only when $`(u,2)`$ and $`(v,1)`$ are both present. The unit bonus has increasing marginals and gives curvature $`\beta=1`$, since each of its actions has singleton value zero. Greedy chooses a positive-gain modular action first and thereby forfeits the bonus. Its value tends to zero as $`\varepsilon,\eta\to0`$. The bonus assignment is feasible and gives $`\mathrm{OPT}\ge1`$.

## Related results and verification

Bai and Bilmes study sums of monotone submodular and supermodular functions on ordinary sets. Their Theorem 3.7 gives $r/(p+r\alpha)$ for intersections of $p$ matroids. The argument here uses curvature comparisons within legal multi-label assignments. [Bai and Bilmes, 2018, Theorem 3.7](https://proceedings.mlr.press/v80/bai18a/bai18a.pdf)

For monotone $k$-submodular maximization, Ohsaka and Yoshida give the greedy bounds $1/2$ under total capacity and $1/3$ under separate capacities. These match (1) at $(\alpha,\beta)=(1,0)$. At $\beta=0$, (2) makes $g$ modular on legal assignments, and $f+g$ has $k$-submodular curvature at most $\alpha$. On the total-capacity side this agrees with the guarantee under a matroid constraint on the support proved by Matsuoka and Ohsaka. [Ohsaka and Yoshida, 2015](https://proceedings.neurips.cc/paper_files/paper/2015/file/f770b62bc8f42a0b66751fe636fc6eb0-Paper.pdf) · [Matsuoka and Ohsaka, 2021, Theorem 1](https://proceedings.mlr.press/v157/matsuoka21b/matsuoka21b.pdf)

Run the finite-example checker from the repository root. [Python checker](../code/verify_kbp_greedy.py)

~~~text
python code/verify_kbp_greedy.py
~~~

For a given total-capacity run, the relabeling certificate computes an upper bound on the optimum using the observed greedy sequence, the curvatures, and certified bounds on label changes. [Relabeling certificate](k-bp-relabel.md)
