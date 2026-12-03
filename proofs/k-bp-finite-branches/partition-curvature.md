# The sharp finite greedy ratio from a partition of the label capacities

**English** · [简体中文](partition-curvature.zh-CN.md)

Each element can receive at most one label. The $`N\ge2`$ labels have prescribed positive integer capacities $`C=(C_1,\ldots,C_N)`$. Greedy starts from the empty assignment and repeatedly chooses a feasible action of largest current marginal gain until the assignment is maximal. The objective $`h=f+g`$ is a sum of normalized monotone functions. The marginals of $`f`$ decrease along compatible extensions, and those of $`g`$ increase. Their actual curvatures $`\alpha,\beta`$ are measured on the full assignment domain, with the one-label-per-element constraint. Write $`\Gamma(C;\alpha,\beta)`$ for the infimum of greedy value divided by positive optimum over finite instances and tie choices at these capacities and curvatures.

Put $`P=\sum_{i=1}^N C_i`$, $`C(I)=\sum_{i\in I}C_i`$, $`q=1-\alpha`$ and $`r=1-\beta`$. Define

**(1)**

```math
K=\max_{I\subseteq[N]}\min\{C(I),P-C(I)\}
 =\max\{C(I): I\subseteq[N],\ C(I)\le P/2\}.
```

**Theorem.** For every $`C`$ as above and $`0\le\alpha\le\beta\lt 1`$,

**(2)**

```math
\Gamma(C;\alpha,\beta)=\frac{r}{2-\beta/K}.
```

The guarantee holds under every tie rule, and finite instances with strict greedy choices approach it at the prescribed capacities and actual curvatures. The two-label case is (2) with $`K=\min(C_1,C_2)`$. [Two-label theorem, §2.2](../k-bp-capacity-proportions.md#22-any-two-capacities-when-the-submodular-curvature-is-no-larger)

## The lower bound

Fix a greedy output $`S`$ with successive gains $`a_i`$ and an optimum $`O`$ with $`h(O)\gt 0`$. For each $`o\in O`$, set $`f_o=f(\{o\})`$, $`g_o=g(\{o\})`$ and $`v_o=r f_o+g_o`$, and define

**(3)**

```math
H=h(S)=\sum_i a_i,\quad U=\sum_{o\in O}v_o,\quad
L=\max_{o\in O}v_o,\quad G=\max_{o\in O}g_o,\quad D=2H-U .
```

Whenever $`o`$ can still be added to the current prefix, its marginal is at least $`q f_o+g_o\ge v_o`$, since $`q\ge r`$.

For $`t\gt 0`$ let $`M(t)=\#\{o\in O:v_o\ge t\}`$ and $`J(t)=\#\{i:a_i\ge t\}`$. Take the prefix just before the first step with gain below $`t`$, or take the whole trajectory if every gain is at least $`t`$. Write $`m`$ for its length and $`s`$ for the sum of the capacities of its full labels. Then $`s\le m\le J(t)`$. Every action counted by $`M(t)`$ is blocked by an occupied element or a full label. Otherwise its marginal would have prevented the next gain from falling below $`t`$, or it would contradict maximality at the end of the trajectory. The occupied elements block at most $`m`$ actions in $`O`$, since $`O`$ uses each element at most once. The full labels account for at most $`s`$ further actions in $`O`$. Thus

**(4)**

```math
\begin{gathered}
M(t)\le\min\{P,m+s\},\qquad
M(t)\le 2J(t),\\ M(t)-J(t)\le \min\{P-m,s\}\le\min\{P-s,s\}\le K.
\end{gathered}
```

The prefix construction accommodates later gains that rise above $`t`$. The last inequality in (4) uses the subset of labels that are full at this prefix.

We have $`H=\int_0^\infty J(t)\,dt`$, $`U=\int_0^\infty M(t)\,dt`$, and $`M(t)=0`$ for $`t\gt L`$. Integrating $`M(t)\le J(t)+K`$ up to $`L`$ gives $`D\ge H-KL`$. Also $`a_1\ge L`$, because every optimal singleton is feasible at the empty assignment and has value at least $`v_o`$. On $`(L,a_1]`$ we have $`2J(t)-M(t)\ge2`$, and this integrand is nonnegative everywhere by (4). If $`o_*`$ attains $`L`$, then $`r a_1\ge r(f_{o_*}+g_{o_*})=L-\beta g_{o_*}`$. Hence

**(5)**

```math
D\ge H-KL,\qquad
D\ge 2(a_1-L)\ge \frac{2\beta(L-G)}r .
```

In expanding $`g(O)`$, add an action attaining $`G`$ first. Its marginal is $`G`$, and every later action $`o`$ contributes at most $`g_o/r`$. Also $`f(O)\le\sum_o f_o`$ by diminishing marginals. It follows that $`r h(O)\le U-\beta G`$. Because $`K\ge1`$, $`D\ge0`$ and $`L\ge G`$, (5) gives $`(1-\beta/K)D\ge rD\ge\beta(L-G)`$. Substituting both estimates in (5) yields

**(6)**

```math
2H-rh(O)\ \ge\ D+\beta G\quad
\ge\ \beta L+\frac{\beta}{K}D\quad
\ge\ \frac{\beta}{K}H .
```

Dividing by $`h(O)\gt 0`$ proves the claimed guarantee for the chosen trajectory.

## Matching instances with strict choices

Choose a subset $`I`$ with $`C(I)=K`$. List the $`K`$ slots of labels in $`I`$ as $`\ell_1,\ldots,\ell_K`$, using each label as many times as it has slots. Select $`K`$ slots outside $`I`$ and list their labels as $`m_1,\ldots,m_K`$. This selection is possible because $`P-K\ge K`$. For distinct elements $`u_i,v_i`$, use the intended greedy actions $`(u_i,\ell_i)`$ and put a unit weight $`w_o=1`$ on each of the $`2K`$ comparison actions $`(u_i,m_i)`$ and $`(v_i,\ell_i)`$. All other weights $`w_o`$ are zero. The comparison actions together form a feasible assignment $`O_{\rm cmp}`$. Set

**(7)**

```math
g(A)=\frac{\sum_{o\in A}w_o-\beta\max_{o\in A} w_o}{r},
\qquad \max\varnothing=0.
```

With unit weights, a comparison action has marginal $`1`$ before the first unit-weight selection and $`1/r`$ afterwards. Other actions have zero marginal. Thus $`g`$ is monotone, has increasing marginals, and has actual curvature $`\beta`$, witnessed by two compatible comparison actions.

Plan the $`K`$ intended greedy actions first and then $`P-K`$ filler actions on fresh elements, one for every slot outside $`I`$. Give these $`P`$ actions private $`f`$-weights in the planned order, $`1+\varepsilon_i`$ for the first $`K`$ actions and $`\varepsilon_i`$ for the fillers, with $`\varepsilon_1\gt \cdots\gt \varepsilon_P\gt 0`$. Add two more elements with one valued action each, on a label in $`I`$. Each action has a private coverage resource of weight $`q\eta`$, and the two share a resource of weight $`\alpha\eta`$, where $`0\lt \eta\lt \varepsilon_P`$. All other $`f`$-weights are zero. The $`f`$-component is a sum of private weights and this coverage function. Its marginal is always at least $`q`$ times its singleton, and adding one witness action after the other attains the factor $`q`$ on the full assignment domain. This gives actual curvature $`\alpha`$, including $`\alpha=0`$.

Before the first $`K`$ choices are made, the best feasible comparison marginal is at most $`1`$. The decreasing private bonuses make each intended greedy action the unique maximum. At step $`K`$ all labels in $`I`$ are full and all $`u_i`$ are occupied, eliminating every comparison action. The fillers then have unique largest gains in the planned order, and at the end all capacities are full. The resulting values satisfy

**(8)**

```math
h(S)=K+\sum_{i=1}^P\varepsilon_i,\qquad
h(O_{\rm cmp})=\frac{2K-\beta}{r}.
```

Let all bonuses tend to zero, with $`\eta\lt \varepsilon_P`$ at each instance. The actual optimum is at least $`h(O_{\rm cmp})`$, so (8) and the universal lower bound squeeze the greedy ratio to (2).

## Explicit cases and computation

With three labels, every nontrivial partition isolates one label on one side. Writing $`C_{\max}=\max_i C_i`$, this gives $`K=\min(C_{\max},P-C_{\max})`$. With $`N`$ equal capacities $`C_i=n`$, it gives $`K=n\lfloor N/2\rfloor`$, including $`K=n`$ for three labels.

For $`\beta\gt 0`$ the ratio in (2) decreases strictly with $`K`$. With $`N`$ variable and capacities encoded in binary, deciding whether $`K=P/2`$ is equivalent to PARTITION. The problem stays NP-complete with $`P`$ even, since doubling every capacity preserves the answer. In particular, deciding whether $`\Gamma(C;\alpha,\beta)`$ equals $`r/(2-2\beta/P)`$ on even-total inputs is weakly NP-complete already at fixed rational curvatures $`(\alpha,\beta)=(0,1/2)`$. [Karp, *Reducibility Among Combinatorial Problems*](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf)

A Boolean subset-sum table indexed by $`0,\ldots,\lfloor P/2\rfloor`$ computes $`K`$ in $`O(NP)`$ time and $`O(P)`$ space. Start with only zero reachable, then process each capacity and update the indices in descending order. The largest reachable sum is $`K`$. When $`\beta=0`$, (2) is $`1/2`$ for every capacity vector in the stated curvature range.
