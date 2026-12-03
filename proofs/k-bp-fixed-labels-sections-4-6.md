# The sharp greedy approximation ratio for every fixed number of labels (Sections 4–6)

**English** · [简体中文](k-bp-fixed-labels-sections-4-6.zh-CN.md)

[Sections 1–3](k-bp-fixed-labels.md) · **Sections 4–6** · [Sections 7–9](k-bp-fixed-labels-sections-7-9.md)

## 4. The rate of convergence as the number of labels grows

Fix $`0\le\beta\lt \alpha\lt 1`$ and put

```math
q=1-\alpha,\qquad r=1-\beta,\qquad b=\alpha-\beta,\qquad
B=2+b,\qquad \lambda=2/q,\qquad \rho=q/2.
```

Let

```math
C_0=\max\{1+q^{-1},b^{-1}\},\qquad
C=\max\left\{\frac{2(1+\alpha)}{\alpha}\sqrt{C_0},b^{-1}\right\},
\qquad
\gamma=\left(1+\frac{C+1}{\sqrt{\lambda}-1}\right)^{-2}.
```

For every feasible comparison $`O`$ and every greedy output $`S`$ with $`N`$ labels, regardless of tie-breaking,

**(4.1)**

```math
B h(S)-r h(O)\ \ge\ \gamma\lambda^{-(N-1)}h(S).
```

Consequently $`\Gamma_N(\alpha,\beta)\ge r/(B-\gamma\lambda^{-(N-1)})\gt r/B`$ for each fixed $`N\ge2`$. The construction below gives

```math
\Gamma_N(\alpha,\beta)
\ \le\ \frac{r}{B-b\rho^{N-2}/\sum_{k=0}^{N-2}\rho^k}
\qquad (N\ge3).
```

Together these inequalities give $`\Gamma_N(\alpha,\beta)-r/B=\Theta_{\alpha,\beta}(\rho^N)`$ as $`N\to\infty`$ for each fixed pair of curvatures in this range.

### 4.1. Coverage and exchange accounting

Pad with zero elements if needed so that the specified greedy trajectory fills every label. Let $`s_i`$ be the action selected at step $`i`$, $`S_i`$ the prefix through that step, and $`S_0=\varnothing`$. Write

```math
F_i=\Delta_{s_i}f(S_{i-1}),\qquad
G_i=\Delta_{s_i}g(S_{i-1}),\qquad
a_i=F_i+G_i,\qquad H=\sum_i a_i=h(S).
```

Apply the preceding paired-coverage reduction to $`f`$, keeping $`g`$. It preserves $`f(O)`$, each greedy gain, and the validity of the chosen trajectory. In the resulting coverage function, each shared resource has exactly two holders, a greedy action $`s_i\notin O`$ and a comparison action $`o\in O`$ on a different element. Write $`w_{io}\ge0`$ for their shared weight, with zero for absent pairs. The row budget is $`\sum_{o\in O}w_{io}\le\alpha F_i`$. Different comparison actions cover disjoint resources.

In the general exchange, maintain a feasible assignment containing $`S_{i-1}`$, starting from $`O`$. If it already contains $`s_i`$, retain that action. Otherwise delete a conflicting action on the same element if present. If the chosen label is still full, delete an action on that label outside the prefix. Then insert $`s_i`$. The label has room in the prefix, which ensures such a deletion is possible. Charge each comparison action once, on first deletion or when retained. The final exchange assignment is $`S`$ because $`S`$ fills every capacity. At most two actions are charged at any step and each is individually feasible just before that step. For $`o\in O`$, let $`\tau(o)`$ be its charge step and set $`u_o=\Delta_o h(S_{\tau(o)-1})`$. Write

```math
\begin{aligned}
e_i&=2a_i-\sum_{\tau(o)=i}u_o\ge0,\\ X&=\sum_{o\in O}\Delta_o f(S_{\tau(o)-1}),\\ Y&=\sum_{o\in O}\Delta_o g(S_{\tau(o)-1}),\qquad
Y_0=\sum_{o\in O}g(o),
\end{aligned}
```

where $`g(o)=g(\{o\})`$, and likewise $`f(o)=f(\{o\})`$.

Define the unused weight at step $`i`$ by

```math
E_i=\alpha F_i-\sum_{\tau(o)\gt i}w_{io}.
```

The row budget implies $`E_i\ge\sum_{\tau(o)\le i}w_{io}\ge0`$. Each $`f`$-charge is its singleton value less the shared weight covered before its charge step. The comparison singletons sum to $`f(O)`$. Hence $`\sum_i E_i=X+\alpha f(S)-f(O)`$. The curvature inequalities give $`qf(O)\le X`$ and $`r g(O)\le Y_0\le Y`$. Expanding $`D=BH-rh(O)`$ yields

**(4.2)**

```math
\begin{aligned}
D&=\sum_i e_i+b\sum_i G_i
   +\frac b\alpha\sum_i E_i+\frac\beta\alpha[X-q f(O)]
   +Y-rg(O)\\ &\ge \sum_i e_i+b\sum_i G_i+\frac b\alpha\sum_i E_i+(Y-Y_0).
\end{aligned}
```

Split the trajectory at the steps when labels first fill, including each such step in the phase it ends. There are $`N`$ phases. Use $`i\in j`$ to mean that step $`i`$ belongs to phase $`j`$. Write $`m_j`$ for the number of steps and $`H_j=\sum_{i\in j}a_i`$ for the gain in phase $`j`$. In phase $`N`$ only one label has room. Any same-element action in the exchange assignment must use that label, in which case it is $`s_i`$ and is retained. In the other case there is at most one capacity deletion. Thus $`e_i\ge a_i`$ in this phase and $`H_N\le D`$.

### 4.2. Variation of greedy gains within a phase

In phase $`j`$, let $`p_j=\min_{i\in j}a_i`$, choose a step $`t_*`$ with gain $`p_j`$, and define

```math
\mathcal V_j=\sum_{i\in j}(a_i-p_j).
```

Consider a step $`i\lt t_*`$ in this phase. If there is at most one charge, then $`a_i-p_j\le e_i`$. If there are two charges, let $`o_i`$ be the action removed to free capacity. The other charge is at most $`a_i`$, so $`u_{o_i}\ge a_i-e_i`$. The label of $`o_i`$ still has capacity before every step of this phase. There are two cases.

- If its element remains unassigned before $`t_*`$, then $`o_i`$ is a candidate at $`t_*`$. Its $`g`$-marginal has not decreased since step $`i`$, and its $`f`$-marginal has fallen by $`\sum_{i\le k\lt t_*}w_{k,o_i}`$. Thus $`a_i-p_j\le e_i+\sum_{i\le k\lt t_*}w_{k,o_i}`$. These weights occur at or after the charge of $`o_i`$. Each pair $`(k,o_i)`$ is counted at most once, and the weights counted from row $`k`$ sum to at most $`E_k`$.
- If that element is assigned at an earlier step $`k\lt t_*`$, then $`i\lt k`$ and $`o_i`$ is still a candidate just before that step. By curvature and the increasing $`g`$-marginal, $`a_k\ge q u_{o_i}`$. The comparison action $`o_i`$ has already been removed, so there is no same-element charge at step $`k`$ and $`e_k\ge a_k`$. Hence $`a_i-p_j\le e_i+e_k/q`$. The comparison elements are distinct, so the second term charges each such $`k`$ at most once.

For $`i\gt t_*`$, the future greedy action $`s_i`$ is feasible already at $`t_*`$. Its $`f`$-marginal at selection is at most its earlier $`f`$-marginal, which is at most $`p_j`$. Consequently $`a_i-p_j\le G_i`$. Adding the bounds and applying (4.2) gives

**(4.3)**

```math
\mathcal V_j\le
(1+q^{-1})\sum_{i\in j} e_i+\sum_{i\in j}E_i+\sum_{i\in j}G_i
\le C_0 D.
```

### 4.3. Shared weight generated and spent within a phase

Let $`I_j`$ be the total shared weight from rows $`i`$ in phase $`j`$ to comparison actions with $`\tau(o)`$ in the same phase and $`\tau(o)\gt i`$. Also define

```math
V_j=\sum_{\tau(o)\in j}
       [\Delta_o g(S_{\tau(o)-1})-g(o)]\ge0,
\qquad \sum_j V_j=Y-Y_0.
```

If $`H_j=0`$ then $`I_j=0`$ by the row budgets. For $`H_j\gt 0`$ and $`\mathcal V_j\gt 0`$, put $`k=\lceil m_j\sqrt{\mathcal V_j/H_j}\rceil`$. There is a step $`t_0`$ among the first $`k`$ with $`a_{t_0}-p_j\le\mathcal V_j/k`$, by averaging. If $`\mathcal V_j=0`$, take $`k=1`$ and the first step. The shared weight in the phase from rows before $`t_0`$ is bounded by $`\alpha[(k-1)H_j/m_j+\mathcal V_j]`$, because each step has gain $`p_j`$ plus its contribution to $`\mathcal V_j`$, $`p_j\le H_j/m_j`$, and every shared row has budget at most $`\alpha a_i`$.

Each comparison action charged in this phase at step $`\tau(o)\ge t_0`$ is also feasible at $`t_0`$. Since its $`h`$-marginal there is at most $`a_{t_0}`$ and its $`g`$-marginal is at least $`g(o)`$, its additional $`f`$-loss before being charged is bounded by

```math
\begin{aligned}
\Delta_o f(S_{t_0-1})-\Delta_o f(S_{\tau(o)-1})
 &\le (a_{t_0}-p_j)+(a_{\tau(o)}-u_o)\\ &\quad +[\Delta_o g(S_{\tau(o)-1})-g(o)],
\end{aligned}
```

using $`a_{\tau(o)}\ge p_j`$. At most $`2m_j`$ comparison actions are charged in the phase, and the sum of the terms $`a_{\tau(o)}-u_o`$ is at most $`\sum_{i\in j}e_i`$. Combining these estimates for rows before and from $`t_0`$ gives

**(4.4)**

```math
\begin{aligned}
I_j
 &\le \alpha[(k-1)H_j/m_j+\mathcal V_j]
        +2m_j\mathcal V_j/k+\sum_{i\in j}e_i+V_j\\ &\le 2(1+\alpha)\sqrt{\mathcal V_j H_j}+\sum_{i\in j}e_i+V_j .
\end{aligned}
```

For the second inequality, use $`\mathcal V_j\le H_j`$, $`(k-1)H_j/m_j\le\sqrt{\mathcal V_j H_j}`$, and $`m_j\mathcal V_j/k\le\sqrt{\mathcal V_j H_j}`$. The last two bounds also hold when $`\mathcal V_j=0`$.

### 4.4. Transfer of shared weight across phases

Let $`\mathcal B_j`$ be the total available shared weight at the end of phase $`j`$, counting resources already covered by a greedy action but held by comparison actions yet to be charged. Let $`K_j`$ be the part of this weight covered in earlier phases whose holders are charged in phase $`j`$. Let $`L_j`$ be the weight newly covered in phase $`j`$ whose holders are charged later. Then

```math
\mathcal B_0=\mathcal B_N=0,\qquad
\mathcal B_j=\mathcal B_{j-1}+L_j-K_j,\qquad
\mathcal B_j\ge L_j .
```

Set $`E_j'=\sum_{i\in j}(E_i+\alpha G_i)`$. The row identities give $`I_j+L_j=\alpha H_j-E_j'`$. The quantity $`K_j+I_j`$ is the $`f`$-loss already incurred by the phase's comparison actions at their charge steps. By curvature the loss for each such $`o`$ is at most $`\alpha/q`$ times its charged $`f`$-marginal. The sum of the charged $`f`$-marginals is at most $`2H_j`$ by the exchange. Consequently

```math
\mathcal B_{j-1}-\mathcal B_j
=K_j+I_j-\alpha H_j+E_j'
\le\alpha(\lambda-1)H_j+E_j'.
```

Writing $`T_j=\sum_{p\ge j}H_p`$, with $`T_{N+1}=0`$, sum over phases greater than $`j`$ to obtain

```math
\mathcal B_j\le\alpha(\lambda-1)T_{j+1}+\sum_{p\gt j}E_p'.
```

Since $`\mathcal B_j\ge L_j=\alpha H_j-E_j'-I_j`$, combine this with (4.3) and (4.4). The total of $`\sum_{p\ge j} E_p' +\sum_{i\in j}e_i+V_j`$ is at most $`\alpha D/b`$ by (4.2), using $`b\le\alpha`$. Also $`H_j\le T_j`$. Adding $`T_{j+1}`$ to both sides of the resulting bound on $`H_j`$ gives

**(4.5)**

```math
T_j\le \lambda T_{j+1}
 +\frac{2(1+\alpha)}{\alpha}\sqrt{C_0DT_j}+\frac{D}{b}
\le\lambda T_{j+1}+C\sqrt{DT_j}+CD.
```

When $`D=0`$, (4.5) and $`T_{N+1}=0`$ imply $`H=0`$. For $`D\gt 0`$, put $`x_j=\sqrt{T_j/D}`$. Then $`x_j^2-Cx_j-C-\lambda x_{j+1}^2\le0`$. Substituting $`x=\sqrt{\lambda}x_{j+1}+C+1`$ into the quadratic on the left gives $`(C+2)\sqrt{\lambda}x_{j+1}+1\gt 0`$. The quadratic has a unique positive root, so $`x_j\le\sqrt{\lambda}x_{j+1}+C+1`$. The last-phase bound gives $`x_N\le1`$. Iteration and the geometric sum give

```math
\sqrt{\frac H D}=x_1\le
\lambda^{(N-1)/2}+(C+1)\sum_{k=0}^{N-2}\lambda^{k/2}
\le\lambda^{(N-1)/2}\left(1+\frac{C+1}{\sqrt{\lambda}-1}\right).
```

Squaring proves (4.1).

### 4.5. A matching construction with halving capacities

Fix $`N\ge3`$ and put $`L=N-1`$. For an integer $`m\ge2`$, use $`m_i=2^{L-i}m`$ pairs of distinct elements $`(u_{i,k},v_{i,k})`$ in layer $`i`$, with $`1\le i\le L`$ and $`1\le k\le m_i`$. Label $`i\le L`$ has capacity $`m_i`$, and label $`N`$ has capacity $`\sum_{i=1}^L m_i`$. Use three distinguished actions per pair,

```math
s_{i,k}=(u_{i,k},i),\qquad
d_{i,k}=(u_{i,k},N),\qquad
z_{i,k}=(v_{i,k},i).
```

All other actions have zero weight. Set $`A_i=q^{\,i-1}`$, and choose $`\varepsilon\gt 0`$. For $`i\lt L`$, give each $`s_{i,k}`$ private coverage weight $`qA_i+\varepsilon`$ and a distinct resource of weight $`\alpha A_i/m_i`$ shared with each of the $`2m_{i+1}=m_i`$ actions $`d_{i+1,k'},z_{i+1,k'}`$. Give each such next-layer action additional private weight $`qA_i`$. Its coverage singleton is then $`A_i`$, of which $`\alpha A_i`$ is shared. Each $`s_{L,k}`$ has private weight $`A_L+\varepsilon`$. The first-layer actions $`d_{1,k},z_{1,k}`$ have no coverage weight.

Let $`f(X)`$ be the total weight of resources covered by the actions in $`X`$. A coverage function is monotone and submodular on action subsets, and its restriction to legal assignments is monotone and orthant-submodular.

Assign complementarity weight $`\omega_o=1`$ to $`d_{1,k},z_{1,k}`$ and zero to all other actions. For a legal assignment $`X`$, take

```math
g(X)=\frac{\sum_{o\in X}\omega_o-\beta\max_{o\in X}\omega_o}{r},
\qquad \max\varnothing=0.
```

Its marginal for weight $`\omega`$ on a background with maximum $`M`$ is $`[\omega-\beta(\omega-M)_+]/r`$, where $`x_+=\max(x,0)`$. This is nondecreasing in $`M`$ and lies between $`\omega`$ and $`\omega/r`$. Two compatible first-layer unit-weight actions attain the two endpoints for the same action, so the actual $`g`$-curvature is $`\beta`$. Every coverage action has at most an $`\alpha`$ fraction of its singleton shared. For a layer-2 comparison action all its shared resources are covered by the compatible assignment of layer-1 greedy actions. Its marginal drops by exactly that fraction, so the actual $`f`$-curvature is $`\alpha`$.

In layer $`i`$, a feasible $`s_{i,k}`$ has marginal $`A_i+\varepsilon`$. Each layer-$`i`$ comparison candidate has marginal $`A_i`$, from its complementarity singleton when $`i=1`$ and from its private coverage after the previous layer is selected when $`i\gt 1`$. Later comparison candidates have singleton at most $`A_i`$, and later greedy actions have marginal below $`A_i+\varepsilon`$. Earlier $`d`$-actions are blocked by element conflicts, and earlier $`z`$-actions by full labels. Thus greedy fills layers in order and selects every $`s_{i,k}`$, independently of the order of ties within a layer. Only zero-gain actions are available on label $`N`$ after these selections.

The comparison assignment $`O'`$ of all $`d_{i,k},z_{i,k}`$ fits every capacity. Its coverage resources are disjoint across the actions. Put $`c_i=m_i A_i`$ and $`V=h(O')`$. Since $`c_{i+1}=\rho c_i`$, the values satisfy

```math
\begin{aligned}
H&=\sum_{i=1}^L c_i+\varepsilon\sum_{i=1}^L m_i,\\ rV&=2c_1-\beta+r\sum_{i=1}^{L-1}c_i
   =B\sum_{i=1}^L c_i-bc_L-\beta .
\end{aligned}
```

The last identity follows from $`B-r=2(1-\rho)`$ and $`(1-\rho)\sum_{i=1}^{L-1}c_i=c_1-c_L`$. Since $`V\le h(O^*)`$ for an optimum $`O^*`$, letting $`m\to\infty`$ and $`\varepsilon\downarrow0`$ gives the stated upper bound. Its denominator differs from $`B`$ by $`b\rho^{N-2}/\sum_{i=0}^{N-2}\rho^i=O_{\alpha,\beta}(\rho^N)`$. The denominator in the ratio bound from (4.1) differs from $`B`$ by $`\gamma\rho^{N-1}`$. Using $`r/(B-\delta)-r/B=r\delta/[B(B-\delta)]`$ gives the claimed matching order for $`\Gamma_N-r/B`$.

## 5. Strict label hierarchy and the limiting constant

Fix $`0\le\beta\lt \alpha\lt 1`$, and write $`q=1-\alpha`$, $`r=1-\beta`$, $`b=\alpha-\beta`$, $`B=2+b`$, and $`c_\alpha=(1-e^{-\alpha})/\alpha`$. The sharp stage variational formula gives $`\Gamma_N=r/R_N`$. The matching-order bounds give $`d_N=B-R_N\gt 0`$ and $`d_N=\Theta_{\alpha,\beta}((q/2)^N)`$. For each $`N\ge2`$,

```math
R_{N+1}\ge R_N+
\frac{R_N-r/c_\alpha}{q+R_N-r/c_\alpha}(B-R_N)\gt R_N,
\qquad
\Gamma_{N+1}\lt \Gamma_N.
```

There is also a constant $`K_{\alpha,\beta}\in(0,\infty)`$ such that

```math
\Gamma_N=\frac rB+K_{\alpha,\beta}(q/2)^N(1+o(1)).
```

Use the notation of the stage variational formula. There are $`M`$ early steps in $`N-1`$ consecutive stages. In stage $`j`$ there are $`m_j`$ steps, with the last at $`t_j`$. Each step $`i`$ has a comparison action $`D_i`$ with deadline $`i`$, and each stage has $`m_j`$ comparison actions $`C_{j,s}`$ with deadline $`t_j`$. A comparison action can be considered up to and including its deadline. An admissible array has nonnegative entries and $`b_1\ge\cdots\ge b_M`$. With $`w_{i,a}=0`$ for $`i\ge d(a)`$ and $`L=\sum_i l_i`$, its constraints are

**(5.1)**

```math
\begin{aligned}
\sum_a w_{i,a}+l_i&\le\alpha b_i, &
\sum_i w_{i,a}&\le\alpha x_a,\\ x_a+y_a-\sum_{i\lt k}w_{i,a}&\le b_k &&(1\le k\le d(a)),\\ L&\le\alpha W.
\end{aligned}
```

Put $`S=\sum_i b_i`$, $`X=\sum_a x_a`$, and $`Y=\sum_a y_a`$. The quotient whose supremum is $`R_N`$ is

```math
\frac{rX+Y+rW+G}{S+\mathcal T(W,L,G)},\qquad
\mathcal T(W,L,G)=\int_0^1\max\{qW+G,(W-L+G)e^{-\alpha u}\}\,du.
```

### Positive complementarity mass near the supremum

The supremum with $`G=0`$ is at least $`2`$. Set all $`b_i=y_a=1`$ and all remaining variables to zero, and use the two comparison actions per early step in the count. Also, $`c_\alpha=\int_0^1 e^{-\alpha u}\,du\gt 1/2`$ since $`e^{-\alpha u}\ge1-\alpha u`$ and $`\alpha\lt 1`$. Adding $`G`$ increases the numerator by $`G`$ and the denominator by at least $`c_\alpha G`$. Consequently the supremum at $`G=0`$, multiplied by the increase in the denominator, is at least the increase in the numerator. The same bound holds when $`S+\mathcal T(W,L,0)=0`$, since then $`W=0`$ and (5.1) forces $`X=Y=0`$. We may use $`G=0`$ throughout.

For each $`a`$, reduce $`x_a`$ to $`\sum_i w_{i,a}/\alpha`$ and add the difference to $`y_a`$. The sum $`x_a+y_a`$ stays fixed, the column constraint of (5.1) becomes equality, and the numerator increases by $`\beta`$ times the transferred amount. A sequence approaching $`R_N`$ can thus be chosen with all these equalities. Summing the row constraints gives $`X\le S-L/\alpha`$. Write $`T=\mathcal T(W,L,0)`$, $`H=S+T\gt 0`$, and $`\mathcal R=(rX+Y+rW)/H`$. Since $`T\ge c_\alpha(W-L)`$, we get

**(5.2)**

```math
r(X+W)\le r(S+W-L)\le r(S+T/c_\alpha)\le (r/c_\alpha)H,
\qquad
Y/H\ge\mathcal R-r/c_\alpha.
```

Here $`c_\alpha\le1`$ and $`R_N\ge2\gt r/c_\alpha`$, so $`Y\gt 0`$ for every array sufficiently close to the supremum.

### Replicating an admissible array

Let $`k`$ be a positive integer. Replace step $`i`$ by the $`k`$ consecutive copies $`(i,p)`$, in order of $`p=1,\ldots,k`$. Replace each comparison action $`a`$ by $`a^{(v)}`$, $`v=1,\ldots,k`$. Give $`D_i^{(v)}`$ deadline $`(i,v)`$, and give every copy of $`C_{j,s}`$ deadline $`(t_j,k)`$. The resulting array has stage lengths $`km_j`$. Each copied step has $`b_i/k`$ and $`l_i/k`$. Each copied comparison action has $`x_a/k`$ and $`y_a/k`$. Set

```math
w_{(i,p),a^{(v)}}=w_{i,a}/k^2.
```

Every nonzero weight precedes every deadline of its recipient's copies, since its original step precedes the original deadline. Row and column sums scale by $`1/k`$. At an eligible step $`(i,p)`$ for $`a^{(v)}`$, all earlier blocks have already contributed their weights. The copied action's current value is therefore at most

```math
\frac{x_a+y_a-\sum_{h\lt i}w_{h,a}}{k}\le \frac{b_i}{k}.
```

The copies of earlier steps within block $`i`$ can only decrease this value. Thus all constraints hold, and the totals $`S,X,Y,W,L`$ and $`\mathcal R`$ stay fixed. Choose $`k`$ with $`b_1/k\le Y`$. The initial comparison bound in (5.1) gives $`x_a+y_a\le b_1`$ before replication. Every copied comparison action now has $`x+y\le Y`$, and every copied step price is at most $`Y`$. In what follows $`x,y`$ denote the copied entries.

### Adding one label

Insert a new first stage of one step, with price $`A=Y/q`$ and zero tail loss. Its two comparison actions, one on the same element and one in the same label, each have $`x=0`$ and $`y=A`$. Both have deadline at the new step. Shift all old step indices and deadlines by one and use the corresponding $`N-1`$ old early labels and one final label. For each old comparison action replace $`(x,y)`$ by $`(x+y/q,0)`$. Add a weight $`\alpha y/q`$ from the new step to this action.

The new row sums to $`\alpha Y/q=\alpha A`$, and each affected column's budget rises by exactly its added weight. At the new first step, the old actions have singletons $`x+y/q\le (x+y)/q\le A`$, and the new comparison actions have singletons $`A`$. The old step prices are at most $`Y\le A`$. At every old eligible step, the new weight has already been subtracted from the old action's singleton. The identity $`x+y/q-\alpha y/q=x+y`$ restores each previous eligibility inequality. The tail variables are unchanged. This constructs an admissible array for $`N+1`$ labels.

The numerator gains $`(r/q-1)Y+2A=BA`$, and the denominator gains $`A`$. For $`\mathcal R\gt r/c_\alpha`$, (5.2) gives $`A/H\ge (\mathcal R-r/c_\alpha)/q\gt 0`$. Since $`\mathcal R\le R_N\lt B`$, the new quotient satisfies

```math
\frac{\mathcal R H+BA}{H+A}
=\mathcal R+\frac{A}{H+A}(B-\mathcal R)
\ge \mathcal R+\frac{\mathcal R-r/c_\alpha}{q+\mathcal R-r/c_\alpha}(B-\mathcal R).
```

Taking $`\mathcal R\to R_N`$ proves the assertion, even when the supremum over stage lengths is approached only in the limit. The tightness direction of the stage variational formula realizes the new array by finite instances with the prescribed actual curvatures and exactly $`N+1`$ labels.

### Convergence of the scaled deficit

For any array with $`G=0`$, the tail cost satisfies $`T/H\le B-\mathcal R`$. To see this, use the finite instances that realize the array in the limit. In one such instance, let $`S_{\rm gre}`$ be the greedy output and $`O'`$ the designated feasible comparison assignment. Write $`H'=h(S_{\rm gre})`$, $`U'=f(S_{\rm gre})`$, and $`T'`$ for the greedy gain after only the last label has capacity left. Maintain a feasible exchange assignment that starts at $`O'`$ and contains the current greedy prefix. If the new greedy action is already in the exchange assignment, retain it and record it as a comparison action. Otherwise remove the old action on the new greedy element if present, remove one more action in the target label if needed for capacity, and insert the greedy action. Record each removed action of $`O'`$ at this step. The prefix fills all label capacities at the end, so the exchange assignment ends at $`S_{\rm gre}`$ and every action of $`O'`$ is recorded exactly once.

Let $`X_{\rm ex},Y_{\rm ex}`$ be the sums of the $`f`$ and $`g`$ marginals of all recorded actions, measured at their respective greedy prefixes before the step. Every recorded action is individually feasible at that prefix. Before the tail there are at most two records per step. In the tail, every exchange action outside the greedy prefix belongs to the last label, since the prefix already fills the other labels. If the exchange assignment contains an action on the current greedy element, it is the same action and can be retained. In the other case a capacity conflict accounts for at most one record. Thus greedy comparisons give $`X_{\rm ex}+Y_{\rm ex}\le 2H'-T'`$.

Each removal in the exchange assignment costs at most the action's recorded $`f`$ marginal by diminishing returns. Each insertion earns at least $`q`$ times its greedy $`f`$ marginal by the full-domain curvature bound. A retained action can be removed and immediately reinserted for this accounting. Summing over the exchange from $`O'`$ to $`S_{\rm gre}`$ gives $`f(O')\le X_{\rm ex}+\alpha U'`$. Each recorded $`f`$ marginal is at least $`q`$ times its singleton, so $`q f(O')\le X_{\rm ex}`$. Each recorded $`g`$ marginal is at least its singleton, and summing upper curvature bounds for the additions of $`O'`$ gives $`r g(O')\le Y_{\rm ex}`$. The weights $`b/\alpha`$ and $`\beta/\alpha`$ are nonnegative and sum to one. Consequently,

```math
\begin{aligned}
r f(O')
&=\frac b\alpha f(O')+\frac\beta\alpha q f(O')
\le X_{\rm ex}+bU',\\ r h(O')
&\le X_{\rm ex}+Y_{\rm ex}+bU'
\le BH'-T'.
\end{aligned}
```

The matching construction gives $`H'\to H`$, $`T'\to T`$, and $`rh(O')\to\mathcal R H`$. This proves the tail bound. After saturating the early column budgets as above, we have $`X+W\le H+(c_\alpha^{-1}-1)T`$. If $`C=1+r(c_\alpha^{-1}-1)`$, the tail bound now yields

```math
\frac YH
\ge \mathcal R-r-r(c_\alpha^{-1}-1)(B-\mathcal R)
=2-q-C(B-\mathcal R).
```

For large $`N`$, $`2-q-Cd_N\gt 0`$. In the added stage construction, $`A/H=Y/(qH)`$. Applying the stronger estimate and letting $`\mathcal R\to R_N`$ gives

```math
d_{N+1}\le\frac{q\,d_N}{2-Cd_N}
=\frac{(q/2)d_N}{1-Cd_N/2}.
```

Set $`u_N=d_N/(q/2)^N`$ and take $`N_0`$ large enough that $`0\lt Cd_N/2\lt 1`$ for $`N\ge N_0`$. Then

```math
u_N\prod_{j=N_0}^{N-1}(1-Cd_j/2)
```

is nonincreasing. The geometric upper bound on $`d_j`$ gives $`\sum_j d_j\lt \infty`$. The product converges to a positive limit, since $`-\log(1-x)\le2x`$ for $`0\le x\le1/2`$. The matching lower bound on $`d_N`$ gives a uniform positive lower bound on $`u_N`$. The displayed sequence therefore has a positive finite limit, as does $`u_N`$. If $`\ell_{\alpha,\beta}=\lim_N u_N`$, then

```math
\Gamma_N-\frac rB=\frac{r d_N}{B R_N},
\qquad
K_{\alpha,\beta}=\frac{r\,\ell_{\alpha,\beta}}{B^2}\in(0,\infty).
```

For $`0\le\alpha\le\beta\lt 1`$ and for $`\alpha=1`$, $`0\le\beta\lt 1`$, the two-label examples already approach the universal bounds $`r/2`$ and $`r/(3-\beta)`$, respectively. Extra labels can have positive capacities and zero-valued actions. The decisive greedy comparisons and the designated comparison value are preserved. Once every feasible marginal is zero, the diminishing $`f`$ marginals stay zero and the $`g`$ singleton and its upper curvature bound are both zero for every still feasible action. Thus the limiting ratios remain the same for every $`N\ge2`$ in these curvature regimes.

## 6. A finite-stage variational formula

Suppose $`0\le\beta\lt \alpha\lt 1`$. Write $`K=N-1`$ for the number of stages before the last label is the only one with room. In each stage $`j=1,\ldots,K`$, choose $`\theta_j\in[0,1]`$ and a scale $`\lambda_j\ge0`$. Define

```math
w(x)=(1-x/2)^\alpha,\qquad
I(\theta)=\int_0^\theta w(x)\,dx,\qquad
Q(\theta)=(1-\theta)w(\theta),\qquad
J(\theta)=I(\theta)+Q(\theta).
```

Use $`I_j,Q_j,J_j`$ for these functions at $`\theta_j`$. For $`i\lt j`$, let $`F_{ij}\ge0`$ be the shared coverage supplied by stage $`i`$ to the comparison actions whose last feasible step is in stage $`j`$. Let $`l_i\ge0`$ be the shared coverage supplied by stage $`i`$ to the final comparison actions, whose total coverage value is $`W\ge0`$. Set $`L=\sum_i l_i`$. The constraints are

**(F1)**

```math
\begin{aligned}
\sum_{j\gt i}F_{ij}+l_i &\le \alpha\lambda_i Q_i
&& (1\le i\le K),\\ \sum_{i\lt j}F_{ij} &\le \frac{\alpha}{q}\lambda_j(2-I_j)
&& (1\le j\le K),\\ L &\le \alpha W .
\end{aligned}
```

**Theorem.** The exact ratio is $`\Gamma_N=r/R_N`$, where

**(F2)**

```math
R_N=
\max\frac{\displaystyle
 \sum_{j=1}^K \lambda_j(2-\beta I_j)
 +(1-\beta/\alpha)\sum_{i\lt j}F_{ij}+rW
}{
\displaystyle
 \sum_{j=1}^K \lambda_jJ_j+
 \int_0^1\max\{qW,(W-L)e^{-\alpha x}\}\,dx
}.
```

The maximum ranges over (F1) and the parameters above with a positive denominator. The weights $`\lambda_j,F_{ij},l_i,W`$ scale together, so we may set the denominator to one. The normalized set is compact. Indeed, $`J_j\ge w(\theta_j)\ge2^{-\alpha}`$, the integral is at least $`qW`$, and (F1) bounds all shared weights using the $`\lambda_j`$. The objective is continuous. There are $`O(N^2)`$ variables. For fixed $`\theta_j`$, maximizing the numerator under the constraint that the denominator is at most one is a convex optimization problem. This formulation has the same optimum by homogeneity.

### The upper bound on the comparison coefficient

Start from the stepwise representation (C1)–(C3) with $`G=0`$. Fix stage $`j`$ and write $`m=m_j`$. The stage has $`2m`$ comparison actions whose last feasible step falls in it. One comparison action uses the same element as each greedy action, and $`m`$ independent comparison actions become infeasible when the stage label fills. These counts include the zero-weight actions in (C1). For a comparison action $`o`$ in this stage, let $`u_o`$ be the total shared coverage it receives from earlier stages and $`d_o`$ the shared coverage it receives in this stage before its last feasible step. Put $`v_o=x_o+y_o-u_o`$, its price at the start of the stage, and define

```math
V=\sum_o v_o,\qquad D=\sum_o d_o,\qquad
H_t=\sum_{a=1}^t b'_a,\qquad H=H_m,
```

where $`b'_a`$ is the greedy price at step $`a`$ of this stage. For $`0\le t\lt m`$, record the price of each of the first $`t`$ same-element comparison actions at its own last feasible step. Its recorded price is at most the corresponding greedy price. The remaining $`2m-t`$ actions each have price at most $`b'_{t+1}`$ before step $`t+1`$. The total decrease from the initial prices to the recorded prices is at most $`D`$ by the definition of $`D`$, and at most $`\alpha H_t`$ by the row budgets of the first $`t`$ steps. It follows that

**(F3)**

```math
V\le H_t+(2m-t)b'_{t+1}+\min\{\alpha H_t,D\},
\qquad 0\le t\lt m.
```

The row budgets also give $`0\le D\le\alpha H`$. When $`H=0`$, (F3) gives $`V=0`$, and we set $`\lambda_j=0`$. Otherwise, put $`k=D/\alpha`$. Choose the unique $`\theta\in[0,1]`$ with

```math
\frac{k}{H}=\frac{I(\theta)}{J(\theta)},\qquad
\lambda=\frac{H}{J(\theta)} .
```

The ratio $`I/J`$ is continuous and strictly increasing from zero to one since $`I`$ strictly increases and $`Q`$ strictly decreases. In particular, $`k=\lambda I(\theta)`$.

To see that $`V\le2\lambda`$, consider the scalar flow

```math
\frac{dy}{ds}=\phi_V(y),\qquad
\phi_V(y)=V-y-\alpha\min\{y,k\},\qquad y(0)=0 .
```

Here $`V\ge0`$ since $`u_o+d_o\le\alpha x_o`$. The solution is nondecreasing. At the end of any interval of length $`v`$, its derivative is at most $`e^{-v}`$ times the derivative at the start. In fact, the slopes of $`\phi_V`$ are $`-1-\alpha`$ and $`-1`$, so wherever the derivative of $`\phi_V(y(s))`$ exists it is at most $`-\phi_V(y(s))`$. Compare this flow with (F3) on the grid $`s_t=-\log(1-t/(2m))`$. For $`u=2m-t`$, a grid step has $`1-e^{-(s_{t+1}-s_t)}=1/u`$. By integrating the derivative bound, the flow adds at most $`\phi_V(y(s_t))/u`$ on this step. The map $`z\mapsto z+\phi_V(z)/u`$ is nondecreasing since $`u\ge2`$. Equation (F3) gives $`H_{t+1}\ge H_t+\phi_V(H_t)/u`$. Induction yields $`H_t\ge y(s_t)`$.

For $`V=2\lambda`$, in the coordinate $`x=2(1-e^{-s})`$, the solution is

```math
y=\begin{cases}
\lambda I(x), &0\le x\le\theta,\\ \lambda[I(\theta)+(x-\theta)w(\theta)], &\theta\le x\le1 .
\end{cases}
```

This follows from $`2-(1+\alpha)I(x)=(2-x)w(x)`$ and $`k=\lambda I(\theta)`$. The endpoint is $`\lambda J(\theta)=H`$. The endpoint strictly increases with $`V`$. For two values $`V_2\gt V_1`$, a first crossing is excluded by the positive derivative difference at equal heights, and the difference of the solutions then has derivative at least $`V_2-V_1-(1+\alpha)(y_2-y_1)`$. Thus $`H\ge y(s_m)`$ implies $`V\le2\lambda`$. Set $`\theta_j=\theta`$ and $`\lambda_j=\lambda`$.

The column bound $`u_o+d_o\le\alpha x_o`$ now gives

```math
v_o\ge(q u_o+d_o)/\alpha,\qquad
r x_o+y_o\le v_o+(1-\beta/\alpha)u_o-\beta d_o/\alpha .
```

Sum over the stage and use $`D=\alpha\lambda_j I_j`$. Its total incoming shared weight is at most $`\alpha\lambda_j(2-I_j)/q`$, and its comparison contribution is at most $`\lambda_j(2-\beta I_j)+(1-\beta/\alpha)\sum_o u_o`$. Its outgoing shared weight is at most $`\alpha H-D=\alpha\lambda_jQ_j`$. These conclusions also hold when $`H=0`$, since the column bound then forces every $`u_o=0`$. Recording each transfer between stages as $`F_{ij}`$ and each transfer to the final comparison actions as $`l_i`$ gives (F1). The denominator in (C3) remains exactly the denominator in (F2). The numerator can only increase under the stage bounds, so the maximum in (F2) is an upper bound on $`R_N`$ in (C3).

### Matching finite instances

Fix feasible parameters with positive denominator. First multiply every shared weight $`F_{ij},l_i`$ by $`1-\varepsilon`$ for $`0\lt \varepsilon\lt 1`$. The row and column inequalities with positive transferred weight then have strict slack. By continuity, we may move all $`\theta_j`$ into $`(0,1)`$ and all $`\lambda_j`$ into $`(0,\infty)`$ by sufficiently small amounts while keeping that slack. Rows and columns of zero transferred weight are feasible because their new right-hand sides are positive. The tail inequality $`L\le\alpha W`$ is preserved with $`W`$ fixed. These perturbations can tend to zero, so it suffices to construct an approaching family for the resulting parameters.

For an integer $`n`$ tending to infinity, give stage label $`j`$ capacity $`m_j=n^j`$. Create $`m_j`$ greedy elements with designated label-$`j`$ actions. Each also has a comparison action on the last label. Create $`m_j`$ further elements with comparison actions on label $`j`$. Fix integers $`1\le p_j\lt m_j`$ with $`p_j/m_j\to\theta_j`$. Inside this stage, start at $`a_1=\lambda_j/m_j`$, and for $`1\le t\le p_j`$ let greedy action $`t`$ share weight $`\alpha a_t/(2m_j-t)`$ with each of the $`2m_j-t`$ comparison actions whose last feasible step is after step $`t`$. These include all the independent comparison actions and the same-element comparison actions of later steps. Thus

```math
a_{t+1}=a_t\left(1-\frac{\alpha}{2m_j-t}\right).
```

For steps after $`p_j`$, the greedy price stays at $`a_{p_j+1}`$ and there is no additional sharing with this stage's comparison actions. If $`d_o`$ is the shared weight for one comparison action within the stage, give that action private coverage so its coverage singleton is $`d_o/\alpha`$. Its initial complementary weight is $`\nu_o^0=a_1-d_o/\alpha\ge0`$. Indeed, $`d_o/\alpha\le a_1\sum_{t=1}^{m_j-1}(2m_j-t)^{-1}\lt a_1`$. After allocating the transfers below, use private coverage to make each greedy singleton equal to its price.

Taking logarithms in the product gives $`a_t/a_1=w((t-1)/m_j)+O(m_j^{-1})`$ uniformly for $`t\le p_j+1`$. The logarithmic error per factor is $`O(m_j^{-2})`$, and the sum of the first-order terms is a Riemann sum for $`\log w`$. Hence the greedy value in stage $`j`$ tends to $`\lambda_j J_j`$. The total within-stage shared weight tends to $`\alpha\lambda_j I_j`$, the available shared weight after step $`p_j`$ tends to $`\alpha\lambda_jQ_j`$, and

```math
\sum_{o\text{ in stage }j}\nu_o^0
=2\lambda_j-\alpha^{-1}\sum_{o\text{ in stage }j}d_o
\longrightarrow\lambda_j(2-I_j).
```

For stage $`j`$, let $`U_j=\sum_{i\lt j}F_{ij}`$. Allocate each $`F_{ij}`$ across its destination comparison actions in proportion to their $`\nu_o^0`$, so action $`o`$ receives total $`u_o=U_j\nu_o^0/\sum_{o'}\nu_{o'}^0`$. Strict slack in the incoming budget ensures $`q u_o/\alpha\le\nu_o^0`$ for all sufficiently large $`n`$. Give this action additional shared coverage $`u_o`$ and private coverage $`q u_o/\alpha`$, reducing its complementary weight to $`\nu_o=\nu_o^0-q u_o/\alpha`$. Its total coverage singleton is now $`(d_o+u_o)/\alpha`$. Once all earlier stages finish, the shared weight $`u_o`$ is covered, so its starting price in stage $`j`$ is again $`a_1`$. Its contribution to $`r f(O)+\sum_{o\in O}\nu_o`$ increases by $`(1-\beta/\alpha)u_o`$.

Distribute each transfer $`F_{ij}`$ uniformly among the $`m_i-p_i`$ source greedy actions after step $`p_i`$, using the destination proportions just described. Use the same source actions to provide the shared weight $`l_i`$ to the final comparison actions. Every shared resource belongs to a single greedy action and a single comparison action. The slack in the outgoing budgets ensures for sufficiently large $`n`$ that each source action uses at most $`\alpha`$ times its coverage singleton as shared resources. The comparison actions satisfy the same bound by their singleton definition. Before any earlier sharing is covered, a comparison action in stage $`j`$ has price $`a_1+u_o\le a_1/q`$.

For the last label, take $`\ell=n^{K+2}`$ comparison elements with coverage singleton $`W/\ell`$ and divide the incoming weight $`l_i`$ equally among them. Let the last label have capacity $`d=\ell+\sum_{j=1}^K m_j`$. Create $`d`$ additional elements with competing actions on that label. Set

```math
p_0=(W-L)/\ell,\qquad
p_{t+1}=\max\{qW/\ell,(1-\alpha/\ell)p_t\},
\qquad 0\le t\lt d .
```

Competing action $`t+1`$ shares a distinct resource of weight $`p_t-p_{t+1}`$ with each final comparison action. Give it private coverage so its singleton is $`p_t+\ell^{-2}`$. Its shared total is at most $`\alpha p_t`$. The last comparison actions have total shared weight $`W/\ell-p_d\le\alpha W/\ell`$ each, so their private coverage is $`p_d`$. This also defines a valid construction when $`W=0`$, with $`p_t=0`$ and singleton $`\ell^{-2}`$ for each competing action.

Let $`f`$ be the resulting weighted coverage function and define

```math
g(X)=\frac{\sum_{o\in X}\nu_o-\beta\max_{o\in X}\nu_o}{r},
\qquad \max\varnothing=0 .
```

Only the early comparison actions have the weights $`\nu_o`$ above. All other weights and all undesignated coverage are zero. Each shared fraction is at most $`\alpha`$, so $`f`$ satisfies the required curvature bound. It is monotone $`N`$-submodular as a monotone coverage function on action subsets restricted to legal assignments. The marginal of a weight $`\nu`$ in a background of maximum weight $`b`$ is $`[\nu-\beta(\nu-b)_+]/r`$, which is nondecreasing in $`b`$ and belongs to $`[\nu,\nu/r]`$. Thus $`g`$ is monotone and orthant-supermodular with curvature at most $`\beta`$.

The prescribed greedy path first fills the stage labels in order. Before step $`t`$ in stage $`j`$, every still feasible comparison action from this stage has price $`a_t`$ for $`t\le p_j`$ and $`a_{p_j+1}`$ afterward. The coverage allocated locally from each previous step was the same for every comparison action still feasible at the current step, and the $`g`$ marginal remains its singleton weight since no previous greedy action has positive weight in $`g`$. The designated greedy action has this same price, and the later greedy actions of the stage have weakly smaller prices. Earlier stages' comparison actions are infeasible by an element conflict or their label capacity. Later stages' actions have singleton at most $`\lambda_{j'}/(q m_{j'})`$ for $`j'\gt j`$, which is $`o(1/m_j)`$ because $`m_j=n^j`$. The smallest greedy price of stage $`j`$ is bounded below by a positive constant times $`1/m_j`$ by the product estimate. The final-label comparison and competing actions have singleton $`O(1/\ell)`$, so they are also smaller. These bounds hold simultaneously for all stages when $`n`$ is large.

Only actions on the last label remain when all $`K`$ early stages have finished. The same-element comparison actions from those stages are now infeasible, and the final comparison actions have price $`p_t`$ after the first $`t`$ competing actions. Competing action $`t+1`$ has marginal $`p_t+\ell^{-2}`$ and is a maximum since the $`p_t`$ are nonincreasing and the competing actions share no resources with one another. Thus the prescribed path is a sequence of weak maxima. Strict choices can be enforced throughout this path. With $`M_n=\sum_j m_j+d`$ steps, give the action prescribed at step $`t`$ the additional private weight $`(M_n-t+1)/M_n^3`$. The total added weight tends to zero. At step $`t`$ each still feasible competing action either has a smaller bonus because it is prescribed later or has no bonus.

To attain the actual curvatures, add two independent elements, with one designated action per element on the same existing label. For their coverage, give each action private weight $`q`$ and the pair a shared resource of weight $`\alpha`$. In $`g`$ give each action singleton one, with additional value $`\beta/r`$ when both are chosen. Scale this independent pair so that the largest $`h`$ marginal from either action is less than $`M_n^{-3}`$. The witness actions then lose to every prescribed greedy choice. Against the background containing the other witness action, their marginal ratios are $`q`$ for $`f`$ and $`r`$ for $`g`$. The curvature definition includes this background regardless of capacity, so both actual curvatures are exact.

In the prescribed comparison assignment all comparison actions can be chosen. The last label has room for all the early same-element comparison actions and the $`\ell`$ final ones. Their coverage resources are mutually disjoint. Its $`r h`$ value tends to the numerator in (F2), since the maximum complementary weight is $`O(1/n)`$, each local baseline contribution tends to $`\lambda_j(2-\beta I_j)`$, and the transfers add $`(1-\beta/\alpha)\sum_{i\lt j}F_{ij}`$. The normalized form of the recurrence is

```math
\ell p_t=\max\{qW,(W-L)(1-\alpha/\ell)^t\}.
```

As $`d/\ell\to1`$, Riemann summation gives the integral in (F2) as the limit of $`\sum_{t\lt d}p_t`$. Both sets of private bonuses tend to zero in total. Therefore greedy tends to the denominator in (F2). The actual optimum is at least the value of the prescribed comparison assignment. This proves the reverse inequality in (F2), with the original $`N`$ labels, exact curvatures, and strict greedy choices.

### The two-label reduction

For $`N=2`$ there are no $`F_{ij}`$. The integral decreases weakly with $`L`$, so one can set $`L=\alpha\min\{\lambda_1Q_1,W\}`$. If $`\lambda_1=0`$, the ratio in (F2) is $`r/c_\alpha\lt 2`$, where $`c_\alpha=(1-e^{-\alpha})/\alpha\gt 1/2`$. A value of $`2`$ is feasible using $`\theta_1=0`$, $`\lambda_1\gt 0`$ and $`W=0`$. We may therefore set $`z=W/\lambda_1`$. If $`z\le Q_1`$, the integral equals $`qW`$ and $`(z-\alpha Q_1)e^{-\alpha x}\le qz`$ for $`0\le x\le1`$. If $`z\ge Q_1`$, the integral is $`\lambda_1\int_0^1\max\{qz,(z-\alpha Q_1)e^{-\alpha x}\}\,dx`$. In both cases (F2) reduces to

```math
R_2=\max_{\theta\in[0,1],\,z\ge0}
\frac{2-\beta I(\theta)+rz}
{J(\theta)+\int_0^1\max\{qz,(z-\alpha Q(\theta))e^{-\alpha x}\}\,dx}.
```
