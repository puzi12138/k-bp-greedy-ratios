# The sharp greedy approximation ratio for two label capacities

**English** · [简体中文](k-bp-two-label-exact.zh-CN.md)

The exact formula now extends to every fixed number of labels $N\ge2$. [Fixed-label theorem and proof](k-bp-fixed-labels.md)

## Abstract

Consider maximum-marginal greedy for a sum of a monotone $2$-submodular function and a monotone orthant-supermodular function, with a separate capacity for each label. For each pair of curvatures we determine the worst approximation ratio over finite instances of arbitrary size. The main formula couples the comparison before the first label fills with the gain after it fills. A weighted coverage construction with exactly two labels approaches the formula, including the regime in which the latter gain is a positive fraction of the greedy value.

## 1. Model and result

An action $`o=(e,i)`$ assigns element $`e`$ to label $`i\in\{1,2\}`$. A legal assignment is a set of actions with at most one action per element. Two assignments are compatible if their union is legal. The objective $`h=f+g`$ is defined on all legal assignments. Both $`f`$ and $`g`$ are normalized (zero on the empty assignment), nonnegative and monotone under inclusion. The function $`f`$ is $`2`$-submodular and has diminishing marginals under compatible extension. The $`2`$-submodular inequality is $`f(X)+f(Y)\ge f(X\sqcap Y)+f(X\sqcup Y)`$, where the meet is the action intersection and the join removes both actions on each conflicting element from the union. The function $`g`$ has increasing marginals under compatible extension, also called orthant supermodularity.

Write $`f_o=f(\{o\})`$, $`g_o=g(\{o\})`$, and $`\Delta_o f(X)=f(X\cup\{o\})-f(X)`$ whenever $`o`$ is addable to $`X`$. Let $`\alpha=\kappa_f`$ and $`\beta=\kappa_g`$. With $`q=1-\alpha`$ and $`r=1-\beta`$, the curvature definitions are

```math
q=\min_{X,o:\, f_o\gt 0}\frac{\Delta_o f(X)}{f_o},
\qquad
r=\min_{X,o:\, \Delta_o g(X)\gt 0}\frac{g_o}{\Delta_o g(X)}.
```

The minima range over addable actions and the full legal domain, including assignments beyond the capacity constraints. We use curvature zero for an identically zero component. In particular, $q f_o\le\Delta_o f(X)\le f_o$ and $g_o\le\Delta_o g(X)$. If $r>0$, then $\Delta_o g(X)\le g_o/r$.

The capacities $c_1,c_2$ are positive integers. A legal assignment is feasible if it contains at most $c_i$ actions with label $i$ for both labels. Starting from the empty assignment, greedy adds a feasible action of maximum $h$-marginal at each step, fixes its label, and stops when no feasible action remains. Define $\Gamma_2(\alpha,\beta)$ as the infimum of its value divided by the positive optimal value over finite instances with these actual curvatures and arbitrary positive capacities and over all greedy tie-breaking rules.

For $0\le\beta<\alpha<1$, define the following quantities on $[0,1]$.

```math
\begin{aligned}
w(\theta)&=(1-\theta/2)^\alpha, &
I(\theta)&=\int_0^\theta w(x)\,dx
 =\frac{2[1-(1-\theta/2)^{1+\alpha}]}{1+\alpha},\\ Q(\theta)&=(1-\theta)w(\theta), &
J(\theta)&=I(\theta)+Q(\theta).
\end{aligned}
```

In formulas with a free parameter $\theta$, $I,Q,J$ are evaluated at that parameter. Define $R_*$ by

**(1)**

```math
R_*=\max_{\substack{0\le\theta\le1\\z\ge0}}
\frac{2-\beta I+r z}
{J+\displaystyle\int_0^1\max\{qz,(z-\alpha Q)e^{-\alpha x}\}\,dx}.
```

**Theorem.** The complete ratio is

**(2)**

$$
\Gamma_2(\alpha,\beta)=
\begin{cases}
0, & \beta=1,\\
r/2, & 0\le\alpha\le\beta<1,\\
r/(3-\beta), & \alpha=1,\ 0\le\beta<1,\\
r/R_*, & 0\le\beta<\alpha<1.
\end{cases}
$$

The lower bounds hold for every pair of finite capacities and every tie rule. For each curvature pair, a sequence of finite instances approaches the corresponding bound under every tie rule. The positive-gain construction uses capacity ratios tending to infinity. The result concerns the infimum over variable capacities. The sharp ratio for a prescribed finite capacity pair or capacity ratio is a separate question.

## 2. The prefix up to the first full label

Sections 2–6 assume $0\le\beta<\alpha<1$.

For compatible assignments write $f(U\mid V)=f(U\cup V)-f(V)$. Let $S_t$ be the greedy assignment after $t$ steps, $s_t$ its $t$-th action, $H_t=h(S_t)$, and $a_t=H_t-H_{t-1}$.

We may assume there are enough elements to fill both capacities. If necessary, add elements whose actions leave both functions unchanged. The original greedy path can be followed and extended with zero-gain steps. Removing the added actions from any feasible assignment preserves its objective value and feasibility on the original instance. This operation preserves the curvatures and both values in the ratio.

Relabel so that label 1 fills first, at step $m$. Label 2 then has $d$ vacant places. Set $H=H_m$ and $T=h(S)-H$, where $S$ is the final greedy assignment. Fix an optimum $O$. Among its label-2 actions whose elements are unassigned at $S_m$, choose $D$ of size equal to the smaller of their number and $d$. Set $P=O\setminus D$. The set $D$ is compatible with every greedy prefix. Before step $m$ the elements of $D$ are unassigned, and every step after $m$ uses label 2.

At $S_m$ the number of actions of $P$ on unassigned elements is at most $m$. At most $c_1$ of them have label 1. At most $c_2-d=m-c_1$ have label 2, by the choice of $D$. Thus, at $S_t$ for $t<m$, there are at most $2m-t$ such actions, since each of the remaining $m-t$ steps can assign the element of at most one of them. At this time both labels have room, so each such action is individually feasible.

Define

$$
W=f(D),\qquad L_t=W-f(D\mid S_t)\ (0\le t\le m),\qquad L=L_m,\qquad
F=f(P\mid D),\qquad G_P=\sum_{o\in P}g_o,\qquad G_D=\sum_{o\in D}g_o.
$$

Diminishing marginals and the curvature bound give

**(3)**

```math
0\le L_{t+1}-L_t
=\Delta_{s_{t+1}}f(S_t)-\Delta_{s_{t+1}}f(S_t\cup D)
\le \alpha a_{t+1}\quad(0\le t\lt m),\qquad 0\le L\le\alpha W.
```

For the last inequality, add $D$ in the same order from $S_m$ and from the empty assignment. Each marginal in the first sequence is at least $q$ times the corresponding marginal in the second sequence.

For each action of $P$ whose element is already assigned at $S_t$, record its $f$- and $g$-marginals just before that element was assigned. For every other action of $P$, record the two marginals at $S_t$. Denote the sums by $X_t,Y_t$, respectively. For $0\le t<m$, greedy and the singleton bounds give

**(4)**

$$
X_t+Y_t\le H_t+(2m-t)a_{t+1},\qquad
qF\le X_t,\qquad G_P\le Y_t .
$$

The first bound charges at most one already assigned element per step. For the second, use $F\le\sum_{o\in P} f_o$. To keep track of the loss $L_t$, we also use

**(5)**

$$
F\le X_t+\alpha f(S_t)-L_t.
$$

To prove (5), start with $`D\cup P`$. At step $`i\le t`$, retain $`s_i`$ if the hybrid assignment already contains it. Otherwise remove the action of $`P`$ on that element, if any, and insert $`s_i`$. Before any removal the rest of the hybrid assignment contains $`S_{i-1}`$. The $`f`$-loss of removing the action is therefore at most its recorded $`f`$-marginal. Each insertion has $`f`$-gain at least $`q\,\Delta_{s_i}f(S_{i-1})`$. The final hybrid consists of $`D\cup S_t`$ and the surviving actions of $`P`$ on unassigned elements. Their combined gain over $`D\cup S_t`$ is at most the sum of their $`f`$-marginals at $`S_t`$. Also, $`f(S_t\mid D)=f(S_t)-L_t`$. Summing the changes, and observing that the $`f`$-marginals of the retained actions also appear in $`X_t`$, proves (5). The hybrid at every step is legal, and its value is defined regardless of its label counts.

Now $V_t=H_t-L_t/\alpha$ is nondecreasing from zero by (3). Let

```math
k_0=\min\{F,H-L/\alpha\},\qquad C=F+G_P.
```

From (4) and (5), $`F-X_t\le\alpha\min\{H_t,k_0\}`$. Consequently

**(6)**

```math
C\le H_t+(2m-t)a_{t+1}+\alpha\min\{H_t,k_0\}.
```

The assumption of a positive optimum gives $H>0$. Otherwise the first greedy marginal is zero, all singletons have zero value, and the bounds on both components imply that $h$ is identically zero. Since $0\le k_0\le H$, choose the unique $\theta$ with $k_0/H=I/J$, and put $\lambda=H/J$. The continuous ratio $I/J$ strictly increases from 0 to 1 because $I$ strictly increases, $Q$ strictly decreases, $I(0)=Q(1)=0$, and $J=I+Q$ is always positive.

To bound $C$ for finite $m$, let $x=t/m$, set $s=-\log(1-x/2)$, and compare (6) with the differential equation

```math
\frac{dy}{ds}=C-y-\alpha\min\{y,k_0\},\qquad y(0)=0.
```

After any time interval of length $v$ along the nondecreasing solution, its derivative is at most $e^{-v}$ times its starting value. This follows from the slopes $-1-\alpha$ and $-1$ of the right-hand side as a function of $y$. On a grid step with $u=2m-t$, the time increment is $-\log(1-1/u)$, so the flow adds at most its initial derivative divided by $u$. The discrete map $y\mapsto y+[C-y-\alpha\min(y,k_0)]/u$ is nondecreasing since $u\ge 2$. Applying (6) on each step therefore shows that $H$ is at least the endpoint of the flow.

For $C=2\lambda$, the solution in the $x$-coordinate is $y(x)=\lambda I(x)$ up to $\theta$. It reaches $k_0$ there and then has constant derivative $\lambda w(\theta)$ with respect to $x$. Its value at $x=1$ is $\lambda J=H$. The endpoint strictly increases with $C$, by comparison for this scalar Lipschitz equation. Thus $C\le2\lambda$. As $F\ge k_0=\lambda I$ and $L\le\alpha(H-k_0)$, we have

**(7)**

$$
rF+G_P\le\lambda(2-\beta I),\qquad
L\le\alpha\lambda Q.
$$

## 3. The gain after the first label fills

We prove the finite-instance bound

**(8)**

```math
T\ge\int_0^1\max\{qW+G_D,(W-L+G_D)e^{-\alpha x}\}\,dx.
```

After some of the last $d$ steps, let $Z$ be their total gain and $X$ the part contributed by actions in $D$. Let $c$ be the number of these matched actions, $u$ the number of steps left, and $K=d-c\ge u$. Define

$$
A=W-L+G_D-\alpha(Z-X)-X,\qquad B=qW+G_D-X.
$$

If $`u\gt 0`$, the next greedy gain $`a`$ satisfies $`Ka\ge\max\{0,A,B\}`$. To show $`A\le Ka`$, add all previous unmatched actions of the last $`d`$ steps, in greedy order, to $`S_m\cup D`$. Each such $`f`$-gain is at least $`q`$ times its gain on the greedy path. The resulting assignment can also be obtained by adding the remaining actions of $`D`$ to the current greedy assignment. In the latter order their combined $`f`$-gain is bounded by the sum of their current $`f`$-marginals. It follows that $`W-L`$ is at most the matched $`f`$-gain, plus $`\alpha`$ times the unmatched $`f`$-gain, plus this sum of current marginals. The singleton sum $`G_D`$ is bounded by the matched $`g`$-gain plus the sum of the remaining $`g`$-marginals. Each of the at most $`K`$ remaining actions is individually feasible. Adding the two bounds proves $`A\le Ka`$. The inequality $`qW+G_D\le\sum_{o\in D}(qf_o+g_o)`$ similarly gives $`B\le Ka`$, since each summand is no larger than its actual matched gain or current marginal.

For $0\le t\le1$ define the potential

```math
\mathcal P(A,B,t)=\int_0^t\max\{0,B,Ae^{-\alpha x}\}\,dx,
\qquad t=u/K.
```

When the new greedy action belongs to $D$, the parameters become $A-a,B-a,K-1$. Otherwise they become $A-\alpha a,B,K$. In both cases $u$ decreases by one. We show that the old potential is at most the new potential plus $a$, taking the terminal potential to be zero.

If $`K=1`$, there is just one step left and the potential is at most the gain. Suppose $`K\gt 1`$ and put $`\epsilon=1/K`$. Write $`D_0=\max\{0,A,B\}`$, so $`a\ge\epsilon D_0`$.

**Matched step.** The new integration length is $t'=(t-\epsilon)/(1-\epsilon)$, and $t-t'=\epsilon(1-t')$. Each branch of the integrand falls by at most $a$, and the old integrand is at most $D_0$. Therefore the drop in potential is at most

$$
at'+D_0(t-t')=at'+\epsilon D_0(1-t')\le a .
$$

**Unmatched step.** Let $`B_+=\max\{0,B\}`$. If $`A\le B_+`$, the integrand remains constant at $`B_+`$ and the potential drops by $`\epsilon B_+\le a`$. If $`A\gt B_+`$, it suffices to check $`a=\epsilon A`$. An increase in $`a`$ changes the future potential by at most $`\alpha(t-\epsilon)`$ times that increase, so the gain plus new potential is nondecreasing in $`a`$. At $`a=\epsilon A`$ put

```math
\sigma=-\log(1-\alpha\epsilon)/\alpha\ge\epsilon,\qquad
p(x)=\max\{B_+,Ae^{-\alpha x}\}.
```

The new potential is $`\int_\sigma^{t+\sigma-\epsilon}p(x)\,dx`$. On $`x\ge0`$,
$p(x)\le B_++(A-B_+)e^{-\alpha x}$, which implies

```math
\int_0^\sigma p(x)\,dx\le A\epsilon+B_+(\sigma-\epsilon),
\qquad
\int_t^{t+\sigma-\epsilon}p(x)\,dx\ge B_+(\sigma-\epsilon).
```

Subtracting these estimates bounds the potential drop by $\epsilon A$.

Summing the step bounds yields (8) because the initial potential has $t=1$ and $A=W-L+G_D$, $B=qW+G_D$. The argument also covers $D=\varnothing$, when the claimed bound is zero.

## 4. The variational lower bound

The curvature inequality for $g$ gives $r g(O)\le G_P+G_D$. Using $f(O)=F+W$, (7) implies

$$
r h(O)\le\lambda(2-\beta I)+rW+G_D.
$$

Set $c_\alpha=(1-e^{-\alpha})/\alpha>1/2$ and $z=W/\lambda$. In (8), increasing both $A$ and $B$ by $G_D$ increases the integrand by at least $G_De^{-\alpha x}$. Since $L\le\alpha\lambda Q$,

```math
H+T\ge\lambda\left[J+\int_0^1\max\{qz,(z-\alpha Q)e^{-\alpha x}\}\,dx\right]
  +c_\alpha G_D .
```

At $`z=0,\theta=0`$ the quotient in (1) is 2, and its right derivative in $`\theta`$ there is $`\alpha-\beta\gt 0`$. The quotient tends uniformly to $`r/c_\alpha\lt 2`$ as $`z\to\infty`$. Indeed $`q\lt e^{-\alpha}`$, so for large $`z`$ the exponential branch dominates uniformly. The denominator is bounded below by the positive minimum of $`J`$, and the maximum exists by continuity on a bounded closed parameter set. Thus $`R_*\gt 2`$ and $`c_\alpha R_*\gt 1`$. Comparing the last two displayed bounds yields $`R_*h(S)\ge r h(O)`$.

For fixed $\theta$ and $0\le z\le Q$, the integral in (1) equals $qz$. The quotient on this interval is a linear fractional function and takes its maximum at $z=0$ or $z=Q$. Accordingly, tightness follows from constructing limits for $z=0$ and for $z\ge Q$.

## 5. Matching two-label instances

We use a weighted coverage function on actions for $f$. On the complete action set it is monotone and submodular. Its restriction to legal assignments is $2$-submodular because the $2$-submodular meet is the intersection and the join deletes actions on conflicting elements from the union.

For nonnegative action weights $v_o$, define a complementarity function on legal assignments by

$$
g_v(X)=\frac{\sum_{o\in X}v_o-\beta\max_{o\in X}v_o}{r},
\qquad \max\varnothing=0 .
$$

If the current maximum weight is $`b`$, the marginal of weight $`v`$ is $`[v-\beta(v-b)_+]/r`$, where $`x_+=\max\{x,0\}`$. It increases with $`b`$ and lies in $`[v,v/r]`$. Whenever an action of positive weight can be added to a compatible action of at least that weight, the actual curvature is $`\beta`$.

### Common prefix

Take $n$ pairs of elements $u_i,v_i$, with $n\ge2$. The prefix greedy actions are $b_i=(u_i,1)$. The main comparison actions are $a_i'=(u_i,2)$ and $c_i'=(v_i,1)$. Give label 1 capacity $n$. Choose integers $1\le p<n$ with $p/n\to\theta$ and let

$$
l_1=1,\qquad l_{i+1}=l_i\left(1-\frac{\alpha}{2n-i}\right),\quad
1\le i\le p,\qquad l=l_{p+1}.
$$

For each $i\le p$, give $b_i$ a distinct shared resource of weight $\alpha l_i/(2n-i)$ with each $a_j'$ for $j>i$ and with each $c_j'$. Each of these resources belongs only to the specified pair of actions. Give $b_i$ private weight $q l_i+\varepsilon_n$, where $\varepsilon_n=1/n$. The remaining $b_i$ have total singleton coverage $l+\varepsilon_n$, with their resources specified below.

If a main comparison action $o$ receives total shared weight $b_o$, give it private weight $q b_o/\alpha$. Its coverage singleton is $b_o/\alpha<1$, since

$$
\frac{b_o}{\alpha}\le\sum_{i=1}^{n-1}(2n-i)^{-1}<1 .
$$

Give it complementarity weight $v_o=1-b_o/\alpha$ in $g_v$. All other actions have complementarity weight zero. Each main comparison action has $h$-singleton 1, and the curvature of $g_v$ equals $\beta$ by adding any $c_i'$ to $a_1'$, which has weight 1.

### Zero gain after the prefix

For $z=0$, give label 2 capacity $n$ and give each $b_i$ with $i>p$ its remaining coverage entirely as private weight. Unspecified actions have value zero. At step $i\le p$, the still feasible main comparison actions all have marginal $l_i$, while $b_i$ has marginal $l_i+\varepsilon_n$ and every later $b_j$ has lower marginal. After step $p$ the remaining main comparison actions have marginal $l$, so greedy finishes label 1 with the remaining $b_i$. The main comparison actions are then blocked by element conflicts or the label-1 capacity, and all subsequent greedy gains are zero. The feasible assignment of all $2n$ main comparison actions has value $[2n-\beta(\sum_{i=1}^p l_i+1)]/r$.

### Positive gain after the prefix

Fix $z>0$ with $z\ge Q$. Add $\ell=n^2$ elements, each with a label-2 comparison action, and $d=n+\ell$ more elements, each with a label-2 competing action. Give label 2 capacity $d$. Define

```math
Q_n=(n-p)l/n,\qquad z_n=\max\{z,Q_n\},\qquad B_n=nz_n/\ell .
```

For $i>p$, spread $\alpha l$ of $b_i$'s coverage evenly over separate resources shared with the $\ell$ new comparison actions. Give $b_i$ private weight $q l+\varepsilon_n$. Each new comparison action will have singleton $B_n$, so its marginal after label 1 fills is

$$
y_0=B_n-\alpha nQ_n/\ell\ge qB_n.
$$

For $j=0,\ldots,d-1$, define

```math
y_{j+1}=\max\{qB_n,(1-\alpha/\ell)y_j\}.
```

Give competing action $`j+1`$ an independent shared resource of weight $`y_j-y_{j+1}`$ with each new comparison action. Add private weight to make its singleton $`y_j+\eta_n`$, where $`\eta_n=\min\{n^{-3},(B_n-y_0)/2\}\gt 0`$. This is possible because its total shared weight is at most $`\alpha y_j`$. Give each new comparison action private weight $`y_d`$. Its total coverage is $`B_n`$ by the telescoping sum of all shared weights.

The share of coverage that any action can lose is at most $\alpha$ of its singleton. A main comparison action $c_i'$ receives positive shared weight and loses exactly this fraction in the legal assignment containing the $p$ actions that share with it. Thus $\kappa_f=\alpha$ in both versions of the construction. All unspecified actions are zero.

For sufficiently large $n$, the first $n$ greedy steps are the same as in the zero-gain construction. The new singletons tend to zero, while $l$ is bounded away from zero. Once label 1 fills, every main comparison action is blocked. At step $j+1$ of the last $d$ steps the new comparison actions have marginal $y_j$, and the corresponding competing action has marginal $y_j+\eta_n$. Competing actions share no resources with each other, and their singleton values decrease until the floor $qB_n$ is reached. Any tie among them occurs at this floor, where their shared weights are zero. Thus every tie rule gives the same greedy value.

### Limit and the optimum

The assignment of all main comparison actions together with all new comparison actions is feasible. Their covered resources are mutually disjoint. The total shared weight assigned to the main comparison actions is $\alpha\sum_{i=1}^p l_i$, so their coverage value is $\sum_{i=1}^p l_i$ and their total complementarity weight is $2n-\sum_{i=1}^p l_i$. Writing $I_p=\sum_{i=1}^p l_i$ and $V_n$ for the comparison assignment's value, and using the maximum complementarity weight of 1, we have

**(9)**

$$
rV_n=2n-\beta(I_p+1)+rnz_n,\qquad
h(S)=I_p+(n-p)l+n\varepsilon_n+\sum_{j=0}^{d-1}(y_j+\eta_n).
$$

For the zero-gain version use $z_n=0$ and omit the final sum. Taking logarithms in the product for $l_i$ gives $l_i=(1-(i-1)/(2n))^\alpha+O(1/n)$, uniformly over the prefix. Hence $I_p/n\to I$ and $Q_n\to Q$. For positive $z$,

```math
y_j/B_n=\max\{q,(y_0/B_n)(1-\alpha/\ell)^j\},\qquad
y_0/B_n\longrightarrow 1-\alpha Q/z,\qquad d/\ell\longrightarrow1 .
```

The sum of the $y_j$, divided by $n$, therefore tends to the integral in (1) by Riemann summation. The two perturbation totals vanish after division by $n$. At $\theta=0$ and $\theta=1$ we can use $p=1$ and $p=n-1$, respectively, so all instances still exhibit the actual curvatures.

Choose parameters that maximize (1). Then $`h(S)/V_n\to r/R_*`$. Since $`V_n\le h(O)`$, and the lower bound already holds for the actual optimum of every instance, $`h(S)/h(O)\to r/R_*`$ as well.

## 6. A scalar equation for the ratio

Let $M=\max_{0\le\theta\le1}(2-\beta I)/J$, the value in (1) restricted to $z=0$. If $r/q\le M$, then $R_*=M$, since the integral in (1) is at least $qz$.

Now suppose $r/q>M$. Put

```math
\Phi(s)=\int_0^1\max\{q,se^{-\alpha x}\}\,dx,\qquad
\Psi(s)=\Phi(s)+(1-s)\Phi'(s).
```

For $Q>0$ and $z\ge Q$, the tail integral in (1) is $z\Phi(s)$ with $s=1-\alpha Q/z$. On $q\le s\le q e^\alpha<1$,

$$
\Phi(s)=q+\frac{s-q-q\log(s/q)}{\alpha},
\qquad
\Psi(s)=q+\frac{1-q/s-q\log(s/q)}{\alpha}.
$$

On this interval $\Psi$ strictly increases from $q$ to $c_\alpha$. Beyond it, $\Psi(s)=c_\alpha$. For $R\in[M,r/q]$, let $s(R)$ be the unique solution in $[q,q e^\alpha]$ of $\Psi(s)=r/R$, and set $K(R)=Rq/s(R)$. These expressions are defined since $M>2$ and $c_\alpha>1/2$.

Subtract $R$ times the denominator in (1) from the numerator and maximize over $z$. For $z\le Q$ the $z$-dependent part is $(r-Rq)z$, which is nondecreasing. For $z\ge Q>0$ its derivative is $r-R\Psi(s)$. Thus a maximizing choice is $z=\alpha Q/(1-s(R))$. As $\alpha\Phi'(s)=1-q/s$, substitution gives maximum contribution $(R-K(R))Q$. If $Q=0$, the maximum contribution is zero since $R c_\alpha>r$. Consequently $R_*$ is the unique solution in $(M,r/q)$ of

**(10)**

```math
\max_{0\le\theta\le1}
\bigl\{2-(\beta+R)I(\theta)-K(R)Q(\theta)\bigr\}=0.
```

The left side is continuous. Before elimination it is the maximum of affine functions of $`R`$ with slopes bounded above by $`-\min_\theta J(\theta)\lt 0`$, so it strictly decreases. At $`R=r/q`$, $`K=R\gt M`$, giving a strictly negative value. At $`R=M`$, $`K\lt M`$. For $`\beta\gt 0`$, the prefix quotient decreases as $`\theta`$ approaches 1 from the left, because $`I'=w`$ and $`J'(1)=0`$. A prefix maximizer therefore has $`Q\gt 0`$, giving strict positivity at $`R=M`$. For $`\beta=0`$, the prefix maximizer is $`\theta=1`$. The expression in braces has derivative $`(K-M)w(1)\lt 0`$ there, so moving left gives strict positivity in this case as well. To evaluate the maximization in (10), minimize $`(\beta+R)I+KQ`$. Its derivative has the sign of $`\beta+R-K[1+\alpha(1-\theta)/(2-\theta)]`$, which increases with $`\theta`$. The minimum occurs at an endpoint or at the unique interior stationary point. At $`R=R_*`$ in the positive-tail regime, $`K(R_*)\lt R_*`$, so the derivative is positive at $`\theta=1`$. The maximizing parameter $`\theta_*\lt 1`$ is unique and $`Q(\theta_*)\gt 0`$. The associated parameter $`z_*=\alpha Q(\theta_*)/[1-s(R_*)]\gt Q(\theta_*)`$ is also unique.

| $\alpha$ | $\beta$ | $\theta$ | $s$ | $\Gamma_2(\alpha,\beta)$ |
|---:|---:|---:|---:|---:|
| 0.6 | 0 | 0.966930828007 | 0.407682545848 | 0.418724552302 |
| 0.7 | 0 | 0.794767559573 | 0.335759751434 | 0.403885662135 |
| 0.9 | 0 | 0.323409054481 | 0.136319643297 | 0.361607532598 |
| 0.9 | 0.2 | 0.299925085427 | 0.127180830659 | 0.310748898120 |

For the last row, the matching family has $`J\simeq0.884417`$ and $`z\simeq0.623673`$. When label 1 fills, each of the $`\ell`$ comparison actions has about $`12.72\%`$ of its singleton value left as marginal gain. Over the first $`26.72\%`$ of the remaining steps in the limit, that gain drops to the curvature floor of $`10\%`$. The last $`d`$ steps yield about $`6.80\%`$ of the greedy value.

When $r/q>M$, a positive fraction of greedy value after the first label fills is necessary in any sequence approaching the worst ratio. Equations (7) and (8) give $r h(O)\le M H+(r/q)T$. Thus for every sequence with $h(S)/h(O)\to r/R_*$,

$$
\liminf\frac{T}{H+T}\ge\frac{R_*-M}{r/q-M}>0 .
$$

The loss $L$ must also be a positive fraction. The exponential branch in (8) gives $T\ge c_\alpha(W-L+G_D)$, so $r h(O)\le M H+T/c_\alpha+L\le M(H+T)+L$. This shows $\liminf L/(H+T)\ge R_*-M>0$.

## 7. The boundary cases

For $\beta<1$, a short exchange argument gives the bound

**(11)**

$$
r h(O)\le [2+(\alpha-\beta)_+]h(S).
$$

Maintain a feasible hybrid assignment containing the current greedy prefix, starting from $O$. At a greedy step, retain the chosen action if it is already in the hybrid. Otherwise delete a conflicting action on the same element if present, delete an additional action outside the prefix on the chosen label if its capacity is still full, and insert the greedy action. The greedy action is feasible for the prefix, so such a deletion is possible. By maximality of the final greedy assignment no action outside it remains in the final hybrid.

Charge each action of $O$ once, at its first deletion or, if it survives, at the step that retains it. Let $X_f,X_g$ be the sums of the charged $f$- and $g$-marginals at the corresponding greedy prefixes. At most two actions are charged at any step, and each was individually feasible for that prefix. Hence $X_f+X_g\le2h(S)$. The singleton bounds give $qf(O)\le X_f$ and $r g(O)\le X_g$. If $F_{\rm ins}$ is the sum of the greedy $f$-marginals over insertions into the hybrid, the telescoping deletion and insertion losses give $f(O)\le X_f+\alpha F_{\rm ins}$. Indeed every $f$-loss on deletion is at most the corresponding charge, every $f$-gain on insertion is at least $q$ times the greedy $f$-marginal, and the retained marginals appear both in $X_f$ and in $f(S)-F_{\rm ins}$. If $r\le q$, this gives $rf(O)\le X_f$ directly from the singleton bound. If $r>q$, take a convex combination of the two bounds for $f$ with respective weights $(1-r)/\alpha$ and $(r-q)/\alpha$ on $qf(O)\le X_f$ and $f(O)\le X_f+\alpha F_{\rm ins}$. This gives $rf(O)\le X_f+(\alpha-\beta)F_{\rm ins}$. Adding the bound for $g$ proves (11).

For $0\le\beta<\alpha<1$, the exact two-label ratio is strictly greater than the exchange guarantee in (11). Write $B_0=2+\alpha-\beta$. Once label 1 fills, the exchange charges at most one action per subsequent step. The hybrid already contains all prefix actions on label 1, so any same-element conflict is on label 2 and its deletion also frees a place there. The exchange bound thus improves to $r h(O)\le B_0(H+T)-T$. Also,

$$
B_0J-(2-\beta I)
=[(2+\alpha)I+2Q-2]+(\alpha-\beta)Q.
$$

The bracket is zero at $\theta=0$ and has derivative $\alpha w(\theta)\theta/(2-\theta)>0$ for $\theta>0$. The full expression is positive also at $\theta=0$, so $M<B_0$. With $x=T/(H+T)$, the bound from Section 6 now gives

```math
\frac{r h(O)}{h(S)}\le
\min\{B_0-x,M+(r/q-M)x\}.
```

The right-hand side is continuous on $[0,1]$ and strictly less than $B_0$ at every point. By the matching instances, $R_*<B_0$.

**The case $`0\le\alpha\le\beta\lt 1`$.** Use $`n\ge2`$ element pairs $`u_i,v_i`$ and capacities $`(n,n)`$. Assign complementarity weight 1 to $`(u_i,2)`$ and $`(v_i,1)`$ in $`g_v`$ from Section 5, and add a modular bonus $`1+\varepsilon`$ to each $`(u_i,1)`$. Give other actions weight zero. On an assignment with $`t`$ elements take $`f=0`$ at $`t=0`$ and $`f=\eta[1+q(t-1)]`$ at $`t\ge1`$, for $`\eta\gt 0`$. This nondecreasing concave count function extends to a monotone submodular function of the cardinality of an ordinary action set, so its restriction to legal assignments is $`2`$-submodular. Its actual curvature is $`\alpha`$. The component $`g`$ has actual curvature $`\beta`$, attained on two compatible unit-weight actions. Greedy first fills label 1 with all $`(u_i,1)`$, then fills label 2 with zero-$`g`$ actions. Its $`g`$-value is $`n(1+\varepsilon)`$. The assignment of all unit-weight actions has $`g`$-value $`(2n-\beta)/r`$. Both assignments have the same $`f`$-value. As $`n\to\infty`$ with $`\varepsilon,\eta\to0`$, the ratio approaches $`r/2`$ by (11) and comparison with this feasible value.

**The case $\alpha=1,\ \beta<1$.** Use $n\ge2$ element triples $u_i,v_i,w_i$ and capacities $(n,2n)$. The action $(u_i,1)$ covers a unit resource and a private resource of weight $\varepsilon>0$. The action $(v_i,2)$ covers just that unit resource. Use complementarity weight 1 in $g_v$ for $(u_i,2)$ and $(w_i,1)$, and weight zero elsewhere. Unspecified coverage is also zero. The action $(v_i,2)$ can lose its entire marginal, so the actual curvature of $f$ is 1. Two compatible unit-weight actions certify $\beta$ for $g$. Greedy fills label 1 with all $(u_i,1)$ and then gains zero. Its value is $n(1+\varepsilon)$. Choosing all $(v_i,2),(u_i,2),(w_i,1)$ gives $n+(2n-\beta)/r$. Letting $n\to\infty,\ \varepsilon\to0$ matches (11) at $r/(3-\beta)$.

**The case $\beta=1$.** Take elements $u,v$ with capacities $(1,1)$ and actions $a=(u,1)$, $b=(u,2)$, $c=(v,1)$. Set

```math
g(X)=\varepsilon\,\mathbf 1_{\{a\in X\}}+\mathbf 1_{\{\{b,c\}\subseteq X\}}.
```

This is monotone and orthant-supermodular. Action $`b`$ has singleton zero and marginal 1 in the presence of $`c`$, so the actual curvature is 1. For $`f`$, give assignments of sizes $`0,1,2`$ the respective values $`0,\varepsilon,(2-\alpha)\varepsilon`$. Extending this nondecreasing concave count function with constant values beyond size 2 gives a monotone submodular function on the ordinary action set, so the restriction is $`2`$-submodular. The actual curvature on legal assignments is $`\alpha`$. Greedy starts with $`a`$ and then can only assign $`v`$ to label 2, for value $`(3-\alpha)\varepsilon`$. The feasible assignment $`\{b,c\}`$ has value at least 1. The infimum is zero as $`\varepsilon\downarrow0`$.

## 8. Related results and verification

Ohsaka and Yoshida study maximum-marginal greedy for monotone $k$-submodular objectives under size constraints. Their Theorem 4.1 gives the $1/3$ individual-capacity guarantee, which is the $(\alpha,\beta)=(1,0)$ value in (2). [Ohsaka and Yoshida, NeurIPS 2015](https://proceedings.neurips.cc/paper/2015/hash/f770b62bc8f42a0b66751fe636fc6eb0-Abstract.html)

Bai and Bilmes study curvature guarantees for sums of a submodular and a supermodular function on ordinary sets. Their supplementary Lemma D.2 gives a cardinality-greedy prefix linear program that tracks when the greedy and comparison solutions share an action. The potential in (8) additionally keeps the curvature floor and the loss inherited from the first label. [Bai and Bilmes, ICML 2018](https://proceedings.mlr.press/v80/bai18a.html) · [Supplement](https://proceedings.mlr.press/v80/bai18a/bai18a-supp.pdf)

Theorem 2 in the proceedings version of Matsuoka and Ohsaka states a factor $`1/(1+2c)`$ for the individual-capacity greedy algorithm, with $`c`$ the objective curvature in their Definition 1. A label-modular objective with weights $`\left(\begin{smallmatrix}11&10\\10&1\end{smallmatrix}\right)`$, two elements as rows and two unit-capacity labels as columns, has curvature zero under that definition. Greedy obtains $`12`$ and the optimum is $`20`$. This example contradicts the stated factor at $`c=0`$ for their maximum-marginal rule. [Matsuoka and Ohsaka, ACML 2021](https://proceedings.mlr.press/v157/matsuoka21b/matsuoka21b.pdf)

The references above identify the results used for comparison. We make no claim about priority.

The accompanying Python programs evaluate the scalar equation, enumerate small matching examples, and check the prefix and tail inequalities on reproducible finite trajectories. [Reproduction instructions](../code/k-bp-two-label-exact/README.md)
