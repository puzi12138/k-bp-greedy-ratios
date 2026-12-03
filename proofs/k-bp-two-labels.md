# Greedy K-BP assignment with two labels

**English** · [简体中文](k-bp-two-labels.zh-CN.md)

The later proof determines the exact ratio for all curvature pairs. [Exact two-label theorem and proof](k-bp-two-label-exact.md)

With two labels and a separate capacity for each, greedy admits a strictly stronger size-independent guarantee than the sharp bound for an unrestricted number of labels. The two-label guarantee is exact on a region determined by the two curvatures. The proof uses the first time a label fills and treats the steps on either side of that time separately.

## Model and theorem

An action $`o=(e,i)`$ assigns label $`i\in\{1,2\}`$ to element $`e`$ of a finite ground set. A legal assignment uses each element at most once. The objective $`h=f+g`$ is defined on all legal assignments. Both components are normalized and monotone. The component $`f`$ is bisubmodular, with diminishing marginals under extension of a legal assignment. The component $`g`$ has increasing marginals under such extensions. Write $`f_o,g_o`$ for singleton gains and $`\Delta_o f(X),\Delta_o g(X)`$ for gains on adding $`o`$ to a legal background $`X`$. The full-domain curvatures are

$$
\alpha=1-\min_{X,o:\ f_o>0}\frac{\Delta_o f(X)}{f_o},
\qquad
\beta=1-\min_{X,o:\ \Delta_o g(X)>0}\frac{g_o}{\Delta_o g(X)},
$$

where the minima range over legal additions and an empty minimum is $1$. Throughout the interior result, assume $0\le\beta<\alpha<1$ and put

$$
q=1-\alpha,\qquad r=1-\beta,\qquad b=\alpha-\beta,\qquad B=2+b.
$$

For every legal addition,

$$
q f_o\le\Delta_o f(X)\le f_o,\qquad
g_o\le\Delta_o g(X)\le g_o/r.
$$

These inequalities cover zero singleton gains. A zero $f$ singleton gain forces all of its $f$ marginals to vanish. A positive $g$ marginal for a zero $g$ singleton would give $\beta=1$.

Feasibility imposes positive integer capacities $C_1,C_2$ on the two labels. At each step, greedy fixes a feasible action of maximum $h$ marginal. It continues while a feasible action exists, including at zero gain. Let $\Gamma_2(\alpha,\beta)$ be the infimum of the greedy value divided by the positive optimal value over finite instances with the specified actual curvatures.

For $0\le\theta\le1$, define

```math
w(\theta)=(1-\theta/2)^\alpha,\qquad
I(\theta)=\int_0^\theta w(x)\,dx
=\frac{2[1-(1-\theta/2)^{1+\alpha}]}{1+\alpha},
\qquad
J(\theta)=I(\theta)+(1-\theta)w(\theta).
```

Set

```math
M=\max_{0\le\theta\le1}\frac{2-\beta I(\theta)}{J(\theta)},\qquad
P=B-\frac{B-M}{1+(r/q-M)_+},
\qquad (x)_+=\max\{x,0\}.
```

**Theorem.** One has $2<M<B$ and

**(1)**

$$
\boxed{\displaystyle
\frac rB < \frac rP \le \Gamma_2(\alpha,\beta)\le \frac rM < \frac r2.}
$$

When $r/q\le M$, the exact ratio is $r/M$. This includes every $0\le\beta<\alpha\le\alpha_0$, where $\alpha_0\approx0.5786206361$ is the unique positive root of $\alpha_0^2 2^{1+\alpha_0}=1$. The lower bounds hold for every tie rule. In the constructions, the choices that determine the value have strict gain gaps from competing types of action. The factor $r/B$ is the sharp guarantee when the number of labels may grow. [General K-BP bound](k-bp-greedy.md)

## 1. The first full label

Let $S_t$ be the first $t$ greedy actions, with value $H_t=h(S_t)$ and step gain $a_t=H_t-H_{t-1}$. Let $H$ be the final value and let $O$ be an optimal assignment. We can assume both labels fill. If the ground set is smaller than $C_1+C_2$, add enough elements whose actions have zero gain on either label. Evaluate each component by restricting the assignment to the original ground set. The optimum and curvatures are preserved. Any original greedy run extends to a greedy run on the enlarged ground set by keeping its tie choices and then filling with zero-gain actions.

Rename labels so that label $`1`$ fills first, at step $`m`$. Let $`j=m-C_1`$ be the number of label-$`2`$ actions at that time. The remaining $`d=C_2-j`$ steps use label $`2`$, and their total gain is $`T=H-H_m`$.

Starting with $`E_0=O`$, maintain a feasible assignment $`E_t`$ containing $`S_t`$. If the next greedy action is already in $`E_{t-1}`$, retain it. Otherwise delete any action on the same element, delete an action outside the prefix from the target label if that label is still full, and insert the greedy action. The first $`m`$ steps require at most two deletions each. In the remaining steps all label-$`1`$ slots of $`E_{t-1}`$ are occupied by the prefix. A same-element conflict on label $`1`$ is therefore impossible, and a copy of the proposed action on label $`2`$ would be retained. Hence each remaining step requires at most one deletion.

Charge each action of $O$ at its deletion or at the step when greedy selects it while it is still retained. A deleted action that greedy later inserts keeps its original charge. All inserted actions are protected by the prefix. The exchange ends at the final greedy assignment because the prefix fills both labels. Thus each action of $O$ is charged exactly once. Each charged action is individually feasible at the greedy prefix when charged. Let $X,Y$ be the sums of the charged $f,g$ marginals over all actions of $O$. Since there are at most two charges per step in the first part and one per step in the second,

$$
X+Y\le 2H-T.
$$

Let $F_{\rm ins}$ be the sum of greedy $f$ gains on insertion steps and $X_D$ the sum of $f$ charges at deletions. A deletion costs at most its charged $f$ gain because the remaining exchange background contains the prefix. An insertion gains at least $q$ times its prefix $f$ gain, by the singleton curvature bounds. Summing all changes gives $f(O)-f(S_{C_1+C_2})\le X_D-qF_{\rm ins}$. Retention steps gain $X-X_D$ in the greedy sequence, so $f(S_{C_1+C_2})=F_{\rm ins}+X-X_D$, yielding $f(O)\le X+\alpha F_{\rm ins}$. Summing singleton bounds also gives $q f(O)\le X$ and $r g(O)\le Y$. Take the weighted average of the two bounds for $f$ with weights $b/\alpha$ and $\beta/\alpha$. This gives $r f(O)\le X+bF_{\rm ins}$. Since $F_{\rm ins}\le H$,

**(2)**

$$
r h(O)\le BH-T.
$$

## 2. Reserving comparisons for the remaining steps

Consider the actions of label $2$ in $O$ whose elements are still unassigned at step $m$. Choose a subset $D$ of these actions of size $d$ or, if there are fewer, take all of them. Put $K=O\setminus D$. Match each action of $D$ that greedy selects after step $m$ to its own step. Each other action of $D$ has an element that stays unassigned throughout that part, since all steps there use label $2$. Match these actions to distinct remaining steps. Each matched action was feasible before its step.

When adding $o\in D$ back to $K$, the gain multiplied by $r$ is at most $r f_o+g_o$. The matched greedy gain is at least $q f_o+g_o$, and $r/q>1$. Summing,

**(3)**

$$
r[h(O)-h(K)]\le (r/q)T.
$$

For $`t\lt m`$, let $`K_t`$ be the actions of $`K`$ whose elements have yet to occur in $`S_t`$. At $`m`$, at most $`C_1`$ label-$`1`$ actions and $`j`$ label-$`2`$ actions of $`K`$ remain on unassigned elements, by the choice of $`D`$. Hence $`|K_m|\le m`$. Each step can remove at most one element from this set, so $`|K_t|\le 2m-t`$. Each member of $`K_t`$ is individually feasible at the next step because both labels are still open.

Put $A=rh(K)$ and $F=f(K)$. Consider the legal assignment $Z_t=S_t\cup K_t$. It may exceed a label capacity, which is permitted for evaluating the components. Charge each action of $K$ just before greedy selects its element, or temporarily at time $t$ if it lies in $K_t$. Denote the resulting $f,g$ charges by $X_t,Y_t$. Each completed step accounts for at most one charge. Both labels were feasible at that step, so

$$
X_t+Y_t\le H_t+\sum_{o\in K_t}\Delta_o h(S_t)
\le H_t+(2m-t)a_{t+1}.
$$

To bound the $f$ value, follow $Z_0,\ldots,Z_t$. Each change deletes a conflicting action of $K$ if needed and inserts the next greedy action, unless it is already retained. The same curvature comparison as in Section 1 applies to the deletions and insertions. At the end,

$$
f(Z_t)-f(S_t)\le\sum_{o\in K_t}\Delta_o f(S_t).
$$

If $F_{\rm ins,t}$ is the total greedy $f$ gain of the insertions through $t$, the deletion charges, retention gains and temporary charges therefore give $F\le X_t+\alpha F_{\rm ins,t}\le X_t+\alpha H_t$. The singleton bounds give $qF\le X_t$ and $r g(K)\le Y_t$. Using $rF=F-\beta F=qF+bF$ yields

**(4)**

```math
A\le H_t+(2m-t)a_{t+1}+\min\{\alpha H_t-\beta F,\ bF\},
\qquad 0\le t\lt m.
```

## 3. A bound for every finite prefix

We show that $A\le M H_m$. If $A=0$ this is immediate. Otherwise let $\mu=F/A$, $y_t=H_t/A$, and

```math
R_\mu(y)=1-y-\min\{\alpha y-\beta\mu,\ b\mu\}.
```

Equation (4) gives $y_{t+1}\ge y_t+R_\mu(y_t)/(2m-t)$. Compare it with the solution $y(s)$ of $dy/ds=R_\mu(y)$ starting at $y(0)=0$. Use $s=-\log(1-x/2)$ with $0\le x\le1$. The function $R_\mu$ is continuous, positive at $0$, and has slope $-(1+\alpha)$ for $y<\mu$ and $-1$ for $y>\mu$. Its solution increases toward the unique equilibrium. Along this solution, $R_\mu(y(s+v))\le e^{-v}R_\mu(y(s))$ for $v\ge0$, by the two slopes.

For $x=t/m$ to $x=(t+1)/m$, the time increment is $-\log(1-1/u)$, where $u=2m-t\ge2$. Integration gives an increase of at most $R_\mu(y(s))/u$. The map $y\mapsto y+R_\mu(y)/u$ is increasing because $1+\alpha<2\le u$. Induction on the grid now gives $H_m/A\ge y(\log2)$. This comparison holds for every finite $m$.

Before the solution reaches $y=\mu$, its derivative with respect to $x$ is $(1+\beta\mu)w(x)/2$. After it reaches $\mu$, that derivative is constant and equals its value at the crossing. If the crossing occurs at $x=\theta\in[0,1]$, integration gives

$$
\mu=\frac{I(\theta)}{2-\beta I(\theta)},\qquad
y(\log2)=\frac{J(\theta)}{2-\beta I(\theta)}.
$$

This includes a crossing at the initial point when $\mu=0$. If the crossing lies outside the interval, then $\mu\ge I(1)/(2-\beta I(1))$ and $y(\log2)=(1+\beta\mu)I(1)/2$. This is at least the terminal value at $\theta=1$. The definition of $M$ therefore gives $A\le M H_m$. With (3) we obtain the second estimate

**(5)**

$$
r h(O)\le M(H-T)+(r/q)T.
$$

To bound $M$, write $c=1+b$. Then

$$
R_\mu(y)=1-cy+\beta(\mu-y)_++b(y-\mu)_+\ge1-cy.
$$

Integrating $y'(s)+cy(s)\ge1$ from zero yields $y(\log2)\ge(1-2^{-c})/c$. Each $\theta\in[0,1]$ corresponds to a crossing solution by taking $\mu=I(\theta)/(2-\beta I(\theta))$. It follows that $M\le c/(1-2^{-c})<1+c=B$, since $2^c>1+c$ for $c>1$. The ratio defining $M$ equals $2$ at $\theta=0$ and has right derivative $b>0$ there. Thus $M>2$.

For $H>0$ set $\tau=T/H$. By (2) and (5),

```math
\frac{r h(O)}H\le
\min\{B-\tau,\ M+(r/q-M)\tau\}.
```

If $r/q\le M$, the right side is at most $M$. Otherwise the two lines meet at $\tau=(B-M)/(1+r/q-M)\in(0,1)$, where the smaller of the two is maximized and equals $P$. Since $P<B$, these give the strict improvement in (1). Equation (2) handles $H=0$, which forces $h(O)=0$.

## 4. A two-label construction attaining the upper bound

Take capacities $(n,n)$ and elements $u_1,\ldots,u_n,v_1,\ldots,v_n$. Call $(u_i,1)$ a bad action, and call $(u_i,2)$ and $(v_i,1)$ good actions. Set $(v_i,2)$ to have zero gain. Pick an integer $1\le p<n$ and $0<\varepsilon<1$. Define

$$
l_1=1,\qquad l_{i+1}=l_i\left(1-\frac{\alpha}{2n-i}\right),
\qquad 1\le i\le p.
$$

Use weighted coverage for $f$. For $i\le p$, give $(u_i,1)$ one separate shared resource with each of the $2n-i$ good actions $(u_j,2)$ for $j>i$ and $(v_j,1)$ for all $j$. Each resource belongs to just that pair and has weight $\alpha l_i/(2n-i)$. The bad action also has a private resource of weight $q l_i+\varepsilon$. Each later bad action has only a private resource of weight $l_{p+1}+\varepsilon$. If $L_o$ is the total shared weight of a good action $o$, give it a private resource of weight $q L_o/\alpha$, so its $f$ singleton is $L_o/\alpha$.

Give each good action weight $z_o=1-L_o/\alpha$ and give other actions weight zero. These weights are positive on the good actions because $L_o/\alpha\le\sum_{i=1}^{n-1}1/(2n-i)<1$. Set

$$
g(X)=\frac{\sum_{o\in X} z_o-\beta\max_{o\in X}z_o}{r},
\qquad \max\varnothing=0.
$$

The marginal of an action of weight $v$ at current maximum $z$ is $[v-\beta(v-z)_+]/r$. It is nonnegative and nondecreasing with $z$, with values from $v$ to $v/r$. The unit weight of $(u_1,2)$ and any compatible positive-weight $(v_i,1)$ realize the exact curvature $\beta$. The restriction of weighted coverage on the action set is monotone bisubmodular. Indeed, the meet is the intersection and the bisubmodular join is contained in the ordinary union. A bad action with shared weight $\alpha l_i$ has singleton $l_i+\varepsilon$, so it can lose at most an $\alpha$ fraction. For a good action with $L_o>0$, the maximum loss is $L_o$, an $\alpha$ fraction of its singleton. It attains this loss when all the bad actions that share resources with it are chosen in a legal background. Thus the actual $f$ curvature is $\alpha$.

All good actions start with $h$ gain $1$. Before any good action is chosen, its $g$ gain stays at its singleton value. At the start of step $i\le p$, assuming greedy has chosen the first $i-1$ bad actions, each remaining good action has gain

```math
1-\sum_{j\lt i}\frac{\alpha l_j}{2n-j}=l_i.
```

The bad action $(u_i,1)$ has gain $l_i+\varepsilon$, which also exceeds the gains of later bad actions, since $l_i$ strictly decreases through this part. After step $p$, all remaining bad actions have gain $l_{p+1}+\varepsilon$, while the good actions have gain at most $l_{p+1}$. These bad actions fill label $1$. The remaining feasible actions then have zero gain.

The all-good assignment is optimal. Any feasible assignment can be extended to fill both capacities. A full assignment with $x$ bad actions has $x$ zero actions on the $v$ elements and lacks $2x$ good actions from the all-good assignment. Removing each missing good action loses at least its singleton $h$ value of $1$, since good actions share no coverage resources with one another and the $g$ marginal increases with the background. Adding the $x$ bad actions gains at most $(1+\varepsilon)x$. Thus an assignment with $x>0$ has smaller value than the all-good assignment.

Let $I_p=\sum_{i=1}^p l_i$. The good actions' total singleton coverage value is $I_p$, because the shared weights from bad action $i$ have total $\alpha l_i$. Their total $g$ weight is $2n-I_p$ and their largest weight is $1$. The finite values are

**(6)**

```math
H=I_p+(n-p)l_{p+1}+n\varepsilon,\qquad
r\,\mathrm{OPT}=2n-\beta(I_p+1).
```

Let $n\to\infty$ with $p/n\to\theta$ and $\varepsilon\to0$. Taking logarithms of the product for $l_i$ gives

```math
\log l_i=-\alpha\sum_{j\lt i}\frac1{2n-j}+O(1/n)
=\alpha\log\left(1-\frac{i-1}{2n}\right)+O(1/n)
```

uniformly for $i\le n$, extending the recurrence as needed. The first error comes from summing the quadratic remainders in $\log(1-z)$, and the second from the integral estimate for the sum. Thus $I_p/n\to I(\theta)$ and $H/n\to J(\theta)$. For $\theta=0$ or $1$, take $p=1$ or $p=n-1$ respectively to preserve the actual curvatures. Choosing a maximizer in the definition of $M$ proves $\Gamma_2\le r/M$. This completes (1).

## 5. When the bounds agree

The maximization defining $M$ is one-dimensional. Define

$$
D(\theta)=\frac{\alpha(1-\theta)}{2-\theta}[2-\beta I(\theta)]-\beta J(\theta).
$$

The derivative of $(2-\beta I)/J$ is $w D/J^2$. Since $J'=-\alpha(1-\theta)w/(2-\theta)$,

$$
D'(\theta)=-\frac{\alpha[2-\beta I(\theta)]}{(2-\theta)^2}<0.
$$

When $0<\beta<\alpha$, $D(0)=b>0$ and $D(1)=-\beta I(1)<0$, so the maximizer is the unique interior zero of $D$. When $\beta=0$, the maximizer is $\theta=1$ and

$$
M=\frac{1+\alpha}{1-2^{-(1+\alpha)}},\qquad
qM=\frac{1-\alpha^2}{1-2^{-(1+\alpha)}}.
$$

For fixed $\alpha$, the function $qM/r$ is continuous and strictly increasing in $\beta$. For each fixed $\theta$, differentiation gives

$$
\frac{\partial}{\partial\beta}
\left[\frac{2-\beta I(\theta)}{(1-\beta)J(\theta)}\right]
=\frac{2-I(\theta)}{(1-\beta)^2J(\theta)}>0.
$$

The maximum over the compact $\theta$ interval preserves continuity and strict increase. As $\beta\uparrow\alpha$, the maximizing point tends to $0$, since for $\beta=\alpha$ one has $D(0)=0$ and $D'<0$. Then $M\to2$ and $qM/r\to2$.

Let $\alpha_0\approx0.5786206361$ be the unique root of $\alpha_0^2 2^{1+\alpha_0}=1$ in $(0,1)$. The left side increases strictly on that interval. This is the point at which $qM=1$ for $\beta=0$. Consequently $r/q\le M$ holds in the following regions.

- For $0<\alpha\le\alpha_0$, it holds for all $0\le\beta<\alpha$. At $\beta=0$, the exact ratio is $[1-2^{-(1+\alpha)}]/(1+\alpha)$.
- For $\alpha_0<\alpha<1$, there is a unique $\beta_0(\alpha)\in(0,\alpha)$ satisfying $qM=1-\beta_0(\alpha)$, with $M$ evaluated at $(\alpha,\beta_0(\alpha))$. The bounds in (1) give the exact ratio $r/M$ for $\beta_0(\alpha)\le\beta<\alpha$.

Below this threshold the estimates can leave a gap. The next constructions give additional upper bounds there.

## 6. Constructions with positive gains after the first label fills

Take $n\ge2$ triples of elements $(u_i,v_i,z_i)$ and capacities $(n,2n)$. Give $(u_i,1)$ and $(v_i,2)$ a shared resource of weight $\alpha$ and private resources of weights $q+\varepsilon$ and $q$, respectively, with $0<\varepsilon<1$. Give $(u_i,2)$ and $(z_i,1)$ unit weights in the same function $g$ as in Section 4. All unspecified actions have zero singleton gains. The two curvatures are exact. The coverage singleton of $(v_i,2)$ is $1$ and its marginal is $q$ after $(u_i,1)$. Two compatible unit-weight actions attain the $g$ curvature.

Greedy fills label $1$ with the $u_i$ at gain $1+\varepsilon$ per action. At each of these steps the other actions have gain at most $1$, because no positive-weight action has been chosen. Once label $1$ fills, greedy adds all $(v_i,2)$ at gain $q$ each, with subsequent steps of zero gain. Its value is $n(1+\varepsilon+q)$. A feasible comparison assignment uses all $(v_i,2),(u_i,2),(z_i,1)$, with value $n+(2n-\beta)/r$. Letting $n\to\infty$ and $\varepsilon\to0$ gives

**(7)**

$$
\Gamma_2(\alpha,\beta)\le\frac{r(2-\alpha)}{3-\beta}.
$$

A second version combines this construction with Section 4. Keep the first $`p`$ bad actions of the coverage construction and all its original good actions. Each later bad action $`(u_i,1)`$ shares a new resource of weight $`\alpha l_{p+1}`$ with a distinct new element's label-$`2`$ action. Their private weights are $`q l_{p+1}+\varepsilon`$ and $`q l_{p+1}`$, respectively. The new element's other label has zero gain, and the new actions have zero weight in $`g`$. Set capacities to $`(n,2n-p)`$. Greedy still chooses the same first $`n`$ actions up to ties within the last layer, since each new action has gain at most $`l_{p+1}`$. After label $`1`$ fills, the $`n-p`$ new label-$`2`$ actions give positive gains $`q l_{p+1}`$ each. The comparison assignment can include all original good actions and all these new label-$`2`$ actions. The original witnesses for both curvatures still apply, and the new pairs obey the same curvature bounds.

Thus the greedy value is $I_p+(1+q)(n-p)l_{p+1}+n\varepsilon$. The comparison value equals the all-good value in (6) plus $(n-p)l_{p+1}$. Writing $Q(\theta)=(1-\theta)w(\theta)$, the same limit as before gives, for every $0\le\theta\le1$,

**(8)**

$$
\Gamma_2(\alpha,\beta)\le
\frac{r[I(\theta)+(1+q)Q(\theta)]}{2-\beta I(\theta)+r Q(\theta)}.
$$

The choice $\theta=0$ in (8) recovers (7). For $(\alpha,\beta)=(9/10,1/5)$, (7) gives $11/35$, while $M\le (17/10)/(1-2^{-17/10})<5/2$ gives $r/M>8/25>11/35$. The strict estimate on $M$ follows from $2^{17/10}>2^{5/3}>25/8$. Thus the expression $r/M$ can be strictly above the true ratio outside the region in Section 5. Choosing $\theta=5/16$ in (8) improves this example's upper bound to approximately $0.311335$.

| $(\alpha,\beta)$ | Unrestricted-label ratio | Two-label lower bound | Two-label upper bound | Status |
| --- | ---: | ---: | ---: | --- |
| $(0.5,0)$ | 0.400000 | 0.430964 | 0.430964 | Exact |
| $(0.6,0.2)$ | 0.333333 | 0.363412 | 0.363412 | Exact |
| $(0.9,0.8)$ | 0.095238 | 0.099456 | 0.099456 | Exact |
| $(0.6,0)$ | 0.384615 | 0.415097 | 0.418726 | (8) with $\theta=29/30$ |
| $(0.9,0.2)$ | 0.296296 | 0.301329 | 0.311335 | (8) with $\theta=5/16$ |

The displayed values are rounded. For fixed $\beta<1$, as $\alpha\uparrow1$, (7) and the unrestricted-label lower bound both tend to $r/(3-\beta)$. At $\alpha=1$ the same construction proves the upper bound with $q=0$, and the unrestricted-label bound proves equality. At $\alpha\le\beta<1$, the exact two-label ratio is $r/2$ by the two-label complementarity construction in the general proof. At $\beta=1$, the two-label infimum is zero. [General K-BP bound and boundary constructions](k-bp-greedy.md)

## Related work and verification

Ohsaka and Yoshida give a $1/3$ guarantee for monotone $k$-submodular maximization under separate label capacities. Bai and Bilmes give a curvature bound for sums of submodular and supermodular functions on ordinary sets under intersections of matroids. Singh, Guillory and Bilmes give approximation guarantees under two capacities for their class of simple bisubmodular functions. The first-full-label comparison here applies to the two-component assignment model above. [Ohsaka–Yoshida, Theorem 4.1](https://proceedings.neurips.cc/paper_files/paper/2015/file/f770b62bc8f42a0b66751fe636fc6eb0-Paper.pdf) · [Bai–Bilmes, Theorem 3.7](https://proceedings.mlr.press/v80/bai18a/bai18a.pdf) · [Singh–Guillory–Bilmes, Corollary 1](https://proceedings.mlr.press/v22/singh12/singh12.pdf)

Run the two checkers from the repository root. They verify finite examples and the estimates used above. [Bound checker](../code/verify_kbp_two_label_bounds.py) · [Construction checker](../code/verify_kbp_two_label_examples.py)

~~~text
python code/verify_kbp_two_label_bounds.py
python code/verify_kbp_two_label_examples.py
~~~
