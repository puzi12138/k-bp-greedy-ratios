# A mixed-tail construction at capacity ratio $21/20$

[Main results](fixed-ratio.md) · [简体中文](mixed-example.zh-CN.md) · [Exact ratio for proportions close to equality](near-equality.md) · [A certified ratio interval](small-certificate.md) at $`(\alpha,\beta)=(0.9,0.2)`$

Fix $\alpha=9/10$, $\beta=1/5$, $q=1/10$, and $r=4/5$. Write $w(\theta)=(1-\theta/2)^\alpha$, $I(\theta)=\int_0^\theta w$, $Q=(1-\theta)w$, and $J=I+Q$. For capacity ratio $\rho=21/20$, the envelope obtained by letting the original prefix compete with a tail whose singletons are all bounded by its frozen price is

```math
U_{\rm old}=\inf_{\substack{0\le \theta\le1\\0\le z\le w(\theta)/20}}
\frac{r\left[J+\min\left\{z-L,\ \int_0^{21}\max(qz,(z-L)e^{-\alpha t})\,dt\right\}\right]}
{2-\beta I+rz},\qquad L=\alpha\min(Q,z).
```

We show that $U_{\rm old}>100/303$. A construction with some tail comparison actions selected and others displaced, using the same capacity ratio, has limiting worst-case upper bound less than $1600/4851<100/303$.

## Global bound on the old envelope

The integral is at least $21qz\ge z\ge z-L$. For the reciprocal comparison coefficient take the trial value $R=303/125$. At fixed $\theta$, the surplus $2-\beta I+rz-R(J+z-L)$ increases up to $z=Q$ because $r-Rq>0$ and decreases thereafter because $r-R<0$. Its maximum under the cap on $z$ is at $z=\min(Q,w/20)$. Set $\sigma=r-Rq$ and $u=1-\theta/2$. The resulting surplus is

$$
F=2-(\beta+R)I-RQ+\sigma\min(Q,w/20).
$$

On $`u\in[21/40,1]`$, this has the form $`A+(B-Cu)u^{9/10}`$ with $`A=2-2(\beta+R)/(1+\alpha)`$, $`B=R+\sigma/20`$, and $`C=2[R-(\beta+R)/(1+\alpha)]\gt 0`$. Its derivative in $`u`$ has the sign of $`\alpha B-(1+\alpha)Cu`$. The maximum is at $`u_*=551673/990800`$, where $`A=-362/475`$ and $`B-Cu_*=61297/47500`$. The exact power comparison $`u_*^9\lt (5904/10000)^{10}`$ gives

$$
F\le-\frac{362}{475}+\frac{61297}{47500}\frac{5904}{10000}
=-\frac{6407}{29687500}<0.
$$

On $`u\in[1/2,21/40]`$, the same form has $`B=R-\sigma`$ and $`C=2[R-\sigma-(\beta+R)/(1+\alpha)]\gt 0`$. The stationary point $`20997/23054`$ exceeds the interval, so its maximum is at $`21/40`$ and satisfies the preceding negative bound. The entire old envelope thus exceeds $`r/R=100/303`$.

## The mixed construction

Let $n$ tend to infinity through multiples of $1000$, with capacities $(n,21n/20)$. The designated prefix uses label 1 on $n$ elements $u_i$. Use the usual $2n$ main comparison actions, $(u_i,2)$ and $(v_i,1)$ for fresh elements $v_i$. There are also $xn$ high-price tail comparison actions on fresh elements on label 2, where $x=49/1000$, and $yn$ light-price tail comparison actions on other fresh elements on that label, where $y=1/1000$. Both tail groups have pure coverage objectives. With the $n$ main label-2 actions, they fill that label in the comparison assignment.

Take $t_0=3/10$, $\theta=9/10$, $p_0=nt_0$, and $p=n\theta$. Let the unperturbed greedy prefix prices be $l_1=1$ and

```math
l_{i+1}=
\begin{cases}
l_i(1-\alpha/(2n-i)),&i\le p_0,\\ l_i(1-\alpha/(2n-i+xn)),&p_0\lt i\le p,\\ l_i,&p\lt i\lt n.
\end{cases}
```

For $i\le p$, row $i$ shares weight $\alpha l_i$ equally over the individual main comparison columns $(u_j,2)$ for $j>i$ and all $(v_j,1)$. For $p_0<i\le p$, include all $xn$ high-price tail columns in that equal share. Every resource belongs to its row and exactly one comparison column. Give row $i\le p$ enough private coverage to make its singleton $l_i+n^{-2}$. Each main comparison column with a total shared weight $s$ has private coverage $qs/\alpha$ and complementarity weight $1-s/\alpha$. These weights are nonnegative because $s/\alpha\le (n-1)/(n+1)<1$. Use the complementarity function

$$
g(X)=\frac{\sum_{a\in X}\omega_a-\beta\max_{a\in X}\omega_a}{r},
\qquad \max\varnothing=0,
$$

with these weights $\omega_a$ and zero weight elsewhere. Along the greedy prefix the complementarity marginal of each comparison column is its weight.

Put $v_n=l_{p_0+1}$ and $w_n=l_{p+1}$. Each high-price tail column has already shared weight $v_n-w_n$ through step $p$. Its total singleton is $v_n$. Give it private coverage $qv_n$ and share the remaining $w_n-qv_n$ with frozen rows $p+1,\ldots,n$, equally over those rows. For large $n$, $w_n>qv_n$. A frozen row therefore devotes a total of $x(w_n-qv_n)/(1-\theta)\le0.49w_n<\alpha w_n$ to shared coverage. Add a private weight to make its singleton $w_n+n^{-2}$. The high-price columns start at $v_n$, stay below the decreasing greedy price before step $p_0+1$, and thereafter track the unperturbed price through step $p+1$. They weakly decrease further during the frozen rows. The $2n$ main comparison actions also compete at the unperturbed price until they are blocked. Thus greedy picks all prefix rows in their order, with any order among the frozen rows.

Each light-price tail comparison column has singleton $`\eta=1/10000`$ and shares no coverage with the prefix. Give the construction $`(1+y)n`$ new competing actions, one for each remaining slot after the high-price group is selected. These actions use label 2 and have pure coverage. Start the light column price at $`b_0=\eta`$ and set $`b_{j+1}=\max\{q\eta,(1-\alpha/(yn))b_j\}`$. Competing action $`j+1`$ shares $`b_j-b_{j+1}`$ with each light-price column and receives enough private weight for singleton $`b_j+n^{-2}`$. The light-price column receives private weight $`b_{(1+y)n}`$. This is the same pairwise-resource recurrence used for the ordinary tail construction.

All light-price singletons and competing singletons are strictly below the prefix prices for large $n$. After label 1 fills, the high-price columns have residual price $qv_n>\eta+n^{-2}$ and greedy selects all of them before the competitors. They do not change the light group. Greedy then selects the competing actions in order and uses all label-2 capacity while leaving the light-price group unselected. If competing actions tie at the floor, they have no shared coverage and their order has no effect. The competing gains total at most $(1+y)n(\eta+n^{-2})$.

Every loss of coverage for an action is at most an $\alpha$ fraction of its singleton by the per-row and per-column budgets. A main $(v_i,1)$ column loses precisely this fraction when all its shared coverage is taken by the compatible active prefix. The complementarity marginal for weight $\omega$ is in $[\omega,\omega/r]$ and increases with the maximum weight already selected. Action $(u_1,2)$ has weight $1$, so a compatible $(v_i,1)$ column of positive weight has marginal $\omega/r$ against it. These witnesses give the actual curvatures over the full legal assignment domain.

## Separation by rational inequalities

Taking logarithms in the recurrence for $l_i$ gives the prefix-price limit $w(t)$ on $0\le t\le t_0$ and $v[(2+x-t)/(2+x-t_0)]^\alpha$ on $t_0\le t\le\theta$. Write

```math
v=(17/20)^{9/10},\qquad w_*=[(17/20)(1149/1749)]^{9/10},\qquad
I_h=\frac{2+xv-(1149/1000)w_*}{19/10}.
```

Here $`w_*`$ is the frozen price in this construction and $`I_h`$ is the total active prefix integral. The high-price group receives $`xn(v_n-w_n)`$ shared weight before the freeze. Subtracting this from the total active-row shared weight gives the main comparison coverage per $`n`$, namely $`I_{\rm main}=I_h-(x/\alpha)(v-w_*)`$ in the limit. The comparison value multiplied by $`r/n`$ tends to $`E=2-\beta I_{\rm main}+r(xv+y\eta)`$. The greedy value divided by $`n`$ has upper limit

$$
H=I_h+(1-\theta)w_*+qxv+(1+y)\eta.
$$

The exact rational comparisons $`(17/20)^9\lt (8640/10000)^{10}`$ and $`[(17/20)(1149/1749)]^9\gt (5919/10000)^{10}`$ give $`v\lt 8640/10000`$ and $`w_*\gt 5919/10000`$. For $`R'=4851/2000`$, the coefficient of $`v`$ in $`E-R'H`$ is $`-100911629/3420000000\lt 0`$, and that of $`w_*`$ is $`45632981/34200000\gt 0`$. Substituting the two rational bounds yields

$$
E-R'H\ge\frac{399473671}{1140000000000}>0.
$$

Hence the upper limit of the greedy-to-optimum ratio for this family is at most $rH/E<r/R'=1600/4851$. The high-price group starts sharing in the active prefix, and the frozen rows have enough spare capacity for its remaining coverage loss. The light-price group permits a mixed greedy tail while preserving the strict separation.
