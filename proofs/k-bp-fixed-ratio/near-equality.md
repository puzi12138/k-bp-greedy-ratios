# Exact ratio for proportions close to equality

[Main results](fixed-ratio.md) · [简体中文](near-equality.zh-CN.md) · [The right derivative at equal capacities](derivative.md) · [An explicit scalar equation for positive supermodular curvature](small-scalar.md) · [A certified ratio interval](small-certificate.md) at $`(\alpha,\beta)=(0.9,0.2)`$

Fix $0\le\beta<\alpha<1$ in the positive-tail region $r>qM$, where $q=1-\alpha$, $r=1-\beta$, and $M$ is the equal-capacity coefficient. There is $\delta_0>0$, depending on these curvatures, for which the following formula holds for $0<\delta<\delta_0$. For $F,U\ge0$, let $Y=Y_\delta(F,U)$ be the value at $x=1$ of the solution with $y(0)=0$ to

**(S1)**

```math
y'=\max\left\{
\frac{2-y-\alpha F}{2-x},\ \frac{2-(1+\alpha)y}{2-x},\ \frac{2+U-(1+\alpha)y}{2+\delta-x}
\right\}
\qquad(0\le x\le1).
```

Then the limiting worst ratio for capacities with larger-to-smaller ratio tending to $1+\delta$ and smaller capacity tending to infinity is

**(S2)**

```math
\gamma(1,1+\delta)=\frac{r}{R_\delta},\qquad
R_\delta=
\max_{\substack{F\ge0,\ 0\le U\le\delta\\F+U\le Y_\delta(F,U)}}
\frac{2-\beta F+rU}{Y_\delta(F,U)+qU}.
```

An optimizer has $0<U<\delta$. When $\beta=0$, an optimizer can also satisfy $F+U=Y_\delta(F,U)$.

## Finite-trajectory bounds

Let $a\le b$ be the capacities, $\delta=b/a-1$, and $m\ge a$ the first saturation step. Complete the greedy path with zero-value elements if needed. The tail uses only the remaining label and has $d=a+b-m$ steps. Denote its gain by $T$. Let $D$ consist of as many of the optimum's actions as possible, up to $d$, on the remaining label and on elements unassigned after step $m$. Set $P=O\setminus D$ and $\ell=|D|$. The unrestricted two-label counting argument gives $|P|\le2m$. We also have $|P|+\ell\le a+b\le(2+\delta)m$.

For the first $`m`$ steps put $`b_i=\min_{j\le i}a_j`$, where $`a_j`$ is the actual greedy gain. Put $`H_t=\sum_{i\le t}b_i`$ and $`H=H_m`$. The greedy $`f`$ gain at step $`i`$ is at most $`b_i`$, since that action was feasible at every earlier step and $`f`$ has decreasing marginals. Write $`g_o=g(\{o\})`$ and define

**(S3)**

```math
W=f(D),\quad G=\sum_{o\in D}g_o,\quad U=W+G,\quad
L_t=W-f(D\mid S_t),\quad L=L_m,\quad
F_0=f(P\mid D),\quad C=F_0+\sum_{o\in P}g_o,\quad
F=\min\{F_0,H-L/\alpha\}.
```

For $t<m$, record the $f$ marginal of each $P$ action at $S_t$ if its element is unassigned, and just before assignment of its element otherwise. Let $X_t$ be their sum. Adding the respective $g$ singletons to the recorded marginals bounds an individual record by $b_{t+1}$ in the first case and $b_i$ if recorded at step $i\le t$. The action was feasible at every preceding step, its $f$ marginal could only decrease, and its $g$ marginal was always at least its singleton. If $E$ consists of the steps where a $P$ action is recorded, the record sum is at most $\sum_{i\in E}b_i+(|P|-|E|)b_{t+1}\le H_t+(|P|-t)b_{t+1}$. The original prefix exchange with $D$ held fixed gives $F_0-X_t\le\alpha H_t-L_t$. The singleton curvature floor also gives $F_0-X_t\le\alpha F_0$. Since $L_{t+1}-L_t\le\alpha b_{t+1}$, we have $F_0-X_t\le\alpha F$. Finally, all $D$ actions are candidates at $S_t$, so $U-L_t\le\ell b_{t+1}$. Consequently

**(S4)**

$$
\begin{aligned}
C&\le H_t+(2m-t)b_{t+1}+\alpha F,\\
C&\le (1+\alpha)H_t+(2m-t)b_{t+1},\\
C+U&\le (1+\alpha)H_t+((2+\delta)m-t)b_{t+1}.
\end{aligned}
$$

We also have $0\le L\le\alpha W$, $F+L/\alpha\le H$, and $rh(O)\le C-\beta F+U-\beta W$. The steps of the actual greedy path may mix the labels before first saturation. The count bounds and (S4) use only $m\ge a$ and apply to all such paths.

Here is the additional tail bound used below. If $`\ell\gt 0`$ and $`d\ge(\ell/\alpha)\log(1/q)`$, then $`T\ge A_0=W-L+G`$. Assume $`A_0\gt 0`$, as the bound for $`A_0=0`$ follows from monotonicity. In a tail prefix with gain $`Z`$, of which $`X`$ comes from actions in $`D`$, put $`A=A_0-\alpha(Z-X)-X`$, $`D_*=A_0-Z`$, and let $`v`$ be the number of $`D`$ actions still unselected. While $`D_*\gt 0`$, the original marginal charge inequality gives $`v a_{\rm next}\ge A\ge D_*\gt 0`$. In particular $`v\gt 0`$. The ratio $`s=(A-\alpha D_*)/A`$ is in $`[q,1)`$, since $`D_*\le A`$ and $`A-\alpha D_* = q(A_0-X)`$. Consider the nonnegative potential $`(v/\alpha)\log(1/s)`$, initially $`(\ell/\alpha)\log(1/q)`$. An unmatched step that leaves $`D_*\gt 0`$ keeps $`A-\alpha D_*`$ fixed and decreases $`A`$ by a factor at most $`1-\alpha/v`$, so decreases the potential by at least one. In a matched step $`v`$ decreases by one and

**(S5)**

$$
s'=\frac{s-q a_{\rm next}/A}{1-a_{\rm next}/A}.
$$

If $D_*$ stays positive, $v>1$ and $s<1-\alpha/v$. The right side of (S5) is nondecreasing in $a_{\rm next}/A$. The potential drop is at least

**(S6)**

```math
\frac{-\log s+(v-1)\log\!\left(1+\frac{1-q/s}{v-1}\right)}{\alpha}
\ \ge\ -\frac{v}{\alpha}\log(1-\alpha/v)\ \ge\ 1.
```

For the first inequality, the expression on the left decreases on $s\ge q$, and at $s=1-\alpha/v$ the new ratio is one. If $v=1$, the next step already reaches $Z\ge A_0$. Thus the potential cannot stay positive through $d\ge(\ell/\alpha)\log(1/q)$ steps. If $\ell=0$, the tail inequality is automatic.

The condition for this longer-tail bound holds for every instance with $rh(O)/h(S)\ge M$ when $\delta$ is sufficiently small. To prove it, take any sequence with $\delta\downarrow0$ and these coefficients, normalized by $h(S)=1$. Tracking all of $O$ in the first $a$ steps as in the equal-capacity proof replaces $2a-t$ there by $a+b-t$. The same logarithmic clock gives $rh(O)\le M_\delta H_a$ where

**(S7)**

```math
w_\delta(x)=(1-x/(2+\delta))^\alpha,\quad
I_\delta(\theta)=\int_0^\theta w_\delta(x)\,dx,\quad
J_\delta(\theta)=I_\delta(\theta)+(1-\theta)w_\delta(\theta),\quad
M_\delta=\max_\theta\frac{2+\delta-\beta I_\delta(\theta)}{J_\delta(\theta)}.
```

Thus $M_\delta\to M$, $H_a\to1$, and $T\to0$. The usual tail floor $T\ge qW+G$ gives $U\to0$. If $|P|/m\le2-\eta$ along a subsequence for some $\eta>0$, use the prefix bound before relaxing the count $|P|-t$ and replace it by $(2-\eta')m-t$, with $\eta'=\min(\eta,q/2)$. As in the equal-capacity comparison, the resulting log clock runs to $\log((2-\eta')/(1-\eta'))>\log2$. Every divisor is at least $2-\eta'>1+\alpha$, so the discrete comparison works even for $m=1$. At $C=2\lambda$, with $\lambda=H/J(\theta)$ and $F=\lambda I(\theta)$, the flow has already reached $H$ at $\log2$ and has derivative $\lambda w(\theta)\ge 2^{-\alpha}H$ there. Its additional gain is at least $c_\eta H$ for some $c_\eta>0$ depending only on $\alpha,\eta$. The flow is Lipschitz with constant at most one in $C$, by comparing its slopes in $y$, so $C\le2\lambda-c_\eta H$. It follows that $rh(O)\le M H-c_\eta H+U$, which contradicts $H\ge H_a\to1$. Therefore $|P|/m\to2$. Since $|P|+\ell\le(2+\delta)a$ and $m\ge a$, we obtain $\ell/m\to0$ and $m/a\to1$. Hence $d/m\to1$, proving that every such sequence eventually satisfies the longer-tail condition.

## Upper bound on the comparison coefficient

Consider any sequence with $a\to\infty$ and its capacity ratio tending to $1+\delta$, with $\delta$ sufficiently small. Coefficients below $M$ already satisfy the bound in (S2), since its feasible point with $U=0$ gives $M$. On the others, $U/h(S)$ is uniformly small when $\delta$ is small, by (S7) and the tail floor. Since $C+U\ge rh(O)$, we may normalize to $C=2$ with all variables bounded. The three inequalities (S4) yield $H\ge Y_\delta(F,U)$ in a subsequential limit. Indeed, the forward update at mesh size $1/m$ is increasing in its input because each denominator is at least $m+1$ in (S4). The maximum of the three updates is likewise increasing and has Lipschitz constant at most one. On bounded parameters the fields in (S1) are Lipschitz, so an exact solution has local mesh error $O(m^{-2})$, giving $H\ge Y_\delta(F,U)-O(m^{-1})$ before passage to the limit.

The longer-tail bound and (S3) now give an upper bound

**(S8)**

$$
\frac{rh(O)}{h(S)}\ \le\
\frac{2-\beta F+U-\beta L/\alpha}{H+U-L},
\qquad H\ge Y,\qquad 0\le L\le\alpha\min(U,H-F).
$$

For values at least $M$, the fraction in (S8) increases with $L$, since its derivative has the sign of the fraction minus $\beta/\alpha$. After taking $L=\alpha\min(U,H-F)$, the fraction decreases in $H$ throughout this positive range. When $H\le F+U$ it becomes $(2+U-\beta H)/(qH+\alpha F+U)$, and when $H\ge F+U$ only the denominator depends on $H$. We may set $H=\max(F,Y)$ in this bound. The solution of (S1) is nondecreasing, since all denominators are positive and its right side is positive until it reaches the largest of the three roots of the numerators. If $F>Y$, the first branch has never been active because it is below the second for $y<F$. Reducing $F$ to $Y$ leaves $Y$ unchanged and weakly improves the bound. Thus the relaxed maximum uses $0\le F\le Y$ and takes the form

**(S9)**

$$
\max\frac{2-\beta F+U-\beta\zeta}{Y+U-\alpha\zeta},
\qquad \zeta=\min(U,Y-F).
$$

We next show that this maximum for small $`\delta`$ is achieved with $`\zeta=U`$ and $`0\lt U\lt \delta`$. For compactness divide all variables by $`2+U`$ and use $`\omega=U/(2+U)\in[0,1]`$, $`f_*=F/(2+U)`$, and $`\psi=Y/(2+U)`$. The resulting ODE has bounded solutions and $`\psi`$ is uniformly bounded below by the solution of the third branch alone. The domain $`0\le f_*\le\psi`$ is compact, including its limit points at $`\omega=1`$. At $`\delta=0`$, the third branch is at least the second, and the ODE has drive 1 and cutoff $`f_*+\omega/\alpha`$. Apply the equal-capacity comparison with this cutoff capped at the endpoint $`\psi`$. For $`\zeta_*=\min(\omega,\psi-f_*)`$ the numerator after division by $`2+U`$ satisfies

**(S10)**

```math
1-\beta(f_*+\zeta_*)\ \le\ M\psi+\frac{\beta}{\alpha}(\omega-\alpha\zeta_*).
```

Indeed, the equal-capacity bound is $`1-\beta\min(f_*+\omega/\alpha,\psi)\le M\psi`$, and the quantity inside the minimum exceeds $`f_*+\zeta_*`$ by at most $`\omega/\alpha-\zeta_*`$. The ratio is strictly below $`M`$ if $`\omega\gt 0`$ since $`\omega-\alpha\zeta_*\ge q\omega\gt 0`$ and $`\beta/\alpha\lt M`$. At $`\omega=0`$ the unique maximizing cutoff is $`F=I(\theta_*)`$ with $`Y=J(\theta_*)`$, where $`\theta_*`$ maximizes the equal-capacity quotient. For $`\beta=0`$ this means $`F=Y=I(1)`$, since $`F\le Y`$ has already been imposed. Continuity and compactness therefore give $`U\to0`$, $`F\to I(\theta_*)`$, and $`Y\to J(\theta_*)`$ for any sequence of relaxed maximizers as $`\delta\downarrow0`$.

When $`\beta\gt 0`$, $`\theta_*\lt 1`$ and $`J(\theta_*)-I(\theta_*)\gt 0`$, so the preceding convergence implies $`F+U\lt Y`$ at all such maximizers for small $`\delta`$. When $`\beta=0`$, at a fixed sufficiently small $`U`$ the equation $`F+U=Y`$ has a unique solution by continuity and monotonic decrease of $`Y-F-U`$ in $`F`$. Below this $`F`$ the denominator $`Y+qU`$ is nonincreasing in $`F`$. Above it, the denominator $`qY+\alpha F+U`$ is strictly increasing. For the latter claim, comparison of the fields in (S1) gives $`Y(F+\Delta,U)\ge Y(F,U)-\alpha(\log 2)\Delta`$ for $`\Delta\ge0`$, using that each field is nonincreasing in $`y`$. Hence for $`\beta=0`$ one can choose a maximizer at $`F+U=Y`$. In both cases (S9) now reduces to the ratio in (S2), potentially with $`U\gt \delta`$.

Write $A,B,D$ for the first, second and third fields in (S1). Once $A$ wins, its resulting constant slope $p$ can only increase its advantage over $B$ and over $D$. The signs for these comparisons along that line are the signs of $y-F$ and $\alpha(y-F)-U+\delta p$, respectively. The phase using $A$ is therefore terminal. If $U\ge\delta$, the field $D$ wins over $B$ from $x=0$ until $A$ takes over, since its slope decreases from $(2+U)/(2+\delta)\le U/\delta$. Along $D$, the sign of $A-D$ is the sign of $\alpha(y-F)-U+\delta p$, whose derivative is $\alpha p(2-x)/(2+\delta-x)>0$. A switch, if present, is unique. Denote its time by $t$ and use $t=1$ if there is no $A$ phase. When the switch occurs, writing $s=1-t$, $c=2-t$, $v=y(t)$ and $p=y'(t)$ gives

**(S11)**

$$
F=v-\frac{U-\delta p}{\alpha},\qquad Y=v+sp.
$$

For $\beta>0$ the limiting switch is $\theta_*\in(0,1)$, so it lies in the interior for all sufficiently small $\delta$. Hold that switch time $t$ fixed while varying $U$. On the initial $D$ flow, $v,p$ are linear in $2+U$, hence $F=(2+U)e-U/\alpha$ and $Y=(2+U)j$ for fixed $e,j$ depending on $t,\delta$. The ratio is

**(S12)**

$$
\frac{(2+U)(1-\beta e)+(\beta q/\alpha)U}{(2+U)j+qU}.
$$

Its derivative is strictly negative for ratios above $\beta/\alpha$, as can be seen by dividing both parts by $2+U$. The constraint $F+U<Y$ stays valid under small changes, so no such maximizer can have $U>\delta$.

For $\beta=0$ vary $U$ along $F+U=Y$. In the region where $A$ occurs, the endpoint sensitivities are $Y_U=v/[(2+U)c]$ at fixed $F$, and $Y_F=-\alpha s/c$ at fixed $U$. These follow by propagating the change in $v$ along the $A$ flow. The derivative of $t$ cancels because the two fields agree at the switch. With $F+U=Y$, (S11) gives $(\delta-\alpha s)p=qU$. Therefore the total derivative satisfies

**(S13)**

$$
(2+U)\frac{dY}{dU}=\frac{v+\alpha s(2+U)}{c+\alpha s},\qquad
Y-(2+U)\frac{dY}{dU}=\frac{2qs}{c+\alpha s}.
$$

This makes the derivative of $(2+U)/(Y+qU)$ strictly negative. If $A$ never occurs, $Y$ is proportional to $2+U$, which gives the same sign. The derivatives agree at $t=1$.

At $U=\delta$ the strict derivative statements also apply from below. For $U<\delta$ near $\delta$, the $D$ phase begins at $x_0=2(1-(U/\delta)^{1/\alpha})$, following the $B$ solution $I(x)$ with $C=2$. In the explicit solution of the $D$ field, the derivative with respect to this starting time vanishes at $x_0=0,\ U=\delta$, since the two fields agree there. Thus the relevant derivatives agree on the two sides of $U=\delta$. If an $A$ switch is present, its endpoint derivative likewise agrees because the two fields agree at that switch. This rules out $U=\delta$ in either curvature case. Finally $U=0$ gives $M$, strictly beaten by the light-tail construction when $r>qM$. It follows that (S9) is exactly the maximum in (S2).

## Matching the ODE

Take parameters in (S2) maximizing its objective. Their $U$ satisfies $0<U<\delta$ and their $F$ is positive for small $\delta$. Decreasing $F$ by an arbitrarily small amount, if needed, makes $F+U<Y$ for rounding purposes. Before $A$ starts, $B$ gives the price $w(x)$ until it falls to $u=U/\delta<1$. If it reaches $u$, then $D$ takes over and the price decreases with derivative $-\alpha p/(2+\delta-x)$. The decay in $D$ is slower than that in $B$, so all these prices are at least $w(x)\ge 2^{-\alpha}>q$. The $A$ phase must start at some $t<1$. Otherwise at $x=1$, the inequality $Y-F\ge U>0$ gives $A>B$ and, if $D$ is active with price $p$, gives $\alpha(Y-F)-U+\delta p\ge -q U+\delta p>0$, so $A>D$ there. At the switch the loss already assigned to the new comparisons is $L_{\rm sw}=\max(0,U-\delta p)$, at most $\alpha U$ by $p>q u$. The main comparisons receive the rest of the sharing before the switch, namely $\alpha y(t)-L_{\rm sw}=\alpha F$ by the field equality at $t$. Thus the remaining prefix has available coverage $\alpha(Y-y(t))$ for the new comparisons, and $F+U\le Y$ ensures this suffices to bring their total loss to $\alpha U$.

Use capacities $n,b$ with $b/n\to1+\delta$, restricting to the actual smaller capacity $n$. Let $\ell=b-n$. Use the equal-capacity construction's $n$ greedy actions $(u_i,1)$ and its $2n$ main comparison actions $(u_i,2),(v_i,1)$, each with initial price 1. Put $\ell$ more comparison actions on new elements on label 2, each with initial price $U n/\ell$. At each step before the freeze spend $\alpha$ times the current maximum price in pairwise shared resources, reducing the prices of the still-unblocked comparison actions. First reduce the higher-priced group, then split uniformly across both groups once their prices coincide. The still-unblocked main group after step $i$ has $2n-i$ members and the new group has $\ell$. When the main group alone receives shares the next price is the current price times $1-\alpha/(2n-i)$. Once prices agree, that factor is $1-\alpha/(2n+\ell-i)$. At the crossing one can split the row within the two groups to obtain exact agreement without reversing their order.

Freeze the main prices after $\lfloor tn\rfloor$ rows and spend only enough of the remaining rows' sharing budgets on the new group to make its loss exactly $\alpha U n$. Each row uses separate resources shared only with the designated comparison action. The product recurrences converge to the $B$ and $D$ price curves, with at most one crossing row, and the frozen part gives the $A$ flow. In particular the main shared loss divided by $n$ tends to $\alpha F$. The strict budget slack from the perturbation of $F$ permits the desired new-group loss in all sufficiently large finite instances. On each greedy action use private coverage to bring its singleton to the prevailing price plus a strictly decreasing bonus of size $o(1)$. The rows share at most an $\alpha$ fraction of their singletons. For each main comparison action, take the coverage singleton to be its shared loss divided by $\alpha$, and give the difference to 1 as complementarity weight in $g_w$. These weights are positive because all prevailing prefix prices are greater than $q$. For each new comparison action, take coverage singleton $U n/\ell$ and no complementarity weight. Its private portion is $qU n/\ell$.

Greedy fills label 1 with the designated actions. The regular comparison actions then become infeasible, and the new ones have total remaining gain $qUn$ and can all be selected on label 2. The comparison assignment fits all $2n$ main actions and all $\ell$ new ones. The complementarity term loses only the bounded maximum-weight correction. The designated comparison value multiplied by $r$ and divided by $n$ tends to $2-\beta F+rU$, and greedy value divided by $n$ tends to $Y+qU$. The new actions can lose exactly an $\alpha$ fraction in the compatible background of the prefix, giving actual curvature $\alpha$. The first same-element alternative still has complementarity weight one, and another compatible positive-weight main comparison action gives actual curvature $\beta$. The specified prefix choices are strict after the bonuses, and the tail ties preserve the value. Letting the rounding perturbation go to zero completes the matching proof of (S2).
