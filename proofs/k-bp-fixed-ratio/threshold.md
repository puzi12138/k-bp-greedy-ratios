# An explicit threshold for the large-ratio formula

[Main results](fixed-ratio.md) · [简体中文](threshold.zh-CN.md) · [The exact conditional value of a single-label tail](conditional-tail.md) · [An exact two-label formula for sufficiently unequal capacities](large-ratio.md) · [An explicit threshold](large-certificate.md) for $`(\alpha,\beta)=(0.9,0.2)`$

Fix $`0\le\beta\lt \alpha\lt 1`$ and $`r/q\gt M`$, where $`q=1-\alpha`$, $`r=1-\beta`$, and $`M=\max_\theta(2-\beta I)/J`$. For $`0\le\theta\le1`$, use $`w(\theta)=(1-\theta/2)^\alpha`$, $`I(\theta)=\int_0^\theta w(x)\,dx`$, $`Q(\theta)=(1-\theta)w(\theta)`$, and $`J=I+Q`$. Write

```math
c(t)=\frac{1-e^{-\alpha t}}{\alpha},\qquad
c_\alpha=c(1),\qquad
t_0=\frac{-\log q}{\alpha},\qquad
\phi_t(A,B)=\int_0^t\max\{0,B,Ae^{-\alpha x}\}\,dx.
```

At each $`(\theta,z)`$ with $`z\ge0`$, put $`A=z-\alpha\min\{Q,z\}`$, $`B=qz`$, and $`N(\theta,z)=2-\beta I+rz`$. Clipping the loss at $`\alpha z`$ leaves the integrand unchanged, because the constant branch dominates for $`z\le Q`$. For a real $`K\gt 1`$, set $`t_K=K/(K-1)`$ and $`R_K=\max_{\theta,z}N(\theta,z)/(J+\phi_{t_K}(A,B))`$. Let $`R_*`$ be this maximum at horizon $`1`$, with its unique maximizing pair $`(\theta_*,z_*)`$, and put $`D_*=J(\theta_*)+\phi_1(z_*-\alpha Q(\theta_*),qz_*)`$.

The following constants depend only on the curvatures.

```math
R_{\mathrm{cap}}=\max\left\{M,\max_{0\le\theta\le1}
\frac{2-\beta I+rQ}{J+qQ}\right\},\qquad
Z=\frac{2-2\cdot2^{-\alpha}+2c_\alpha\alpha}{2c_\alpha-r},
\qquad \omega=\frac{2^{-\alpha}}4.
```

We have $`R_{\mathrm{cap}}\lt R_*`$. The horizon-$`1`$ quotient on $`z=0`$ and $`z=Q(\theta)`$ has no maximizer of the full problem, because $`z_*\gt Q(\theta_*)\gt 0`$. Compactness of these two sets gives the strict gap.

For the second term of $R_{\mathrm{cap}}$, a trial coefficient $R\ge2$ leads to the maximum of $2-(\beta+R)I-[R(1+q)-r]Q$. The sign of the derivative of the subtracted expression $(\beta+R)I+[R(1+q)-r]Q$ is the sign of $\beta+R-[R(1+q)-r][1+\alpha(1-\theta)/(2-\theta)]$, which increases with $\theta$. The angle in the sign test is therefore an endpoint or the unique stationary point.

If $s=K-1$ satisfies

```math
s\gt \frac1{t_0-1},\qquad
s\gt \frac{qz_*}{D_*(R_*/R_{\mathrm{cap}}-1)},\qquad
R_*Z\,\frac{s+1}{s^2}\le\omega,\qquad s\gt 2^\alpha Z,
```

then the infimum $\Gamma_{\le K}$ over all finite capacity pairs of ratio at most $K$ and the fixed-direction limit $\gamma(1,K)$ both equal $r/R_K$. The last condition already follows from the preceding one. For example, an explicit threshold valid for every $K\ge K_0$ is

```math
a_0=\frac{R_*Z}{\omega},\qquad
K_0=2+\max\left\{\frac1{t_0-1},
\frac{qz_*}{D_*(R_*/R_{\mathrm{cap}}-1)},
\frac{a_0+\sqrt{a_0^2+4a_0}}2,\ 2^\alpha Z\right\}.
```

## A tail bound that allows matches

For $A\ge B\ge0$ and $t\ge1$, use

$$
V_t(A,B)=\min_{0\le X\le A}\bigl[X+\phi_t(A-X,B-X)\bigr].
$$

In a greedy tail of $d$ steps with $\ell>0$ initially feasible comparison actions $D$, let $W=f(D)$, $L=W-f(D\mid S_m)$ for the prefix $S_m$, and let $G$ be their total $g$-singleton value. Then $T\ge V_{d/\ell}(W-L+G,qW+G)$.

To see this, track $u$ tail steps and $v$ comparison actions still left. With $Z'$ the gain so far and $X'$ the part from selected $D$-actions, the candidate inequality is $va\ge\max(0,A',B')$ at the next gain $a$, where $A'=W-L+G-\alpha(Z'-X')-X'$ and $B'=qW+G-X'$. When $u>v$, let $Y$ be the total gain from matching steps still to occur before $u=v$ or $v=0$, whichever comes first. Use the potential $Y+\phi_{u/v}(A'-Y,B'-Y)$. At a match, $Y,A',B'$ all decrease by $a$, so the adjusted arguments stay fixed and $u/v$ increases. If the match makes $v=0$ while $u>0$, the candidate inequality gives $A',B'\le0$ at the new state. Just before this last match $Y=a$, so the old potential equals $a$ and the new one is zero.

On an unmatched step with $v>0$, $Y$ is constant, the first adjusted argument decreases by $\alpha a$, and the horizon decreases by $1/v$. The drop of the integral is at most $a$ at every horizon $u/v\ge1/v$. For a constant initial branch this follows from $va\ge\max(0,A',B')$. Otherwise write $\widehat A=A'-Y$, $\widehat B_+=\max(0,B'-Y)$, and $\epsilon=1/v$. It suffices to check $a=\epsilon\widehat A$, because a further increase in $a$ reduces the new integral by at most the increase times $1-e^{-\alpha(u/v-\epsilon)}$. At the test gain the new integrand is the old one shifted by $\sigma=-\log(1-\alpha\epsilon)/\alpha\ge\epsilon$. The initial interval of length $\sigma$ loses at most $\epsilon\widehat A+(\sigma-\epsilon)\widehat B_+$, and the new end interval of length $\sigma-\epsilon$ restores at least $(\sigma-\epsilon)\widehat B_+$. Once $u\le v$, use the ordinary tail potential with $Y=0$. A matching step then shortens the integration interval from $u/v$ to $t'=(u-1)/(v-1)$, with discarded length $(1-t')/v$ when $v>1$. Its drop is at most $a t'+va(1-t')/v=a$. When $u=v=1$, the old potential is at most $a$. Summing the step bounds gives the advertised $V_{d/\ell}$ inequality by taking $X=Y$ initially. If that value exceeds the initial $A$-argument, the initial sum of matching gains alone is at least $V_{d/\ell}$, since choosing $X=A$ gives $V_{d/\ell}\le A$.

## Evaluating the tail bound at the prescribed horizon

Take $1<t<t_0$, so $c(t)<1$. Let $\tau_t\in(0,t)$ solve $\tau_t-c(\tau_t)=t-1$, and put $b_t=e^{-\alpha\tau_t}>q$. Then

$$
V_t(A,B)=
\begin{cases}
\phi_t(A,B),& B\le b_t A,\\
A-(A-B)(b_t-q)/\alpha,& B>b_t A.
\end{cases}
$$

For $`0\le B\lt A`$, the exponential part of the integrand at $`X`$ has length $`\min\{t,\alpha^{-1}\log((A-X)/(B-X))\}`$ if $`X\lt B`$, and length $`t`$ if $`B\le X\lt A`$. This length increases until it reaches $`t`$. At exponential length $`\tau`$ the derivative of the minimized expression is $`1-t+\tau-c(\tau)`$, an increasing function of $`\tau`$. It vanishes at $`\tau_t`$, since the function is negative at $`0`$ and equals $`1-c(t)\gt 0`$ at $`t`$. The minimizing $`X`$ is zero if $`B/A\le b_t`$. Otherwise it is $`(B-b_t A)/(1-b_t)`$. At this choice the weights on $`A`$ and $`B`$ in the result are $`c(\tau_t)`$ and $`1-c(\tau_t)`$, giving the displayed formula. If $`A=B`$, choosing $`X=A`$ gives the minimum $`A`$, also covered by the formula.

For the variational parameters $`A=z-\alpha\min\{Q,z\}`$, $`B=qz`$, the minimum is $`qz`$ when $`0\le z\le Q`$. If $`Q\gt 0`$, it is affine in $`z`$ on $`[Q,z_c]`$, where $`z_c=b_t\alpha Q/(b_t-q)\gt Q`$, and equals $`\phi_t(A,B)`$ for $`z\ge z_c`$. This follows because $`B/A=qz/(z-\alpha Q)`$ decreases to $`q`$ on $`z\ge Q`$. At $`z_c`$ the two branches agree. On each of the first two intervals the quotient $`N/(J+V_t)`$ is linear fractional in $`z`$, so its maximum occurs at an endpoint. The endpoints $`z=0,Q`$ are bounded by $`R_{\mathrm{cap}}`$, and $`z_c`$ is a value of the quotient with $`\phi_t`$. If $`Q=0`$, the latter quotient applies everywhere. Thus, at $`t=t_K`$,

```math
R_K\le\max_{\theta,z}\frac{N(\theta,z)}{J+V_{t_K}(A,B)}
\le \max\{R_K,R_{\mathrm{cap}}\}.
```

The unrestricted maximizing pair has its constant branch active by time $`1`$. Testing it at $`t_K`$ gives $`R_K\ge R_*D_*/(D_*+qz_*/(K-1))`$. The second threshold inequality therefore makes both ends of the last display equal $`R_K`$.

## Absorbing the count deficit for every finite instance

Let the first label fill on step $m$ and let $d$ slots remain on the other label. Use an optimum $O$ and let $D$ contain as many actions of $O$ on initially unassigned tail elements with the remaining label as possible, up to $d$. Write $\ell=|D|$ and $P=O\setminus D$. Let $H^b=\lambda J$ be the sum of running minimum gains among the first $m$ steps, with the angle and scale from the prefix comparison. Set $\delta=(m-d+\ell)_+/m$. The strengthened prefix comparison gives

$$
rh(O)\le\lambda(2-\beta I+rz)+G-\omega\lambda\delta,\qquad
z=W/\lambda,\qquad L\le\alpha\lambda Q .
$$

Indeed, $|P|\le 2m-m\delta$. For $m\ge2$, one can weaken the denominator in the discrete comparison to $(2-\delta/2)m-i$ on step $i+1$. Its minimum is at least $m/2+1\ge2$. The endpoint of the flow at trial coefficient $2\lambda$ then increases by $\lambda w(\theta)(\delta/2)/(2-\delta/2)\ge\omega\lambda\delta$. The flow endpoint is Lipschitz in the coefficient with constant one, giving the same deficit in the prefix coefficient. If $m=1$ and $\delta=1$, the first-step inequality gives $C=f(P\mid D)+G_P\le H^b$, which gives the stated deficit. At $\delta=0$ the ordinary bound applies.

Suppose the desired lower bound fails, so $rh(O)>R_K h(S)\ge2h(S)$. The ordinary tail bound gives $T\ge c_\alpha(W-L+G)$, and $h(S)\ge H^b+T$. Dropping the prefix penalty above yields

$$
\lambda(2c_\alpha-r)z
<\lambda(2-2J+2c_\alpha\alpha Q)+(1-2c_\alpha)G
\le\lambda(2-2\cdot2^{-\alpha}+2c_\alpha\alpha).
$$

We used $J\ge2^{-\alpha}$, $Q\le1$, and $2c_\alpha>1$. Hence $z<Z$. The same calculation with $G=0$ and the exponential branch of $\phi_{t_K}$ gives $z<Z$ whenever the quotient defining $R_K$ is at least $M>2$. Taking $z=0$ attains $M$ for a suitable angle. Continuity on $[0,1]\times[0,Z]$ therefore gives a maximizing pair, and every maximizing pair has $z<Z$.

For $\ell>0$ let $t=d/\ell$. The capacity constraints give $d\le Km$, and $d-\ell\ge(1-\delta)m$, so

$$
t\ge\frac{K}{K-1+\delta},\qquad
(t_K-t)_+\le \frac{K\delta}{(K-1)^2}.
$$

Allowing all $X\ge0$ in the definition of $V_t$ leaves its minimum unchanged, since the expression is $X$ for $X\ge A$. Thus $V_t$ is nondecreasing in both arguments on $A\ge B\ge0$ and homogeneous. For $G\ge0$, $V_t(A+G,B+G)\ge V_t(A,B)+c_\alpha G$. If $X\ge G$, subtract $G$ from $X$ and retain the extra cost $G$. If $X\le G$, both arguments rise by $G-X$ and the integral rises at least $c_\alpha(G-X)$ over the first unit of time. Also $V_{t_K}(A,B)-V_t(A,B)\le A(t_K-t)_+$, by testing a minimizing $X$ for $V_t$ in the longer potential when $t<t_K$, and by monotonicity otherwise.

Apply these facts with $`A=z-\alpha\min\{Q,z\}`$, $`B=qz`$, using $`W-L\ge\lambda A`$. Then

```math
T\ge\lambda V_{t_K}(A,B)+c_\alpha G
-\lambda z\,\frac{K\delta}{(K-1)^2}.
```

If $\ell=0$, then $W=L=G=0$ and the same displayed bound is immediate. Combining the prefix estimate, the variational bound using $V_{t_K}$, and the tail inequality gives

```math
rh(O)-R_Kh(S)
\le (1-R_Kc_\alpha)G+
\lambda\delta\left[R_K z\,\frac{K}{(K-1)^2}-\omega\right]\le0.
```

The final inequality uses $R_K\ge M>2$, $R_K\le R_*$, $z<Z$, and the third threshold inequality. This contradicts the putative violation for every finite instance, including when $\delta=0$.

## Matching at the same finite $K$

For every maximizing pair $`(\theta_K,z_K)`$, $`z_K\gt Q(\theta_K)\gt 0`$. Indeed, the quotient for $`z\le Q`$ is at most $`R_{\mathrm{cap}}`$. When $`Q=0`$, $`\phi_{t_K}\ge c_\alpha z`$ and the quotient is at most $`\max\{M,r/c_\alpha\}=M`$. Since $`z_K\lt Z`$ and $`K-1\gt 2^\alpha Z`$, the largest new singleton tends to $`z_K/(K-1)\lt 2^{-\alpha}\le w(\theta_K)`$ in the two-label construction at $`(n,\lfloor Kn\rfloor)`$. It has $`\ell=\lfloor Kn\rfloor-n`$ tail comparison actions, so the previous prefix comparisons stay strict and its tail recurrence integrates up to $`t_K`$ in the limit. Its feasible comparison fits both capacities, and the original curvature witnesses remain valid. The greedy value divided by that comparison value tends to $`r/R_K`$. The finite lower bound and the existence of the fixed-direction limit now give $`\Gamma_{\le K}=\gamma(1,K)=r/R_K`$.
