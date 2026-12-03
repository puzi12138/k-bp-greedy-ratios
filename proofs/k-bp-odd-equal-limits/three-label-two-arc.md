# A two-equation positive-tail branch for three equal capacities

[简体中文](three-label-two-arc.zh-CN.md) · [Theorems and certificates](README.md)

Let $`\Gamma_{3,n}(\alpha,\beta)`$ be the worst greedy ratio for three labels of capacity $`n`$ with actual curvatures $`\alpha,\beta`$. Write $`\gamma_3^{\rm eq}=\lim_{n\to\infty}\Gamma_{3,n}`$. This note gives two scalar equations and an optimality certificate for a region of the positive-tail problem. The region includes a neighborhood of $`(\alpha,\beta)=(9/10,1/5)`$. At that point,

```math
0.30792656294111\lt \gamma_3^{\rm eq}\lt 0.30792656294113.
```

The certificate starts from the published finite ordered-cut formula. [Finite ordered-cut theorem](https://github.com/puzi12138/k-bp-greedy-ratios/blob/cdf882df616f94eb1475fa1c04013dfad5fa475c/proofs/k-bp-finite-branches/three-ordered-profiles.md)

## 1. Two equations

Assume $`0\le\beta\lt \alpha\lt 1`$. Put $`a=\alpha`$, $`q=1-a`$, $`\mu=1-\beta/a`$, $`m=1+a`$, $`\nu=m/a`$, and $`c=q^{1/a}`$. For two scalars $`0\lt h\lt 1`$ and $`c\lt d\lt 1`$, define

```math
\begin{aligned}
\ell&=d^{-1}\exp((d-1)/c),&
A&=\left(\frac{a q h^{-\nu}d^{1-m}}{-\log h}\right)^{1/m},&
U&=qA^{-a},\\ z&=Ud^{-a},&
u&=U\ell^a,&
f&=qu,\\ y&=1-\ell,&
v&=1-c\ell,&
s&=3+h^{1/a}(A\log h/a-3),\\ C&=\frac{q m^2}{h^{-\nu}(d\ell)^{-m}-1-qm},&
S&=C(h^{-\nu}-1)/m.&
\end{aligned}
```

Let

```math
H_0
=h+3(1-h)-\frac{3(1-h^\nu)}{\nu}
+\frac A a\left(\frac{h^\nu-1}{\nu^2}-\frac{h^\nu \log h}{\nu}\right).
```

**Theorem.** If $`0\lt s\lt 1`$, $`q\lt u\lt z\lt h\lt 1`$, $`C\gt 0`$, and

**(1)**

```math
\begin{aligned}
mH_0+h&=3-z-\frac A\nu(1-z^\nu),\\ \mu\big[S+(1-s)(C+mS)\big]&=1,
\end{aligned}
```

then

**(2)**

```math
\gamma_3^{\rm eq}=\frac{1-\beta}{R},
\qquad R=1+\mu(a+C).
```

The lower guarantee permits every tie rule. A sequence with exact curvatures, equal integer capacities and strictly greedy choices gives the matching limit. If more than one root satisfies these hypotheses, each gives the same value in (2).

## 2. Candidate prices and minimum cuts

Use times $`t\in[0,2]`$, giving the three-label comparison-deadline distribution a mass one atom at time $`1`$ and uniform density one. The head price $`b(t)`$ decreases on $`0\le t\le s`$. Its inverse is

**(3)**

```math
t(p)=3+p^{1/a}\left(A\log(p^{1/a})-3\right)
\qquad(h\le p\le1).
```

It stays at $`h`$ through the deadline atom, and jumps down to $`z`$ just afterward. Write the tail price as $`p(x)`$ at elapsed tail time $`x=t-1`$. The tail has these three pieces.

- For $`0\le x\le y`$, set $`p(x)=Uw^a`$ with $`x=1+w(c\log(w/\ell)-1)`$ and $`\ell\le w\le1/d`$.
- For $`y\le x\le v`$, set $`p(x)=U(1-x)^a`$.
- For $`v\le x\le1`$, set $`p(x)=f`$.

The inverse derivative on the first tail piece is $`c-[1-c\log(w/\ell)]\lt 0`$ because $`d\gt c`$. The quantity $`\log\ell`$ increases to zero as $`d`$ increases from $`c`$ to $`1`$, so $`\ell\lt 1`$. The condition $`q\lt u`$ gives $`A\lt \ell`$. The derivative of (3) with respect to $`p^{1/a}`$ is then $`A\log(p^{1/a})+A-3\lt 0`$. The conditions $`qz\lt u`$ and $`h\gt z\gt u`$ place every threshold price $`q b(t)`$ from the active head and the first tail piece in the middle tail piece. Its endpoint in full time is $`k(t)=2-A b(t)^{1/a}`$. On the middle tail piece take $`k(t)=2`$.

Write $`M(t)=t+\mathbf 1_{\{t\ge1\}}`$, $`H=\int_0^2 b(t)\,dt`$, and $`\phi(p,b)=\min(p-b,ab/q)`$ for $`p\ge b`$. The cut beginning at $`t`$ has value

**(4)**

```math
F(t)=a\int_0^t b+\int_{(t,2]}\phi(b(t),b(i))\,dM(i).
```

At time $`1`$, the definition uses the left price at the atom and admits the separate right limit. On a decreasing piece, away from switching points, the derivative is $`a b+(M(k(t))-M(t))b'`$. Differentiating (3) and the two tail formulas shows that this derivative is zero on both decreasing arcs of the tail and on the decreasing head. On either plateau the cut grows at rate $`ab`$.

The values at the first head and tail starts are $`2-H_0-h+\Phi(1)`$ and $`aH_0+\Phi(z)`$, respectively, where $`\Phi(p)=\int_0^1\phi(p,p(x))\,dx`$ for $`p\ge z`$. The head integral is $`H_0=h+\int_h^1 t(p)\,dp`$. For $`z\le p\le1`$, $`\Phi'(p)=1-Ap^{1/a}`$. Thus the first equation of (1) equates the two starting cuts, which attain the minimum $`W`$. Every decreasing piece gives this same $`W`$. The deadline atom contributes $`h`$ to the effective comparison value, so the coefficient of the candidate is $`(H+h+\mu W)/H`$.

## 3. A dual measure

For a cut start $`e`$ and endpoint $`k`$, the coefficient of a unit price drop at time $`t`$ is

**(5)**

```math
T_{e,k}(t)=
\begin{cases}
at,&t\lt e,\\ ae+(M(k)-M(t))_++(a/q)(M(t)-M(k))_+,&t\ge e .
\end{cases}
```

Here $`x_+=\max(x,0)`$. All selected head endpoints are strictly inside the tail, and all selected starts have zero mass at time $`1`$. Let $`\Lambda`$ be a probability measure on the active starts. Its cumulative start and endpoint masses at time $`t`$ are $`L(t)`$ and $`E(t)`$. With a density on the decreasing arcs, the dual residual

```math
\mathcal D(t)=M(t)-Rt+\mu\int T_{e,k(e)}(t)\,d\Lambda(e)
```

has derivative, off the deadline atom,

**(6)**

```math
\mathcal D'(t)=\mu\left[-C-mL(t)+E(t)/q
+(M(k(t))-M(t))L'(t)\right].
```

On a plateau the final summand is zero. The first two branches of (5) have a jump of $`M(k)-M(e)`$ at the start $`e`$. Integrating this jump over start density gives the final summand of (6). All remaining slopes follow from (5) on either side of $`k`$.

On the head set $`L(t)=C(b(t)^{-\nu}-1)/m`$ for $`0\le t\le s`$, and hold the mass at $`S`$ through the head plateau. There is no endpoint mass yet. Equations (3) and (6) give $`\mathcal D=0`$ on $`[0,s]`$. The residual then decreases at rate $`-\mu(C+mS)`$. At $`t=1`$ it jumps by $`1-\mu S`$, and the second equation of (1) gives $`\mathcal D(1)=0`$.

For the tail, denote the cumulative quantities at time $`1+x`$ by $`L_t(x)`$ and $`E_t(x)`$. Use $`J=C+mL_t-E_t/q`$ and $`J_0=C+mS`$. There are no endpoints in $`0\le x\le y`$ since $`q\lt u`$. On this initial piece set $`C+mL_t(x)=J_0(z/p(x))^\nu`$. This gives a nonnegative additional start density, and

**(7)**

```math
L_t(y)=\frac{C h^{-\nu}(d\ell)^{-m}-C}{m}=q(C+m).
```

The starts in the head and the initial tail piece already determine $`E_t`$ throughout $`[0,v]`$ by pushing their weights forward to their finite endpoints. All other starts will have endpoint $`2`$. Put

**(8)**

```math
J(x)p(x)^\nu=
J_0z^\nu-\frac1q\int_0^x p(w)^\nu\,dE_t(w),
\qquad
L_t(x)=\frac{J(x)-C+E_t(x)/q}{m}.
```

At a finite endpoint, its tail price is $`q`$ times the price of the start. Changing variables to starting prices, the integral in (8) at $`v`$ is

```math
q^\nu\left[\frac C a(-\log h)+\frac{J_0z^\nu}{a}\log(z/u)\right].
```

The definitions give $`c\log(z/u)=a(1-d)`$ and $`z^\nu=c h^\nu(-\log h)/(ad)`$. The right side of (8) is therefore zero at $`v`$. As the integral is nondecreasing, $`J\ge0`$ on $`[0,v]`$. With the initial and middle tail formulas,

```math
D(x):=M(k(1+x))-M(1+x)=-a p(x)/p'(x)\gt 0.
```

Differentiating (8) gives $`L_t'=J/D`$. This extends the already chosen initial density and gives (6) with zero derivative on the tail arcs. All finite endpoints have arrived by $`v`$, giving $`E_t(v)=L_t(y)`$. Equations (7)–(8) then give $`L_t(v)=1`$. After $`v`$ both cumulative masses stay constant up to time $`2`$, and (7) gives slope zero there. The kernel (5) is continuous at $`t=2`$ because no start occurs there and there is no deadline atom there. The density is bounded since $`D`$ has a positive lower bound on the active arcs. This completes the construction of $`\Lambda`$, with $`\mathcal D\le0`$ everywhere and equality on the support of candidate price drops.

The drop measure of the candidate includes drops $`h-z`$ at $`1`$ and $`f`$ at $`2`$. Its integration against $`t`$ gives $`H`$, and against $`M(t)`$ gives $`H+h`$. Its integration against (5) gives (4) for the chosen endpoint. Integrating $`\mathcal D=0`$ on this support, with all dual starts attaining $`F=W`$, yields $`H+h+\mu W=RH`$.

## 4. Passage to integer capacities

In the finite problem, let $`D_n=2n`$, $`M_n(j)=j+n\mathbf 1_{\{j\ge n\}}`$. A price drop at row $`j`$ contributes the finite cut coefficient in equation (3) of the ordered-cut formula, with prefix term $`a(e-1)`$ for $`e\le j`$. Use the preceding measure with indices $`e_n=\lfloor ne\rfloor+1`$ and $`k_n=\lfloor nk(e)\rfloor`$, assigning $`k_n=2n`$ at endpoint $`2`$. For sufficiently large $`n`$ these satisfy $`e_n\le k_n`$, since there is a positive gap between the starts and their endpoints on all three arcs. Finite endpoints in the tail stay separated from the deadline atom.

For $`e\gt j/n`$ the scaled coefficient at row $`j`$ is exactly $`aj/n`$, agreeing with (5). At $`e\lt j/n`$ it differs from (5) by $`O(1/n)`$ uniformly in $`j`$. Bounded density gives mass $`O(j/n)`$ to the latter starts. Consequently the integrated coefficient error is $`O(j/n^2)`$ after division of the finite coefficients by $`n`$. The resulting finite dual gives the upper bound $`R+O(1/n)`$ on the inverse coefficient for every nonincreasing nonnegative price vector. The finite singleton subtraction $`-\beta b_1`$ only strengthens this upper bound.

For the reverse direction, sample the candidate at row times $`j/n`$, with $`b_n=h`$. The cut Riemann sums, divided by $`n`$, approximate (4) uniformly over the finite start indices. The continuous portion of each sum has a uniform $`O(1/n)`$ error by bounded variation of the monotone prices and the piecewise linear function $`\phi`$. The extra $`n`$ columns at $`j=n`$ give the deadline atom exactly, with contribution zero at a start at the atom. A sample in the first head arc attains $`W+O(1/n)`$, and every cut is at least that value up to $`O(1/n)`$. The initial singleton subtraction vanishes after division by $`n`$. The finite deadline realization for each price vector supplies instances with exactly the three integer capacities, strict greedy choices and actual curvatures approaching the resulting coefficient. This proves (2).

## 5. An exact root bracket at $`(9/10,1/5)`$

The accompanying [standard-library certificate](certify-three-label-two-arc.py) checks a contraction on the box of radius $`10^{-16}`$ about the rational center

```math
(h,d)= (0.835718218292539438216,\quad 0.998843880895776673316).
```

Let $`F`$ be left minus right in (1), and use the rational matrix

```math
B=\begin{pmatrix}
0.361605066095&0.000702094850\\ -0.037223826567&0.008413032057
\end{pmatrix}.
```

In the maximum norm, the interval check gives $`\|BF(\text{center})\|\lt 10^{-19}`$ and $`\sup\|I-BF'\|\lt 10^{-8}`$. The map $`x\mapsto x-BF(x)`$ sends the box into itself and is a contraction. The matrix $`B`$ is invertible, so its fixed point is a root of (1). The strict profile conditions hold on the box. The script encloses all operations by directed decimal intervals, with outward neighbors of the correctly rounded exponential and logarithm. Evaluating (2) gives the stated bracket. The derivative bound also ensures that $`F'`$ is invertible at the root. The implicit function theorem and the strict inequalities extend this branch to an open neighborhood in the two curvature parameters.
