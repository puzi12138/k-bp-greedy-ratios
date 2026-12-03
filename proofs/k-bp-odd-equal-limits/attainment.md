# Attainment and the zero-deficit initial segment

**English** · [简体中文](attainment.zh-CN.md) · [Theorems and certificates](README.md)

Let $`2k+1`$ be the number of equal-capacity labels, with $`k\ge1`$, and let $`d=k+1`$ be the number of modeled stages. Assume $`0\le\beta\lt \alpha\lt 1`$ and write $`q=1-\alpha`$ and $`\mu=1-\beta/\alpha`$. A price distribution $`\nu`$ has mass $`d`$ on $`[0,\infty)`$ and finite cost $`H=\int p\,d\nu(p)`$. Its cutoff prices $`a_1,\ldots,a_k`$ satisfy $`-j\in\partial J(a_j)`$, where $`J(y)=\int(p-y)_+\,d\nu(p)`$ is defined on the whole real line. The subgradient condition allows the price at time $`j`$ to be chosen anywhere between the left and right values of the nonincreasing price path.

For $`z\ge0`$, put $`\phi(y,z)=\min((y-z)_+,\alpha z/q)`$ and $`g(y)=\sum_{j=1}^k\phi(y,a_j)`$. The height cut and inverse coefficient are

**(A1)**

```math
\begin{aligned}
W(y)&=\alpha\int_{p\gt y}p\,d\nu(p)+\int\phi(y,p)\,d\nu(p)+g(y),\qquad
W=\inf_{y\ge0}W(y),\\ R(\nu,a)&=\frac{H+\sum_{j=1}^k a_j+\mu W}{H}\quad(H\gt 0),\qquad
K=\alpha H-W.
\end{aligned}
```

The continuous deadline formula maximizes (A1) over bounded price distributions. The following arguments establish attainment in that class and handle $`K=0`$ in the construction of the least convex super-solution.

## 1. Attainment with bounded prices

Write $`R_*`$ for the supremum over bounded profiles. It is finite since $`W\le W(0)=\alpha H`$ and $`a_j\le H/j`$. Giving the first stage price one and every later stage price zero gives $`R=2`$. In particular $`R_*\ge2\gt 1+\mu\alpha`$.

First consider a feasible profile of positive cost on an unbounded price support. Cap every row price at $`P`$, where $`P\gt \max_j a_j`$. The cutoff prices remain admissible since capping preserves both counts at every $`a_j`$. The cost falls by $`\Delta=\int(p-P)_+\,d\nu(p)\gt 0`$. For $`y\lt P`$, the capped height cut equals the old height cut minus $`\alpha\Delta`$. All changed row prices stay above $`y`$, so their only effect is on the prefix supply. At $`y=P`$, the capped cut is $`W(P)-\alpha\int_{p\gt P}p\,d\nu(p)`$. Above $`P`$ the capped cut is nondecreasing since the prefix supply is zero. Monotone convergence in the comparison terms gives

**(A2)**

```math
W(P)-\alpha\int_{p\gt P}p\,d\nu(p)\ \longrightarrow\ \frac\alpha q\left(H+\sum_{j=1}^k a_j\right)\gt \alpha H\ge W.
```

Thus for all sufficiently large $`P`$ the capped optimum shared weight is at least $`W-\alpha\Delta`$. By (A1) capping strictly improves the inverse coefficient whenever $`R(\nu,a)\gt 1+\mu\alpha`$. In particular every admissible unbounded profile has coefficient at most $`R_*`$.

Normalize a maximizing sequence of bounded profiles by $`H_l=1`$. The measures $`\nu_l`$ are tight since each has mass $`d`$ and $`\nu_l((P,\infty))\le1/P`$. Take a weakly convergent subsequence with limit $`\nu`$ of mass $`d`$, and take convergent cutoff prices along the same subsequence using $`0\le a_{j,l}\le 1/j`$. Put $`H=\int p\,d\nu(p)\le1`$ and $`h=1-H`$. The identities

**(A3)**

```math
J_l(y)=1-\int\min(p,y)\,d\nu_l(p)\ \longrightarrow\ h+J(y)
```

hold locally uniformly since all the functions are $`d`$-Lipschitz in $`y`$. The subgradient inequalities pass to the limit, so each $`a_j`$ is admissible for $`\nu`$. At a height $`y`$ at which $`\nu`$ has no atom, the same weak convergence gives $`W_l(y)\to\alpha h+W(y)`$. Indeed, the integrand $`p\mathbf1_{p\le y}`$ is bounded with only a possible discontinuity at $`y`$, and $`\phi(y,p)`$ is bounded and continuous. The right continuity of $`W(y)`$ allows any height to be approached from above by heights with no atom. It follows that

**(A4)**

```math
\limsup_l\inf_{y\ge0}W_l(y)\le\alpha h+\inf_{y\ge0}W(y).
```

If $`H=0`$, all cutoff prices and all limiting height cuts are zero. Then (A4) gives $`R_*\le1+\mu\alpha`$, a contradiction. Otherwise (A1) and (A4) give

**(A5)**

```math
R_*\le (1+\mu\alpha)h+H R(\nu,a)\le(1+\mu\alpha)h+H R_*.
```

Since $`R_*\gt 1+\mu\alpha`$, this forces $`h=0`$ and $`R(\nu,a)=R_*`$. Equation (A2) rules out unbounded support for this maximizer. Scaling its prices puts the support in $`[0,1]`$.

## 2. The initial segment when $`K=0`$

For fixed stage costs $`H_j`$, where $`H_0=0`$ and $`H_d=H`$, the obstacle is $`G(y)=\max_{0\le j\le d}(H_j-jy)`$. The least convex super-solution obeys $`J(0)=H`$, $`J\ge G`$, and, at any open interval on which $`J\gt G`$,

**(A6)**

```math
LJ(y)=\frac{J(qy)}q-\frac{\alpha^2H}q-K-g(y),\qquad
L=(1+\alpha)-\alpha y\frac{d}{dy}.
```

Assume $`K=0`$. Choose the first affine piece of $`G`$ next to zero, shortened if needed to stop before every positive cutoff price. On this interval $`g=0`$. The contact set is an interval containing zero since $`J-G`$ is convex and nonnegative there. If contact extends to a positive height, start with the affine obstacle there. Otherwise (A6) holds throughout an initial open interval to the right of zero.

On an initial open interval of this latter kind put $`m=-J'_+(0)`$ and $`D(y)=J(y)-H+my`$. Then $`LD(y)=D(qy)/q`$. A constant and a linear term cancel from (A6) because $`1-\alpha^2=q(1+\alpha)`$. Convexity gives $`D(y)/y\to0`$ and $`D'(y)\to0`$ as $`y\downarrow0`$. With $`z=\log y`$, $`\tau=\log(1/q)`$, and $`Z(z)=e^{-2z}D(e^z)`$, the equation reads

**(A7)**

```math
Z'(z)=\frac q\alpha\left(Z(z)-Z(z-\tau)\right).
```

Let $`B(z)=e^z Z'(z)`$. Then $`B(z)=D'(e^z)-2D(e^z)/e^z\to0`$ as $`z\to-\infty`$. Integrating $`Z'`$ between the two arguments in (A7) yields

**(A8)**

```math
B(z)=\int_0^\tau\frac q\alpha e^uB(z-u)\,du.
```

The kernel in (A8) is a probability density. Iterating the average $`l`$ times shifts the argument by the sum of $`l`$ independent draws from that density. This sum tends to infinity almost surely since the draws have a positive probability of lying in $`[\tau/2,\tau]`$. The function $`B`$ is bounded to the left of every fixed $`z`$ in the interval. Bounded convergence and $`B(-\infty)=0`$ give $`B(z)=0`$. Consequently $`Z`$ is constant and

**(A9)**

```math
J(y)=H-my+C y^2
```

on the initial interval. Convexity gives $`C\ge0`$. Thus a zero-deficit profile starts with either an affine contact segment or a quadratic segment specified by two real coefficients. Both forms can supply a positive-height starting interval for the method of steps.

## 3. Finite verification of the profile

Starting at any positive height $`\delta`$ in the initial segment, solve (A6) on layers up to $`\min(1,\delta/q)`$, $`\min(1,\delta/q^2)`$, and so on. In each layer the delayed input is known. Split at the prescribed contact endpoints, the breakpoints of $`g`$, and every breakpoint inherited from $`J(qy)`$. Each free piece is obtained by an integrating factor and has the form

**(A10)**

```math
J(y)=A+B y+C y^2+y^c P(\log y),\qquad c=(1+\alpha)/\alpha\gt 2,
```

where $`P`$ is a polynomial. Indeed, the affine and quadratic terms remain in the same class under delay, and the exponent $`c`$ only integrates a polynomial in $`\log y`$ at resonance. At a contact piece use the specified affine piece of $`G`$.

Convexity on each piece of positive width reduces to a finite sign test. The second derivative in (A10) is $`2C+y^{c-2}Q(\log y)`$ with $`Q=c(c-1)P+(2c-1)P'+P''`$. In the variable $`x=\log y`$ its extrema occur at the endpoints or roots of the polynomial $`(c-2)Q+Q'`$, with the constant case evaluated directly. The initial piece is affine or quadratic. Check continuity at piece boundaries and the ordering of the one-sided slopes to conclude global convexity.

At each prescribed cutoff price, verify the anchor value and that $`-j`$ lies between the left and right slopes. This verifies all of the corresponding supporting lines. At zero use the left slope $`-d`$ and at one use the right slope zero, as required by the price representation. The values and slopes at these two endpoints also certify the two outer supporting lines. For a contact segment the right-hand side of (A6) is convex on each subinterval between cutoff prices, since $`-g`$ is convex there. The left side on the segment is affine, so the super-solution inequality reduces to its two one-sided endpoint tests. On a free segment equality holds. At one check the inequality with right slope zero. All these tests are finite for fixed parameters and a fixed positive starting height.
