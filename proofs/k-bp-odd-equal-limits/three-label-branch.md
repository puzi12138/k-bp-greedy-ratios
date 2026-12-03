# An explicit positive-tail limit for three equal labels

**English** · [简体中文](three-label-branch.zh-CN.md) · [Theorems and certificates](README.md)

Let $`\gamma_3^=`$ be the sharp limiting greedy-to-optimum ratio with three labels of capacities $`(n,n,n)`$ as $`n\to\infty`$. The actual coverage and complementarity curvatures are $`\alpha,\beta`$ with $`0\le\beta\lt \alpha\lt 1`$. Put $`q=1-\alpha`$, $`r=1-\beta`$, and $`\mu=1-\beta/\alpha`$.

Set $`v=\alpha^{2/(1+\alpha)}`$ and define $`\alpha_0,\alpha_1`$ by $`v(\alpha_0)=1/2`$ and $`4v(\alpha_1)=2+\alpha_1`$, with $`\alpha_1\gt \alpha_0`$. The thresholds are approximately $`0.578621`$ and $`0.717504`$. For every $`\alpha\in[\alpha_0,\alpha_1]`$ and $`0\le\beta\le\beta_c(\alpha)`$, the exact value is

**(1)**

```math
\boxed{\displaystyle
\beta_c(\alpha)=\frac{\alpha(2v-1)}{2v-\alpha},
\qquad
\gamma_3^=\frac{1-\beta}
 {1+\alpha-\beta+\alpha^2/(2v-\alpha)} .}
```

Within this $`\alpha`$ interval the established positive-tail condition $`r/q\gt R_2^0`$ holds exactly for $`\alpha\gt \alpha_0`$ and $`\beta\lt \beta_c(\alpha)`$. Here $`R_2^0=r/\gamma_2^=`$ is the zero-tail inverse coefficient for one ordinary stage. At $`\beta=\beta_c`$, the profile below can be replaced by an exact zero-tail profile of the same coefficient. The guarantee holds for every tie rule. Strictly greedy finite instances with the prescribed equal integer capacities and the actual curvatures approach the value. [Finite realization and the odd-label criterion](https://github.com/puzi12138/k-bp-greedy-ratios/blob/cdf882df616f94eb1475fa1c04013dfad5fa475c/proofs/k-bp-fixed-n-directions/equal.md)

The function $`v`$ is strictly increasing from zero to one. On $`v\ge1/2`$, its derivative is greater than $`v/\alpha`$. Therefore $`4v-2-\alpha`$ is strictly increasing on this interval, starts below zero and ends above zero, which proves existence and uniqueness of $`\alpha_1`$.

## The price cuts

Normalize the additional deadline price, the last price of the first stage, to one. If it is zero, the effective coefficient is at most $`1+\mu\alpha`$, by the total sharing budget. For positive price this normalization leaves the coefficient unchanged. Let $`\nu_H,\nu_T`$ be the price laws of the first and second stages, both of mass one. Their supports lie in $`[1,\infty)`$ and $`[0,1]`$, respectively. Put $`\nu=\nu_H+\nu_T`$ and $`H=\int z\,d\nu(z)`$. The deadline value before sharing is $`H+1`$, the extra one coming from the additional deadline at price one. For $`c,z\ge0`$, put

**(2)**

```math
\ell_c(z)=(\min(c,z/q)-z)_+,\qquad
C(c)=\alpha\int_{z\gt c}z\,d\nu(z)+\int\ell_c(z)\,d\nu(z)+\ell_c(1).
```

The attainable sharing is $`W=\inf_{c\ge0}C(c)`$, and the inverse coefficient is the supremum of $`(H+1+\mu W)/H`$.

Indeed, at a finite row price $`c`$, its first occurrence has previous supply precisely from prices $`\gt c`$. The remaining compatible column heights below $`c`$ give $`\ell_c`$. Earlier or contemporaneous deadline prices contribute zero. Between two row prices the prefix supply is constant and the column term is nondecreasing in $`c`$. Thus (2) is exactly the fixed-price finite cut formula after dividing time and all deadline counts by $`n`$. The additional finite penalty $`\beta b_1/n`$ may be omitted for an upper bound. Conversely, for a bounded price profile, empirical prices taken at monotone quantiles approximate the strict price tail counts uniformly within $`2/n`$, even when forcing the first stage to end at one. This bounds the supply error uniformly by $`2\sup z/n`$. The functions $`\ell_c(z)`$ are uniformly Lipschitz in $`z`$, giving uniform convergence of the column integrals as well. The finite penalties tend to zero, and the finite cut realization supplies the strict instances. [Fixed-price cuts and their realization](https://github.com/puzi12138/k-bp-greedy-ratios/blob/cdf882df616f94eb1475fa1c04013dfad5fa475c/proofs/k-bp-finite-branches/three-ordered-profiles.md#1-linear-cuts-for-fixed-prices)

## Matching profile

Let $`s=2(1-v)`$, $`\rho=1-s`$, $`a=v^{-\alpha}`$, and $`\eta=2\rho/\alpha`$. In the stated curvature interval $`0\le s\le1`$ and $`0\le\eta\le1`$. Take the first-stage prices

**(3)**

```math
b_H(t)=
\begin{cases}
a(1-t/2)^\alpha,&0\le t\le s,\\ 1,&s\le t\le1.
\end{cases}
```

Take the second stage to have price law $`\eta\,\mathrm{Unif}[0,q]+(1-\eta)\delta_0`$. Equivalently, its prices decrease linearly from $`q`$ to zero in the first $`\eta`$ units of time, then stay zero. When $`\eta=0`$, the whole second stage has price zero. The mean second-stage price is $`H_T=q\rho/\alpha`$.

For $`0\lt c\lt q`$, differentiating the two second-stage terms of $`C(c)`$ gives $`-\alpha c\eta/q`$ and $`+\alpha c\eta/q`$. The head terms are constant there. Hence $`C(c)=C(0)=\alpha H`$ on $`[0,q]`$. On $`[q,1)`$, the supply is constant and the terms $`\ell_c`$ are nondecreasing. At $`c=1`$, the supply loses the head plateau of mass $`\rho`$, and

**(4)**

```math
C(1)=\alpha(H_H-\rho)+\alpha H_T/q=\alpha H .
```

Here $`H_H=\int z\,d\nu_H(z)`$, and the last equality uses $`H_T=q\rho/\alpha`$. For $`1\lt c\lt a`$, all tail heights are capped since $`c\ge1`$, and $`qc\lt 1`$ since $`a\le2^\alpha\lt 1/q`$. Writing $`c=b_H(t)`$, the density on the declining arc is $`(2-t)/(\alpha c)`$. Exactly $`1-t`$ units of first-stage deadline mass lie below $`c`$, in addition to the batch at one, so the derivative of their column terms is $`2-t`$. This cancels the derivative of the supply. For $`c\ge a`$, the supply is zero and the column term is nondecreasing. These checks give $`W=\alpha H`$.

Since $`v^{1+\alpha}=\alpha^2`$, the integral of $`(1-t/2)^\alpha`$ up to $`s`$ is $`2q`$. Thus

**(5)**

```math
H=2qa+\rho+q\rho/\alpha=(2v-\alpha)/\alpha^2,\qquad
R=\frac{H+1+\mu W}{H}=1+\alpha-\beta+\frac1H .
```

## A dual bound for every profile

Write $`K=(R-1)/\mu`$, $`d=(1+\alpha)/\alpha`$ and $`A=(K+1)/(1+\alpha)`$. Use a probability measure $`\lambda`$ on cutoff heights with an atom
$`\lambda_0=(\alpha-qK)/\alpha^2`$ at zero and cumulative distribution

**(6)**

```math
L(c)=A-(A-1)(a/c)^d,\qquad 1\le c\le a ,
```

on the remaining interval. Its cumulative value is constant on $`(0,1)`$ and is one after $`a`$. By $`a^d=1/\alpha^2`$, $`L(1)=\lambda_0`$ and $`L(a)=1`$. The condition $`\beta\le\beta_c(\alpha)`$ is exactly $`K\le\alpha/q`$. Thus $`0\le\lambda_0\le1`$, and $`A\gt 1`$ gives a nonnegative density on $`[1,a]`$.

Define

**(7)**

```math
F(z)=\int(\alpha z\,{\bf1}_{\{c\lt z\}}+\ell_c(z))\,d\lambda(c),
\qquad G(z)=F(z)-Kz .
```

For $`0\le z\le1`$, the bound $`\ell_c(z)\le\alpha z/q`$ on the positive-height cuts gives
$`F(z)\le z[\alpha\lambda_0+\alpha(1-\lambda_0)/q]=Kz`$. Equality holds for $`z\le q`$, where every positive cutoff reaches $`z/q`$. For $`1\le z\le a`$, the relation $`z/q\gt a`$ yields

**(8)**

```math
F'(z)=\alpha zL'(z)+(1+\alpha)L(z)-1=K .
```

Hence $`G(z)=G(1)`$ there. For $`z\gt a`$ one has $`F(z)=\alpha z`$, so $`G`$ decreases. Integrating (2) against $`\lambda`$ now gives, for all admissible profiles,

**(9)**

```math
H+1+\mu W-RH
 \le 1+\mu\left[G(1)+\int\ell_c(1)\,d\lambda(c)\right].
```

The matching profile makes every inequality in (9) an equality. Its prices lie in the equality ranges of $`G`$, and every cut in the support of $`\lambda`$ has $`C(c)=W`$. Equation (5) therefore makes the right side of (9) zero. This proves the claimed global bound.

At $`\beta=\beta_c(\alpha)`$, the identities $`K=\alpha/q`$ and $`R=r/q`$ hold. Replacing all tail prices by zero lowers $`H`$ by $`H_T`$ and the minimum in (2) by $`\alpha H_T/q`$, since the cuts $`1\le c\le a`$ remain tight and all other cuts stay above them. The drop in $`1+\mu W`$ is $`(R-1)H_T`$, giving the same inverse coefficient with zero tail. This proves $`R_2^0=r/q`$ at the boundary. For $`\beta\lt \beta_c`$, the established formula gives $`R_2^0\le R\lt r/q`$. For $`\beta\gt \beta_c`$, the function $`r/q-R_2^0`$ is strictly decreasing in $`\beta`$, since $`R_2^0`$ is a supremum of affine functions whose slopes belong to $`[-1,0]`$. This proves the stated scope of the branch.

At $`\alpha=2/3,\beta=1/5`$ the limiting ratio lies between $`0.35455427102299`$ and $`0.35455427102300`$. The script uses exact rational power comparisons to bracket the two curvature thresholds and the ratio. [Standard-library verification](verify-three-label-branch.py)
