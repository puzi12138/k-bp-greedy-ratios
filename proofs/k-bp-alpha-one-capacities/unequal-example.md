# Three unequal capacities (2, 2, 5) at curvature one

[General theorem](general.md) · [简体中文](unequal-example.zh-CN.md) · [Reproduction](REPRODUCE.md)

The capacity vector has $`P=9`$ and $`K=4`$. A nested pair bracketing $`P/3=3`$ with upper endpoint at most $`P/2`$ would need totals $`s\le2`$ and $`t=4`$. These violate $`3t\le P+s`$. For actual submodular curvature one and $`0\le\beta\lt 1`$, put $`r=1-\beta`$. The exact finite ratio is

**(1)**

```math
\begin{aligned}
R_1&=3-\tfrac32\beta, &
R_2&=(180-81\beta)/61,\\ R_3&=(45-18\beta)/16, &
R_4&=(9-2\beta)/4,\\ \Gamma((2,2,5);1,\beta)&=\frac{1-\beta}{\max(R_1,R_2,R_3,R_4)} .
\end{aligned}
```

The successive switches are $`2/7,15/22,9/10`$. For example $`\Gamma((2,2,5);1,1/2)=61/279`$. The numerator in the inverse coefficient is the effective comparison value $`r h(O)`$. Bounds apply to every tie rule and the matching instances have strict choices at the prescribed capacities and actual curvatures.

## Four feasible profiles

The general theorem puts the label of capacity five last and clears prices after step four. Thus only order $`(2,2,5)`$ is needed, with cumulative deadline counts $`(1,4,5,8,9)`$ through steps one to five. The first two rows fill one small label and the next two fill the other. On each of these four elements put a comparison action using the large label. Each small label also has two independent comparison actions. The last comparison uses the fifth slot of the large label on a fresh element. It remains feasible after step four with zero marginal. [Large-label construction](general.md)

| Branch | First four row prices | $`H`$ | $`B`$ | $`W`$ |
|---|---|---:|---:|---:|
| $`R_1`$ | $`(1,1,0,0)`$ | $`2`$ | $`4`$ | $`2`$ |
| $`R_2`$ | $`(1,1,3/5,9/20)`$ | $`61/20`$ | $`119/20`$ | $`61/20`$ |
| $`R_3`$ | $`(1,1,3/5,3/5)`$ | $`16/5`$ | $`32/5`$ | $`13/5`$ |
| $`R_4`$ | $`(1,1,1,1)`$ | $`4`$ | $`8`$ | $`1`$ |

Give every comparison column its deadline price as complementary singleton and use shared coverage for the specified payments. On the first branch pay $`2/5`$ to each of the five columns due after step two, half from each of the first two rows. On the second and third branches make those same initial payments. For the second branch the third row pays $`3/20`$ to each of the four columns due later, and the fourth row pays $`9/20`$ to the last column. For the third branch the third row pays $`3/5`$ to the last column. For the fourth branch the first row pays one unit to the last column. All unspecified row capacity is private coverage. These allocations verify the quote at every feasible step, including the deadline step. The last payment to any column precedes its deadline. The strict perturbation and curvature calibration of the general theorem apply verbatim.

## Upper certificates

For $`1\le j\le4`$, let $`u_j=b_j-b_{j+1}`$ with $`b_5=0`$. By homogeneity we may take any $`b_1\gt 0`$, so $`H=\sum j u_j`$, $`B=\sum M(j)u_j`$ and the maximum penalty is $`\beta b_1`$. The height cut at step $`e`$ gives

**(2)**

```math
T_{e,j}=\begin{cases}j,&j\lt e,\\ e-1+9-M(j),&j\ge e,\end{cases}
\qquad W\le\sum_{j=1}^4 T_{e,j}u_j\quad(1\le e\le5).
```

It suffices to give convex weights $`\pi_e`$ for which

**(3)**

```math
L_j=Rj-M(j)+\beta-(1-\beta)\sum_e\pi_e T_{e,j}\ \ge0\qquad(1\le j\le4).
```

The table gives the entire residual vector. Each entry follows by substitution in (2)–(3).

| $`\beta`$ | $`R`$ | Nonzero cut weights | $`(L_1,L_2,L_3,L_4)`$ |
|---:|---:|---|---|
| $`0`$ | $`3`$ | $`\pi_4=1`$ | $`(1,0,1,0)`$ |
| $`2/7`$ | $`18/7`$ | $`(\pi_3,\pi_4)=(2/5,3/5)`$ | $`(8/7,0,0,0)`$ |
| $`15/22`$ | $`45/22`$ | $`(\pi_1,\pi_3)=(1/7,6/7)`$ | $`(12/11,0,0,0)`$ |
| $`9/10`$ | $`9/5`$ | $`\pi_1=1`$ | $`(9/10,0,9/10,0)`$ |
| $`1`$ | $`7/4`$ | $`\pi_1=1`$ | $`(7/4,1/2,5/4,0)`$ |

For each fixed price sequence the maximal value $`(B-\beta b_1+rW)/H`$ is affine in $`\beta`$. Interpolating the endpoint bounds and using the exhibited profile on each interval proves (1). The row at $`\beta=1`$ is the limiting certificate for this interpolation. The actual ratio at complementary curvature one is zero by the pair-reward construction. [General theorem](general.md)
