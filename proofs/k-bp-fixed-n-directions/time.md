# An equal-capacity time-grid program with an explicit error bound

[Main theorem](capacity-directions.md) · [简体中文](time.zh-CN.md)

Fix $`N\ge2`$, $`0\le\beta<\alpha<1`$, $`q=1-\alpha`$, and $`r=1-\beta`$. Let $`\gamma_N^{=}`$ be the sharp limiting greedy-to-optimum ratio along equal capacities. Write $`N=2k`$ or $`2k+1`$, with $`k=\lfloor N/2\rfloor`$.

## One linear program

For an integer $`m\ge1`$, use $`D=\lceil N/2\rceil m`$ row bands with nonincreasing prices $`b_i\ge0`$. Give each band $`i`$ one comparison group of mass $`c_o=1`$ with deadline $`d_o=i`$. At every band $`jm`$, $`1\le j\le k`$, add a group of mass $`c_o=m`$ with that deadline. Let $`X_o,Y_o\ge0`$ be a group's total coverage and complementarity singletons, and let $`w_{io}\ge0`$ be coverage shared from band $`i`$. Allow sharing only for $`i\le d_o`$. The band-end program maximizes $`V=\sum_o(rX_o+Y_o)`$ subject to

**(T1)**

```math
\begin{aligned}
H=\sum_{i=1}^D b_i&=1,\\
\sum_o w_{io}&\le\alpha b_i,\\
\sum_i w_{io}&\le\alpha X_o,\\
X_o+Y_o-\sum_{t\le i}w_{to}&\le c_o b_i &&(i\le d_o).
\end{aligned}
```

Call its optimum $`R_m^+`$. The band-start program, of optimum $`R_m^-`$, uses $`w_{io}=0`$ for $`i\ge d_o`$ and compares using $`\sum_{t<i}w_{to}`$. Prefix sums of sharing give sparse formulations of both programs with $`O((Nm)^2)`$ variables, constraints, and nonzero coefficients. Each share is the difference of consecutive cumulative variables for its group.

**Theorem.** Put $`s=\lceil 2(1+\alpha)/q\rceil`$. For $`m>s`$,

**(T2)**

```math
(1-s/m)R_m^+\ \le\ R_m^-\ \le\ \frac{r}{\gamma_N^{=}}\ \le\ R_m^+,
\qquad
\gamma_N^{=}=\lim_{m\to\infty}\frac{r}{R_m^+}.
```

With $`a=r/R_m^+`$ this gives the interval $`[a,\min\{r/2,a/(1-s/m)\}]`$, of width at most $`rs/(2m)`$. The width is the smaller of $`r/2-a`$ and $`as/(m-s)`$, whose intersection gives this bound. A verified feasible band-start solution can improve the upper endpoint.

## Extracting a band-end solution

Use equal integer capacities $`n=mL`$ and pad with zero-value elements to fill the greedy and optimal assignments. After $`t`$ steps at most $`t+n\lfloor t/n\rfloor`$ comparison actions have expired, by counting occupied elements and full labels. Use canonical deadlines with one action at each step through $`\lceil N/2\rceil n`$, and $`n`$ extra actions at steps $`jn`$ for $`1\le j\le k`$. For every $`1\le t\le\lceil N/2\rceil n`$, the number of canonical deadlines strictly before $`t`$ is exactly $`(t-1)+n\lfloor(t-1)/n\rfloor`$. At the final modeled step there are both deadline types when $`N=2k`$ and only the per-step deadline when $`N=2k+1`$. Sorting true and canonical deadlines and pairing in order puts each canonical deadline no later than its true counterpart. An assigned action can therefore compete at the start of its canonical deadline step.

Apply the two-action coverage reduction to get comparison singletons $`x_o`$ summing to $`f(O)`$, nonnegative incoming shares, and outgoing share at each step at most $`\alpha`$ times its greedy $`f`$-marginal. That marginal is bounded by the running minimum of greedy gains, since the selected action was feasible at each earlier step and its $`f`$-marginal could only decrease. Let $`y_o=g(\{o\})`$. The residual coverage plus $`y_o`$ is nonincreasing while the action is feasible and is bounded by the same running minimum. This applies also when greedy eventually selects that comparison action. Its own greedy row supplies no shares in the reduction. Drop incoming shares at or after the canonical deadline and keep the singletons. This preserves the reduced comparison at every eligible step. The total effective comparison satisfies $`rh(O)\le\sum_o(rx_o+y_o)`$ by the curvature bound on $`g`$.

Group the steps into bands of $`L`$ and use the sum of running-minimum prices in each band as $`b_i`$. For a group whose deadline comes later, all its actions can compete at the last step of the band, of price at most $`b_i/L`$. For the per-step group expiring in this band, sum the quote at each action's own assigned deadline. This sum is at most $`b_i`$. The capacity-deadline group expires at the band's last step, so its total quote is at most $`m b_i`$. Replacing the received coverage by the amount at the end of the band can only decrease these quotes. This gives (T1) when shares and singletons are added across each group. Its unnormalized greedy price sum is positive and at most the actual greedy value. Rescaling and taking the equal-direction limit along $`n=mL`$ gives $`r/\gamma_N^{=}\le R_m^+`$. [Coverage reduction](https://github.com/puzi12138/k-bp-greedy-ratios/blob/6db7137316a9b3e599d7d724c3c91e6bdfb09e17/proofs/k-bp-fixed-labels.md)

## Moving from band ends to band starts

The feasible set in (T1) is bounded, since the first-band comparison gives $`X_o+Y_o\le c_o+\alpha`$. Also $`R=R_m^+\ge2`$ by using positive prices constant in the first stage, with equal unit quotes and only complementarity singletons for its two sets of comparison actions. All later prices and values are zero. The same choice works at band starts, proving $`\gamma_N^{=}\le r/2`$ by the construction below.

Take an optimum of (T1) and remove the first $`s`$ bands and their per-band groups. No mass-$`m`$ group is removed because $`s<m`$. Write $`H_0=\sum_{i\le s}b_i`$ and $`H_1=1-H_0`$. For each surviving group subtract the lost incoming share $`u_o`$ from $`X_o`$ and remove those edges. This preserves its later residual quote and preserves its curvature constraint because $`\alpha X_o-u_o\le\alpha(X_o-u_o)`$. The effective value of a deleted group is at most its deadline price plus incoming share. Each removed share is charged at most once across the deleted groups and surviving groups. The retained effective value consequently satisfies

**(T3)**

```math
V_1\ge R-(1+\alpha)H_0
=R H_1+(R-1-\alpha)H_0 .
```

Here $`H_1>0`$. Otherwise all retained prices and supplies vanish, and the first retained band-end comparisons force all adjusted singletons to vanish, contrary to (T3).

Move the first-stage survivors to the beginning and append $`s`$ private bands to that stage at its original last price $`b_m`$. Give their per-band groups zero value. The first mass-$`m`$ group keeps its deadline at the end of the first stage. It and all later groups already meet the bound at price $`b_m`$ at the old last band's end. Thus the padded data satisfy the band-end constraints and add cost at most $`sH_1/(m-s)`$, because every retained first-stage price is at least $`b_m`$.

Write the resulting prices as $`a_1,\ldots,a_D`$, with $`a_1=b_{s+1}`$. Raise the first band price to $`(1+\alpha)a_1`$ and the price of each band $`i>1`$ to $`a_{i-1}`$. The first band-end constraint and its total supply at most $`\alpha a_1`$ bound every group's initial quote per unit mass by $`(1+\alpha)a_1`$, since $`c_o\ge1`$. In any later band $`i\le d_o`$, the bound at its new price was already paid at the previous band end. Delete just the edges $`w_{d_o,o}`$ and keep all singletons. Such a deleted edge never appears in a new band-start comparison for its group, even at a stage boundary. All row and column budgets remain valid. The price increase has total cost $`(1+\alpha)a_1-a_D\le(1+\alpha)a_1`$. Since $`H_0\ge s a_1`$ and $`R\ge2`$, this cost is covered by the surplus in (T3):

**(T4)**

```math
\frac{R-1-\alpha}{R}H_0\ge\frac{q}{2}s a_1
\ge(1+\alpha)a_1,\qquad
H_{\rm start}\le H_1+\frac{sH_1}{m-s}+(1+\alpha)a_1
\le\frac{m}{m-s}\frac{V_1}{R}.
```

The resulting band-start solution establishes the first inequality of (T2) after normalization.

## Realizing band-start data

Use $`L`$ greedy clones in each row band and $`c_oL`$ comparison clones in each group, with all capacities $`mL`$. For stages $`j=1,\ldots,k`$, the greedy actions use label $`j`$, their same-element alternatives label $`k+j`$, and the independent group at the stage end label $`j`$. For odd $`N=2k+1`$, the final stage uses greedy label $`k+1`$ and same-element comparison label $`2k+1`$. In the even case, the last modeled band contains both the last same-element alternatives and the independent group for label $`k`$. In the odd case, the label $`2k+1`$ remains open through the last modeled band. All comparisons expire by the end of the scheduled bands. Their assignment uses exactly $`mL`$ actions on each label.

Give greedy clones coverage singleton $`b_i/L`$ and comparison clones coverage singleton $`X_o/(c_oL)`$. Divide each shared weight over all source-target clone pairs and give the remaining singleton weight private coverage. Every share goes to a strictly later deadline, so its two holders have different elements. The row and column budgets give the $`f`$-curvature bound. With comparison weights $`y=Y_o/(c_oL)`$, realize complementarities by $`(\sum y-\beta\max y)/r`$, assigning zero weight to all other actions. Its marginal on a comparison action along greedy is $`y`$, and its marginal on any background lies in $`[y,y/r]`$. The band-start constraints make each scheduled choice a maximizer. Fill remaining capacities with zero-value actions, then give all prescribed actions strictly decreasing private bonuses of total $`o(1)`$. This makes greedy strict.

A witness pair on new elements gives both actual curvatures. Give each action private coverage $`q`$, joint coverage $`\alpha`$, complementarity singleton one, and a joint bonus $`\beta/r`$. In the background with the other witness the curvature ratios are exactly $`q`$ and $`r`$. Scale this independent pair below the smallest greedy bonus. The correction $`\beta\max y`$ to the effective comparison value is $`O(1/L)`$. Sending $`L`$ to infinity proves $`R_m^-\le r/\gamma_N^{=}`$.
