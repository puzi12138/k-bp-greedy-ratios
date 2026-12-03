# A finite deadline formula for integer capacities

[Main theorem](capacity-directions.md) · [简体中文](serial.zh-CN.md)

Fix $`N\ge2`$ and positive integer capacities $`C=(C_1,\ldots,C_N)`$ with total $`P=\sum_a C_a`$. Each element admits at most one label in a legal assignment. The normalized monotone objective is $`h=f+g`$, with diminishing marginals for $`f`$ and increasing marginals for $`g`$ on compatible extensions. Take actual curvatures $`0\le\alpha\le1`$ and $`0\le\beta<1`$, and set $`q=1-\alpha`$, $`r=1-\beta`$. These curvatures are measured on the full legal assignment domain. Let $`\Gamma(C)`$ be the infimum of greedy value divided by positive optimal value over finite instances with these capacities and curvatures and all greedy tie choices.

For a permutation $`\pi`$ of the labels write $`c_i=C_{\pi_i}`$ and $`S_i=\sum_{j\le i}c_j`$, with $`S_0=0`$. Consider a serial greedy path using all slots on label $`\pi_1`$, followed by all slots on label $`\pi_2`$, and so on. Form a list of deadlines by writing one entry $`t`$ at each step $`t`$. At step $`t=S_i`$ write $`c_i`$ extra entries of value $`t`$, after the step entry. Keep the first $`P`$ entries. Write $`d_o`$ for entry $`o`$, and $`D=d_P`$.

Let $`i`$ be the stage containing step $`D`$. Put $`m=S_{i-1}`$, $`c=c_i`$, $`F=P-S_i`$, and $`K=P-2m`$. Then $`K>0`$, and

**(S1)**

```math
t=\min(c,K),\qquad u=K-t,\qquad D=m+t.
```

Here $`t`$ counts the step entries of the last retained stage and $`u`$ counts its extra entries. Call $`\pi`$ admissible if

**(S2)**

```math
F\ge t\quad\text{when }t\lt c,\qquad
F\ge c-1\quad\text{when }t=c.
```

The second condition allows the saturation step to contribute an independent comparison action on the current label.

For a fixed list $`d=(d_1,\ldots,d_P)`$, define $`R_\pi`$ as the maximum of

**(S3)**

```math
r\sum_{o=1}^P x_o+\sum_{o=1}^P y_o-\beta z
```

over nonnegative prices $`b_1,\ldots,b_D`$, coverage singletons $`x_o`$, complementarity singletons $`y_o`$, a variable $`z`$, and weights $`w_{ho}`$ for $`1\le h<d_o`$. Impose

**(S4)**

```math
\begin{aligned}
&b_1\ge\cdots\ge b_D,\qquad \sum_{h=1}^{D}b_h=1,\qquad y_o\le z\le1,\\
&\sum_{o:\,d_o>h}w_{ho}\le\alpha b_h,\qquad
  \sum_{h\lt d_o}w_{ho}\le\alpha x_o,\\
&x_o+y_o-\sum_{h\lt j}w_{ho}\le b_j
       \qquad(1\le j\le d_o,\ 1\le o\le P).
\end{aligned}
```

Here $`z\le1`$ is harmless because $`x_o+y_o\le b_1\le1`$. All variables are bounded by one. The feasible set is closed, and positive modular values give a positive objective, so the maximum exists. There are $`O(PD)`$ variables and constraints.

**Theorem.** For every positive integer capacity vector,

**(S5)**

```math
\max_{\pi\ {\rm admissible}}R_\pi
\ \le\ \frac r{\Gamma(C)}\ \le\ \max_{\pi}R_\pi .
```

If a permutation maximizing $`R_\pi`$ is admissible, the right-hand side is exact using at most $`N!`$ linear programs. This includes capacity vectors for which every permutation is admissible. Each comparison action in the realizing instances lies outside the greedy assignment. In the exact cases the ratio infimum is approached by instances with the original capacities, the prescribed actual curvatures, and strict greedy choices.

## 1. Domination by the serial deadlines

In an arbitrary $`P`$-step greedy path let $`\pi`$ be the order in which labels fill. Zero-value elements can be appended to complete the greedy and optimal assignments to capacity. Every actual saturation step of $`\pi_i`$ is at least $`S_i`$, since filling the first $`i`$ labels uses $`S_i`$ slots.

For each comparison action the last feasible step is the earlier of the step occupying its element and the step filling its label. Give an element that greedy never occupies occupation time $`P+1`$. Feasibility is tested just before each step, so an action can compete on the step that occupies its element or fills its label. By the end of step $`v`$, at most $`v`$ comparison elements have been occupied. Saturated labels contribute at most $`\sum_{i:S_i\le v}c_i`$ additional comparison actions. The number of comparison deadlines at or before $`v`$ is thus at most

**(S6)**

```math
\min\left(P,\,v+\sum_{i:S_i\le v}c_i\right).
```

This is exactly the number of serial deadlines at or before $`v`$. On sorting both lists, each serial deadline is at most the corresponding actual deadline.

Normalize the original greedy value to one, and let $`a_h`$ be its step gains and $`b_h^0=\min_{j\le h}a_j`$. The $`f`$-marginal of its chosen action at step $`h`$ is at most $`b_h^0`$, because that action could compete at every earlier step and its $`f`$-marginal decreases. The two-action coverage reduction gives a singleton $`x_o`$ for every comparison action, with $`\sum_o x_o=f(O)`$. Its column can receive shared coverage at steps strictly before its actual deadline, with total at most $`\alpha x_o`$; the weights in a row total at most $`\alpha b_h^0`$. At each feasible prefix the residual coverage in the column is at most the original $`f`$-marginal there. This reduction also covers common actions, which can receive weights before their selection but provide none as rows. [Coverage reduction](https://github.com/puzi12138/k-bp-greedy-ratios/blob/6db7137316a9b3e599d7d724c3c91e6bdfb09e17/proofs/k-bp-fixed-labels.md)

Take $`y_o=g(\{o\})`$. Residual coverage plus $`y_o`$ is nonincreasing and at every feasible step is bounded by that step's actual greedy gain. It therefore obeys the stricter bound $`b_h^0`$. Relabel columns in the sorted order of their actual deadlines and shorten each one to its corresponding serial deadline. Discard its incoming weights at and after that deadline. None of the retained price inequalities changes because the price at step $`j`$ uses only weights from steps $`h<j`$. Thus the price and curvature constraints in (S4) hold with $`b_h^0`$ for $`1\le h\le D`$.

To bound the comparison's supermodular value, expand $`g(O)`$ by first adding an action of largest singleton $`z^0=\max_o y_o`$. Its first marginal is $`z^0`$, and the marginal of every later action is at most $`y_o/r`$. Hence

**(S7)**

```math
r h(O)\le r\sum_o x_o+\sum_o y_o-\beta z^0.
```

This bound uses all comparison actions, including those common to the original greedy path. By construction $`0<H_0=\sum_{h\le D}b_h^0\le1`$. Divide the quantities by $`H_0`$ to obtain a feasible point of (S4). The resulting objective is at least $`r h(O)/H_0\ge r h(O)`$, as required for the upper bound on $`r/\Gamma(C)`$ in (S5).

## 2. Assigning the serial deadlines to labels

In the serial path, associate each step entry from a stage before the current one with an ordinary comparison action on the greedily occupied element of that step. Assign the extra entries of each such completed stage to independent actions on that stage's label, filling its comparison capacity. Thus $`m`$ early comparison actions on greedy elements still need labels, and the remaining comparison capacity lies on the current and later labels. Assign the $`u`$ extra entries of the current stage to independent actions on the current label.

If $`F\ge t`$, place each of the $`t`$ current step entries on its greedy element with a comparison label among the later labels. These labels remain open at their assigned steps. The remaining capacity for early step entries is $`c-u+F-t=m`$, exactly their number. Assign these entries arbitrarily among these remaining slots. The associated greedy elements are occupied while the current and later labels all have room.

It remains to handle the admissible borderline $`t=c`$ and $`F=c-1`$. Move the final step entry $`D=m+c`$ to an independent comparison element on the current label. Its deadline remains $`D`$, the saturation step of that label. The other $`c-1`$ step entries of the current stage fit on the later labels. Since $`u=F-m=c-1-m`$ in this case, the current label has exactly $`c-u-1=m`$ slots left for the early step entries. Give these entries that label. This realizes the same multiset even when the last retained entry is immediately before a group of extra entries of equal deadline.

Condition (S2) is also necessary to realize this deadline list **with the given serial greedy order and with ordinary comparison actions**. For every step of the current stage strictly before its saturation, the only way to obtain a comparison deadline at that step is to put a comparison action on the element occupied then. Such a comparison must use a later label. At a step before the current label fills, its own label is unavailable for an ordinary action on the same element as the selected action. Each such current step therefore uses one of the $`F`$ later-label comparison slots. This gives $`F\ge t`$ when $`t<c`$, and $`F\ge c-1`$ when $`t=c`$.

With the additional constraint that every retained step entry must use the corresponding greedy element, the condition is $`F\ge t`$ also when $`t=c`$. Since $`K=c+F-m`$, this stronger condition is equivalent to $`c\le\max(m,F)`$. The borderline construction above accounts for the one additional admissible case.

## 3. Realizing the linear program

Take any feasible point of (S4) and use the assignment just described. Give greedy row $`h`$ coverage singleton $`b_h`$ and comparison column $`o`$ coverage singleton $`x_o`$. Implement $`w_{ho}`$ as a separate resource shared between the two actions. They use distinct elements because $`h<d_o`$. Use private resources for the balance of each singleton. Greedy actions have no shared resources with one another, and comparison actions have none with one another. Both budgets in (S4) give $`f`$-curvature at most $`\alpha`$.

Put a weight $`y_o`$ on comparison action $`o`$, and weight zero on all other actions. For the complementary component use

**(S8)**

```math
g(X)=\frac{\sum_{a\in X} y_a-\beta\max_{a\in X}y_a}{r}
```

with the empty maximum set to zero. Its marginals increase and range from the action's singleton $`y_a`$ to $`y_a/r`$, giving $`g`$-curvature at most $`\beta`$. Along the greedy path no comparison action is selected, and its marginal from (S8) equals its singleton. Thus all comparisons at step $`j\le D`$ are bounded by $`b_j`$ by (S4). A future greedy row has price at most $`b_j`$. Give all remaining greedy rows after $`D`$ zero price. By then every comparison action has lost feasibility. The greedy value is one, and $`r`$ times the comparison value is the objective (S3) at a maximizing point with $`z=\max_o y_o`$.

Give scheduled greedy actions strictly decreasing positive modular bonuses tending to zero. At a step, future greedy rows have smaller bonuses and all other old actions have zero bonus, giving strict comparisons. Add a smaller independent component on two fresh elements and two actions on existing labels. Each witness action has private coverage $`q`$ and both share a resource of weight $`\alpha`$. Give each supermodular singleton one and give the pair the additional value $`\beta/r`$. The background containing the other witness action attains each curvature bound. Scale the component below the smallest greedy bonus so the schedule stays strict. The comparison stays feasible with its original value, and the perturbed greedy value tends to one. This proves the left-hand bound of (S5).

## 4. Capacity vectors covered by the exact formula

If a permutation fails (S2), its final retained stage has both $`m<c`$ and $`F<c`$. The failure condition when $`t<c`$ is then automatic, since $`t=c+F-m>F`$. When $`t=c`$, failure requires $`F\le c-2`$. Conversely suppose the labels other than one of capacity $`c`$ can be partitioned into groups of totals $`m,F<c`$, with at least one of the totals below $`c-1`$. Order the group with greater total before $`c`$ and the other group after $`c`$. The retained list stops within stage $`c`$ or at its end because $`P-2m=c+F-m`$ lies in $`[1,c]`$. If the totals are unequal, $`t<c`$ and the order fails (S2). If they are equal and below $`c-1`$, $`t=c`$ and $`F\le c-2`$, so it also fails. If the only partitions with both totals below $`c`$ have $`m=F=c-1`$, all orders are admissible.

This characterizes when every serial order satisfies (S2). Only a unique largest capacity can cause failure, because another capacity at least $`c`$ would lie in one of the two groups. In particular the exact formula applies whenever the largest capacity is tied, or $`3\max_a C_a\le P+2`$. On three labels every permutation is admissible precisely when the largest capacity is tied or the capacities are a permutation of $`(a,a,a+1)`$ for a positive integer $`a`$. In the latter case the single largest label has two other capacities $`c-1`$ each.

The formula also yields the limiting ratio in several real directions via exact integer formulas along a convergent sequence. If the largest coordinates of a positive direction $`p`$ are tied, simultaneous coordinatewise rounding down preserves the tie. If $`3\max_a p_a\le\sum_a p_a`$ and the largest coordinate is unique, round that coordinate down and the others up in $`np`$. For large $`n`$ this preserves the label of maximum capacity and yields $`3\max_a C_a\le\sum_a C_a`$. In either case the exact finite formula applies along this sequence. The capacity-direction limit theorem gives its limit as $`\gamma(p)`$.

## 5. Three unit capacities

For $`C=(1,1,1)`$ the serial deadlines are $`(1,1,2)`$. In (S4), the first two columns may use $`x=0`$ and $`y=b_1`$. Indeed replacing a first-step column's weights by these values increases its $`y`$ by at least its old $`x`$, and the increase of the maximum penalty is at most $`\beta`$ times the sum of the increases in $`y`$. Thus the objective does not decrease, and now $`z=b_1`$.

For the column with deadline two, write $`a=x+y`$. In the range $`0\le\beta<\alpha<1`$, the best choice is $`a=\min(b_1,b_2/q)`$ and $`x=(a-b_2)_+/\alpha`$. Indeed minimal coverage suffices to pay the needed loss and maximizes $`r x+y=a-\beta x`$. For $`s=b_2/b_1`$, the resulting coefficient is fractional linear on each of $`[0,q]`$ and $`[q,1]`$. It is decreasing on $`[q,1]`$, because its derivative there has the sign of $`2\beta/\alpha+\beta-3<0`$. Only $`s=0,q`$ need be considered. Therefore

**(S9)**

```math
\Gamma(1,1,1)=
\frac{r}{\max\bigl\{2-\beta,\,(3-2\beta)/(2-\alpha)\bigr\}}.
```

For $`(\alpha,\beta)=(0.9,0.2)`$, this gives $`22/65`$.
