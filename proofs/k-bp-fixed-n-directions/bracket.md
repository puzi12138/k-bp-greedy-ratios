# Two-sided time-bin bounds for three equal capacities

[Main theorem](capacity-directions.md) · [简体中文](bracket.zh-CN.md)

Let $\gamma_3=\gamma_3(1,1,1)$ denote the asymptotic worst greedy ratio when each of three labels has capacity $n$ and $n$ tends to infinity. Keep $0\le\beta<\alpha<1$ and $r=1-\beta$. For $(\alpha,\beta)=(9/10,1/5)$, a common grid with $m=128$ time bins per label gives the rigorous bounds

$$
0.307817<
\frac{800000000000000}{2598946428937961}
\ \le\ \gamma_3\ \le\
\frac{3600000000092316}{11686871112688097}
<0.308038.
$$

The lower bound uses the linear program with comparisons at bin ends. The upper bound uses a rational profile feasible for comparisons at bin starts, and a matching coverage construction from that profile.

## The bin-end relaxation

Pad with zero elements so that greedy and an optimum both fill all capacities. At the start of step $t$, at most $t-1$ comparison elements are assigned and at most $\lfloor(t-1)/n\rfloor$ labels are full. Hence at most $(t-1)+n\lfloor(t-1)/n\rfloor$ optimal actions have lost feasibility. For $1\le t\le2n$, this is exactly the number of standard deadlines strictly before $t$, where the standard list contains one deadline at each step $1,\ldots,2n$ and $n$ extra deadlines at step $n$. It follows by sorting that the standard deadline of every optimal action is weakly earlier than its actual final feasible step.

Apply the pairwise coverage representation to $f$. It preserves the sum of the comparison coverage singletons, which is $f(O)$. Each row supplies at most $\alpha$ times its selected $f$ marginal, and each column can lose at most $\alpha$ times its coverage singleton. Use the original $g$ singleton on each comparison column. Its sum bounds $r g(O)$. Coverage plus this singleton is a nonincreasing comparison price on the entire feasible prefix for that action. The row gain $b_t$ is the minimum actual greedy gain through step $t$. The comparison price at $t$ is at most $b_t$ since it was feasible at all earlier steps. The actual selected $f$ marginal at $t$ is also at most $b_t$, by diminishing marginals and the feasibility of that action at all earlier steps. Keep only shared weights from rows strictly before the standard deadline. This preserves the comparison prices through the standard deadline, while any weight removed from a comparison column can be made private to preserve its singleton.

Take $n=mL$ and divide the first $2n$ steps into $2m$ bins of $L$ steps. Normalize $\sum_{t\le2n}b_t=1$. This sum is positive when the optimum is positive because a positive value and the singleton bounds force a positive first selected gain. Let $B_i$ be the sum of the gains $b_t$ in bin $i$. Each ordinary group of comparison columns collects the $L$ step deadlines in one bin. The additional capacity cutoff group collects the $n=mL$ extra deadlines at step $n$. Let $d_j$ be the deadline bin of group $j$, $w_jL$ its mass, and $X_j,Y_j$ its total coverage and complementarity singletons. Here $w_j=1$ for an ordinary group and $w_j=m$ for the capacity cutoff group. Use nondecreasing cumulative shared weights $U_{ij}$ up to the end of bin $i$, with $U_{0j}=0$. The relaxation is

$$
\begin{aligned}
B_1\ge\cdots\ge B_{2m}\ge0,\qquad &\sum_i B_i=1,\\
X_j+Y_j-U_{ij}&\le w_jB_i &&(i\le d_j),\\
U_{d_jj}&\le\alpha X_j,\\
\sum_{j:i\le d_j}(U_{ij}-U_{i-1,j})&\le\alpha B_i &&(1\le i\le2m).
\end{aligned}
$$

If $i<d_j$, all columns of group $j$ compete throughout bin $i$. Their prices at its end are no larger than at each earlier point. Summing their price inequalities at every step of the bin and dividing by $L$ gives the second row. At an ordinary group's deadline bin, each column competes on its own standard deadline step. Summing once over those steps gives $B_i$. At the capacity cutoff, every column competes at step $n$, with $n b_n\le mB_m$. The final row follows by summing the resource budgets of all steps of the bin. This proves that every finite instance with $m\mid n$ fits the relaxation.

Let $R_m^+$ be its maximum of $r\sum_jX_j+\sum_jY_j$. The normalization uses gains through step $2n$ whose sum is at most the actual total greedy value. Therefore every such finite instance has ratio at least $r/R_m^+$. The existence of the fixed-direction limit transfers this lower bound along the subsequence $m\mid n$ to $\gamma_3$.

## The bin-start construction

For an upper bound on $\gamma_3$, use no shared weight from the deadline bin itself and replace the second row by $X_j+Y_j-U_{i-1,j}\le w_j B_i$ for $i\le d_j$. Any feasible profile realizes an instance with capacities $(mL,mL,mL)$ as follows. The first $m$ bins of $L$ rows each use label 1 and have same-element comparison actions on label 3. The cutoff group consists of $mL$ independent comparison actions on label 1. The next $m$ bins use label 3 and have same-element comparison actions on label 2. These groups fill all three comparison capacities. Complete greedy with $mL$ zero-gain actions on label 2.

Every row in bin $i$ has coverage singleton $B_i/L$ and zero complementarity weight. Each column in group $j$ has singletons $X_j/(w_j L)$ and $Y_j/(w_j L)$. Give each ordered row and column pair from bin $i$ and group $j$ a separate common resource of weight $(U_{ij}-U_{i-1,j})/(w_jL^2)$ for $i<d_j$. Private coverage completes the singletons. No such resource joins actions on the same element, since shares occur strictly before the comparison deadline bin. The row and column curvature budgets hold. At the start of any bin the largest still feasible comparison price is at most $B_i/L$, and it only decreases within the bin when preceding shared resources are covered. A comparison action whose standard deadline is earlier has already been blocked by its element or the filled first label. Later greedy rows have no larger singleton. Thus tiny strictly decreasing private bonuses force the entire prescribed greedy order at an arbitrarily small extra cost for each fixed $L$.

Use $g(X)=(\sum_{o\in X}y_o-\beta\max_{o\in X}y_o)/r$, with zero weights on greedy rows. Its candidate marginal on the greedy path is each action's weight. The coverage and complementarity functions have curvatures at most the prescribed values. An independent two-action curvature witness, scaled below the strict bonuses and supported on one existing label, gives the actual curvatures while leaving the prescribed choices in place. The designated comparison columns have mutually disjoint coverage, so $r$ times their comparison value is $r\sum_j X_j+\sum_jY_j-\beta\max_o y_o$. The last term tends to zero as $L\to\infty$, and the total greedy cost tends to $\sum_i B_i$. Consequently a feasible profile with positive comparison value gives

$$
\gamma_3\le
\frac{r\sum_i B_i}{r\sum_jX_j+\sum_jY_j}.
$$

## Deterministic rational verification

In the bin-end program, write the inequalities as $Dv\le0$, the normalization as $Ev=1$, and the objective as $c^{\mathsf T}v$. Feasible coordinates are bounded by $B_i\le1$, $U_{ij}\le\alpha$, and $X_j,Y_j\le w_j+\alpha$. The cumulative resource bound follows by summing the row budgets. The column bound follows from the first-bin price constraint. For any nonnegative rational multipliers $a$ and any rational scalar $z$, writing $K_l$ for the coordinate caps gives

$$
c^{\mathsf T}v\le z+\sum_l K_l[c-D^{\mathsf T}a-E^{\mathsf T}z]_{l,+}.
$$

For the bin-start profile, the verifier reads nonnegative rational row-to-group weights strictly before each group's deadline and checks their sum against the group's column budget. In each row bin it recomputes the required maximum comparison price and the outgoing shared weight divided by $\alpha$. Taking their maximum and then the nonincreasing suffix maximum gives valid $B_i$. Their total is the certified cost in the bin-start bound.

## Other fixed numbers of equal capacities

For any $N\ge2$, the same cutoff construction uses $\lceil N/2\rceil m$ row bins, one ordinary group per row bin, and one additional group of mass $m$ at each bin $jm$ for $1\le j\le\lfloor N/2\rfloor$. The general equal-capacity deadline theorem gives this standard list and its matching label arrangement. The bin-end and bin-start arguments then apply group by group. For example, at $N=4$ and $m=16$ the certified bounds are

$$
\frac{200000000000000}{671362683345559}\ \le\
\gamma_4(1,1,1,1)\ \le\
\frac{1200000000000292}{4023292083590441}.
$$

They contain the independently obtained scalar value $\gamma_4(1,1,1,1)\simeq0.298100181465$ for these curvatures.

## Uniform error from the bin-end program

For $N=3$, the original bin-end program also gives a uniform convergence guarantee. Let $k=\lceil2(1+\alpha)/(1-\alpha)\rceil$ and $m>k$. Then

$$
\frac{r}{R_m^+}\le\gamma_3\le
\left(1+\frac{k}{m-k}\right)\frac{r}{R_m^+}.
$$

Indeed $R=R_m^+\ge2$, as seen by using equal positive prices for the first $m$ bins and zero later prices, with zero-loss comparison columns in the first stage. Take optimal bin-end data and delete the first $k$ row bins and their ordinary comparison groups. For each remaining column subtract $U_{kj}$ from its singleton $X_j$ and all its subsequent cumulative shared weights. This preserves the residual bids and relaxes its curvature inequality. The deleted groups lose at most $B_j+U_{jj}$ each in effective comparison value. All removed shared weight from the prefix, across deleted and surviving columns together, is at most $\alpha H_{\rm pre}$ where $H_{\rm pre}=\sum_{i\le k}B_i$. Thus the new comparison value $V'$ and remaining cost $H_{\rm rem}=1-H_{\rm pre}$ satisfy

$$
V'/R\ge H_{\rm rem}+\frac{R-1-\alpha}{R}H_{\rm pre}.
$$

Here $H_{\rm rem}>0$. If it vanished, no later bin could share or pay a positive remaining comparison price. Every remaining column would have zero value, contrary to the displayed inequality and $R\ge2$.

Set the first surviving row price to $(1+\alpha)B_{k+1}$ and each subsequent row price to the preceding original price. This makes all bin-start comparisons feasible. In the first retained bin the price increase covers its own shared resources, whose contribution to any group's price per unit of mass is at most $\alpha B_{k+1}/w_j$. Later bins use the preceding bin-end bound. Delete the resource share from each group's own deadline bin since only earlier shares enter the last comparison. Monotonicity of the old prices and the row budgets ensure feasibility of all remaining shares. The new cost $H'$ obeys

$$
H'\le H_{\rm rem}+(1+\alpha)B_{k+1}\le V'/R .
$$

The last inequality uses $H_{\rm pre}\ge k B_{k+1}$ and $(R-1-\alpha)/R\ge(1-\alpha)/2$. The missing $k$ bins of label 1 can be filled immediately before the last retained bin of that label at that bin's new price. These rows need no shared resources and have no comparison column on their elements. The last retained bin price bounds every active comparison at the insertion point, so the added choices can be forced by the same vanishing bonuses. That price is no larger than $H'/(m-k)$ by monotonicity. The $k$ omitted comparison groups may be padded with zero-value actions on label 3. This restores equal capacities and increases the cost by at most $kH'/(m-k)$, giving the upper error bound.

## Reproduction

The saved 128-bin certificate contains the integer-scaled bin-end multipliers and the rational bin-start profile. The standard-library check recomputes both fractions in the displayed ratio bracket. NumPy and SciPy are needed to generate candidate solutions. Two different solver releases may produce different rational profiles. The saved data allow the reported endpoints to be checked without the solver.

~~~text
python -S -B bracket_triple.py --verify bracket-triple-128.json
python -B bracket_triple.py 128 --method highs-ipm
python -B bracket_triple.py 128 --method highs-ipm --begin
python -B bracket_triple.py 16 --labels 4 --method highs-ipm
python -B bracket_triple.py 16 --labels 4 --method highs-ipm --begin
~~~
