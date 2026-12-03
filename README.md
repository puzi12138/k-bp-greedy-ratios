# Sharp greedy ratios for K-BP assignment

**English** · [简体中文](README.zh-CN.md)

Each element can be assigned to at most one label. The objective is the sum of a monotone $N$-submodular function and a monotone orthant-supermodular function. At each step, greedy chooses the feasible element–label pair with the largest marginal gain.

## Separate capacities with a fixed number of labels

For every $N\ge2$ and every pair of actual curvatures $(\alpha,\beta)\in[0,1]^2$, the main theorem gives the exact worst-case ratio of greedy to the optimum. Its guarantee holds for each positive integer capacity vector and every tie rule. The sharp value is the infimum over finite instances and capacity vectors with that label count. Matching constructions use exactly $N$ labels.

The ratio is zero at $\beta=1$, $(1-\beta)/2$ when $\alpha\le\beta<1$, and $(1-\beta)/(3-\beta)$ when $\alpha=1$ and $\beta<1$. For $0\le\beta<\alpha<1$, a scalar equation with $N-2$ backward updates characterizes the exact ratio. It decreases strictly as $N$ grows and approaches $(1-\beta)/(2+\alpha-\beta)$ at rate $((1-\alpha)/2)^N$. The proof also characterizes when nearly worst-case instances must earn a positive fraction of their greedy value after the penultimate label fills. [Main theorem and proof](proofs/k-bp-fixed-labels.md)

If the capacity vector is prescribed in advance, finitely many linear programs give the exact ratio for $\beta<1$. At $\beta=1$ the ratio is zero for every such vector. [Prescribed capacities](proofs/k-bp-fixed-labels.md#2-fixed-capacities-and-a-finite-linear-program) · [Boundary cases](proofs/k-bp-fixed-labels-sections-7-9.md#9-the-curvature-boundary)

When the submodular curvature is $`\alpha=1`$, a scalar recursion on the greedy price drops gives the exact finite ratio for every prescribed positive integer capacity vector. The inverse ratio coefficient is the upper envelope of finitely many affine functions of the complementary curvature. For example, the capacities (2, 2, 5) at $`\beta=1/2`$ have sharp ratio **61/279**. [General theorem and examples](proofs/k-bp-alpha-one-capacities/general.md)

At this curvature, two labels of capacities (3,5) have a single switch at complementary curvature 16/21. The exact worst-case ratio is 19/86 at curvature 1/2 and 1/8 at the switch. For other prescribed capacities, a dynamic program recovers an optimal price chain. Under proportional scaling, capacity subset sums determine the eventual exact coefficient for three or more labels. [Two-label phases](proofs/k-bp-alpha-one-followup/two-label.md) · [Dynamic program](proofs/k-bp-alpha-one-followup/chain-dp.md) · [Proportional scaling](proofs/k-bp-alpha-one-followup/dilation.md) · [Theorems and reproduction](proofs/k-bp-alpha-one-followup/REPRODUCE.md)

## Prescribed capacity proportions

For every fixed $N\ge3$, every positive real vector $p$ and $0\le\beta<\alpha<1$, the sharp limiting ratio is now known whenever the integer capacities satisfy $C^{(n)}/n\to p$. The proof constructs instances at those same capacities in which every greedy choice is strict. A finite family of linear programs gives bounds at any prescribed accuracy. Among all proportions for the same number of labels, equal capacities maximize the limiting guarantee. [Theorem and matching construction](proofs/k-bp-fixed-n-directions/capacity-directions.md) · [Why equal capacities maximize the guarantee](proofs/k-bp-fixed-n-directions/refinement.md)

For every fixed odd number $`N\ge3`$ of equal-capacity labels and $`0\le\beta\lt\alpha\lt1`$, the sharp large-capacity limit is a maximum over $`O(N)`$ real parameters. Each stage contributes at most two free endpoints. Three labels require only two parameters and one monotone scalar equation. At curvatures (0.9, 0.2), the limiting ratio lies strictly between **0.30792656294111 and 0.30792656294113**. [Odd-label theorem and proofs](proofs/k-bp-odd-equal-limits/README.md) · [Three-label root certificate](proofs/k-bp-odd-equal-limits/three-label-two-arc.md) · [Earlier rational bounds](proofs/k-bp-fixed-n-directions/bracket.md) · [Reproduce the earlier bounds](code/k-bp-fixed-n-directions/README.md)

When both labels have capacity $`k`$, a finite formula gives the sharp ratio for every positive integer $`k`$ and every curvature pair. Explicit thresholds determine the minimizing construction, and the first-order correction quantifies the gap to the large-capacity limit. At curvatures $`(0.9,0.2)`$, the finite guarantee is **37.78%** for two slots per label and **36.14%** for three. The equal-capacity limit is **33.30%**. [Finite formula and proof](proofs/k-bp-finite-equal.md)

With any finite equal capacity and $`\alpha,\beta\lt1`$, adding a label to an even number of labels lowers the sharp guarantee exactly when the previous guarantee exceeds $`1-\alpha`$. [Finite parity theorem](proofs/k-bp-finite-parity.md)

For three labels of equal finite capacity, an exact test determines when two greedy price levels attain the worst-case ratio. At curvatures (0.9, 0.2) the ratio is exactly 44/135 with two slots per label. With three slots, the same construction gives a strictly higher ratio than the worst case. [Three-label criterion and proof](proofs/k-bp-three-two-level.md)

With three labels and two slots per label, five explicit coefficients determine the sharp greedy ratio when $`0\le\beta\lt\alpha\lt1`$. Direct formulas cover all remaining curvatures. At curvatures (0.8, 0.2), the exact ratio is 4096/11605. [Exact formula and proof](proofs/k-bp-three-labels-two-slots.md)

For any fixed number of labels with equal integer capacity, an ordered list of candidate price profiles now gives the exact finite guarantee in the range $`0\le\beta\lt\alpha\lt1`$. The candidate set depends on the capacity and on $`\alpha`$ and can be used for every $`\beta`$ in this range. With three labels of three slots each at (0.9, 0.2), the sharp ratio is **8694/27065** (about **32.12%**). The same finite guarantees bound the large-capacity limit with an explicit error. [Finite formulas and proofs](proofs/k-bp-finite-branches/finite-branch-index.md)

For every fixed label count, the worst-case ratio has a continuous limit as capacities grow in prescribed positive proportions. The proof characterizes which proportions attain the unrestricted guarantee for three or more labels. [Capacity theorems and proofs](proofs/k-bp-capacity-proportions.md) · [Reproduce the examples](code/k-bp-capacity-proportions/README.md)

For two labels with capacities $(n,\lfloor\rho n\rfloor)$, an exact variational formula gives the limiting worst-case ratio for every fixed $1<\rho<\infty$ and $0\le\beta<\alpha<1$. Matching instances realize the bound in the limit. A finite price grid gives upper and lower bounds at any prescribed accuracy. At $(\alpha,\beta)=(0.9,0.2)$ the limiting ratio is approximately **32.64%** at $\rho=1.10$ and **31.10%** at $\rho=100$. [Fixed-ratio theorem and examples](proofs/k-bp-fixed-ratio/fixed-ratio.md) · [Error bounds](proofs/k-bp-fixed-ratio/grid.md) · [Reproduction instructions](code/k-bp-fixed-ratio/README.md)

## Companion notes

| Result | Proof |
| --- | --- |
| Shared total capacity and the sharp bound when the label count can vary | [General curvature bounds](proofs/k-bp-greedy.md) |
| Two separate label capacities | [Exact two-label ratio](proofs/k-bp-two-label-exact.md) · [Earlier two-label bounds](proofs/k-bp-two-labels.md) |
| A certificate from the observed greedy choices under a shared total capacity | [Relabeling certificate](proofs/k-bp-relabel.md) |

The proofs establish the guarantees and matching constructions. The programs evaluate the scalar equation and check examples, asymptotics, and linear programs. [Fixed-label reproduction](code/k-bp-fixed-labels/README.md) · [Two-label reproduction](code/k-bp-two-label-exact/README.md)

References and attribution appear in the proofs. More topics and results are listed in the [mathematics research catalog](https://github.com/puzi12138/math-research).
