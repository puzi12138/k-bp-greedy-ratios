# Sharp greedy ratios for K-BP assignment

**English** · [简体中文](README.zh-CN.md)

Each element can be assigned to at most one label. The objective is the sum of a monotone $N$-submodular function and a monotone orthant-supermodular function. At each step, greedy chooses the feasible element–label pair with the largest marginal gain.

## Separate capacities with a fixed number of labels

For every $N\ge2$ and every pair of actual curvatures $(\alpha,\beta)\in[0,1]^2$, the main theorem gives the exact worst-case ratio of greedy to the optimum. Its guarantee holds for each positive integer capacity vector and every tie rule. The sharp value is the infimum over finite instances and capacity vectors with that label count. Matching constructions use exactly $N$ labels.

The ratio is zero at $\beta=1$, $(1-\beta)/2$ when $\alpha\le\beta<1$, and $(1-\beta)/(3-\beta)$ when $\alpha=1$ and $\beta<1$. For $0\le\beta<\alpha<1$, a scalar equation with $N-2$ backward updates characterizes the exact ratio. It decreases strictly as $N$ grows and approaches $(1-\beta)/(2+\alpha-\beta)$ at rate $((1-\alpha)/2)^N$. The proof also characterizes when nearly worst-case instances must earn a positive fraction of their greedy value after the penultimate label fills. [Main theorem and proof](proofs/k-bp-fixed-labels.md)

If the capacity vector is prescribed in advance, finitely many linear programs give the exact ratio for $\beta<1$. At $\beta=1$ the ratio is zero for every such vector. [Prescribed capacities](proofs/k-bp-fixed-labels.md#2-fixed-capacities-and-a-finite-linear-program) · [Boundary cases](proofs/k-bp-fixed-labels.md#9-the-curvature-boundary)

## Companion notes

| Result | Proof |
| --- | --- |
| Shared total capacity and the sharp bound when the label count can vary | [General curvature bounds](proofs/k-bp-greedy.md) |
| Two separate label capacities | [Exact two-label ratio](proofs/k-bp-two-label-exact.md) · [Earlier two-label bounds](proofs/k-bp-two-labels.md) |
| A certificate from the observed greedy choices under a shared total capacity | [Relabeling certificate](proofs/k-bp-relabel.md) |

The proofs establish the guarantees and matching constructions. The programs evaluate the scalar equation and check examples, asymptotics, and linear programs. [Fixed-label reproduction](code/k-bp-fixed-labels/README.md) · [Two-label reproduction](code/k-bp-two-label-exact/README.md)

These research notes expand a topic from the [mathematics notes collection](https://github.com/puzi12138/math-notes-e-and-grid-snakes). References and attribution appear in the proofs.
