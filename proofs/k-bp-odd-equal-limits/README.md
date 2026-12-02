# Positive-tail limits for an odd number of equal-capacity labels

**English** · [简体中文](README.zh-CN.md) · [Repository overview](../../README.md)

Fix $`N=2k+1\ge3`$ labels, each of integer capacity $`n`$, and fix actual curvatures $`0\le\beta\lt \alpha\lt 1`$. Write $`\gamma_N^{=}`$ for the limit as $`n\to\infty`$ of the worst greedy-to-optimum ratio, with positive optimum. The equal-capacity deadline theorem and its time-grid programs identify this limit and give convergent two-sided bounds. The following results eliminate the price function from the optimization. [Published equal-capacity theorem](https://github.com/puzi12138/k-bp-greedy-ratios/blob/cdf882df616f94eb1475fa1c04013dfad5fa475c/proofs/k-bp-fixed-n-directions/equal.md)

**All odd label counts.** Set $`\mu=1-\beta/\alpha`$. The stage cutoff prices $`a_j`$, cumulative costs, a shared-weight deficit $`K`$, and at most two price endpoints per stage give

```math
\frac{1-\beta}{\gamma_N^{=}}
=1+\alpha-\beta+
\max \frac{\sum_{j=1}^{k}a_j-\mu K}{H},
```

where $`H\gt 0`$ is the total cost. The two proofs below specify the admissible parameters and establish attainment. In each stage there is at most one open interval on which the solution leaves its piecewise affine lower bound. Once the endpoints are given, a linear equation determines the solution and finitely many tests verify each trial. The outer optimization has $`O(N)`$ real parameters. The guarantee holds under every tie rule, and finite instances with strict greedy choices and the specified actual curvatures approach the ratio along the prescribed equal integer capacities. [Formula and matching proof](odd-equal-free-boundaries.md) · [Attainment, zero deficit and finite tests](attainment.md)

**Three labels.** Across the full range of interior curvatures, the tail can be chosen from explicit two-parameter families. A monotone scalar equation then determines the head cost. If $`v=\alpha^{2/(1+\alpha)}`$, $`1/2\lt v\le(2+\alpha)/4`$ and $`0\le\beta\lt \alpha(2v-1)/(2v-\alpha)`$, the inverse coefficient equals $`1+\alpha-\beta+\alpha^2/(2v-\alpha)`$. A second branch gives an implicit exact value with a global optimality certificate at $`(\alpha,\beta)=(0.9,0.2)`$, where the ratio is approximately $`0.30792656294`$. [Two-parameter formula](three-label-two-parameters.md) · [Explicit branch](three-label-branch.md) · [Two-equation branch and certificate](three-label-two-arc.md)

**Reproduction.** The height cuts, explicit branch and two-equation root each have a standard-library check. The matching profile and global bound establish optimality. The two-equation result also uses a certified root in the stated box. The general formula retains a finite-dimensional optimization. A single scalar closed form and an operation count per trial depending only on the label count remain open. [Height cuts](verify-height-cuts.py) · [Explicit-branch checks](verify-three-label-branch.py) · [Interval root certificate](certify-three-label-two-arc.py)
