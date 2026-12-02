# Sharp branches for three labels with finite capacities

**English** · [简体中文](finite-branch-index.zh-CN.md)

Let $`\Gamma_{N,n}`$ be the infimum of greedy value divided by positive optimum when each of $`N`$ labels has $`n`$ slots. The integer capacities and actual curvatures are prescribed. Every tie rule satisfies each lower bound. Matching instances with a unique choice at every step approach the sharp value. Write $`r=1-\beta`$.

## Beyond the two-level profile

- **An adjacent branch for every $`n\ge3`$.** The early price drops from 1 to $`s=1-\alpha/(2n)`$, and the tail starts at $`q=1-\alpha`$. The three cuts determining the largest shared weight start at $`1,2,n+1`$. The inequalities in (3) are necessary and sufficient for these prices to attain the sharp ratio. For every $`n\ge3`$, they hold on an open set next to the two-level region. Equation (8a) characterizes all optimal prices when the inequalities are strict. [General branch theorem](post-facet-general.md)
- **Explicit branches at capacities $`(3,3,3)`$.** The formulas cover $`41/50\le\alpha\le1`$ and every $`0\le\beta\le1`$. At $`\alpha=9/10`$ the switches are $`63/248,24/29`$ and $`\Gamma_{3,3}(9/10,1/5)=8694/27065`$. At $`\alpha=41/50`$ four distinct intervals have positive length. [Three-branch formula](three-slot-slice.md) · [Four-branch supplement](three-slot-four-branches.md) · [Rational slice certificate](verify-three-slot-slice.py)
- **Other curvatures and finite capacities.** For every $`n\ge1`$ and $`0\le\beta\lt \alpha\lt 1`$, the ordered-cut formula expresses $`r/\Gamma_{3,n}`$ as the maximum of fewer than $`13^{2n}`$ affine functions of $`\beta`$. At a fixed $`\alpha`$, determinants and finite comparisons determine the candidates. The proof covers equal-capacity deadline tables of any label count with fewer than $`13^D`$ candidates for a table of $`D`$ steps. For unequal capacities an ordinary serial table carries a realizability condition. The general [finite-template theorem](../k-bp-fixed-labels.md#2-fixed-capacities-and-a-finite-linear-program) covers all prescribed capacities. [Ordered-cut theorem](three-ordered-profiles.md) · [Endpoint enumeration](ordered-endpoints.md) · [Exact enumeration program](ordered-profiles.py)

A different sharp branch occurs below the two-level projection threshold $`\alpha=n/(n+1)`$. For every $`n\ge2`$, its necessary and sufficient test uses four cut weights and at most two early-stage slacks. The finite sharp ratios themselves also bound the directional limit. With $`s=\lceil(2+\beta)(1+\alpha)/(1-\alpha)\rceil`$, one has $`(1-s/n)\Gamma_{N,n}\le\gamma_N^{\rm eq}\le\Gamma_{N,n}`$ for $`n\gt s`$ in the interior curvature range. [Four-cut branch below the threshold](second-four-cut.md) · [Error bound at the prescribed integer capacity](equal-integer-rate.md)

With three labels and two slots per label, five explicit candidates give the exact ratio at all interior curvatures. [Exact formula for two slots per label](../k-bp-three-labels-two-slots.md)

## Curvature boundaries at prescribed integer capacities

Write $`P=\sum_i C_i`$ and let $`K`$ be the largest subset sum of the label capacities that is at most $`P/2`$. For $`0\le\alpha\le\beta\lt 1`$, the exact ratio at any prescribed capacities is $`r/(2-\beta/K)`$. At $`\alpha=1`$ the three-equal-label formula is $`r/(2+r-\beta/n)`$. For at least five equal labels, a finite explicit formula also covers all $`\beta\lt 1`$. Both proofs give a universal lower bound and a matching construction. [Subset sums and prescribed capacities](partition-curvature.md) · [Capacity partitions at curvature one](alpha-one-partition.md)

## Reproducing the exact examples

For the two-level criterion, the unique $`\beta`$ at $`\alpha=n/(n+1)`$ is $`n(n-1)/(n^2+n-1)`$ for $`n\ge2`$. The ordered-cut proof gives a rational example where a dual certificate requires a cut inside a threshold plateau. [Two-level criterion](../k-bp-three-two-level.md#4-the-curvature-threshold-and-a-strict-drop-from-two-labels) · [Interior threshold example](three-ordered-profiles.md#7-an-interior-threshold-cut-can-be-necessary)

Run the following commands in this directory. The first verifies the step-price certificates at all four endpoints. The others independently enumerate the upper envelope for two slices. All three commands use the Python standard library.

~~~sh
python -S -B verify-three-slot-slice.py
python -S -B ordered-profiles.py 3 9/10
python -S -B ordered-profiles.py 3 7/10
~~~

These branch results fix $`n`$, and the enumeration bound grows with $`n`$. The published directional formula and its error bounds continue to describe the large-capacity limit for odd equal label counts with a positive tail. [Capacity-direction theorem](../k-bp-fixed-n-directions/capacity-directions.md)
