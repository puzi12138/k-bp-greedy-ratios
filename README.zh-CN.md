# K-BP 多标签分配的贪心紧界

[English](README.md) · **简体中文**

每个元素至多分给一个标签。目标函数是一个单调 $`N`$ 子模函数与一个单调正交超模函数之和。贪心每步选取当前可行、边际收益最大的元素与标签组合。

## 标签数固定且各标签分别限容量

对于每个 $`N\ge2`$ 和每对实际曲率 $`(\alpha,\beta)\in[0,1]^2`$，主定理给出贪心值与最优值之比的精确最坏界。下界对每组正整数容量以及任意平局处理均成立。精确最坏比在指定标签数下，对所有有限实例和容量向量取下确界。匹配构造恰用 $`N`$ 个标签。

$`\beta=1`$ 时最坏比为零。$`\alpha\le\beta<1`$ 时为 $`(1-\beta)/2`$。$`\alpha=1`$ 且 $`\beta<1`$ 时为 $`(1-\beta)/(3-\beta)`$。在 $`0\le\beta<\alpha<1`$ 的情形，精确值由包含 $`N-2`$ 次反向更新的一元方程确定。它随 $`N`$ 严格下降，并以 $`((1-\alpha)/2)^N`$ 的阶趋近 $`(1-\beta)/(2+\alpha-\beta)`$。证明还刻画了哪些参数下，逼近最坏比的实例在倒数第二个标签满载后，必须取得占总贪心收益正比例的收益。[主定理与证明](proofs/k-bp-fixed-labels.zh-CN.md)

如果预先指定容量向量，$`\beta<1`$ 时可用有限多个线性规划刻画精确最坏比。$`\beta=1`$ 时，每组指定容量对应的精确最坏比均为零。[指定容量的刻画](proofs/k-bp-fixed-labels.zh-CN.md#2-固定容量的有限线性规划) · [曲率边界](proofs/k-bp-fixed-labels-sections-7-9.zh-CN.md#9-曲率边界)

次模曲率 $`\alpha=1`$ 时，任意预定正整数容量向量的精确最坏比均可通过对贪心价格降幅作标量递推得到。逆系数是关于互补曲率的有限仿射函数上包络。例如容量 (2, 2, 5)、$`\beta=1/2`$ 时，锐值为 **61/279**。[一般定理与算例](proofs/k-bp-alpha-one-capacities/general.zh-CN.md)

在子模曲率为一时，容量 (3,5) 的两标签问题只有一个切换点 16/21。互补曲率为 1/2 时精确最坏比为 19/86，在切换点为 1/8。对一般预定容量，动态规划可还原最优价格链。三个及以上标签同比扩容时，容量子集和决定充分大倍数的精确逆系数。[两标签分支](proofs/k-bp-alpha-one-followup/two-label.zh-CN.md) · [动态规划](proofs/k-bp-alpha-one-followup/chain-dp.zh-CN.md) · [同比扩容](proofs/k-bp-alpha-one-followup/dilation.zh-CN.md) · [定理与复算](proofs/k-bp-alpha-one-followup/REPRODUCE.zh-CN.md)

## 预先指定标签容量比例

对每个固定的 $`N\ge3`$、每个正实向量 $`p`$ 以及 $`0\le\beta<\alpha<1`$，只要整数容量满足 $`C^{(n)}/n\to p`$，就有精确的渐近最坏比。证明在同一列容量上构造出逼近下界的实例，每一步的贪心选择都是唯一的。有限多个线性规划可以按指定精度给出上下界。固定标签数后，各标签容量相等能使渐近保证达到最大。[定理与匹配构造](proofs/k-bp-fixed-n-directions/capacity-directions.zh-CN.md) · [等容量为何最优](proofs/k-bp-fixed-n-directions/refinement.zh-CN.md)

固定任意奇数 $`N\ge3`$ 个等容量标签与曲率 $`0\le\beta\lt\alpha\lt1`$，大容量极限的精确最坏比可由 $`O(N)`$ 个实参数上的最大值求出。每阶段至多需要确定两个自由端点。三标签只需两个实参数和一个单调方程。在曲率 (0.9, 0.2)，极限比严格介于 **0.30792656294111 与 0.30792656294113** 之间。[奇数标签定理与证明](proofs/k-bp-odd-equal-limits/README.zh-CN.md) · [三标签根证书](proofs/k-bp-odd-equal-limits/three-label-two-arc.zh-CN.md) · [先前的有理数界](proofs/k-bp-fixed-n-directions/bracket.zh-CN.md) · [有理数界复算说明](code/k-bp-fixed-n-directions/README.md)

两个标签各有 $`k`$ 个名额时，现有有限公式给出每个正整数 $`k`$ 和全部曲率下的精确最坏比。显式阈值决定哪个构造最坏，一阶修正给出有限容量与大容量极限的差距。在曲率 $`(0.9,0.2)`$ 下，每个标签有两个名额时保证为 **37.78%**，三个名额时为 **36.14%**，等容量极限为 **33.30%**。[有限公式与证明](proofs/k-bp-finite-equal.zh-CN.md)

每个标签有相同的有限容量，且 $`\alpha,\beta\lt1`$ 时，给偶数个标签再增加一个标签会严格降低保证，当且仅当原保证大于 $`1-\alpha`$。[有限容量奇偶定理](proofs/k-bp-finite-parity.zh-CN.md)

三个标签各有相同的有限容量时，现已给出两档价格构造达到精确最坏比的充要条件。曲率 (0.9, 0.2) 下，每标签两个名额时最坏比恰为 44/135，三个名额时同一构造严格高于最坏比。[三标签判据与证明](proofs/k-bp-three-two-level.zh-CN.md)

三个标签各有两个名额且 $`0\le\beta\lt\alpha\lt1`$ 时，只需比较五个显式分式即可得到精确最坏贪心比。其余曲率也有闭式。在曲率 (0.8, 0.2) 下，精确值为 4096/11605。[精确公式与证明](proofs/k-bp-three-labels-two-slots.zh-CN.md)

固定标签数、每个标签名额相同时，在 $`0\le\beta\lt\alpha\lt1`$ 的范围内，一份有限的候选价格清单给出精确最坏比。清单由容量和 $`\alpha`$ 决定，可用于该范围内的所有 $`\beta`$。三个标签各有三个名额、曲率为 (0.9, 0.2) 时，精确值为 **8694/27065**（约 **32.12%**）。这些有限容量保证也给出大容量极限的显式误差界。[有限容量公式与证明](proofs/k-bp-finite-branches/finite-branch-index.zh-CN.md)

对每个固定标签数，容量按指定的正比例增长时，最坏比都有极限，且极限随比例连续变化。证明刻画了三个及以上标签在哪些比例下能达到容量不限的最坏比。[容量定理与证明](proofs/k-bp-capacity-proportions.zh-CN.md) · [例子的复算方法](code/k-bp-capacity-proportions/README.md)

两个标签的容量取 $`(n,\lfloor\rho n\rfloor)`$ 时，对每个固定的 $`1<\rho<\infty`$ 和 $`0\le\beta<\alpha<1`$，变分公式给出精确的渐近最坏比，匹配实例在极限中达到该界。用有限个价格档就能按指定精度给出上下界。取 $`(\alpha,\beta)=(0.9,0.2)`$ 时，$`\rho=1.10`$ 的渐近最坏比约为 **32.64%**，$`\rho=100`$ 时约为 **31.10%**。[固定比例定理与算例](proofs/k-bp-fixed-ratio/fixed-ratio.zh-CN.md) · [误差界](proofs/k-bp-fixed-ratio/grid.zh-CN.md) · [复算说明](code/k-bp-fixed-ratio/README.md)

## 相关证明

| 结论 | 证明 |
| --- | --- |
| 共用总容量与标签数可变时的精确界 | [一般曲率紧界](proofs/k-bp-greedy.zh-CN.md) |
| 两个标签各有容量 | [两标签精确比](proofs/k-bp-two-label-exact.zh-CN.md) · [早期两标签界](proofs/k-bp-two-labels.zh-CN.md) |
| 根据共用总容量下的实际贪心选择给出证书 | [改标损失证书](proofs/k-bp-relabel.zh-CN.md) |

数学证明给出了保证和匹配构造。配套程序用于求解标量方程，复算实例、渐近式和线性规划。[固定标签数复核](code/k-bp-fixed-labels/README.md) · [两标签复核](code/k-bp-two-label-exact/README.md)

各份证明列出所用文献与已有结果。更多课题与成果见[数学研究目录](https://github.com/puzi12138/math-research/blob/main/README.zh-CN.md)。
