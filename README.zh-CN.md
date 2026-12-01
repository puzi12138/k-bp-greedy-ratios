# K-BP 多标签分配的贪心紧界

[English](README.md) · **简体中文**

每个元素至多分给一个标签。目标函数是一个单调 $N$ 子模函数与一个单调正交超模函数之和。贪心每步选取当前可行、边际收益最大的元素与标签组合。

## 标签数固定且各标签分别限容量

对于每个 $N\ge2$ 和每对实际曲率 $(\alpha,\beta)\in[0,1]^2$，主定理给出贪心值与最优值之比的精确最坏界。下界对每组正整数容量以及任意平局处理均成立。精确最坏比在指定标签数下，对所有有限实例和容量向量取下确界。匹配构造恰用 $N$ 个标签。

$\beta=1$ 时最坏比为零。$\alpha\le\beta<1$ 时为 $(1-\beta)/2$。$\alpha=1$ 且 $\beta<1$ 时为 $(1-\beta)/(3-\beta)$。在 $0\le\beta<\alpha<1$ 的情形，精确值由包含 $N-2$ 次反向更新的一元方程确定。它随 $N$ 严格下降，并以 $((1-\alpha)/2)^N$ 的阶趋近 $(1-\beta)/(2+\alpha-\beta)$。证明还刻画了哪些参数下，逼近最坏比的实例在倒数第二个标签满载后，必须取得占总贪心收益正比例的收益。[主定理与证明](proofs/k-bp-fixed-labels.zh-CN.md)

如果预先指定容量向量，$\beta<1$ 时可用有限多个线性规划刻画精确最坏比。$\beta=1$ 时，每组指定容量对应的精确最坏比均为零。[指定容量的刻画](proofs/k-bp-fixed-labels.zh-CN.md#2-固定容量的有限线性规划) · [曲率边界](proofs/k-bp-fixed-labels.zh-CN.md#9-曲率边界)

## 相关证明

| 结论 | 证明 |
| --- | --- |
| 共用总容量与标签数可变时的精确界 | [一般曲率紧界](proofs/k-bp-greedy.zh-CN.md) |
| 两个标签各有容量 | [两标签精确比](proofs/k-bp-two-label-exact.zh-CN.md) · [早期两标签界](proofs/k-bp-two-labels.zh-CN.md) |
| 根据共用总容量下的实际贪心选择给出证书 | [改标损失证书](proofs/k-bp-relabel.zh-CN.md) |

数学证明给出了保证和匹配构造。配套程序用于求解标量方程，复算实例、渐近式和线性规划。[固定标签数复核](code/k-bp-fixed-labels/README.md) · [两标签复核](code/k-bp-two-label-exact/README.md)

各份证明列出所用文献与已有结果。更多课题与成果见[数学研究目录](https://github.com/puzi12138/math-research/blob/main/README.zh-CN.md)。
