# 奇数个等容量标签的正尾极限

[English](README.md) · **简体中文** · [仓库总览](../../README.zh-CN.md)

设每个标签的整数容量都为 $`n`$，标签数固定为 $`N=2k+1\ge3`$。曲率满足 $`0\le\beta\lt \alpha\lt 1`$。本文求贪心值与正最优值的最坏比在 $`n\to\infty`$ 时的极限 $`\gamma_N^{=}`$。此前的等容量截止表和分档规划已经确定这个极限，并能从两侧逼近它。这里把连续价格函数从优化变量中消去。[已发表的等容量定理](https://github.com/puzi12138/k-bp-greedy-ratios/blob/cdf882df616f94eb1475fa1c04013dfad5fa475c/proofs/k-bp-fixed-n-directions/equal.zh-CN.md)

**一般奇数。** 令 $`\mu=1-\beta/\alpha`$。选择阶段截止价 $`a_j`$、各段累计成本、共享亏损 $`K`$，以及每阶段至多两个价格端点，可得精确公式

```math
\frac{1-\beta}{\gamma_N^{=}}
=1+\alpha-\beta+
\max \frac{\sum_{j=1}^{k}a_j-\mu K}{H}.
```

这里 $`H\gt 0`$ 为总成本。可行参数的条件、最大值的取得性和双方匹配见两份证明。每个阶段至多有一条离开分段仿射障碍的开区间。指定端点后，解由线性方程向前计算，给定一组参数后的检验有限。外层有 $`O(N)`$ 个实参数。这个极限给每种平局规则的保证，从每个整数容量的严格贪心实例可逼近它，并能使两个实际曲率恰为指定值。[一般公式与匹配](odd-equal-free-boundaries.zh-CN.md) · [极值取得、零亏损与有限检验](attainment.zh-CN.md)

**三标签。** 全部内点曲率范围只需在给定的尾价格族中取两个实参数，头部成本由一个单调方程给出。进一步，在 $`v=\alpha^{2/(1+\alpha)}`$、$`1/2\lt v\le(2+\alpha)/4`$、$`0\le\beta\lt \alpha(2v-1)/(2v-\alpha)`$ 时，逆系数为 $`1+\alpha-\beta+\alpha^2/(2v-\alpha)`$。另一分支在 $`(\alpha,\beta)=(0.9,0.2)`$ 给出带全局最优性证书的隐式精确值，其近似为 $`0.30792656294`$。[三标签两参数公式](three-label-two-parameters.zh-CN.md) · [显式分支](three-label-branch.zh-CN.md) · [两方程分支与认证](three-label-two-arc.zh-CN.md)

**复核材料。** 高度切割、显式分支和两方程实根各有一份标准库程序。最优性来自原始构造和全局上界；两方程证书还需在给定根盒中证明有根。一般公式保留有限维优化，一元闭式以及只依赖标签数的统一逐候选运算次数仍未给出。[高度切割](verify-height-cuts.py) · [显式分支核验](verify-three-label-branch.py) · [区间根证书](certify-three-label-two-arc.py)
