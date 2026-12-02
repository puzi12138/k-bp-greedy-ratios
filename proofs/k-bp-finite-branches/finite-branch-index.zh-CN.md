# 三标签有限容量的精确分支

[English](finite-branch-index.md) · **简体中文**

设 $`\Gamma_{N,n}`$ 为 $`N`$ 个标签各有 $`n`$ 个名额时，贪心收益与正最优收益之比的下确界。所有结论都固定整数容量和实际曲率。下界对每一种平局处理成立，反向实例以严格的逐步选择逼近锐值。以下以 $`r=1-\beta`$ 记互补曲率的剩余系数。

## 两档失效后的精确值

- **每个 $`n\ge3`$ 的首个相邻分支。** 新价格在早段从 1 降至 $`s=1-\alpha/(2n)`$，以 $`q=1-\alpha`$ 进入尾段。三个决定最大共享量的截止步是 $`1,2,n+1`$。式 (3) 的线性不等式是这一价格向量达到最坏比的充要条件。每个 $`n\ge3`$ 都有一个与原两档区域相邻的参数开集满足该条件。式 (8a) 还给出各不等式严格时的全部最优价格。[一般分支证明](post-facet-general.zh-CN.md)
- **容量 $`(3,3,3)`$ 的显式分段式。** 对 $`41/50\le\alpha\le1`$ 和每个 $`0\le\beta\le1`$，各分支及切换曲线都可直接计算。在 $`\alpha=9/10`$ 上，切换点为 $`63/248,24/29`$，且 $`\Gamma_{3,3}(9/10,1/5)=8694/27065`$。在 $`\alpha=41/50`$ 上共有四个非空分支。[三分支主稿](three-slot-slice.zh-CN.md) · [四分支附录](three-slot-four-branches.zh-CN.md) · [有理切片证书](verify-three-slot-slice.py)
- **其他曲率与整数容量。** 对每个 $`n\ge1`$ 和 $`0\le\beta\lt \alpha\lt 1`$，有序切割公式把 $`r/\Gamma_{3,n}`$ 写成少于 $`13^{2n}`$ 条关于 $`\beta`$ 的仿射函数的最大值。给定 $`\alpha`$，候选仅由行列式和有限次比较决定。具有 $`D`$ 步的等容量多标签截止表同样适用，候选少于 $`13^D`$。不等整数容量的普通串行表须检查其截止顺序能否实现。任意预定容量仍可用原一般有限模板计算。[有序候选定理](three-ordered-profiles.zh-CN.md) · [端点候选](ordered-endpoints.zh-CN.md) · [有理数枚举程序](ordered-profiles.py)

在原两档区域的曲率门槛 $`\alpha=n/(n+1)`$ 以下，还有一个不同的精确分支。对每个 $`n\ge2`$，其充要判据只需四个切割权重及至多两个首段余量。在 $`0\le\beta\lt \alpha\lt 1`$ 时，还可用实际有限锐界夹逼方向极限。令 $`s=\lceil(2+\beta)(1+\alpha)/(1-\alpha)\rceil`$，则每个 $`n\gt s`$ 都满足 $`(1-s/n)\Gamma_{N,n}\le\gamma_N^{\rm eq}\le\Gamma_{N,n}`$。[门槛以下的四切割分支](second-four-cut.zh-CN.md) · [实际整数容量的误差保证](equal-integer-rate.zh-CN.md)

三个标签各有两个名额时，全曲率下只需比较五个显式候选。[各有两个名额的精确公式](../k-bp-three-labels-two-slots.zh-CN.md)

## 任意整数容量的曲率边界

设 $`P=\sum_i C_i`$，$`K`$ 为所有标签子集的容量和中不超过 $`P/2`$ 的最大值。对 $`0\le\alpha\le\beta\lt 1`$，任意预定容量的精确比是 $`r/(2-\beta/K)`$。在 $`\alpha=1`$ 边界，三等容量的精确比为 $`r/(2+r-\beta/n)`$。当等容量的标签数至少为五时，也有覆盖所有 $`\beta\lt 1`$ 的有限显式公式。两篇证明均给出下界和匹配构造。[一般容量的子集公式](partition-curvature.zh-CN.md) · [完全覆盖曲率的容量分组公式](alpha-one-partition.zh-CN.md)

## 复算有理数算例

在两档判据的左端点 $`\alpha=n/(n+1)`$，唯一的 $`\beta`$ 为 $`n(n-1)/(n^2+n-1)`$，其中 $`n\ge2`$。有序切割稿给出了一个有理数例子，其中对偶证书必须使用阈值平台内部的切割。[两档判据](../k-bp-three-two-level.zh-CN.md#4-曲率门槛和严格下降的参数) · [内部切割例子](three-ordered-profiles.zh-CN.md#7-对偶证书有时必须使用阈值区间的内部切割)

在本目录运行下列命令。第一条检查全部四个端点上的阶跃价证书。后两条独立枚举两组参数的上包络。程序只使用 Python 标准库。

~~~sh
python -S -B verify-three-slot-slice.py
python -S -B ordered-profiles.py 3 9/10
python -S -B ordered-profiles.py 3 7/10
~~~

这里的有限结论与 $`n\to\infty`$ 的方向极限是两个问题。上述分支逐个处理固定 $`n`$，候选数量会随 $`n`$ 增长。奇数等容量正尾方向的极限沿用已发表的精确变分式与误差界。[容量方向定理](../k-bp-fixed-n-directions/capacity-directions.zh-CN.md)
