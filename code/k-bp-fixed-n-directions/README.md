# Price-grid certificates for a fixed capacity direction

Use Python 3.10 or later in this directory. NumPy and SciPy are needed to solve the linear programs. The `--verify` mode uses only the standard library.

## Reproducing the bounds

```text
python -B price_grid.py --p 1 1 1 --eta .4
python -B price_grid.py --p 1 1 1 --eta .4 --dual > geometric-certificate.json
python -S -B price_grid.py --verify geometric-certificate.json
python -S -B price_grid.py --verify equal-three-witness.json
python -B price_grid.py --p 1 1 1 --deadlines 10 37 37 --prices 1 .985 .97 .955 .94 .925 .91 .895 .88 .865 .85 .835 .82 .8 .75 .7 .65 .6 .5 .4 .3 .2 .15 .12 .105 .1 .095 .09 .085 .08 .075 .07 .065 .06 .055 .05 0
python -B price_grid.py --p 1 1 1 --alpha .2 --beta .1 --step .75 --dual > arithmetic-certificate.json
python -S -B price_grid.py --verify arithmetic-certificate.json
```

At curvatures $(\alpha,\beta)=(0.9,0.2)$ and direction $(1,1,1)$, the geometric run checks 171 deadline vectors on 18 levels. The certified grid coefficient is in $[2.526599150505170,2.526599150505173]$. Including the truncation factor yields the directional ratio interval $[0.296296296296296,0.316631152131927]$. The custom 37-level run gives the directional upper bound $0.308952985407596$. The included 23-level witness with small rational entries gives the exact upper bound $11451681600/37064341547$, which is less than $0.308967625540536$. These custom prices are chosen for the witness and have no truncation certificate.

Specify at least two positive rational capacities with `--p` and curvatures with `--alpha` and `--beta`. The defaults are $(1,1,1)$ and $(0.9,0.2)$. Use `--eta` for the geometric truncation theorem, `--step` for the arithmetic grid with a linear error bound, or strictly decreasing custom `--prices`. Custom prices can end at zero. With custom prices, omit `--deadlines` to search all cutoff vectors, up to permutation of labels with equal capacity. Use one-based indexes when supplying deadlines. Labels can have the same deadline and need no repeated prices.

The solver proposes a primal point and dual multipliers. The program checks primal capacities, losses and cumulative budgets with exact fractions. It also bounds every positive dual residual by a verified upper bound on its corresponding variable. For `--eta` and `--step` the ratio lower bound includes the analytic truncation factor and verification requires every branch of the corresponding grid. The sample arithmetic run checks 56 deadline branches on six levels, with exact grid coefficient $105/64$. For `--prices` the ratio lower bound is the universal bound $r/(2+\alpha-\beta)$. The grid coefficient interval refers to the supplied branch if `--deadlines` is present and to the searched grid otherwise.

Use `--primal` to export the rational profile. Use `--dual` to export that profile and the rational multipliers. The JSON rows contain the level, greedy label, comparison label and mass, with comparison label zero for elements omitted by the comparison. The columns contain the comparison label, deadline, attached row level, attached row label, mass and loss per unit mass. An independent comparison column has null row fields.

## Equal-capacity certificates and strict greedy paths / 等容量证书与严格轨迹

~~~text
python -S -B equal_triple.py --unit-certificate
python -S -B equal_triple.py --direction-witness
python -B equal_triple.py 1 2 4 8 16 32
python -S -B odd_gap.py --certify-example
python -S -B verify_realization.py
python -S -B bracket_triple.py --verify bracket-triple-128.json
~~~

The first two commands verify an exact finite ratio and a rational asymptotic upper bound. The optimization run checks finite primal and dual bounds, including the finite maximum-singleton deduction. The odd-gap calculation encloses two scalar roots using rational arithmetic. The greedy replay checks simultaneous deadline prices, two common blocks sharing coverage within one level, the last active comparison and actual curvatures. The 128-bin certificate gives a lower and an upper bound for the limiting three-equal-label ratio. [Finite equal-capacity LP](EQUAL_TRIPLE.md) · [Time-bin certificate](../../proofs/k-bp-fixed-n-directions/bracket.md)

前两条命令分别验证有限精确比和有理渐近上界。有限规划按每个容量核验原始与对偶证书，保留最大单点扣项。奇数间隙程序以有理数夹定两个标量根。贪心回放核验多个同价截止、同档两共同块的共享量、最后可行比较动作和两项实际曲率。128 档证书分别给出三等容量极限的下界和匹配实例上界。[等容量有限规划](EQUAL_TRIPLE.md) · [时间分档证书](../../proofs/k-bp-fixed-n-directions/bracket.zh-CN.md)

## 中文复跑说明

在本目录用 Python 3.10 或更新版本执行上列命令。求解线性规划需要 NumPy 和 SciPy，`--verify` 只用标准库。曲率 $(0.9,0.2)$、等容量方向 $(1,1,1)$ 的几何网格用 18 个价格档，按对称性合并后共 171 个截止向量。网格系数在 $[2.526599150505170,2.526599150505173]$ 内。计入统一截断误差后，方向最坏比在 $[0.296296296296296,0.316631152131927]$ 内。

37 档自选价格给出的严格上界为 $0.308952985407596$。随附的 23 档证书使用较短的有理数条目，给出精确上界 $11451681600/37064341547<0.308967625540536$。自选价格用于提供可行见证，相应的方向下界仍是通用保证 $r/(2+\alpha-\beta)$。

`--p` 接受至少两个正有理容量，`--alpha`、`--beta` 指定曲率。`--eta` 选择有误差保证的几何网格，`--step` 使用具有线性误差界的等差网格。`--prices` 指定严格递减的价格，末价可以为零。自选价格可用 `--deadlines` 为每个标签指定从 1 起算的截止档，同档可有多个标签。不指定时按等容量标签的对称性枚举全部分支。

`--primal` 输出有理原始证书，`--dual` 还输出有理对偶乘子。程序逐项核对原始证书的容量、曲率预算及累计供需。对偶证书用每个变量的上界补偿其正残差。几何网格和等差网格的双边认证均涵盖全部截止分支及解析截断误差。等差示例用六档检查 56 个截止分支，网格系数恰为 $105/64$。
