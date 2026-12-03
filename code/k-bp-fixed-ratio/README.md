# Numerical checks and rational certificates / 复算与有理数证书

[English results](../../proofs/k-bp-fixed-ratio/fixed-ratio.md) · [中文结论](../../proofs/k-bp-fixed-ratio/fixed-ratio.zh-CN.md)

Run the following commands with Python 3.10 or later in this directory. The certificate and construction scripts use the standard library. The price-grid linear program also requires NumPy and SciPy.

在本目录使用 Python 3.10 或更新版本执行下列命令。证书程序与构造复跑只用标准库，价格网格线性规划还使用 NumPy 和 SciPy。

```text
python -B verify_equal.py
python -B verify_price_profile.py
python -B verify_small_ratio_stationary.py
python -B verify_near_equal_slope.py
python -B verify_large_ratio_threshold.py
python -B verify_mixed_example.py
python -B price_grid_lp.py --rho 2 --eta .4
python -B price_grid_lp.py --rho 2 --first-label 1 --cutoff 8 --prices 1 .9 .9 .82 .8 .74 .7 .66 .6 .58 .5 .42 .4 .3 .25 .2 .15 .1 .075 .05 0
```

| Command file | What it checks / 复核内容 |
|---|---|
| `verify_price_profile.py` | Rebuilds integer instances from price levels, tests triggers and shared coverage in tied levels, and replays greedy. / 从价格档重建整数实例，核对触发动作、同价档共享及贪心轨迹。 |
| `verify_small_ratio_stationary.py` | Uses rational inequalities and integer powers to certify the scalar formula throughout $`1\lt \rho\le1.103`$ at $`(0.9,0.2)`$, enclose its values at $`1.05`$ and $`1.10`$, and bracket the first zero of the construction's frozen budget in $`(1.103,1.104)`$. / 用有理数和整数幂比较认证整段简式，给出 $`1.05`$、$`1.10`$ 两个比例的数值括区，并验证匹配构造的冻结预算首次归零的区间。 |
| `verify_near_equal_slope.py` | Evaluates the right derivative and checks it by quadrature and finite differences of a constructed family. / 求右导数，并用数值积分和紧例差商对照。 |
| `verify_large_ratio_threshold.py` | Certifies the sufficient inequalities for every real $\rho\ge85$ at $(0.9,0.2)$ using rational bounds, then evaluates the roots numerically. / 先用有理数界认证大比例适用区间，再数值求根。 |
| `verify_mixed_example.py` | Verifies the rational separation between a mixed construction and the optimized restricted construction at $\rho=21/20$. / 复核混合构造与受限构造族的有理数严格分离。 |
| `price_grid_lp.py` | With `--eta` it generates the theorem's geometric grid, checks rational dual upper bounds on every branch and includes the truncation error. With `--prices` it provides a verified primal witness. / 指定 `--eta` 后按定理生成网格，逐分支核对有理对偶上界并计入截断误差。指定 `--prices` 后给出可核验的有理可行解。 |

At $\rho=2$ the listed 21-level profile gives $\gamma(1,2)<0.312398855218$ at $(0.9,0.2)$. Together with the strict improvement over the unrestricted ratio it gives $0.3107488981197<\gamma(1,2)<0.312398855218$. For prescribed accuracy use `--eta` with the positive geometric grid and the multiplicative correction in the theorem. Smaller values of $\eta$ give tighter analytic error bounds and require more computation. The function library `verify_equal.py` also runs on its own to reproduce the equal-capacity baseline. [Uniform grid theorem](../../proofs/k-bp-fixed-ratio/grid.md)

在 $(0.9,0.2)$ 处，给出的 21 档可行解证明 $\gamma(1,2)<0.312398855218$。结合固定比例严格优于容量不限的已证下限，可得 $0.3107488981197<\gamma(1,2)<0.312398855218$。需要预定精度时，使用 `--eta` 及截断定理规定的正几何网格和乘法修正。减小 $\eta$ 可降低解析误差界，计算规模随之增加。配套函数文件 `verify_equal.py` 也可单独运行以复算等容量基线。[统一网格定理](../../proofs/k-bp-fixed-ratio/grid.zh-CN.md)
