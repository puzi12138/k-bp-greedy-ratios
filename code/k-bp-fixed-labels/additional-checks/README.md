# Additional fixed-label checks / 固定标签数补充复核

Use Python 3.10 or newer. Keep these four Python files in the same directory and run the commands there. The first three commands use only the Python standard library. The fixed-capacity comparison also requires NumPy and SciPy.

使用 Python 3.10 或更新版本。请将四个 Python 文件放在同一目录，在该目录执行下列命令。前三条命令只用 Python 标准库。固定容量对照还需要 NumPy 和 SciPy。

```text
python -B n_exact_ratio.py 3 0.9 0.2
python -B n_reconstruct.py
python -B n_rate_constant.py 0.9 0.2 --steps 24
python -B n_trace_lp.py 1 1 1 --alpha .9 --beta .2 --compare-full
```

| Program | What it computes | 计算内容 |
|---|---|---|
| `n_exact_ratio.py` | The sharp approximation ratio over arbitrary positive integer capacities for a fixed label count. Supports $N\ge2$ and actual curvatures in $[0,1]^2$. The example gives approximately `0.297013173738191`. | 给定标签数、允许正整数容量任意变化时的精确最坏近似比。支持 $N\ge2$ 和 $[0,1]^2$ 内的实际曲率。示例约为 `0.297013173738191`。 |
| `n_reconstruct.py` | Reconstructs the scales and coverage flows between successive phases, checks their constraints, and evaluates the finite-stage quotient. The default run checks 12 interior cases. | 重建相邻阶段的尺度和覆盖流，检查约束并代回有限阶段变分分式。默认核对 12 组内点参数。 |
| `n_rate_constant.py` | Approximates the leading asymptotic constant by truncating the product in the proof. The 24-step example gives approximately `5.732562912349847`. | 截断证明中的乘积，近似计算渐近首项常数。截断到 24 步得约 `5.732562912349847`。 |
| `n_trace_lp.py` | Solves the interval LP for each template at the given capacities. `--compare-full` also solves the full compatible-state LP for each template. For capacities $(1,1,1)$ and curvatures $(0.9,0.2)$, the example checks 34 templates and obtains a ratio of approximately `0.338461538462`. | 对给定容量下的每个模板求解区间线性规划。`--compare-full` 同时求解各模板的全相容状态线性规划。容量 $(1,1,1)$、曲率 $(0.9,0.2)$ 的示例检查 34 个模板，得到约 `0.338461538462`。 |

Reconstruction and product evaluation use $0\le\beta<\alpha<1$. The fixed-capacity command accepts $0\le\alpha,\beta<1$ and enumerates the templates, whose count can grow rapidly with the capacities. The interval and full LP results use floating-point arithmetic. The product command reports the change between successive truncations as a convergence diagnostic. The proof gives the infinite-product formula, and the numerical output is a finite truncation estimate.

流量重建和乘积计算适用于 $0\le\beta<\alpha<1$。固定容量命令接受 $0\le\alpha,\beta<1$，并逐个枚举模板，模板数可随容量迅速增长。区间与全状态线性规划均用浮点运算。乘积命令输出相邻两次截断的差值供观察收敛。证明给出无穷乘积公式，程序输出有限截断近似。
