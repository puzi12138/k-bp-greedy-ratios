# Reproducing the sharp fixed-label ratio / 固定标签数精确比的复算

[English proof](../../proofs/k-bp-fixed-labels.md) · [中文证明](../../proofs/k-bp-fixed-labels.zh-CN.md) · [Evaluator](fixed_label_ratio.py) · [Numerical checks](verify_ratio.py)

The scripts use Python 3.10 or newer and the standard library. Keep the two Python files in the same directory and run the commands there.

程序使用 Python 3.10 或更新版本及其标准库。请将两个 Python 文件放在同一目录，在该目录执行下列命令。

```text
python -B fixed_label_ratio.py 3 0.9 0.2
python -B fixed_label_ratio.py 4 0.6 0.2 --digits 25
python -B verify_ratio.py
```

## Inputs and output / 输入与输出

The three positional arguments are the number of labels $N\ge2$, the actual submodular curvature $\alpha$, and the actual supermodular curvature $\beta$. The evaluator covers the entire square $[0,1]^2$. The output `Gamma_N` is the sharp worst-case approximation ratio with separate label capacities, where the infimum allows arbitrary positive integer capacities. For $\beta<1$, `R` is the coefficient in $\Gamma_N=(1-\beta)/R$. The first example gives `Gamma_N = 0.2970131737381910446336253693520902233499`.

三个位置参数依次为标签数 $`N\ge2`$、实际次模曲率 $`\alpha`$ 和实际超模曲率 $`\beta`$。程序覆盖整个 $`[0,1]^2`$。输出 `Gamma_N` 是分标签容量约束下的精确最坏近似比，下确界允许容量在任意正整数间变化。$`\beta\lt 1`$ 时，`R` 为 $`\Gamma_N=(1-\beta)/R`$ 中的系数。第一条命令得 `Gamma_N = 0.2970131737381910446336253693520902233499`。

For $0\le\beta<\alpha<1$, the script reports $B-R$ with $B=2+\alpha-\beta$, the first-stage angle, and the intermediate angles in backward order. `tail s` and `tail p0` are the tail parameter and the value of one unit of coverage sent to the tail. When the latter is zero, the evaluator reports `tail s = n/a` and the formula permits an empty tail.

在 $`0\le\beta\lt \alpha\lt 1`$ 时，程序还显示 $`B-R`$（$`B=2+\alpha-\beta`$）、首阶段参数和按逆序列出的各中间阶段参数。`tail s` 为末段参数，`tail p0` 为每单位流入末段的覆盖价值。后者为零时，程序显示 `tail s = n/a`，公式允许空的末段。

## Numerical precision / 数值精度

The `--digits` option specifies the displayed significant digits, with a default of 40. The evaluator uses Decimal arithmetic with guard digits. The bound $B-R_N\le(\alpha-\beta)((1-\alpha)/2)^{N-2}$ determines the scale of the initial root bracket and extra working precision. For large $N$, `Gamma_N` may display the same digits as the universal limit while `B - R` still resolves the gap. Running time and working precision grow with $N$ and with curvatures close to the endpoints. The program reports an error when the scale underflows the available Decimal exponent range. Its decimal outputs are numerical approximations. Repeating a calculation with a larger `--digits` tests the stability of the displayed digits.

`--digits` 指定显示的有效数字位数，默认 40 位。求值采用带保护位的 Decimal 运算，由上界 $`B-R_N\le(\alpha-\beta)((1-\alpha)/2)^{N-2}`$ 确定初始根区间的尺度及额外工作精度。$`N`$ 很大时，`Gamma_N` 的前几位可能与通用极限相同，`B - R` 仍可显示差距。标签数增多或曲率靠近端点时，所需工作精度和运行时间会增长。若该尺度小于 Decimal 支持的指数范围，程序会报错。输出小数为数值近似，增大 `--digits` 重新运行可以核对显示数字是否稳定。

The check program uses the original two-variable variational quotient for $N=2$. For $N=3,4$, it integrates the tail explicitly and uses a grid followed by derivative-free maximization at every stage. This independently checks the intermediate-angle calculation. The program also checks the boundary formulas and repeats the $N=18$ example at two working precisions to compare a gap of about $2.53\times10^{-107}$. The accompanying mathematical proof establishes the exact ratio for all admissible inputs.

复核程序在 $N=2$ 时直接优化原来的双参数变分分式。在 $N=3,4$ 时，显式计算末段积分，在每个阶段做网格搜索和无导数极大化，独立核对中间阶段的参数计算。程序还核对边界公式，并用两种工作精度复算 $N=18$ 时约为 $2.53\times10^{-107}$ 的差距。配套数学证明给出适用于全部允许输入的精确比。

## Additional checks / 补充复核

The research scripts also reconstruct maximizing flows, evaluate the leading-constant product, and compare the fixed-capacity linear program with a full function-value formulation. [Additional checks](additional-checks/README.md)

补充脚本从递推重建极值流量、求渐近首项常数的乘积，并将指定容量的线性规划与全函数值模型逐个模板对照。[运行说明](additional-checks/README.md)
