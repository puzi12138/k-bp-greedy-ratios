# Reproducing the two-label results / 两标签结果复跑

[English proof](../../proofs/k-bp-two-label-exact.md) · [简体中文证明](../../proofs/k-bp-two-label-exact.zh-CN.md)

Run the commands in the repository's `code/k-bp-two-label-exact` directory with Python 3.10 or newer. All seven scripts use only the Python standard library.

在仓库的 `code/k-bp-two-label-exact` 目录使用 Python 3.10 或更高版本执行以下命令。七个脚本只依赖 Python 标准库。

```text
python tail_ratio.py 0.9 0.2
python tail_tight_checks.py
python tail_cert_checks.py
python boundary_checks.py
```

The first command numerically evaluates the exact formula for the infimum over finite two-label instances. Its inputs are the actual submodular and supermodular curvatures, in that order, over the full square $[0,1]^2$. The remaining commands check matching constructions, the conditional prefix and single-label tail inequalities, and the boundary constructions. They include full-enumeration checks on small instances as well as larger recurrences used in the asymptotic proof.

第一条命令按证明中的精确公式求取固定两标签最坏近似比的数值，输入依次为实际次模曲率与实际超模曲率，均允许取 $[0,1]$ 中任意值。其余命令核对匹配构造、条件化前缀与单标签尾段不等式，以及曲率边界的构造。其中既有小实例的完整枚举，也有用于校验渐近构造的大规模递推。

## Expected output / 预期输出

```text
theta = 0.2999250854273924958449748446362137234587
s = 0.1271808306590635350866871903681868928093
R = 2.574425862297819164278247156665124455402
r/R = 0.3107488981197365794881040868979571145074
```

The fields `theta` and `s` identify the variational parameters when the formula applies. In the interior regime with an optimum at zero tail mass, `s` is reported as `n/a`. For the boundary branches both are `n/a`, and the reported ratio follows from the corresponding boundary construction.

当变分式适用时，字段 `theta` 与 `s` 给出其参数。在尾段质量为零的分支，`s` 显示 `n/a`。在曲率边界的分支，两项均显示 `n/a`，比值按相应边界公式计算。

## Files / 文件

| File | Purpose |
|---|---|
| `tail_ratio.py` | Decimal evaluation of the exact worst-case ratio throughout the curvature square |
| `tail_tight_checks.py` | Light-weight long-tail witnesses, exact enumeration and asymptotic checks |
| `tail_cert_checks.py` | Seeded checks of the prefix and potential inequalities and an independent coarse grid |
| `boundary_checks.py` | Witnesses for $\alpha\le\beta$, $\alpha=1$, and $\beta=1$ |
| `two_src_check.py`, `two_tight_checks.py`, `tight_checks.py` | Shared self-authored enumeration and construction utilities |

The certificate script uses rational arithmetic for assignments and marginal gains. It evaluates exponential integrals with 65-digit decimal precision and a relative tolerance of $2\times10^{-35}$. The scalar evaluator uses guard digits and returns up to 40 significant digits. The finite tests serve as reproducibility checks for the general proof.

前缀与尾势检查对分配和边际等采用有理数计算，指数积分以 65 位 Decimal 精度和 $2\times10^{-35}$ 的相对容差核对。标量求解器使用额外精度并最多输出 40 位有效数字。有限测试用于复核一般证明。
