# Capacity-ratio checks for two-label K-BP / 两标签 K-BP 容量比复核

[English proof](../../proofs/k-bp-capacity-proportions.md) · [中文证明](../../proofs/k-bp-capacity-proportions.zh-CN.md)

Run all three scripts from this directory with Python 3.10 or newer. They use the standard library.

在本目录中使用 Python 3.10 或更新版本运行这三个脚本。程序只用标准库。

## Equal capacities / 等容量

~~~text
python -B verify_equal.py
python -B verify_equal.py 0.9 0.2 --capacities 16 64 256 1024 --digits 30
~~~

The arguments are the actual submodular curvature $\alpha$ and supermodular curvature $\beta$. With no arguments, the script runs three examples. For $0\le\beta<1$, it reports a cutoff $\theta$ maximizing the early-stage quotient $M$ and evaluates the limiting worst ratio $(1-\beta)/M$ for equal capacities. It also prints the exact formula $(1-\beta)/(2-\beta)$ numerically for capacities $(1,1)$. At $\beta=1$ both ratios are zero.

参数依次为实际次模曲率 $\alpha$ 和实际超模曲率 $\beta$。省略参数时运行三组示例。在 $0\le\beta<1$ 时，程序求前段系数 $M$ 的一个最大点 $\theta$，并计算等容量最坏比的极限 $(1-\beta)/M$。同时数值求取固定容量 $(1,1)$ 的精确公式 $(1-\beta)/(2-\beta)$。在 $\beta=1$ 时两个比值均为零。

| $(\alpha,\beta)$ | Maximizer $\theta$ / 最大点 | Equal-capacity limit / 等容量极限 |
|---|---:|---:|
| $(0.9,0.2)$ | 0.898075826364 | 0.332987544759 |
| $(1,0)$ | 1 | 0.375000000000 |
| $(0.6,0.2)$ | 0.821558635293 | 0.363411611407 |

For each listed $`k\ge2`$, the script chooses the closest cutoff $`p`$ to $`k\theta`$ in $`\{1,\ldots,k-1\}`$ and evaluates the zero-tail construction. The table gives the greedy value divided by the designated feasible comparison value, which is an upper bound on the true ratio for that instance. The last column multiplies the difference from the limiting ratio by $`k`$. At $`\alpha=0`$, the modular-prefix construction has $`p=0`$.

对每个列出的 $`k\ge2`$，程序在 $`\{1,\ldots,k-1\}`$ 中取最接近 $`k\theta`$ 的截点 $`p`$，代入零尾段构造。表格中的比值以指定可行比较解的目标值为分母，是该实例真实比值的上界。最后一列是这个比值与极限之差乘以 $`k`$。当 $`\alpha=0`$ 时使用模函数前段，取 $`p=0`$。

## Finite-error check / 有限误差复核

For $0<\alpha\le1$, let $l_1=1$ and $l_{i+1}=l_i(1-\alpha/(2k-i))$. The comparison uses $w(x)=(1-x/2)^\alpha$. Writing $u_i=(2k-i)^{-1}\le1/3$, the difference of the logarithms of consecutive factors for $l_i$ and $w((i-1)/k)$ satisfies

对于 $`0\lt \alpha\le1`$，记 $`l_1=1`$、$`l_{i+1}=l_i(1-\alpha/(2k-i))`$，并取 $`w(x)=(1-x/2)^\alpha`$。记 $`u_i=(2k-i)^{-1}\le1/3`$，则 $`l_i`$ 和 $`w((i-1)/k)`$ 的相邻乘积因子对数之差满足

$$
-\frac54u_i^2\le \log(1-\alpha u_i)+\alpha\log(1+u_i)\le0.
$$

The bounds follow from integrating $(1-x)^{-1}$ and $(1+x)^{-1}$. Summing the logarithms gives $0\le w((i-1)/k)-l_i\le 5/(4k)$. Using $|w'|\le1$, $|J'|\le1/2$, $|p/k-\theta|\le1/k$, and the private bonus $1/k$ per greedy action gives $|h(S)/k-J(\theta)|\le13/(4k)$. Likewise $| (1-\beta)V/k-(2-\beta I(\theta))|\le15/(4k)$ for the designated comparison value $V$. Both normalizing denominators are at least one, and $J(\theta)\le1$. Together with the equal-capacity lower bound, these estimates give the check $0\le h(S)/V-(1-\beta)/M\le7/k$. The $\alpha=0$ construction obeys the same bound directly. The printed decimals are numerical evaluations.

对 $`(1-x)^{-1}`$ 和 $`(1+x)^{-1}`$ 积分可得上述不等式。对数求和给出 $`0\le w((i-1)/k)-l_i\le 5/(4k)`$。用 $`|w'|\le1`$、$`|J'|\le1/2`$、$`|p/k-\theta|\le1/k`$ 加上每个贪心动作的私有奖励 $`1/k`$，得 $`|h(S)/k-J(\theta)|\le13/(4k)`$。指定比较值 $`V`$ 同样满足 $`|(1-\beta)V/k-(2-\beta I(\theta))|\le15/(4k)`$。两项归一化分母均至少为一，且 $`J(\theta)\le1`$。与等容量下界结合，得到复核式 $`0\le h(S)/V-(1-\beta)/M\le7/k`$。$`\alpha=0`$ 的构造可直接验证同一界。程序输出的小数是数值近似。

## Positive tails and large capacity ratios / 正收益尾段与大容量比

~~~text
python -B verify_large_ratio.py
python -B verify_large_ratio.py 0.9 0.2 --ratios 4 16 64 256 --digits 30
~~~

The second script applies to $0\le\beta<\alpha<1$ and $r/q>M$, where $r=1-\beta$ and $q=1-\alpha$. For each trial coefficient, it integrates the maximum of the exponential and constant tail branches and maximizes the tail surplus by golden-section search. It reconstructs the original two-parameter quotient at the resulting optimum. The default curvatures $(0.9,0.2)$ give

第二个脚本适用于 $`0\le\beta\lt \alpha\lt 1`$ 且 $`r/q\gt M`$，其中 $`r=1-\beta`$、$`q=1-\alpha`$。对每个试探系数，程序积分指数和常数尾段分支的逐点最大值，再用黄金分割法最大化尾段净收益。最后把求得的参数代回原来的两参数分式。默认曲率 $`(0.9,0.2)`$ 的数值如下。

| Quantity / 量 | Approximation / 近似值 |
|---|---:|
| $\theta_*$ | 0.29992508542739249584 |
| $s_*$ | 0.12718083065906353509 |
| $z_*$ | 0.62367309157058160231 |
| $`\Gamma_*=r/R_*`$ | 0.31074889811973657949 |
| $`D_*=J(\theta_*)+\tau(\theta_*,z_*)`$ | 0.94895821077895768960 |
| $`\Gamma_*qz_*/D_*`$ | 0.02042299900997761362 |

For each displayed $`K`$ satisfying $`z_* /(K-1)\lt w(\theta_*)`$, the script extends the tail integration from duration $`1`$ to $`K/(K-1)`$. The resulting construction ratio is an upper bound on the worst ratio in direction $`(1,K)`$. The scaled difference $`K`$ times its gap above $`\Gamma_*`$ tends to the leading constant in the last row. The printed values use Decimal arithmetic. The large-$`K`$ limit for the worst ratio itself follows from the mathematical bounds in the proof.

对每个满足 $`z_* /(K-1)\lt w(\theta_*)`$ 的 $`K`$，脚本将尾段积分长度从 $`1`$ 延长到 $`K/(K-1)`$。所得构造比值是容量方向 $`(1,K)`$ 上最坏比的上界。将该值与 $`\Gamma_*`$ 的差乘以 $`K`$，会趋近表中最后一行的首项系数。打印的数值由 Decimal 算术给出。最坏比本身的大 $`K`$ 极限由正文的上下界推出。

## Exact finite examples / 有限实例精确复核

```text
python -B verify_capacity_ratios.py
```

The program checks greedy choices, actual curvature witnesses and the finite product for zero complementarity curvature using rational arithmetic. For the small examples with at most six original elements it also enumerates feasible assignments to compute the optimum. It prints a separate high-precision evaluation of the equal and unrestricted ratios.

程序用有理数精确核对贪心选择、实际曲率见证和零互补曲率的有限乘积。至多含六个原始元素时，还枚举可行分配求最优值。另行输出等容量与容量不限时两项系数的高精度复算值。
