# Equal-capacity three-label linear program / 等容量三标签线性规划

The capacities are $(n,n,n)$ and $r=1-\beta$. The finite proof reduces the worst greedy ratio to $r/R_n$, where $R_n$ is the maximum of one linear program. There are $2n$ greedy gains in decreasing order and $3n$ comparison columns with deadlines

容量为 $(n,n,n)$，记 $r=1-\beta$。有限规模的数学证明把贪心最坏比化为 $r/R_n$，其中 $R_n$ 是一个线性规划的最优值。模型包含 $2n$ 个递减的贪心收益以及 $3n$ 个比较列，截止步依次为

$$
1,\ldots,n,\qquad
\underbrace{n,\ldots,n}_{n},\qquad
n+1,\ldots,2n.
$$

Each $w_{ho}$ is allowed only when $h<d_o$. The constraints at a price comparison include the deadline itself and use only weights on strictly earlier rows. The objective is $r\sum_o x_o+\sum_o y_o-\beta u$, with $\sum_h b_h=1$ and $u\ge y_o$ for every column. The finite objective includes the maximum-weight correction $-\beta u$. The direction witness uses a clone limit in which that correction tends to zero.

共享权重 $w_{ho}$ 只在 $h<d_o$ 时允许。价格约束覆盖截止步本身，只扣除严格较早步骤的共享权重。目标是 $r\sum_o x_o+\sum_o y_o-\beta u$，并要求 $\sum_h b_h=1$、每个比较列均满足 $u\ge y_o$。有限规模目标包含最大互补权的扣减项 $-\beta u$，容量方向见证则通过复制让这一项趋于零。

## Running the checks / 运行复算

The two certificate modes require Python 3.10 or newer and use only the standard library. The optimization mode also requires NumPy and SciPy.

两种证书模式只需 Python 3.10 或更新版本的标准库。优化模式还需要 NumPy 和 SciPy。

~~~text
python -B equal_triple.py --unit-certificate
python -B equal_triple.py --direction-witness
python -B equal_triple.py 1 2 4 8 16 32
python -B equal_triple.py 1 2 4 --alpha 0.6 --beta 0.2
~~~

The optimization mode calls SciPy's sparse HiGHS interface. It then verifies a rational primal point and a rational dual bound. When exact primal feasibility needs repair, it mixes the rounded point with an explicit point strictly satisfying every nontrivial inequality. The dual check computes the objective residual after subtracting the nonnegative inequality multipliers and the equality multiplier. Each positive residual is multiplied by the corresponding valid variable cap. The displayed certified intervals use outward rounding. When the primal and dual objectives coincide exactly, the program also prints the resulting fractions.

优化模式调用 SciPy 的稀疏 HiGHS 接口，随后核验一个有理原始可行点与有理对偶上界。当舍入后的原始解需要修复时，将其与一个严格满足所有非平凡不等式的显式可行点作凸组合。对偶核验用目标系数减去不等式和等式乘子的贡献，并将剩余的正系数乘以相应变量的有效上界。显示的认证区间向外舍入。若原始与对偶目标精确相等，程序也会输出分数。

For $(\alpha,\beta)=(0.9,0.2)$, the unit-capacity certificate gives $R_1=26/11$ and ratio $22/65$. The rational direction witness verifies the row and column shared-weight constraints at $n=20$ and gives the asymptotic equal-capacity upper bound $134574552/436000531\simeq0.308656853448$ after cloning.

在 $(\alpha,\beta)=(0.9,0.2)$ 时，单位容量证书给出 $R_1=26/11$ 和最坏比 $22/65$。有理容量方向见证核验了 $n=20$ 时的共享权重行列约束，经复制得到等容量渐近上界 $134574552/436000531\simeq0.308656853448$。
