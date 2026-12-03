# 三标签各三名额的精确贪心比

[English](three-slot-slice.md) · **简体中文**

每个元素至多取一个标签，三个标签的容量各为三。对归一、单调的目标 $`h=f+g`$，贪心每步选择当前边际最大的可行动作。$`\,f`$ 和 $`g`$ 的边际在相容扩张下分别递减和递增。记 $`\Gamma_{3,3}(\alpha,\beta)`$ 为固定两项实际曲率后，对所有有限实例和所有平局选择取贪心收益与正最优值之比的下确界。

## 精确公式

令

```math
\alpha_L=\frac{\sqrt{3697}-41}{24},\qquad
\alpha_U=\frac{\sqrt{15}}{2}-1,\qquad
q=1-\alpha,\qquad r=1-\beta .
```

当 $`\alpha_L\le\alpha\le\alpha_U`$ 时，记

```math
\begin{gathered}
c=1-\alpha/6,\qquad
H_*=(2\alpha^3+3\alpha^2-25\alpha+36)/6,\qquad
W_*=\alpha(23-5\alpha-2\alpha^2)/6,\\ R_{\mathrm I}=1+\frac{3c-\beta+(1-\beta/\alpha)W_*}{H_*},\qquad
R_{\mathrm{II}}=\frac{3-4\beta/3}{1+q},\qquad
R_{\mathrm{III}}=2-\beta/3,\\ \beta_{12}=\frac{3\alpha(4\alpha^2+8\alpha-11)}{2\alpha^3+9\alpha^2+17\alpha-30},\qquad
\beta_{23}=\frac{3(2\alpha-1)}{2+\alpha}.
\end{gathered}
```

此时 $`0\le\beta_{12}\lt \beta_{23}\lt \alpha`$，并且

**(1)**

```math
\frac{r}{\Gamma_{3,3}(\alpha,\beta)}=
\begin{cases}
R_{\mathrm I},\qquad 0\le\beta\le\beta_{12},\\ R_{\mathrm{II}},\qquad \beta_{12}\le\beta\le\beta_{23},\\ R_{\mathrm{III}},\qquad \beta_{23}\le\beta\lt 1 .
\end{cases}
```

当 $`\alpha_U\le\alpha\le1`$ 时，只需在 $`0\le\beta\le\beta_{23}`$ 取 $`R_{\mathrm{II}}`$，在 $`\beta_{23}\le\beta\lt 1`$ 取 $`R_{\mathrm{III}}`$，沿用同一个 $`\beta_{23}`$。当 $`\alpha=\alpha_U`$ 时，式 (1) 的第一个区间缩成 $`\beta=0`$。当 $`\alpha=1`$ 时，$`\beta_{23}=1`$。对任意 $`\alpha`$，$`\beta=1`$ 时下确界为零。所有下界对任意平局规则成立，同一容量及指定实际曲率下有严格贪心实例逼近。

## 截止价格与共享上界

对 $`0\le\beta\lt \alpha\lt 1`$，记 $`\mu=1-\beta/\alpha`$。精确有限截止定理使用六个非增、非负的行价格 $`b_1,\ldots,b_6`$，每行有一个在该行到期的比较列，第 3 行另有三个比较列到期。令 $`H=\sum_i b_i\gt 0`$。到期步为 $`d_o`$ 的比较列 $`o`$ 所对应的到期价格为 $`p_o=b_{d_o}`$。固定这些价格时，比较解的最大有效值为

**(2)**

```math
V_\beta=H+3b_3-\beta b_1+\mu W,\qquad
W=\min_{1\le e\le6}
\left[
\alpha\sum_{h\lt e}b_h+
\sum_o\min\{(b_e-p_o)_+,(\alpha/q)p_o\}
\right].
```

该最小值可作为共享量实现。从各区间 $`[p_o,p_o/q]`$ 的不交并中选取高度最低的 $`W`$ 个单位，再用按时间顺序出现的行供给支付所选单位，支付次序按高度递减。每个切口保证所有高于 $`b_e`$ 的所选单位在第 $`e`$ 行以前付清，包括在该行到期的列的全部选中单位。以 $`l_o`$ 表示列 $`o`$ 的所选长度，取单点权重 $`x_o=l_o/\alpha`$、$`y_o=p_o-ql_o/\alpha`$。有限截止定理用微小扰动和曲率见证给出严格匹配实例，并从任意贪心轨迹提取可行表。因此 $`r/\Gamma_{3,3}=\sup_b V_\beta/H`$。提取、实现与消元的完整证明见两篇原稿。[有限截止定理](../k-bp-fixed-n-directions/serial.zh-CN.md) · [两档判据第 1 节](../k-bp-three-two-level.zh-CN.md)

## 第一分支

匹配价格为

**(3)**

```math
b^*=(1,c,c,q,qc,q^2(1+\alpha/3)).
```

令 $`s=\alpha/q`$。在式 (2) 中对每项最小值取其一个自变量，得到以下四个对所有价格都成立的上界。

**(4)**

```math
\begin{gathered}
C_A=6b_1-b_2-4b_3-b_4+s(b_5+b_6),\\ C_B=5b_1-b_2-4b_3+s(b_4+b_5+b_6),\\ C_C=\alpha b_1+5b_2-4b_3-b_4+s(b_5+b_6),\\ C_D=\alpha(b_1+b_2+b_3)+2b_4-b_5-b_6 .
\end{gathered}
```

前两式都取 $`e=1`$，分别使用第 4 步到期项的两个自变量。第三式取 $`e=2`$，第四式取 $`e=4`$。在式 (3) 上，$`b_4=qb_1`$ 使前两式相等，$`b_2=(1-\alpha/6)b_1`$ 使第三式也取到同一值。每个所取自变量都实现相应的最小值。四式共同值为 $`W_*`$。第 3、5、6 行的真实切口值分别比前一行增加 $`\alpha c`$、$`2\alpha q/3`$ 和 $`\alpha q^2/2`$。所以式 (2) 的最小值为 $`W_*`$。式 (3) 的行价格和为 $`H_*`$，代入得 $`V_\beta/H_*=R_{\mathrm I}`$。

为证明普适上界，令 $`L=R_{\mathrm I}-1`$，并取权重

**(5)**

```math
\begin{gathered}
w_D=\alpha\mu-qL,\qquad
w_B=q(L+\mu-3w_D),\\ w_A=\frac{L-\alpha\mu+\beta-(5-\alpha)w_B}{6-\alpha},\qquad
w_C=\mu-w_A-w_B-w_D,\\ \nu=L+\mu-6w_C-(1+\alpha)w_D .
\end{gathered}
```

这些权重给出恒等式

**(6)**

```math
3b_3-\beta b_1+\sum_{i\in\{A,B,C,D\}}w_i C_i
= LH-\nu(b_2-b_3).
```

选取 $`w_D,w_B,w_A`$ 分别使 $`b_5,b_6`$、$`b_4`$ 和 $`b_1`$ 的系数相等，$`\nu`$ 使 $`b_2`$ 的系数相等。代入式 (3)，因四个 $`C_i`$ 都等于 $`W_*`$，也核实了 $`b_3`$ 的系数。四个权重和为 $`\mu`$。故只要它们及 $`\nu`$ 都非负，式 (6) 就给出 $`V_\beta\le R_{\mathrm I}H`$。

令 $`D_0=6H_*`$、$`D=2\alpha^3+9\alpha^2+17\alpha-30`$。下表第一列端点值乘以了 $`D_0`$，第二列端点值乘以了 $`D`$。

| 量 | $`\beta=0`$ 时乘以 $`D_0`$ | $`\beta=\beta_{12}`$ 时乘以 $`D`$ |
| --- | --- | --- |
| $`w_A`$ | $`-3(30\alpha^2-60\alpha+29)`$ | $`15(\alpha-1)(4\alpha-3)`$ |
| $`w_B`$ | $`(\alpha-1)(2\alpha^2+107\alpha-108)`$ | $`(\alpha-1)(2\alpha^2-61\alpha+57)`$ |
| $`w_C`$ | $`-3(4\alpha^2+8\alpha-11)`$ | $`0`$ |
| $`w_D`$ | $`2(17\alpha-9)`$ | $`-5(4\alpha-3)`$ |
| $`\nu`$ | $`3(12\alpha^2+41\alpha-42)`$ | $`3(6\alpha^2+2\alpha-9)`$ |

由式 (3) 有 $`D_0\gt 0`$。利用 $`D`$ 的单调性及在 $`\alpha=47/50`$ 的取值可知 $`D\lt 0`$。所用区间满足 $`41/50\lt \alpha_L\le\alpha\le\alpha_U\lt 47/50`$。第一列有 $`30\alpha^2-60\alpha+29=30q^2-1\lt 0`$，且因在 $`47/50`$ 处仍为负，$`2\alpha^2+107\alpha-108\lt 0`$。其余符号由两个端点的定义和 $`17\alpha\gt 9`$ 决定。第二列中，利用单调性及 $`47/50`$ 处的取值可知 $`2\alpha^2-61\alpha+57\gt 0`$ 和 $`6\alpha^2+2\alpha-9\lt 0`$。因此各权重及 $`\nu`$ 在两个端点都非负。它们关于 $`\beta`$ 都是仿射的，故式 (6) 在 $`[0,\beta_{12}]`$ 上成立。

直接代入可得 $`R_{\mathrm I}=R_{\mathrm{II}}`$ 在 $`\beta_{12}`$ 成立，$`R_{\mathrm{II}}=R_{\mathrm{III}}`$ 在 $`\beta_{23}`$ 成立。由 $`D\lt 0`$ 和 $`\alpha_U`$ 的定义得 $`\beta_{12}\ge0`$。在 $`\beta_{12}`$，权重和为 $`\mu\gt 0`$，因为 $`w_D\gt 0`$。此时 $`w_D=\alpha\mu-q(R_{\mathrm{II}}-1)\gt 0`$，即 $`r/q\gt R_{\mathrm{II}}`$。仿射函数 $`r/q-R_{\mathrm{II}}`$ 随 $`\beta`$ 严格递减，在 $`\beta_{23}`$ 取零，故 $`\beta_{12}\lt \beta_{23}`$。最后由 $`\alpha-\beta_{23}=(1-\alpha)(3-\alpha)/(2+\alpha)`$ 得 $`\beta_{23}\lt \alpha`$。

## 其余分支和曲率边界

当 $`\beta_{23}\le\beta\lt \alpha\lt 1`$ 时，$`r/q\le R_{\mathrm{III}}`$。对两个各三名额的标签，只要 $`2R_{\mathrm{III}}\le5\beta/\alpha`$，由已发表两档判据的首步切口就知系数为 $`R_{\mathrm{III}}`$。在 $`\beta_{23}`$，$`5\beta/\alpha-2R_{\mathrm{III}}=(20\alpha-15)/[\alpha(2+\alpha)]\gt 0`$，随后随 $`\beta`$ 增大。有限奇偶判据据此给出加入第三标签后仍为同一值。前三行价格取一、后三行取零，给六个早截止比较列单位互补权，可实现 $`R_{\mathrm{III}}`$。[首步切口第 4 节](../k-bp-three-two-level.zh-CN.md) · [有限奇偶判据](../k-bp-finite-parity.zh-CN.md)

中段 $`[\beta_{12},\beta_{23}]`$ 的两个端点系数均为 $`R_{\mathrm{II}}`$。固定 $`\alpha`$ 后，式 (2) 对每个价格向量都是关于 $`\beta`$ 的仿射函数，除以 $`H`$ 再取上确界即得凸函数。由两个端点作线性插值，得到整段以 $`R_{\mathrm{II}}`$ 为上界。价格向量 $`(1,1,1,q,q,q)`$ 在整段都达到 $`R_{\mathrm{II}}`$，故结论取等。若 $`\alpha_U\le\alpha\lt 1`$，则已发表两档判据在 $`\beta=0`$ 时有 $`B_0=R_{\mathrm{II}}`$、$`t_0=3q/(1+q)\le1`$，且

```math
P(t_0)=\frac{11-8\alpha-4\alpha^2}{1+q}\le0.
```

将 $`\beta=0`$ 与 $`\beta=\beta_{23}`$ 的界作插值，即得该曲率区间的两段公式。当 $`\alpha\le\beta\lt 1`$ 时，对每列有 $`rx_o+y_o\le p_o`$。把首列的 $`y_o`$ 取为 $`b_1`$ 后可得 $`V_\beta\le H+3b_3-\beta b_1\le(2-\beta/3)H`$，并沿用 $`R_{\mathrm{III}}`$ 的匹配构造。

当 $`\alpha=1`$、$`\beta\lt 1`$ 时，记 $`\ell_o`$ 为比较列的共享量。由截止价和列预算有 $`rx_o+y_o\le r\ell_o+p_o`$，而 $`\sum_o\ell_o\le H`$。用相同的最大单点扣项，得到 $`V_\beta\le(2+r-\beta/3)H`$。价格取 $`(1,1,1,0,0,0)`$，早列给单位互补权，三个尾列各给单位覆盖并分别由一个早行全额供给，达到此界。$`\beta=1`$ 时，对任意预定容量用纯互补构造即得下确界零。[曲率边界第 6 节](../k-bp-three-two-level.zh-CN.md)

## 有理数算例

当 $`\alpha=9/10`$ 时，切换点和三个系数化为

```math
\beta_{12}=\frac{63}{248},\qquad
\beta_{23}=\frac{24}{29},\qquad
R_{\mathrm I}=\frac{190}{69}-\frac{5720}{4347}\beta,\qquad
R_{\mathrm{II}}=\frac{30}{11}-\frac{40}{33}\beta,\qquad
R_{\mathrm{III}}=2-\frac{\beta}{3}.
```

切换点的比值分别为 $`37/120`$ 和 $`1/10`$。取 $`\beta=1/5`$，匹配价格为 $`(1,17/20,17/20,1/10,17/200,13/1000)`$，精确近似比为

```math
\Gamma_{3,3}(9/10,1/5)=\frac{8694}{27065}=0.3212266765\ldots .
```

当 $`41/50\le\alpha\le\alpha_L`$ 时，第四种价格向量给出低 $`\beta`$ 的新增区间。[四分支扩展](three-slot-four-branches.zh-CN.md)
