# 每个固定标签数下贪心算法的精确最坏近似比（第 4 至 6 节）

[English](k-bp-fixed-labels-sections-4-6.md) · **简体中文**

[第 1 至 3 节](k-bp-fixed-labels.zh-CN.md) · **第 4 至 6 节** · [第 7 至 9 节](k-bp-fixed-labels-sections-7-9.zh-CN.md)

## 4. 最坏近似比随标签数增长的收敛速率

固定 $`0\le\beta\lt \alpha\lt 1`$，令

```math
q=1-\alpha,\qquad r=1-\beta,\qquad b=\alpha-\beta,\qquad
B=2+b,\qquad \lambda=2/q,\qquad \rho=q/2.
```

定义

```math
C_0=\max\{1+q^{-1},b^{-1}\},\qquad
C=\max\left\{\frac{2(1+\alpha)}{\alpha}\sqrt{C_0},b^{-1}\right\},
\qquad
\gamma=\left(1+\frac{C+1}{\sqrt{\lambda}-1}\right)^{-2}.
```

对 $`N`$ 个标签下的任意可行比较分配 $`O`$ 和任意平局规则所得的贪心输出 $`S`$，有

**(4.1)**

```math
B h(S)-r h(O)\ \ge\ \gamma\lambda^{-(N-1)}h(S).
```

因此固定任意 $`N\ge2`$，都有 $`\Gamma_N(\alpha,\beta)\ge r/(B-\gamma\lambda^{-(N-1)})\gt r/B`$。本节末尾的构造给出

```math
\Gamma_N(\alpha,\beta)
\ \le\ \frac{r}{B-b\rho^{N-2}/\sum_{k=0}^{N-2}\rho^k}
\qquad (N\ge3).
```

合并两式，对这一范围内的每一对固定曲率，当 $`N\to\infty`$ 时有 $`\Gamma_N(\alpha,\beta)-r/B=\Theta_{\alpha,\beta}(\rho^N)`$。

### 4.1. 覆盖表示与交换记账

需要时补入零元素，使指定贪心轨迹填满所有标签。记第 $`i`$ 步选出的动作为 $`s_i`$，前 $`i`$ 步得到的前缀为 $`S_i`$，且 $`S_0=\varnothing`$。设

```math
F_i=\Delta_{s_i}f(S_{i-1}),\qquad
G_i=\Delta_{s_i}g(S_{i-1}),\qquad
a_i=F_i+G_i,\qquad H=\sum_i a_i=h(S).
```

对 $`f`$ 应用上一节的两元覆盖归约，并保留 $`g`$。归约保持 $`f(O)`$、每步贪心收益和指定轨迹的贪心合法性。在所得覆盖函数中，每项共享资源只归两个动作持有，即 $`s_i\notin O`$ 和与其元素不同的比较动作 $`o\in O`$。记二者共享的权重为 $`w_{io}\ge0`$，无共享的对应权重取零。每行预算为 $`\sum_{o\in O}w_{io}\le\alpha F_i`$。不同比较动作的覆盖资源互不相交。

沿用一般交换，从 $`O`$ 开始维护一个含 $`S_{i-1}`$ 的可行分配。如果其中已含 $`s_i`$，原样保留。否则先删除同元素的冲突动作（如有）。若目标标签仍满，再删除该标签上一个前缀外动作。随后插入 $`s_i`$。该标签在前缀中尚有余量，因此需要腾名额时总有可删动作。每个比较动作在首次删除或原样保留时记账一次。由于 $`S`$ 填满所有容量，最终交换分配就是 $`S`$。每步至多记两项，每个被记账动作在该步之前均单独可行。用 $`\tau(o)`$ 记 $`o\in O`$ 的记账步，令 $`u_o=\Delta_o h(S_{\tau(o)-1})`$。记

```math
\begin{aligned}
e_i&=2a_i-\sum_{\tau(o)=i}u_o\ge0,\\ X&=\sum_{o\in O}\Delta_o f(S_{\tau(o)-1}),\\ Y&=\sum_{o\in O}\Delta_o g(S_{\tau(o)-1}),\qquad
Y_0=\sum_{o\in O}g(o),
\end{aligned}
```

其中 $`g(o)=g(\{o\})`$，$`f(o)=f(\{o\})`$。

定义第 $`i`$ 步的剩余权重

```math
E_i=\alpha F_i-\sum_{\tau(o)\gt i}w_{io}.
```

行预算给出 $`E_i\ge\sum_{\tau(o)\le i}w_{io}\ge0`$。比较动作的 $`f`$ 记账边际等于其单点值减去记账前已被覆盖的共享权。比较动作的单点和为 $`f(O)`$，故 $`\sum_i E_i=X+\alpha f(S)-f(O)`$。曲率不等式给出 $`qf(O)\le X`$ 及 $`r g(O)\le Y_0\le Y`$。展开 $`D=BH-rh(O)`$，得到

**(4.2)**

```math
\begin{aligned}
D&=\sum_i e_i+b\sum_i G_i
   +\frac b\alpha\sum_i E_i+\frac\beta\alpha[X-q f(O)]
   +Y-rg(O)\\ &\ge \sum_i e_i+b\sum_i G_i+\frac b\alpha\sum_i E_i+(Y-Y_0).
\end{aligned}
```

在各标签首次填满处划分轨迹，将填满该标签的一步计入相应阶段的末步。共得到 $`N`$ 段。以 $`i\in j`$ 表示第 $`i`$ 步属于第 $`j`$ 段，记该段步数为 $`m_j`$，收益为 $`H_j=\sum_{i\in j}a_i`$。第 $`N`$ 段只有一个标签有余量。若交换分配中有与新动作同元素的动作，它只能取该标签，因而就是 $`s_i`$，可原样保留。如果没有同元素动作，至多需要删除一项腾出名额。因此该段每步有 $`e_i\ge a_i`$，故 $`H_N\le D`$。

### 4.2. 同一阶段内的贪心收益变化

第 $`j`$ 段令 $`p_j=\min_{i\in j}a_i`$，取收益达到 $`p_j`$ 的一步 $`t_*`$，并定义

```math
\mathcal V_j=\sum_{i\in j}(a_i-p_j).
```

考虑该段中 $`i\lt t_*`$ 的一步。若至多一项被记账，则 $`a_i-p_j\le e_i`$。若有两项，记用于腾名额的动作为 $`o_i`$。另一项的边际至多为 $`a_i`$，故 $`u_{o_i}\ge a_i-e_i`$。在该段每步之前，$`o_i`$ 的标签仍有余量。分两种情形讨论。

- 若其元素在 $`t_*`$ 之前仍未分配，则 $`o_i`$ 在 $`t_*`$ 仍是候选动作。与第 $`i`$ 步相比，其 $`g`$ 边际未下降，$`f`$ 边际共损失 $`\sum_{i\le k\lt t_*}w_{k,o_i}`$。故 $`a_i-p_j\le e_i+\sum_{i\le k\lt t_*}w_{k,o_i}`$。这些权重均在 $`o_i`$ 记账时或记账后才被覆盖。每一对 $`(k,o_i)`$ 至多计一次，第 $`k`$ 行各项之和至多为 $`E_k`$。
- 若其元素较早在第 $`k`$ 步被分配，其中 $`i\lt k\lt t_*`$，则 $`o_i`$ 在第 $`k`$ 步之前仍是候选动作。由曲率和 $`g`$ 边际不减，$`a_k\ge q u_{o_i}`$。因为比较动作 $`o_i`$ 已经移除，第 $`k`$ 步没有同元素动作记账，故 $`e_k\ge a_k`$。于是 $`a_i-p_j\le e_i+e_k/q`$。各比较动作的元素互异，因此第二项对每个 $`k`$ 至多计一次。

对 $`i\gt t_*`$，未来贪心动作 $`s_i`$ 在第 $`t_*`$ 步已经可行。它被选取时的 $`f`$ 边际不超过先前的 $`f`$ 边际，先前的边际又至多为 $`p_j`$。因此 $`a_i-p_j\le G_i`$。求和并应用 (4.2)，得到

**(4.3)**

```math
\mathcal V_j\le
(1+q^{-1})\sum_{i\in j} e_i+\sum_{i\in j}E_i+\sum_{i\in j}G_i
\le C_0 D.
```

### 4.3. 同一阶段内产生并消耗的共享权重

令 $`I_j`$ 为第 $`j`$ 段源行 $`i`$ 对同段内记账、且 $`\tau(o)\gt i`$ 的比较动作所覆盖的共享权总量。再定义

```math
V_j=\sum_{\tau(o)\in j}
       [\Delta_o g(S_{\tau(o)-1})-g(o)]\ge0,
\qquad \sum_j V_j=Y-Y_0.
```

若 $`H_j=0`$，由行预算知 $`I_j=0`$。若 $`H_j\gt 0`$ 且 $`\mathcal V_j\gt 0`$，取 $`k=\lceil m_j\sqrt{\mathcal V_j/H_j}\rceil`$。在前 $`k`$ 步中可取一步 $`t_0`$，满足 $`a_{t_0}-p_j\le\mathcal V_j/k`$。若 $`\mathcal V_j=0`$，取 $`k=1`$，令 $`t_0`$ 为本段首步。由于每步收益等于 $`p_j`$ 加上该步对 $`\mathcal V_j`$ 的贡献，且 $`p_j\le H_j/m_j`$、每行共享量至多为 $`\alpha a_i`$，本段从 $`t_0`$ 之前各行覆盖的共享权重至多为 $`\alpha[(k-1)H_j/m_j+\mathcal V_j]`$。

在本段到第 $`\tau(o)\ge t_0`$ 步才记账的比较动作，在第 $`t_0`$ 步也可行。它在该步的 $`h`$ 边际至多为 $`a_{t_0}`$，$`g`$ 边际至少为 $`g(o)`$。再用 $`a_{\tau(o)}\ge p_j`$，可将记账前新增的 $`f`$ 损失估计为

```math
\begin{aligned}
\Delta_o f(S_{t_0-1})-\Delta_o f(S_{\tau(o)-1})
 &\le (a_{t_0}-p_j)+(a_{\tau(o)}-u_o)\\ &\quad +[\Delta_o g(S_{\tau(o)-1})-g(o)],
\end{aligned}
```

本段至多有 $`2m_j`$ 个比较动作记账，且各项 $`a_{\tau(o)}-u_o`$ 之和至多为 $`\sum_{i\in j}e_i`$。合并 $`t_0`$ 之前与从 $`t_0`$ 起两部分的估计，得到

**(4.4)**

```math
\begin{aligned}
I_j
 &\le \alpha[(k-1)H_j/m_j+\mathcal V_j]
        +2m_j\mathcal V_j/k+\sum_{i\in j}e_i+V_j\\ &\le 2(1+\alpha)\sqrt{\mathcal V_j H_j}+\sum_{i\in j}e_i+V_j .
\end{aligned}
```

第二个不等式使用了 $`\mathcal V_j\le H_j`$、$`(k-1)H_j/m_j\le\sqrt{\mathcal V_j H_j}`$ 及 $`m_j\mathcal V_j/k\le\sqrt{\mathcal V_j H_j}`$。当 $`\mathcal V_j=0`$ 时，后两个估计也成立。

### 4.4. 阶段间的共享权重递推

令 $`\mathcal B_j`$ 为第 $`j`$ 段末已被贪心覆盖、且其比较动作尚未记账的共享权重。令 $`K_j`$ 为在更早阶段被覆盖、相应比较动作在本段记账的共享权重。令 $`L_j`$ 为本段新覆盖、相应比较动作在以后阶段才记账的共享权重。则

```math
\mathcal B_0=\mathcal B_N=0,\qquad
\mathcal B_j=\mathcal B_{j-1}+L_j-K_j,\qquad
\mathcal B_j\ge L_j .
```

设 $`E_j'=\sum_{i\in j}(E_i+\alpha G_i)`$。逐行求和给出 $`I_j+L_j=\alpha H_j-E_j'`$。本段比较动作截至各自记账前已受的 $`f`$ 损失恰为 $`K_j+I_j`$。由曲率，每个该类动作 $`o`$ 的损失至多是其 $`f`$ 记账边际的 $`\alpha/q`$ 倍。由交换记账，本段各 $`f`$ 记账边际之和至多为 $`2H_j`$。因此

```math
\mathcal B_{j-1}-\mathcal B_j
=K_j+I_j-\alpha H_j+E_j'
\le\alpha(\lambda-1)H_j+E_j'.
```

记 $`T_j=\sum_{p\ge j}H_p`$，则 $`T_{N+1}=0`$。对第 $`j`$ 段之后各段求和，得到

```math
\mathcal B_j\le\alpha(\lambda-1)T_{j+1}+\sum_{p\gt j}E_p'.
```

由于 $`\mathcal B_j\ge L_j=\alpha H_j-E_j'-I_j`$，可结合 (4.3) 与 (4.4) 估计 $`H_j`$。由 (4.2) 及 $`b\le\alpha`$，$`\sum_{p\ge j} E_p' +\sum_{i\in j}e_i+V_j`$ 总和至多为 $`\alpha D/b`$。又有 $`H_j\le T_j`$。将所得 $`H_j`$ 上界两边加上 $`T_{j+1}`$，即得

**(4.5)**

```math
T_j\le \lambda T_{j+1}
 +\frac{2(1+\alpha)}{\alpha}\sqrt{C_0DT_j}+\frac{D}{b}
\le\lambda T_{j+1}+C\sqrt{DT_j}+CD.
```

当 $`D=0`$ 时，由 (4.5) 及 $`T_{N+1}=0`$ 推得 $`H=0`$。当 $`D\gt 0`$ 时，取 $`x_j=\sqrt{T_j/D}`$。于是 $`x_j^2-Cx_j-C-\lambda x_{j+1}^2\le0`$。将 $`x=\sqrt{\lambda}x_{j+1}+C+1`$ 代入左端二次多项式，得到 $`(C+2)\sqrt{\lambda}x_{j+1}+1\gt 0`$。该二次式恰有一个正根，因此 $`x_j\le\sqrt{\lambda}x_{j+1}+C+1`$。由末段估计 $`x_N\le1`$。迭代并求和给出

```math
\sqrt{\frac H D}=x_1\le
\lambda^{(N-1)/2}+(C+1)\sum_{k=0}^{N-2}\lambda^{k/2}
\le\lambda^{(N-1)/2}\left(1+\frac{C+1}{\sqrt{\lambda}-1}\right).
```

平方后即得 (4.1)。

### 4.5. 逐层折半的匹配构造

固定 $`N\ge3`$，令 $`L=N-1`$。给定整数 $`m\ge2`$，第 $`i`$ 层使用 $`m_i=2^{L-i}m`$ 对不同的元素 $`(u_{i,k},v_{i,k})`$，其中 $`1\le i\le L`$、$`1\le k\le m_i`$。标签 $`i\le L`$ 的容量为 $`m_i`$，标签 $`N`$ 的容量为 $`\sum_{i=1}^L m_i`$。每对元素有三个指定动作

```math
s_{i,k}=(u_{i,k},i),\qquad
d_{i,k}=(u_{i,k},N),\qquad
z_{i,k}=(v_{i,k},i).
```

其余动作权重均为零。取 $`A_i=q^{\,i-1}`$ 及 $`\varepsilon\gt 0`$。对 $`i\lt L`$ 的每个 $`s_{i,k}`$，给予私有覆盖权 $`qA_i+\varepsilon`$，并使其与下一层的每个 $`d_{i+1,k'},z_{i+1,k'}`$ 各共享一项权重为 $`\alpha A_i/m_i`$ 的独立资源。下一层共有 $`2m_{i+1}=m_i`$ 个这类动作。给每个这类动作另添私有权 $`qA_i`$，则其覆盖单点为 $`A_i`$，共享部分为 $`\alpha A_i`$。每个 $`s_{L,k}`$ 只有私有权 $`A_L+\varepsilon`$。第一层的 $`d_{1,k},z_{1,k}`$ 无覆盖权重。

令 $`f(X)`$ 为 $`X`$ 中动作所覆盖资源的总权重。覆盖函数在动作子集上单调且次模，限制到合法分配后保持单调性与正交次模性。

给 $`d_{1,k},z_{1,k}`$ 赋互补权重 $`\omega_o=1`$，其余动作的互补权重均取零。对合法分配 $`X`$，取

```math
g(X)=\frac{\sum_{o\in X}\omega_o-\beta\max_{o\in X}\omega_o}{r},
\qquad \max\varnothing=0.
```

在已有最大权重为 $`M`$ 的背景中，权重为 $`\omega`$ 的动作边际为 $`[\omega-\beta(\omega-M)_+]/r`$，其中 $`x_+=\max(x,0)`$。该边际随 $`M`$ 不减，并介于 $`\omega`$ 与 $`\omega/r`$ 之间。第一层有两个相容的单位权动作，其中一个动作先后在空背景与含另一动作的背景中达到两个端点，因此 $`g`$ 的实际曲率为 $`\beta`$。每个覆盖动作的共享部分至多占其单点的 $`\alpha`$ 比例。对任一个第二层比较动作，选取所有与之相容的第一层贪心动作即能覆盖它的全部共享资源，使其边际恰损失该比例。因此 $`f`$ 的实际曲率为 $`\alpha`$。

在第 $`i`$ 层，任何可行的 $`s_{i,k}`$ 的边际均为 $`A_i+\varepsilon`$。本层每个可行比较动作的边际均为 $`A_i`$。第一层取得互补单点，后续层在上一层选完后取得剩余的私有覆盖。更晚层的比较候选动作单点至多为 $`A_i`$，更晚层的贪心动作边际低于 $`A_i+\varepsilon`$。更早的 $`d`$ 动作被同元素冲突挡住，更早的 $`z`$ 动作被满载标签挡住。故无论如何处理层内平局，贪心都按层依次选择所有 $`s_{i,k}`$。选完后，标签 $`N`$ 上只有零收益动作可用。

由全部 $`d_{i,k},z_{i,k}`$ 组成的比较分配 $`O'`$ 满足各标签容量，其中各动作的覆盖资源互不相交。令 $`c_i=m_i A_i`$、$`V=h(O')`$。由于 $`c_{i+1}=\rho c_i`$，有

```math
\begin{aligned}
H&=\sum_{i=1}^L c_i+\varepsilon\sum_{i=1}^L m_i,\\ rV&=2c_1-\beta+r\sum_{i=1}^{L-1}c_i
   =B\sum_{i=1}^L c_i-bc_L-\beta .
\end{aligned}
```

最后一个等号使用了 $`B-r=2(1-\rho)`$ 和 $`(1-\rho)\sum_{i=1}^{L-1}c_i=c_1-c_L`$。对最优分配 $`O^*`$ 有 $`V\le h(O^*)`$。令 $`m\to\infty`$ 且 $`\varepsilon\downarrow0`$，即得本节给出的上界。其分母与 $`B`$ 相差 $`b\rho^{N-2}/\sum_{i=0}^{N-2}\rho^i=O_{\alpha,\beta}(\rho^N)`$。由 (4.1) 得出的比值下界，其分母与 $`B`$ 相差 $`\gamma\rho^{N-1}`$。应用 $`r/(B-\delta)-r/B=r\delta/[B(B-\delta)]`$，即得 $`\Gamma_N-r/B`$ 的匹配收敛阶。

## 5. 标签数的严格层级与渐近常数

固定 $`0\le\beta\lt \alpha\lt 1`$，记 $`q=1-\alpha`$、$`r=1-\beta`$、$`b=\alpha-\beta`$、$`B=2+b`$ 及 $`c_\alpha=(1-e^{-\alpha})/\alpha`$。分阶段紧变分式给出 $`\Gamma_N=r/R_N`$。匹配阶的上下界给出 $`d_N=B-R_N\gt 0`$ 和 $`d_N=\Theta_{\alpha,\beta}((q/2)^N)`$。对每个 $`N\ge2`$，有

```math
R_{N+1}\ge R_N+
\frac{R_N-r/c_\alpha}{q+R_N-r/c_\alpha}(B-R_N)\gt R_N,
\qquad
\Gamma_{N+1}\lt \Gamma_N.
```

此外，存在常数 $`K_{\alpha,\beta}\in(0,\infty)`$，使

```math
\Gamma_N=\frac rB+K_{\alpha,\beta}(q/2)^N(1+o(1)).
```

沿用分阶段变分式的记号。前 $`N-1`$ 段共有 $`M`$ 步。第 $`j`$ 段有 $`m_j`$ 步，段末为第 $`t_j`$ 步。每步 $`i`$ 有一个比较动作 $`D_i`$，截止步为 $`i`$。每段另有 $`m_j`$ 个比较动作 $`C_{j,s}`$，截止步都为 $`t_j`$。比较动作在截止步仍可参加比较。可行数组的各项均非负，且 $`b_1\ge\cdots\ge b_M`$。约定 $`i\ge d(a)`$ 时 $`w_{i,a}=0`$，并记 $`L=\sum_i l_i`$。数组满足

**(5.1)**

```math
\begin{aligned}
\sum_a w_{i,a}+l_i&\le\alpha b_i, &
\sum_i w_{i,a}&\le\alpha x_a,\\ x_a+y_a-\sum_{i\lt k}w_{i,a}&\le b_k &&(1\le k\le d(a)),\\ L&\le\alpha W.
\end{aligned}
```

记 $`S=\sum_i b_i`$、$`X=\sum_a x_a`$、$`Y=\sum_a y_a`$。$`R_N`$ 是下列分式的上确界

```math
\frac{rX+Y+rW+G}{S+\mathcal T(W,L,G)},\qquad
\mathcal T(W,L,G)=\int_0^1\max\{qW+G,(W-L+G)e^{-\alpha u}\}\,du.
```

### 接近上确界的数组保有正互补权

取 $`G=0`$ 后，上确界至少为 $`2`$。令各 $`b_i=y_a=1`$，其余各项取零，计数上每个早期步骤对应两个比较动作。由 $`e^{-\alpha u}\ge1-\alpha u`$ 及 $`\alpha\lt 1`$，有 $`c_\alpha=\int_0^1 e^{-\alpha u}\,du\gt 1/2`$。加入 $`G`$ 后，分子增加 $`G`$，分母至少增加 $`c_\alpha G`$。因此，取 $`G=0`$ 时的上确界乘以分母的增量，至少等于分子的增量。这个上界也适用于 $`S+\mathcal T(W,L,0)=0`$，因为此时 $`W=0`$，且式 (5.1) 蕴含 $`X=Y=0`$。以下可取 $`G=0`$。

把每项 $`x_a`$ 减到 $`\sum_i w_{i,a}/\alpha`$，并把差额加给 $`y_a`$。和 $`x_a+y_a`$ 保持原值，式 (5.1) 的列约束变为等式，分子增加量是转移权重的 $`\beta`$ 倍。因此，可选一列逼近 $`R_N`$ 的数组，使所有这些列约束都取等号。对行约束求和得 $`X\le S-L/\alpha`$。记 $`T=\mathcal T(W,L,0)`$、$`H=S+T\gt 0`$、$`\mathcal R=(rX+Y+rW)/H`$。由 $`T\ge c_\alpha(W-L)`$，得

**(5.2)**

```math
r(X+W)\le r(S+W-L)\le r(S+T/c_\alpha)\le (r/c_\alpha)H,
\qquad
Y/H\ge\mathcal R-r/c_\alpha.
```

这里 $`c_\alpha\le1`$，且 $`R_N\ge2\gt r/c_\alpha`$，所以充分接近上确界的数组都有 $`Y\gt 0`$。

### 复制可行数组

取正整数 $`k`$。把第 $`i`$ 步换成按 $`p=1,\ldots,k`$ 排列的连续副本 $`(i,p)`$。把每个比较动作 $`a`$ 换成 $`k`$ 个副本 $`a^{(v)}`$，其中 $`v=1,\ldots,k`$。令 $`D_i^{(v)}`$ 的截止步为 $`(i,v)`$，令各 $`C_{j,s}`$ 的副本的截止步都为 $`(t_j,k)`$。新段长为 $`km_j`$。每个步骤副本取得 $`b_i/k`$ 及 $`l_i/k`$，每个比较动作副本取得 $`x_a/k`$ 及 $`y_a/k`$，并令

```math
w_{(i,p),a^{(v)}}=w_{i,a}/k^2.
```

非零权重的原步骤早于原截止步，因此非零权重的各副本也早于该动作各副本的截止步。每行及每列的权重之和都缩为原来的 $`1/k`$。若 $`a^{(v)}`$ 在 $`(i,p)`$ 仍可参加比较，则所有更早步骤组的权重都已扣除。该比较动作的当前值至多为

```math
\frac{x_a+y_a-\sum_{h\lt i}w_{h,a}}{k}\le \frac{b_i}{k}.
```

第 $`i`$ 组内更早的副本只会使当前值进一步下降。故全部约束仍成立，且总量 $`S,X,Y,W,L`$ 及分式值 $`\mathcal R`$ 均保持原值。取 $`k`$ 使 $`b_1/k\le Y`$。复制之前，式 (5.1) 在首步给出 $`x_a+y_a\le b_1`$。因此复制后的每个比较动作都满足 $`x+y\le Y`$，每个早期步骤的价格也至多为 $`Y`$。下文的 $`x,y`$ 指复制后的各项。

### 增添一个标签

前置一个只含一步的新阶段，令其价格为 $`A=Y/q`$，尾段损失取零。其同元素和同标签两个比较动作均取 $`x=0`$、$`y=A`$，都在新步骤截止。所有旧步骤编号及截止步各加一，仍保留相应的 $`N-1`$ 个早期标签和一个末标签。对每个旧比较动作，把 $`(x,y)`$ 改为 $`(x+y/q,0)`$，并从新步骤给它增加权重 $`\alpha y/q`$。

新行的权重和为 $`\alpha Y/q=\alpha A`$，每个受影响的列增加的预算恰等于新增权重。在新首步，旧比较动作的单点为 $`x+y/q\le(x+y)/q\le A`$，新比较动作的单点为 $`A`$。旧步骤的价格都至多为 $`Y\le A`$。进入旧步骤后，旧比较动作的单点已经扣掉新权重。等式 $`x+y/q-\alpha y/q=x+y`$ 恢复每个原比较不等式。尾段变量保持原值。因此所得数组满足 $`N+1`$ 个标签下的可行约束。

分子增加 $`(r/q-1)Y+2A=BA`$，分母增加 $`A`$。当 $`\mathcal R\gt r/c_\alpha`$ 时，式 (5.2) 给出 $`A/H\ge(\mathcal R-r/c_\alpha)/q\gt 0`$。由 $`\mathcal R\le R_N\lt B`$，新分式满足

```math
\frac{\mathcal R H+BA}{H+A}
=\mathcal R+\frac{A}{H+A}(B-\mathcal R)
\ge \mathcal R+\frac{\mathcal R-r/c_\alpha}{q+\mathcal R-r/c_\alpha}(B-\mathcal R).
```

取 $`\mathcal R\to R_N`$ 即证结论，允许段长上确界由实例族逼近。分阶段变分式的反向构造将该数组实现为有限实例族，实际曲率为指定值，标签数恰为 $`N+1`$。

### 缩放后的亏损收敛

对任一 $`G=0`$ 的可行数组，尾段成本满足 $`T/H\le B-\mathcal R`$。用实现该数组的有限实例族验证此式。在其中一个实例上，记 $`S_{\rm gre}`$ 为贪心输出，$`O'`$ 为构造指定的可行比较分配，$`H'=h(S_{\rm gre})`$、$`U'=f(S_{\rm gre})`$，并记 $`T'`$ 为只剩最后一个标签可用后的贪心收益。维护一个包含当前贪心前缀的可行交换分配，初始取 $`O'`$。若新贪心动作已在交换分配中，就原样保留并记账。否则先删去同元素的旧动作，再按需从目标标签删去一项以腾出名额，最后插入新贪心动作，并记录该步从 $`O'`$ 中删去的动作。贪心前缀最终填满所有容量，所以交换分配最终等于 $`S_{\rm gre}`$，且 $`O'`$ 中每个动作恰好记账一次。

令 $`X_{\rm ex},Y_{\rm ex}`$ 为各记账动作在对应步骤的贪心前缀上的 $`f,g`$ 边际之和。每个记账动作在该前缀均可单独添加。尾段之前，每步至多记两项。进入尾段时，贪心前缀已填满其他标签，交换分配中位于前缀之外的动作都取末标签。若交换分配已有同元素动作，其标签也相同，可以原样保留。否则至多为腾出末标签名额记一项。因此，贪心比较给出 $`X_{\rm ex}+Y_{\rm ex}\le 2H'-T'`$。

每次实际删除的 $`f`$ 损失至多为该动作的记账边际，因为交换背景包含当时的贪心前缀。由全域曲率，每次插入的 $`f`$ 增益至少为对应贪心 $`f`$ 边际的 $`q`$ 倍。原样保留的动作在记账时可视为先删后加。沿 $`O'`$ 到 $`S_{\rm gre}`$ 的全过程求和得 $`f(O')\le X_{\rm ex}+\alpha U'`$。每个记账 $`f`$ 边际至少为相应单点的 $`q`$ 倍，故 $`q f(O')\le X_{\rm ex}`$。每个记账 $`g`$ 边际至少为相应单点，逐项加入 $`O'`$ 并应用曲率上界得 $`r g(O')\le Y_{\rm ex}`$。权重 $`b/\alpha`$ 与 $`\beta/\alpha`$ 均非负，且和为一。于是

```math
\begin{aligned}
r f(O')
&=\frac b\alpha f(O')+\frac\beta\alpha q f(O')
\le X_{\rm ex}+bU',\\ r h(O')
&\le X_{\rm ex}+Y_{\rm ex}+bU'
\le BH'-T'.
\end{aligned}
```

匹配构造中有 $`H'\to H`$、$`T'\to T`$、$`rh(O')\to\mathcal R H`$，从而得到尾段成本上界。按前文将早期列预算取到等号后，有 $`X+W\le H+(c_\alpha^{-1}-1)T`$。令 $`C=1+r(c_\alpha^{-1}-1)`$，再由尾段成本上界得

```math
\frac YH
\ge \mathcal R-r-r(c_\alpha^{-1}-1)(B-\mathcal R)
=2-q-C(B-\mathcal R).
```

对充分大的 $`N`$，有 $`2-q-Cd_N\gt 0`$。在增添标签的构造中，$`A/H=Y/(qH)`$。应用较强的估计，再令 $`\mathcal R\to R_N`$，得

```math
d_{N+1}\le\frac{q\,d_N}{2-Cd_N}
=\frac{(q/2)d_N}{1-Cd_N/2}.
```

记 $`u_N=d_N/(q/2)^N`$，并取足够大的 $`N_0`$，使 $`N\ge N_0`$ 时 $`0\lt Cd_N/2\lt 1`$。于是

```math
u_N\prod_{j=N_0}^{N-1}(1-Cd_j/2)
```

随 $`N`$ 非增。$`d_j`$ 的几何上界给出 $`\sum_j d_j\lt \infty`$，由 $`0\le x\le1/2`$ 时 $`-\log(1-x)\le2x`$ 可知乘积趋于正数。$`d_N`$ 同阶的下界使 $`u_N`$ 有统一正下界。因此上式收敛到正的有限极限，$`u_N`$ 也如此。若 $`\ell_{\alpha,\beta}=\lim_N u_N`$，则

```math
\Gamma_N-\frac rB=\frac{r d_N}{B R_N},
\qquad
K_{\alpha,\beta}=\frac{r\,\ell_{\alpha,\beta}}{B^2}\in(0,\infty).
```

当 $`0\le\alpha\le\beta\lt 1`$ 或 $`\alpha=1`$、$`0\le\beta\lt 1`$ 时，已有两标签实例分别逼近通用界 $`r/2`$ 和 $`r/(3-\beta)`$。可以给新增标签正整数容量，并令其动作收益为零。起决定作用的贪心比较以及指定比较解的值保持原值。一旦全部可行边际为零，每个仍可行的动作的 $`f`$ 边际继续为零，$`g`$ 单点值及相应的曲率上界也为零。因此在这些曲率范围内，极限比值对所有 $`N\ge2`$ 相同。

## 6. 有限阶段变分式

设 $`0\le\beta\lt \alpha\lt 1`$，令 $`K=N-1`$，即只剩末标签还有名额之前的阶段数。对每个阶段 $`j=1,\ldots,K`$，选择 $`\theta_j\in[0,1]`$ 和尺度 $`\lambda_j\ge0`$。定义

```math
w(x)=(1-x/2)^\alpha,\qquad
I(\theta)=\int_0^\theta w(x)\,dx,\qquad
Q(\theta)=(1-\theta)w(\theta),\qquad
J(\theta)=I(\theta)+Q(\theta).
```

用 $`I_j,Q_j,J_j`$ 表示这些函数在 $`\theta_j`$ 处的值。对 $`i\lt j`$，令 $`F_{ij}\ge0`$ 为第 $`i`$ 阶段向最后可行步位于第 $`j`$ 阶段的比较动作提供的共享覆盖权。令 $`l_i\ge0`$ 为第 $`i`$ 阶段向末段比较动作提供的共享覆盖权，这批比较动作的覆盖值为 $`W\ge0`$。设 $`L=\sum_i l_i`$。约束为

**(F1)**

```math
\begin{aligned}
\sum_{j\gt i}F_{ij}+l_i &\le \alpha\lambda_i Q_i
&& (1\le i\le K),\\ \sum_{i\lt j}F_{ij} &\le \frac{\alpha}{q}\lambda_j(2-I_j)
&& (1\le j\le K),\\ L &\le \alpha W .
\end{aligned}
```

**定理。** 精确最坏比为 $`\Gamma_N=r/R_N`$，其中

**(F2)**

```math
R_N=
\max\frac{\displaystyle
 \sum_{j=1}^K \lambda_j(2-\beta I_j)
 +(1-\beta/\alpha)\sum_{i\lt j}F_{ij}+rW
}{
\displaystyle
 \sum_{j=1}^K \lambda_jJ_j+
 \int_0^1\max\{qW,(W-L)e^{-\alpha x}\}\,dx
}.
```

最大值取遍满足上述参数范围和 (F1) 且分母为正的点。权重 $`\lambda_j,F_{ij},l_i,W`$ 可以同比例缩放，使分母等于 1。归一后可行域是紧集。因为 $`J_j\ge w(\theta_j)\ge2^{-\alpha}`$，积分至少为 $`qW`$，而 (F1) 用各 $`\lambda_j`$ 控制了全部共享权重。目标连续。变量个数为 $`O(N^2)`$。固定各 $`\theta_j`$，可在分母至多为 1 的约束下最大化分子，这构成凸优化问题。由齐次性，此表述给出相同的最优值。

### 比较系数的普适上界

使用取 $`G=0`$ 的逐步变分式 (C1)–(C3)。固定第 $`j`$ 阶段，写 $`m=m_j`$。共有 $`2m`$ 个比较动作的最后可行步位于本阶段。每个贪心动作各对应一个同元素比较动作，另有 $`m`$ 个独立的比较动作在本段标签满载时失活。这些计数包括 (C1) 中的零权动作。对本段的比较动作 $`o`$，令 $`u_o`$ 为它从更早阶段收到的共享覆盖权，$`d_o`$ 为它在本段最后可行步之前收到的共享覆盖权。它的段首价格为 $`v_o=x_o+y_o-u_o`$。定义

```math
V=\sum_o v_o,\qquad D=\sum_o d_o,\qquad
H_t=\sum_{a=1}^t b'_a,\qquad H=H_m,
```

其中 $`b'_a`$ 是本段第 $`a`$ 步的贪心价格。对 $`0\le t\lt m`$，把前 $`t`$ 个同元素比较动作的价格记在各自最后可行的一步，其记录价格至多等于该步的贪心价格。其余 $`2m-t`$ 个动作在第 $`t+1`$ 步前的价格均至多为 $`b'_{t+1}`$。由 $`D`$ 的定义，从段首到记录时的总降价至多为 $`D`$。由前 $`t`$ 步的行预算，它也至多为 $`\alpha H_t`$。因此

**(F3)**

```math
V\le H_t+(2m-t)b'_{t+1}+\min\{\alpha H_t,D\},
\qquad 0\le t\lt m.
```

行预算还给出 $`0\le D\le\alpha H`$。当 $`H=0`$ 时，(F3) 给出 $`V=0`$，取 $`\lambda_j=0`$。否则令 $`k=D/\alpha`$，选择唯一的 $`\theta\in[0,1]`$ 使

```math
\frac{k}{H}=\frac{I(\theta)}{J(\theta)},\qquad
\lambda=\frac{H}{J(\theta)} .
```

由于 $`I`$ 严格递增且 $`Q`$ 严格递减，$`I/J`$ 连续且从 0 严格增至 1。因此 $`k=\lambda I(\theta)`$。

为证明 $`V\le2\lambda`$，考虑标量微分方程

```math
\frac{dy}{ds}=\phi_V(y),\qquad
\phi_V(y)=V-y-\alpha\min\{y,k\},\qquad y(0)=0 .
```

由 $`u_o+d_o\le\alpha x_o`$ 可得 $`V\ge0`$。解单调不减。从任意起点经过时长 $`v`$ 后，导数至多为起点导数的 $`e^{-v}`$ 倍。这是因为 $`\phi_V`$ 两段的斜率为 $`-1-\alpha`$ 和 $`-1`$，所以 $`\phi_V(y(s))`$ 在可导处的导数至多为 $`-\phi_V(y(s))`$。在网格 $`s_t=-\log(1-t/(2m))`$ 上与 (F3) 比较。令 $`u=2m-t`$，一步满足 $`1-e^{-(s_{t+1}-s_t)}=1/u`$。积分导数界得，此步解的增量至多为 $`\phi_V(y(s_t))/u`$。由于 $`u\ge2`$，映射 $`z\mapsto z+\phi_V(z)/u`$ 不减。由 (F3)，$`H_{t+1}\ge H_t+\phi_V(H_t)/u`$，故归纳得 $`H_t\ge y(s_t)`$。

当 $`V=2\lambda`$ 时，换成坐标 $`x=2(1-e^{-s})`$，解为

```math
y=\begin{cases}
\lambda I(x), &0\le x\le\theta,\\ \lambda[I(\theta)+(x-\theta)w(\theta)], &\theta\le x\le1 .
\end{cases}
```

将 $`2-(1+\alpha)I(x)=(2-x)w(x)`$ 与 $`k=\lambda I(\theta)`$ 代入即可验证。终值是 $`\lambda J(\theta)=H`$。终值随 $`V`$ 严格递增。对 $`V_2\gt V_1`$，两解在同一高度时导数之差为正，因此较大的解始终在上方，而解之差的导数至少为 $`V_2-V_1-(1+\alpha)(y_2-y_1)`$。故 $`H\ge y(s_m)`$ 推出 $`V\le2\lambda`$。令 $`\theta_j=\theta`$、$`\lambda_j=\lambda`$。

列预算 $`u_o+d_o\le\alpha x_o`$ 给出

```math
v_o\ge(q u_o+d_o)/\alpha,\qquad
r x_o+y_o\le v_o+(1-\beta/\alpha)u_o-\beta d_o/\alpha .
```

对本段求和，并利用 $`D=\alpha\lambda_j I_j`$，得到总入流至多为 $`\alpha\lambda_j(2-I_j)/q`$，比较值的有效分量至多为 $`\lambda_j(2-\beta I_j)+(1-\beta/\alpha)\sum_o u_o`$。总出流至多为 $`\alpha H-D=\alpha\lambda_jQ_j`$。当 $`H=0`$ 时，这些结论仍成立，因为列预算还迫使每个 $`u_o=0`$。把跨阶段共享权记为 $`F_{ij}`$，流向末段比较动作的权重记为 $`l_i`$，即得 (F1)。(C3) 的分母与 (F2) 的分母相同，而阶段估计只会增大分子。因此 (F2) 的最大值是 (C3) 中 $`R_N`$ 的上界。

### 匹配的有限实例

固定一组分母为正的可行参数。先把全部共享权重 $`F_{ij},l_i`$ 乘以 $`1-\varepsilon`$，其中 $`0\lt \varepsilon\lt 1`$。有正共享权重的行和列都获得严格余量。由连续性，可以把各 $`\theta_j`$ 移入 $`(0,1)`$，把各 $`\lambda_j`$ 移入 $`(0,\infty)`$，同时保留正共享行列的严格余量。无共享权重的行列新的右端为正，仍然可行。固定 $`W`$ 时，末段约束 $`L\le\alpha W`$ 仍成立。这些扰动可以趋于零。因此只需为扰动后的参数构造逼近实例。

令整数 $`n`$ 趋于无穷，第 $`j`$ 个阶段标签的容量取 $`m_j=n^j`$。建 $`m_j`$ 个贪心元素，每个元素的指定贪心动作取标签 $`j`$，另有一个取末标签的比较动作。再建 $`m_j`$ 个独立的比较元素，指定它们取标签 $`j`$。选整数 $`1\le p_j\lt m_j`$ 使 $`p_j/m_j\to\theta_j`$。本段从 $`a_1=\lambda_j/m_j`$ 开始。对 $`1\le t\le p_j`$，令第 $`t`$ 个贪心动作与每个最后可行步在第 $`t`$ 步之后的本段比较动作各共享一块权为 $`\alpha a_t/(2m_j-t)`$ 的资源。这 $`2m_j-t`$ 个动作包括全部独立比较动作和后续步骤的同元素比较动作。因此

```math
a_{t+1}=a_t\left(1-\frac{\alpha}{2m_j-t}\right).
```

第 $`p_j`$ 步之后，贪心价格保持为 $`a_{p_j+1}`$，且这部分贪心动作不再与本段比较动作共享资源。对一项收到本段共享量 $`d_o`$ 的比较动作，补足私有覆盖，使其覆盖单点为 $`d_o/\alpha`$，并给它初始互补权 $`\nu_o^0=a_1-d_o/\alpha\ge0`$。这是因为 $`d_o/\alpha\le a_1\sum_{t=1}^{m_j-1}(2m_j-t)^{-1}\lt a_1`$。分配下文的跨段共享权之后，用私有覆盖补足各贪心动作，使其覆盖单点等于该步价格。

对递推乘积取对数，得到 $`a_t/a_1=w((t-1)/m_j)+O(m_j^{-1})`$，误差对 $`t\le p_j+1`$ 一致。每项对数的二阶误差为 $`O(m_j^{-2})`$，一阶项之和是 $`\log w`$ 的黎曼和。因此第 $`j`$ 段早期贪心值趋于 $`\lambda_jJ_j`$，本段内共享总量趋于 $`\alpha\lambda_j I_j`$，第 $`p_j`$ 步之后可用于对外共享的覆盖权趋于 $`\alpha\lambda_jQ_j`$，且

```math
\sum_{o\text{ in stage }j}\nu_o^0
=2\lambda_j-\alpha^{-1}\sum_{o\text{ in stage }j}d_o
\longrightarrow\lambda_j(2-I_j).
```

设第 $`j`$ 段总入流为 $`U_j=\sum_{i\lt j}F_{ij}`$。每项 $`F_{ij}`$ 按目标动作的 $`\nu_o^0`$ 比例分配，故动作 $`o`$ 收到的总入流为 $`u_o=U_j\nu_o^0/\sum_{o'}\nu_{o'}^0`$。入流预算的严格余量保证当 $`n`$ 充分大时，$`q u_o/\alpha\le\nu_o^0`$。给动作 $`o`$ 增加 $`u_o`$ 的跨段共享和 $`q u_o/\alpha`$ 的私有覆盖，并把互补权减至 $`\nu_o=\nu_o^0-q u_o/\alpha`$。其覆盖单点现为 $`(d_o+u_o)/\alpha`$。更早阶段完成时，入流 $`u_o`$ 已被覆盖，故本段的起始比较价格恰为 $`a_1`$。该动作对 $`r f(O)+\sum_{o\in O}\nu_o`$ 的贡献增加 $`(1-\beta/\alpha)u_o`$。

从第 $`i`$ 段流向第 $`j`$ 段的 $`F_{ij}`$ 在第 $`i`$ 段第 $`p_i`$ 步之后的 $`m_i-p_i`$ 个贪心动作间均分，在第 $`j`$ 段比较动作间按上述比例分配。向末段比较动作提供 $`l_i`$ 的也是第 $`i`$ 段的这批贪心动作。每块共享资源恰属一个贪心动作和一个比较动作。出流预算的严格余量保证当 $`n`$ 充分大时，每个源动作的共享量至多是其覆盖单点的 $`\alpha`$ 倍。比较动作的共享量也由其覆盖单点定义满足同一界。在任何更早的共享被覆盖之前，第 $`j`$ 段比较动作的价格为 $`a_1+u_o\le a_1/q`$。

对末标签，建 $`\ell=n^{K+2}`$ 个比较元素，每个指定动作的覆盖单点为 $`W/\ell`$。将入流 $`l_i`$ 在它们之间均分。末标签容量为 $`d=\ell+\sum_{j=1}^K m_j`$。再建 $`d`$ 个元素，其指定动作都在末标签上作为竞争动作。令

```math
p_0=(W-L)/\ell,\qquad
p_{t+1}=\max\{qW/\ell,(1-\alpha/\ell)p_t\},
\qquad 0\le t\lt d .
```

第 $`t+1`$ 个竞争动作与每个末段比较动作各共享一块权重 $`p_t-p_{t+1}`$ 的独立资源，并补入私有覆盖使其单点为 $`p_t+\ell^{-2}`$。它的总共享量至多为 $`\alpha p_t`$。每个末段比较动作累计获得的共享量是 $`W/\ell-p_d\le\alpha W/\ell`$，私有权为 $`p_d`$。当 $`W=0`$ 时，该构造也成立，此时 $`p_t=0`$，各竞争动作的单点为 $`\ell^{-2}`$。

令 $`f`$ 为上述加权覆盖函数，并定义

```math
g(X)=\frac{\sum_{o\in X}\nu_o-\beta\max_{o\in X}\nu_o}{r},
\qquad \max\varnothing=0 .
```

仅前 $`K`$ 段的比较动作取上述互补权 $`\nu_o`$，其余互补权和未指定的覆盖均为零。每个动作的共享比例至多为 $`\alpha`$，故 $`f`$ 满足曲率上界。单调覆盖函数从普通动作子集限制到合法分配后仍为单调 $`N`$-子模函数。对权为 $`\nu`$ 的动作，在背景最大权为 $`b`$ 时，其互补边际是 $`[\nu-\beta(\nu-b)_+]/r`$，随 $`b`$ 不减且介于 $`\nu`$ 与 $`\nu/r`$ 之间。因此 $`g`$ 单调，具有正交超模性，且曲率至多为 $`\beta`$。

指定的贪心轨迹依次填满各阶段标签。在第 $`j`$ 段第 $`t`$ 步前，仍可行的本段比较动作在 $`t\le p_j`$ 时价格为 $`a_t`$，之后为 $`a_{p_j+1}`$。这是由于本段每个先前动作对所有当前仍可行的比较动作覆盖的权重相同，且之前的贪心动作在 $`g`$ 中都为零权，所以比较动作的互补边际恰为单点权。指定的贪心动作取相同的价格，本段后续贪心动作的价格弱低。已完成阶段的比较动作因元素冲突或标签容量失活。若 $`j'\gt j`$，更晚阶段的动作单点至多为 $`\lambda_{j'}/(q m_{j'})`$。由 $`m_j=n^j`$，这是 $`o(1/m_j)`$。由乘积估计，第 $`j`$ 段最小的贪心价格由某个正数乘以 $`1/m_j`$ 从下方控制。末标签的比较与竞争动作单点为 $`O(1/\ell)`$，也更小。$`n`$ 充分大时，这些比较在所有阶段同时成立。

前 $`K`$ 段结束时，只有末标签还有可行动作。前段的同元素比较动作已经失活。在选完前 $`t`$ 个竞争动作后，末段比较动作的价格为 $`p_t`$。第 $`t+1`$ 个竞争动作的边际为 $`p_t+\ell^{-2}`$，由于 $`p_t`$ 不增且竞争动作之间无共享资源，它达到最大值。指定顺序因此逐步为弱最大。可以使沿该顺序的每一步都严格取胜。令总步数为 $`M_n=\sum_j m_j+d`$，给第 $`t`$ 步的指定动作增加私有权 $`(M_n-t+1)/M_n^3`$，其总增加量趋于零。任一仍可行且与第 $`t`$ 步竞争的动作，或在指定顺序中更晚、奖励更小，或没有额外奖励。

为实现指定的实际曲率，再添两个独立元素，每个元素在同一个现有标签上指定一个动作。在覆盖分量上，两动作的私有权均为 $`q`$，共同资源权为 $`\alpha`$。在 $`g`$ 中，各动作的单点值取 1，二者同选时额外增加 $`\beta/r`$。将这组独立见证按比例缩小，使其任一动作的最大 $`h`$ 边际低于 $`M_n^{-3}`$。这样见证动作在每一步都严格落后。在以另一见证动作为背景的合法分配上，二者分别达到 $`f`$ 的边际比 $`q`$ 和 $`g`$ 的边际比 $`r`$。合法分配的曲率定义允许该背景超过容量，因此两项实际曲率恰为指定值。

全部比较动作可以同选。末标签恰可容纳前段同元素比较动作和 $`\ell`$ 个末段比较动作。它们的覆盖资源互不相交。最大互补权为 $`O(1/n)`$，各段的本地基准贡献趋于 $`\lambda_j(2-\beta I_j)`$，跨段共享令总贡献增加 $`(1-\beta/\alpha)\sum_{i\lt j}F_{ij}`$，故该分配的 $`r h`$ 值趋于 (F2) 的分子。递推可以写为

```math
\ell p_t=\max\{qW,(W-L)(1-\alpha/\ell)^t\}.
```

由于 $`d/\ell\to1`$，黎曼和表明 $`\sum_{t\lt d}p_t`$ 趋于 (F2) 的末段积分。两类私有奖励之和均趋于零。因此贪心值趋于 (F2) 的分母。实际最优值至少为所构造的比较值，故 (F2) 的反向不等式成立。匹配构造只用原来的 $`N`$ 个标签，实际曲率精确，且贪心每一步都严格取胜。

### 退回两标签

当 $`N=2`$ 时没有 $`F_{ij}`$。积分随 $`L`$ 不增，故可取 $`L=\alpha\min\{\lambda_1Q_1,W\}`$。若 $`\lambda_1=0`$，(F2) 的比值为 $`r/c_\alpha\lt 2`$，其中 $`c_\alpha=(1-e^{-\alpha})/\alpha\gt 1/2`$。取 $`\theta_1=0`$、$`\lambda_1\gt 0`$、$`W=0`$ 即可达到 2，因此可令 $`z=W/\lambda_1`$。若 $`z\le Q_1`$，积分为 $`qW`$，且对 $`0\le x\le1`$ 有 $`(z-\alpha Q_1)e^{-\alpha x}\le qz`$。若 $`z\ge Q_1`$，积分为 $`\lambda_1\int_0^1\max\{qz,(z-\alpha Q_1)e^{-\alpha x}\}\,dx`$。两种情形下 (F2) 都化为

```math
R_2=\max_{\theta\in[0,1],\,z\ge0}
\frac{2-\beta I(\theta)+rz}
{J(\theta)+\int_0^1\max\{qz,(z-\alpha Q(\theta))e^{-\alpha x}\}\,dx}.
```
