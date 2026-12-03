# 每个固定标签数下贪心算法的精确最坏近似比（第 7 至 9 节）

[English](k-bp-fixed-labels-sections-7-9.md) · **简体中文**

[第 1 至 3 节](k-bp-fixed-labels.zh-CN.md) · [第 4 至 6 节](k-bp-fixed-labels-sections-4-6.zh-CN.md) · **第 7 至 9 节**

## 7. 精确系数的标量递推

设 $`0\le\beta\lt \alpha\lt 1`$，记 $`b=\alpha-\beta`$、$`B=2+b`$、$`\mu=b/\alpha`$，沿用第 6 节的 $`q=1-\alpha`$、$`r=1-\beta`$ 和函数 $`I,Q,J`$。对试探系数 $`R\in[2,B]`$，将 (F2) 的分子减去 $`R`$ 倍分母，称为试探盈余。存在试探盈余为正的可行点当且仅当 $`R\lt R_N`$。

### 7.1. 末段的单位覆盖价值

令 $`c_\alpha=(1-e^{-\alpha})/\alpha\gt 1/2`$。若可传入末段的覆盖量至多为 $`u\ge0`$，末段的最大盈余为 $`p_0(R)u`$，其中

**(7.1)**

```math
p_0(R)=
\begin{cases}
0,&r/R\le q,\\[2pt]
R(1-q/s)/\alpha,&r/R\gt q.
\end{cases}
```

在第二种情况下，$`s`$ 是下式在 $`(q,qe^\alpha)`$ 内的唯一解。

**(7.2)**

```math
q+\frac{1-q/s-q\log(s/q)}{\alpha}=\frac rR.
```

末段实际使用的覆盖量为 $`L\in[0,u]`$，且 $`W\ge L/\alpha`$。当 $`r/R\le q`$ 时，尾段成本 $`\mathcal T_\alpha(W,L,0)`$ 至少为 $`qW`$，取空尾段即达到零盈余。若 $`L=0`$，末段成本为 $`c_\alpha W`$，且 $`r-Rc_\alpha\lt 0`$。下面设 $`r/R\gt q`$ 且 $`L\gt 0`$。置 $`s=1-L/W\in[q,1)`$，并令

```math
\Phi(s)=\int_0^1\max\{q,se^{-\alpha x}\}\,dx.
```

末段盈余为 $`W[r-R\Phi(s)]`$。固定 $`L`$ 对 $`W`$ 求导，得 $`r-R\Psi(s)`$，其中 $`\Psi(s)=\Phi(s)+(1-s)\Phi'(s)`$。当 $`s\in[q,qe^\alpha]`$ 时，积分的两个分支在 $`x=\log(s/q)/\alpha`$ 相交，故

```math
\Phi(s)=q+\frac{s-q-q\log(s/q)}{\alpha},\qquad
\Psi(s)=q+\frac{1-q/s-q\log(s/q)}{\alpha}.
```

由 $`\log q+\alpha\lt 0`$，该区间的右端小于 1。在该区间上，$`\Psi'(s)=q(1-s)/(\alpha s^2)\gt 0`$，两端的函数值分别为 $`q`$ 和 $`c_\alpha`$。当 $`s\ge qe^\alpha`$ 时，$`\Phi(s)=c_\alpha s`$，$`\Psi(s)=c_\alpha`$。由于 $`r/R\lt c_\alpha`$，对每个 $`L\gt 0`$，唯一最优值在 $`W=L/(1-s)`$ 取得，其中 $`s`$ 由 (7.2) 给定。此时盈余为 $`RL\Phi'(s)=p_0(R)L`$。这个单位价值为正，所以最优解使用全部 $`L=u`$。在分界 $`r/R=q`$ 处，$`s\downarrow q`$，故 (7.1) 连续。

### 7.2. 后向消元与符号检验

普通阶段选择角参数 $`\theta`$ 后，单位尺度的盈余、出流上限和入流上限依次为

```math
U_R(\theta)=2-\beta I(\theta)-RJ(\theta),\qquad
A(\theta)=\alpha Q(\theta),\qquad
C(\theta)=\frac{\alpha}{q}\bigl(2-I(\theta)\bigr).
```

由于 $`0\le I\le1`$，有 $`C\gt 0`$。实际送入普通阶段的每单位覆盖，在 (F2) 的分子中另有 $`\mu`$ 的贡献。从 (7.1) 出发，作 $`N-2`$ 次更新，并计算

**(7.3)**

```math
\begin{aligned}
p_{j+1}(R)
 &=\max\left\{\,p_j(R),\ \mu+\max_{0\le\theta\le1}\frac{U_R(\theta)+p_j(R)A(\theta)}{C(\theta)}\right\},\\ \Delta_N(R)&=\max_{0\le\theta\le1}
\bigl\{U_R(\theta)+p_{N-2}(R)A(\theta)\bigr\}.
\end{aligned}
```

则 $`R_N`$ 是 $`\Delta_N`$ 在 $`[2,B]`$ 上的唯一零点，且 $`\Gamma_N=r/R_N`$。

考虑由 $`j`$ 个普通阶段与末段组成的后缀，并给它来自更早阶段的覆盖预算 $`u`$。(F1) 允许把预算送入该后缀中的任意阶段，也允许留有不用的覆盖。初始后缀只有末段，最大盈余为 $`p_0u`$。归纳假设是对每个 $`u\ge0`$，后缀的最大盈余均为 $`p_j u`$ 且能取到。现在在它之前加入一个普通阶段。设给新阶段分配 $`z\in[0,u]`$，要求 $`z\le\lambda C(\theta)`$，其余覆盖可以直接送往后缀。新阶段至多再向后送出 $`\lambda A(\theta)`$。因为 $`p_j\ge0`$，固定 $`\theta,\lambda,z`$ 后，可将全部预算 $`u-z+\lambda A(\theta)`$ 交给后缀使用，后缀可按需取用其中一部分。(F1) 允许任意一对先后阶段之间有流量，因此可以把后缀所需的各笔流量拆分到两个来源，使其各自满足预算。此时总盈余为

**(7.4)**

```math
p_j u+(\mu-p_j)z+\lambda\bigl[U_R(\theta)+p_jA(\theta)\bigr].
```

若某个 $`\theta`$ 使括号为正，取 $`u=z=0`$ 及正尺度即可获得无外部输入的正盈余，再把更早阶段的尺度置零，便有 $`R\lt R_N`$。增大尺度可使未归一化的盈余无界，因此单位价值的解释只适用于首次未通过符号检验之前。若所有括号均非正，给定 $`z,\theta`$ 后取最小尺度 $`\lambda=z/C(\theta)`$ 即能最大化 (7.4)。再优化 $`\theta`$ 和关于 $`z`$ 的仿射函数，可以在 $`z=0`$ 或 $`z=u`$ 取到最优值。两种选择分别对应直接送往后缀，以及通过新阶段且恰好用足新阶段的入流上限。由此得到 (7.3) 的更新。$`u=0`$ 时最优仍为零，归纳得以继续。

完整实例的第一普通阶段没有外部输入。若此前每次检验都通过，最后一次检验为正当且仅当存在正的试探盈余。也可以在首次检验为正后继续作 (7.3) 的形式更新。形式价格 $`p_j`$ 随 $`j`$ 不减，且 $`A(\theta)\ge0`$，因此其后的括号最大值至少为第一次出现的正值。于是 $`\Delta_N(R)\gt 0`$ 当且仅当 $`R\lt R_N`$。

末段价格连续，而各角参数最大值均在紧区间 $`[0,1]`$ 上取，故 $`\Delta_N`$ 连续。末段价格是给定单位预算时的盈余最优值，其可行域与 $`R`$ 无关，所以价格随 $`R`$ 不增。对试探值 $`R'\gt R`$，由 (7.3) 和 $`J(\theta)\gt 0`$ 归纳可得 $`p_j(R')\le p_j(R)`$。因此

```math
\Delta_N(R')\le
\Delta_N(R)-(R'-R)\min_{0\le\theta\le1}J(\theta).
```

这给出严格递减性。只取一个正尺度普通阶段、不设覆盖流，并令角参数略大于零，即得大于 2 的系数，因为 $`\bigl[(2-\beta I)/J\bigr]'_{\theta=0}=\alpha-\beta\gt 0`$。通用交换界给出 $`R_N\le B`$。由符号刻画和连续性可得 $`\Delta_N(R_N)=0`$，而根右侧为负，因此可以在 $`[2,B]`$ 上二分求 $`R_N`$。

### 7.3. 计算角参数极值

置 $`k_j=R-\alpha p_j`$、$`M_R=\beta+R`$，并定义

**(7.5)**

```math
\begin{aligned}
h_R(k)&=2-\min_{0\le\theta\le1}
\{M_R I(\theta)+kQ(\theta)\},\\ d_R(k)&=\min_{0\le\theta\le1}
\frac{M_R I(\theta)+kQ(\theta)-2}{2-I(\theta)}.
\end{aligned}
```

本轮括号的最大值是 $`h_R(k_j)`$，括号除以 $`C(\theta)`$ 后的最大值是 $`-q\,d_R(k_j)/\alpha`$。所以 (7.3) 的更新也可写成

**(7.6)**

```math
k_{j+1}=\min\{k_j,\ R-b+q\,d_R(k_j)\}.
```

若 $`h_R(k_j)\le0`$，代入 $`\theta=0`$ 得 $`k_j\ge2`$。同一角参数给 $`d_R(k)\le(k-2)/2`$，因此只要 $`k\ge2`$，

```math
R-b+q\,d_R(k)-k\le R-B-(1-q/2)(k-2)\le0.
```

逐轮检查 $`h_R(k_j)`$ 时，每次通过后可直接取 $`k_{j+1}=R-b+q\,d_R(k_j)`$。用这个简化更新一直算到最后一轮，也得到相同的最终符号。当 $`k_j\ge2`$ 时，序列不增。一旦 $`k_j\lt 2`$，不等式 $`k_{j+1}\le 2+q(k_j-2)/2\lt 2`$ 使其后每次检验均为正。由于 $`h_R(k)`$ 随 $`k`$ 不增，且 $`h_R(k)\ge2-k`$，首次为正的检验在两种情况下都一直保持到末轮。用到的 $`k`$ 均为正。起点为 $`R`$ 或 $`Rq/s\gt 0`$，而 $`k\ge0`$ 时 $`d_R(k)`$ 中的分式至少为 $`-1`$，故 $`R-b+q\,d_R(k)\ge R-r\gt 0`$。

为计算 (7.5)，设 $`w(\theta)=(1-\theta/2)^\alpha`$、$`\eta(\theta)=\alpha(1-\theta)/(2-\theta)`$，则 $`I'=w`$、$`Q'=-(1+\eta)w`$。将 $`M_R I+kQ`$ 的导数除以 $`w\gt 0`$，得随 $`\theta`$ 严格递增的 $`M_R-k(1+\eta)`$。记 $`g=M_R/k-1`$。若 $`g\ge\alpha/2`$，极小点为 $`\theta=0`$。若 $`g\le0`$，极小点为 $`\theta=1`$。其余情况取 $`\theta=(\alpha-2g)/(\alpha-g)`$。

$`d_R(k)`$ 中分式的导数符号与 $`-E_{R,k}(\theta)`$ 相同，其中

```math
E_{R,k}(\theta)=k\bigl[(2-I(\theta))(1+\eta(\theta))-Q(\theta)\bigr]-2(M_R-1).
```

具体而言，导数为 $`-w(\theta)E_{R,k}(\theta)/(2-I(\theta))^2`$。由 $`Q'=-(1+\eta)w`$ 可得

```math
E'_{R,k}(\theta)=k(2-I(\theta))\eta'(\theta)\lt 0.
```

若 $`E_{R,k}(0)\le0`$，取 $`\theta=0`$。若 $`E_{R,k}(1)\ge0`$，取 $`\theta=1`$。其余情况在 $`(0,1)`$ 上求单调方程 $`E_{R,k}(\theta)=0`$ 的唯一根。每个试探系数至多需求解 $`N-2`$ 次这样的角参数方程，另需直接求出最后一次检验的角参数以及计算尾段的 (7.1)–(7.2)。

### 7.4. 取得极值的参数及两标签情形

在根处，选择达到 $`\Delta_N(R_N)=0`$ 的第一阶段角参数，并取任意正的第一阶段尺度。(7.4) 中的最优选择便可恢复 (F1)–(F2) 的一组极值参数。每当覆盖流入一个普通阶段，令其尺度为入流除以 $`C(\theta)`$，角参数取到递推第二项的最优值。对通过检验的试探系数，由 (7.6) 可知单位价值更新的第二项至少与第一项相同。因此可以将出流送给紧随其后的阶段，并使接收阶段的入流约束取等。若一个阶段无出流，后续尺度可为零。若 $`p_0\gt 0`$，末段用足收到的覆盖，并取 $`W=L/(1-s)`$。若 $`p_0=0`$，可以不使用最后的出流预算，取 $`L=W=0`$。由第 6 节的匹配构造，上述极值参数给出恰用 $`N`$ 个标签、近似比趋于 $`r/R_N`$ 的实例。

当 $`N=2`$ 时，普通阶段无需消元。$`\Delta_2(R)=0`$ 化为

```math
\min_{0\le\theta\le1}
\bigl\{(\beta+R)I(\theta)+(R-\alpha p_0(R))Q(\theta)\bigr\}=2.
```

这正是两标签的标量方程。在 (F2) 中只有一个普通阶段尺度 $`\lambda\gt 0`$。固定 $`W`$ 时，增大 $`L`$ 只能降低末段成本，故可取 $`L=\alpha\min\{W,\lambda Q(\theta)\}`$。置 $`z=W/\lambda`$，得两标签公式的分母
$`J(\theta)+\int_0^1\max\{qz,(z-\alpha Q(\theta))e^{-\alpha x}\}\,dx`$
和分子 $`2-\beta I(\theta)+rz`$。当 $`z\le Q(\theta)`$ 时此式仍成立，因为积分化为 $`qz`$。若 $`\lambda=0`$，只能取 $`L=0`$ 的末段，且 $`W\gt 0`$ 时系数为 $`r/c_\alpha\lt 2`$。

### 7.5　何时必须有正收益尾段

令 $`R_N^0`$ 为 (F2) 中限制 $`W=L=0`$ 所得的最大值。它由同一递推 (7.3) 求根，只需把 $`p_0`$ 固定为零。两个根满足

**(7.7)**

```math
R_N^0=R_N \quad\Longleftrightarrow\quad r/q\le R_N,\qquad
R_N^0\lt R_N \quad\Longleftrightarrow\quad r/q\gt R_N.
```

若 $`r/q\le R_N`$，包括等号情形，(7.1) 已给出 $`p_0(R_N)=0`$，所以受限方程的根就是 $`R_N`$。匹配族还可以做到每个有限实例的尾段收益恰为零。沿用第 6 节的构造，令 $`W=L=0`$，末标签容量取 $`\sum_j m_j`$，省去为正收益尾段引入的末标签比较元素和替代元素。保留早期各段中取末标签的比较动作。只给早期贪心轨迹添加严格递减的私有奖励，并把两个精确曲率见证动作都放在第一标签。它们的边际足够小，在第一标签满载前不会被选中，满载后便不可行。早期各段结束时，所有剩余可行动作的边际均为零，因此任何尾段平局规则都得到零收益。比较分配仍满足各标签容量。

现设 $`r/q\gt R_N`$，在 $`R=R_N`$ 处由 (7.1) 得 $`p_0(R)\gt 0`$。记 $`V_p(\theta)=U_R(\theta)+pA(\theta)`$、$`M_R=\beta+R`$、$`k=R-\alpha p`$。先考虑 $`N\gt 2`$。严格层级给出 $`R_N\gt R_2`$，而两标签公式中取 $`\theta=1,W=0`$ 给出 $`R_2\ge 2/I(1)-\beta`$。于是 $`2-M_R I(1)\lt 0`$。对任意 $`p\ge0`$，中间商 $`V_p/C`$ 在 $`\theta=1`$ 处的导数符号与下式相同。

```math
k(2-I(1))-2(M_R-1)\le 2-M_R I(1)\lt 0.
```

这里用到了 $`k\le M_R`$。因此各极大角参数都小于 $`1`$，并满足 $`Q\gt 0`$。若 $`p'\lt p`$，在 $`V_{p'}/C`$ 的任一最大点比较，便得它的最大值严格小于 $`V_p/C`$ 的最大值。因此 (7.3) 的两个更新分支均随 $`p`$ 严格递增。把 $`p_0(R_N)`$ 改成零，后续每一步的价格都会严格下降。最后一次检验也严格下降。若较小价格下的最大点小于 $`1`$，就在该点比较，利用 $`Q\gt 0`$ 得到严格不等式。若最大点为 $`1`$，其值为 $`2-M_R I(1)\lt 0`$，而不受限时末次检验为零。

若 $`N=2`$，末次检验直接使用 $`p_0`$。取零价格下的一个最大点。若该点小于 $`1`$，价格增至正值会严格提高该点的值。若该点等于 $`1`$，此点的值不随价格改变，但当 $`p\gt 0`$ 时，$`V_p`$ 在此处的导数为 $`-w(1)(\beta+\alpha p)\lt 0`$。略小于 $`1`$ 的角参数有严格更大的值。两种情况都说明受限检验在 $`R_N`$ 处严格为负，故 $`R_N^0\lt R_N`$。因为 $`R_N^0\le R_N`$，(7.7) 还给出 $`r/q\gt R_N`$ 当且仅当 $`r/q\gt R_N^0`$。

对原始贪心轨迹，设只剩一个标签有名额时已获得的收益为 $`H`$，余下收益为 $`T`$。必要时用零值元素补全轨迹。在提取 (C3) 时舍弃流向尾段的覆盖，并令 $`W=L=G=0`$，则早期比较贡献至多为 $`R_N^0\sum_i b_i\le R_N^0 H`$。对记入尾段的比较动作，(C2) 给出 $`T\ge qW+G`$，于是 $`rW+G\le (r/q)T`$。因此对真实最优解 $`O`$ 有

```math
r h(O)\le R_N^0 H+(r/q)T.
```

特别地，若 $`r/q\gt R_N`$，任何逼近最坏近似比的实例序列都满足

**(7.8)**

```math
\liminf\frac{T}{H+T}\ge
\frac{R_N-R_N^0}{r/q-R_N^0}\gt 0.
```

若 $`r/q\lt R_N`$，在同一不等式中取 $`R_N^0=R_N`$，可知任何这样的序列均有 $`T/(H+T)\to0`$。在 $`r/q=R_N`$ 的等号情形，尾段收益恒为零的实例族仍能逼近最坏近似比。

因为 $`R_N`$ 从下方严格增至 $`B`$，每个有限 $`N\ge2`$ 都必须有正比例的尾段收益当且仅当

```math
r/q\ge B \quad\Longleftrightarrow\quad \alpha(1+\alpha-\beta)\ge1.
```

若 $`r/q\lt B`$，当 $`N`$ 充分大时零尾段族就能逼近最坏近似比。对 $`\beta=0`$，要求每个有限 $`N`$ 均有正收益尾段的临界值为 $`\alpha=(\sqrt5-1)/2`$。例如 $`(\alpha,\beta)=(3/5,0)`$ 时，$`r/q=5/2`$。两标签的零尾段最优角参数为 $`\theta=1`$，且 $`R_2^0=(8/5)/(1-2^{-8/5})\lt 5/2`$，这里用到 $`25^5\lt 2^8\cdot9^5`$。三个标签取 $`\theta_1=\theta_2=0`$、$`(\lambda_1,\lambda_2)=(1,1/5)`$、$`F_{12}=3/5`$ 及 $`W=L=0`$，便得 $`R_3^0\ge5/2`$。所以两标签需要正收益尾段，三标签已经可以用零尾段实例族逼近最坏近似比。

## 8. 渐近首项常数的乘积表达式

固定 $`0\le\beta\lt \alpha\lt 1`$，令 $`\rho=q/2`$。沿用第 7 节的标量递推。初值为 $`k_0(R)=R-\alpha p_0(R)`$，精确系数满足 $`h_{R_N}(k_{N-2}(R_N))=0`$。定义

```math
u_0=k_0(B)-2,\qquad
\phi(x)=q\,d_B(2+x),\qquad
u_{j+1}=\phi(u_j)\quad(j\ge0).
```

则每个 $`u_j`$ 都严格为正。第 5 节的渐近首项常数由以下收敛乘积给出。

**(8.1)**

```math
\mathcal L_{\alpha,\beta}
=u_0\prod_{j=0}^{\infty}\frac{\phi(u_j)}{\rho u_j},
\qquad
K_{\alpha,\beta}
=\frac{r(1-\rho)}{B^2\rho^2}\,\mathcal L_{\alpha,\beta}.
```

两个量均严格为正。截取乘积的前 $`m`$ 个因子时，相对误差为 $`O_{\alpha,\beta}(\rho^m)`$。有限标签数的最坏比满足

**(8.2)**

```math
\Gamma_N-\frac rB
=K_{\alpha,\beta}\rho^N
\bigl[1+O_{\alpha,\beta}(N\rho^N)\bigr].
```

### 8.1. 通用系数处的递推

第 4 节的两标签严格间隙给出 $`R_2\lt B`$。由第 7 节的符号判定，$`h_B(k_0(B))\lt 0`$。取 $`\theta=0`$ 可知 $`h_B(k)\ge2-k`$，所以 $`u_0\gt 0`$。在 $`R=B`$ 时，$`M_B=2+\alpha`$。函数

```math
(2+\alpha)I(\theta)+2Q(\theta)-2
```

在 $`\theta=0`$ 时为零，导数为 $`\alpha w(\theta)\theta/(2-\theta)`$，故在 $`\theta\gt 0`$ 时严格为正。若 $`x\gt 0`$，加上 $`xQ(\theta)`$ 后在 $`\theta=0`$ 也严格为正，所以 $`d_B(2+x)\gt 0`$。再将 $`\theta=0`$ 代入 $`d_B(2+x)`$ 的分式，得到 $`\phi(x)\le\rho x`$。因此 $`0\lt u_j\le u_0\rho^j`$。第 7 节的简化递推在每一步给出 $`k_j(B)=2+u_j`$，所有符号检验值均严格为负。

下面同时估计两个角度优化问题。对 $`\varepsilon,x\ge0`$，令

```math
F_{\varepsilon,x}(\theta)
=(2+\alpha-\varepsilon)I(\theta)+(2+x)Q(\theta)-2.
```

在 $`\theta=0`$ 处，$`F_{\varepsilon,x}`$ 的导数除以 $`w`$ 后等于 $`-\varepsilon-(1+\alpha/2)x`$。这个商随 $`\theta`$ 增长的斜率为 $`(2+x)\alpha/(2-\theta)^2\ge\alpha/2`$。对于分式 $`F_{\varepsilon,x}/(2-I)`$，使用第 7 节的函数 $`E_{B-\varepsilon,2+x}`$。它在零点的值为 $`(1+\alpha)x+2\varepsilon`$，且因 $`2-I\ge1`$，其导数至多为 $`-\alpha/2`$。因此当 $`x+\varepsilon\downarrow0`$ 时，两个极小角度都是 $`O_\alpha(x+\varepsilon)`$。由归一化导数或 $`E`$ 的单调性，从零点到相应极小角度之间的导数绝对值也是 $`O_\alpha(x+\varepsilon)`$。从 $`\theta=0`$ 起积分即得

**(8.3)**

```math
\min_\theta F_{\varepsilon,x}(\theta)
=x+O_\alpha((x+\varepsilon)^2),\qquad
d_{B-\varepsilon}(2+x)
=x/2+O_\alpha((x+\varepsilon)^2).
```

特别地，$`\phi(x)=\rho x+O_\alpha(x^2)`$。式 (8.1) 中每个乘积因子都在 $`(0,1]`$ 内，与 1 的差为 $`O_\alpha(u_j)`$。由于 $`\sum_j u_j\lt \infty`$，乘积收敛到正值。首 $`m`$ 个因子的乘积再乘 $`u_0`$ 恰为 $`u_m/\rho^m`$。被省略的因子与 1 的差之和为 $`O_{\alpha,\beta}(\rho^m)`$，所以

**(8.4)**

```math
u_m=\mathcal L_{\alpha,\beta}\rho^m
\bigl[1+O_{\alpha,\beta}(\rho^m)\bigr].
```

### 8.2. 比较有限标签数的根与 $`B`$

递推初值 $`k_0(R)`$ 在 $`B`$ 附近局部 Lipschitz。尾段对实际使用的覆盖量具有齐次性，单位输入的最大有效值可写为

```math
p_0(R)=
\max\left\{0,\ \sup_{W\ge1/\alpha}
\bigl[rW-R\mathcal T_\alpha(W,1,0)\bigr]\right\}.
```

尾段成本满足 $`\mathcal T_\alpha(W,1,0)\ge c_\alpha(W-1)`$。由于 $`r-Bc_\alpha\lt 0`$，当 $`R`$ 足够接近 $`B`$ 时，上确界可在同一个有界 $`W`$ 区间上取。在这个区间上，目标关于 $`R`$ 仿射，斜率一致有界。取最大值后仍有 Lipschitz 性。

令 $`m=N-2`$、$`\varepsilon=B-R_N\gt 0`$，并对 $`j\le m`$ 记 $`x_j=k_j(R_N)-2`$。在根处，形式递推的价格 $`p_j(R_N)`$ 随 $`j`$ 不减，末次符号检验值为零，故此前每次的检验值都非正。于是 $`x_j\ge0`$，可以使用简化更新

```math
x_{j+1}=-\varepsilon+q\,d_{B-\varepsilon}(2+x_j).
```

尾段价格随 $`R`$ 不增，所以 $`x_0\le u_0`$。由定义，$`d_R(k)`$ 对 $`R`$ 和 $`k`$ 均单调不减。逐步比较得到 $`x_j\le u_j`$。将 $`\theta=0`$ 代入 $`d_{B-\varepsilon}(2+x_j)`$，分式的值为 $`x_j/2`$。因此当 $`m\ge1`$ 时，$`0\le x_m\le-\varepsilon+\rho u_{m-1}`$，从而 $`\varepsilon\le u_0\rho^m`$。在根处有 $`\min_\theta F_{\varepsilon,x_m}(\theta)=0`$。由式 (8.3) 并在 $`x_m\to0`$ 时吸收 $`O(x_m^2)`$ 项，可得 $`x_m=O_{\alpha,\beta}(\varepsilon^2)`$。

令 $`v_j=(u_j-x_j)/\varepsilon`$。递推初值的局部 Lipschitz 性给出随 $`N\to\infty`$ 一致有界的 $`v_0`$。比较 $`d_B(2+u_j)`$ 与 $`d_{B-\varepsilon}(2+x_j)`$ 时，分别在第一个目标和第二个目标的极小点代入两个目标，便得到极小值之差的下界和上界。在任一共同角度，两个目标之差除以 $`\varepsilon`$ 为

**(8.5)**

```math
\frac{I(\theta)}{2-I(\theta)}
+v_j\frac{Q(\theta)}{2-I(\theta)}.
```

其中 $`0\le I/(2-I)\le1`$，$`0\le Q/(2-I)\le1/2`$。后一上界是因为 $`2Q+I`$ 在零点取值 2，且导数为 $`-w(1+2\eta)\lt 0`$。由递推和式 (8.5) 得 $`0\le v_{j+1}\le1+q+\rho v_j`$，故 $`v_j`$ 的界可以与 $`j\le m`$ 及充分大的 $`N`$ 无关。根据前面的角度估计，式 (8.5) 中所用的两个极小角度均为 $`O_\alpha(u_j+\varepsilon)`$。两个系数函数的导数有界，在零点分别取值 0 和 $`1/2`$，所以

```math
v_{j+1}=1+\rho v_j+O_{\alpha,\beta}(u_j+\varepsilon),
```

误差对 $`j\lt m`$ 一致。逐步迭代并用 $`u_j\le u_0\rho^j`$，得到

```math
v_m=\frac{1}{1-\rho}
+O_{\alpha,\beta}\!\left(
\rho^m+\sum_{j\lt m}\rho^{m-1-j}(\rho^j+\varepsilon)\right)
=\frac{1}{1-\rho}+O_{\alpha,\beta}((m+1)\rho^m).
```

又有 $`u_m/\varepsilon=v_m+x_m/\varepsilon`$，其中 $`x_m/\varepsilon=O_{\alpha,\beta}(\varepsilon)`$。结合式 (8.4) 即得

```math
B-R_N=(1-\rho)\mathcal L_{\alpha,\beta}\rho^{N-2}
\bigl[1+O_{\alpha,\beta}(N\rho^N)\bigr].
```

再代入 $`\Gamma_N-r/B=r(B-R_N)/(BR_N)`$，得到式 (8.2)。本节估计均在固定曲率对下成立。

## 9. 曲率边界

当 $`\beta\lt 1`$ 时，第 4 节使用的一般交换给出

```math
r h(O)\le [2+(\alpha-\beta)_+]h(S),\qquad t_+=\max(t,0).
```

维护一个包含当前贪心前缀的可行混合分配。插入贪心动作时，先删除同元素冲突，在所选标签仍满时再删一项以腾出容量。若贪心动作已在混合分配中，就将它保留。设 $`X,Y`$ 分别为各比较动作在删除或被保留时、于当时贪心前缀所记的 $`f,g`$ 边际之和。各动作当时单独可行，因此 $`X+Y\le2h(S)`$。单点界给出 $`qf(O)\le X`$ 和 $`rg(O)\le Y`$。沿混合分配求和还得到 $`f(O)\le X+\alpha F_{\rm ins}`$，其中 $`F_{\rm ins}`$ 汇总实际插入步的贪心 $`f`$ 边际。每次删除的损失至多是记账的边际，每次插入的增益至少是该步贪心 $`f`$ 边际的 $`q`$ 倍，保留动作的贪心边际已经计入 $`X`$。若 $`r\le q`$，直接用 $`rf(O)\le X`$。若 $`r\gt q`$，把关于 $`f`$ 的两个界分别按权 $`\beta/\alpha`$ 与 $`(\alpha-\beta)/\alpha`$ 相加，得 $`rf(O)\le X+(\alpha-\beta)F_{\rm ins}`$。再用 $`F_{\rm ins}\le h(S)`$ 即得上式。

下列两标签构造都可嵌入任意 $`N\ge2`$。让额外标签有正容量，将分配投影到前两个标签后计算两个分量，额外标签动作的边际均为零。这样全域实际曲率不变。当 $`\beta\lt 1`$ 时，令 $`v_a`$ 为非负互补权，使用

```math
g_v(X)=\frac{\sum_{a\in X}v_a-\beta\max_{a\in X}v_a}{r},\qquad
\max\varnothing=0.
```

权为 $`v`$ 的动作边际介于 $`v`$ 与 $`v/r`$ 之间，并随背景最大权不减。下面的实例中，两个相容的单位权动作给出实际曲率 $`\beta`$ 的见证。未指定的资源和权均为零。

**$`0\le\alpha\le\beta\lt 1`$。** 取 $`n\ge2`$ 对元素 $`(u_i,v_i)`$，前两个标签的容量为 $`(n,n)`$。令 $`(u_i,2),(v_i,1)`$ 的互补权为一，在 $`g`$ 中给 $`(u_i,1)`$ 另加模收益 $`1+\varepsilon`$。当前两个标签共分配 $`t`$ 个元素时，取 $`f(0)=0`$，$`t\ge1`$ 时取 $`f(t)=\eta[1+q(t-1)]`$，其中 $`\eta,\varepsilon\gt 0`$。该单调凹计数函数的实际曲率为 $`\alpha`$。贪心先选择所有 $`(u_i,1)`$，再选择所有 $`(v_i,2)`$，后者的剩余 $`f`$ 边际为正。贪心取得 $`f(2n)+n(1+\varepsilon)`$，全选 $`2n`$ 个单位权动作给出可行比较值 $`f(2n)+(2n-\beta)/r`$。令 $`n\to\infty`$ 且 $`\eta,\varepsilon\to0`$，得精确比 $`r/2`$。

**$`\alpha=1,\ \beta\lt 1`$。** 取 $`n\ge2`$ 组三元素 $`(u_i,v_i,w_i)`$，容量为 $`(n,2n)`$。动作 $`(u_i,1)`$ 覆盖一块单位资源及权为 $`\varepsilon\gt 0`$ 的私有资源。$`(v_i,2)`$ 只覆盖同一块单位资源，故它的边际可降到零。给 $`(u_i,2)`$ 和 $`(w_i,1)`$ 单位互补权。贪心先选全部 $`(u_i,1)`$，此后可行边际均为零。对每个 $`i`$ 选择 $`(u_i,2),(v_i,2),(w_i,1)`$ 的分配取得 $`n+(2n-\beta)/r`$。贪心值为 $`n(1+\varepsilon)`$，极限比为 $`r/(3-\beta)`$。

**$`\beta=1`$。** 取两个元素 $`u,v`$ 以及动作 $`a=(u,1)`$、$`b=(u,2)`$、$`c=(v,1)`$。令 $`g(X)=\varepsilon\mathbf1_{a\in X}+\mathbf1_{\{b,c\}\subseteq X}`$，其中 $`\varepsilon\gt 0`$。动作 $`b`$ 的边际在空背景上为零，在含 $`c`$ 的背景上为一。对投影后的元素数 $`0,1,2`$，给 $`f`$ 依次赋值 $`0,\varepsilon,(2-\alpha)\varepsilon`$，实际曲率为 $`\alpha`$。贪心唯一首选 $`a`$，同元素冲突随即阻断 $`b`$，故贪心总值至多为 $`(3-\alpha)\varepsilon`$。分配 $`\{b,c\}`$ 在**任意**正整数容量向量下均可行，收益至少为一。令 $`\varepsilon`$ 趋于零，得到 $`\Gamma_N=0`$；此结论对预先指定的正整数容量向量也成立。
