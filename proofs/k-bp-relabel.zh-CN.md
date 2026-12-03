# 总容量下，怎样检验贪心算法选定的标签？

[English](k-bp-relabel.md) · **简体中文**

在总容量约束下，某个标签在选择它时最有利，加入其他元素后却可能输给同一元素的另一个标签。下面利用已观察到的贪心选择及目标函数来估计这份损失。沿用[K-BP 紧界定理](k-bp-greedy.zh-CN.md)的假设。记有效容量 $`K=\min(C,|V|)\ge1`$，贪心前缀为 $`S_0,\ldots,S_K`$，即使余下的可行边际为零也补足容量。记 $`s_j=(e_j,\ell_j)`$ 为第 $`j`$ 次选择，$`a_j=h(S_j)-h(S_{j-1})`$，$`H=h(S_K)`$。用 $`\kappa_f=\alpha`$、$`\kappa_g=\beta`$ 表示主文中两分量的曲率。取 $`q=1-\kappa_f`$、$`r=1-\kappa_g\gt 0`$ 及 $`b=(r-q)_+`$。

若两个分配在共同选中的元素上标签相同，就称它们相容。令 $\mathcal X_j$ 包含所有大小至多 $K-1$、未分配 $e_j$、且与 $S_{j-1}$ 相容的背景。背景中可以缺少此前的贪心元素。定义

```math
d_j=\max_{x\in\mathcal X_j,\,i\in[k]}
  \left(\Delta_{e_j,i}h(x)-\Delta_{e_j,\ell_j}h(x)\right),
\qquad E=\sum_{j=1}^{K-1}d_j,\qquad
\rho_K=\frac rK\sum_{t=0}^{K-1}(1-b/K)^t.
```

**命题。** 设 $\mathrm{OPT}$ 是可行最优值，则 $H\ge\rho_K(\mathrm{OPT}-E)$。因而 $H/\rho_K+E$ 是最优值的上界。由于可取 $i=\ell_j$，每个 $d_j$ 都非负。也可以用已证明的上界替代 $d_j$ 的精确值。对于一般的黑箱目标，精确计算最大损失可能需要枚举许多背景。

### 按贪心前缀给最优解改标

固定一个最优分配 $O$ 和一个前缀长度 $t<K$。按 $j=1,\ldots,t$ 的次序，只要 $O$ 选过 $e_j$，就将它的标签改为 $\ell_j$。每次改标时暂时移去这个元素，所得背景属于 $\mathcal X_j$。最终得到的 $R_t$ 与 $O$ 的支持集相同，与 $S_t$ 相容，且目标值至少为 $\mathrm{OPT}-E$。

记 $`M=\{j\le t:e_j\in\mathop{\mathrm{supp}}\nolimits(O)\}`$、$`B=[t]\setminus M`$ 和 $`D=R_t\setminus S_t`$，其中把分配视作带标签动作的集合。令 $`F_j,G_j`$ 分别是 $`a_j`$ 中来自 $`f,g`$ 的边际收益，取

$$
X=\sum_{j\in M}F_j+\sum_{o\in D}\Delta_o f(S_t),\qquad
Y=\sum_{j\in M}G_j+\sum_{o\in D}\Delta_o g(S_t).
$$

按贪心次序把 $`B`$ 中的动作加到 $`R_t`$ 上，由边际下界，$`f`$ 至少增加 $`q\sum_{j\in B}F_j`$。另一方面，从 $`S_t`$ 加入 $`D`$，由边际递减，$`f`$ 至多增加 $`\sum_{o\in D}\Delta_o f(S_t)`$。两种加法终点相同。并集可以超过容量，因为目标定义在所有合法标签分配上。于是 $`f(R_t)\le X+\kappa_f\sum_{j\in B}F_j`$。再将 $`R_t`$ 的每个动作与它的单点收益比较，得到 $`qf(R_t)\le X`$ 和 $`rg(R_t)\le Y`$。

若 $r\le q$，直接用 $rf(R_t)\le X$。若 $r>q$，则对前两个关于 $f(R_t)$ 的不等式分别乘以 $(r-q)/\kappa_f$ 和 $(1-r)/\kappa_f$ 后相加。两种情形均给出

$$
rh(R_t)\le X+Y+b\sum_{j\in B}F_j.
$$

因为 $t<K$，在 $S_t$ 上单独加入任意 $o\in D$ 都可行，其 $h$ 边际至多为 $a_{t+1}$。又有 $|D|\le K-|M|$ 且 $0\le F_j\le a_j$。故每个 $0\le t<K$ 都满足

$$
r(\mathrm{OPT}-E)\le
\sum_{j\in M}a_j+b\sum_{j\in B}a_j+(K-|M|)a_{t+1}.
$$

由于 $O$ 的支持集固定，每个前缀对应的 $M$ 都是同一个步号集在当前前缀的截取。对这组数值不等式应用 Bai 与 Bilmes 的基数约束前缀引理，在其记号中取 $(\alpha,\beta)=(b,0)$，左端取 $r(\mathrm{OPT}-E)$。若左端为正，引理给出 $H\ge\rho_K(\mathrm{OPT}-E)$，其中等比和形式通过连续性也覆盖 $b=0$。若左端非正，结论由 $H\ge0$ 直接成立。[Bai 与 Bilmes，补充材料引理 D.2](https://proceedings.mlr.press/v80/bai18a/bai18a-supp.pdf#page=2)

### 怎样检查改标损失

对 $s=(e_j,\ell_j)$，记 $f_s,g_s$ 为相应单点值。以下是只用单点值即可检查的 $d_j=0$ 充分条件：

$$
q f_s+g_s\ \ge\ f_{(e_j,i)}+g_{(e_j,i)}/r
\qquad\text{对所有 }i\ne\ell_j.
$$

左侧是所选动作边际的下界，右侧是每个替代动作边际的上界。若目标值与同一元素的标签无关，也直接有 $`d_j=0`$。在主文的两元素例子中，$`d_1=9`$：若已经分配了 $`v`$，把 $`u`$ 改为贪心选定的标签就会损失九个单位。复核程序枚举了这个例子，还在由标签计数和加性奖励决定的目标上，比较了直接背景枚举与独立计算。[精确复核程序](../code/verify_kbp_relabel.py)
