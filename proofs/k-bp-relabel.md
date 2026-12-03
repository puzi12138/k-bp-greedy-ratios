# A finite-capacity certificate for greedy label choices

**English** · [简体中文](k-bp-relabel.zh-CN.md)

In a total-capacity K-BP instance, fixing a label early can lose value when other elements are added. This note bounds that loss using the objective and the observed greedy choices. It uses the assumptions of the [tight greedy bound](k-bp-greedy.md). Let $K=\min(C,|V|)\ge1$ be the effective capacity and let $S_0,\dots,S_K$ be the greedy prefixes, filling any remaining feasible positions even when their gain is zero. Write $s_j=(e_j,\ell_j)$ for the chosen actions, $a_j=h(S_j)-h(S_{j-1})$ and $H=h(S_K)$. Write $\kappa_f=\alpha$ and $\kappa_g=\beta$ for the component curvatures in the main note. Put $q=1-\kappa_f$, $r=1-\kappa_g>0$ and $b=(r-q)_+$.

Two assignments are compatible if they agree on all elements both assign. Let $\mathcal X_j$ consist of backgrounds of size at most $K-1$ that leave $e_j$ unassigned and are compatible with $S_{j-1}$. A background may omit previously selected elements. Define

```math
d_j=\max_{x\in\mathcal X_j,\,i\in[k]}
  \left(\Delta_{e_j,i}h(x)-\Delta_{e_j,\ell_j}h(x)\right),
\qquad E=\sum_{j=1}^{K-1}d_j,\qquad
\rho_K=\frac rK\sum_{t=0}^{K-1}(1-b/K)^t.
```

**Claim.** If $\mathrm{OPT}$ is the maximum feasible value, then $H\ge\rho_K(\mathrm{OPT}-E)$. In particular $H/\rho_K+E$ is an upper bound on the optimum. The loss is nonnegative because $i=\ell_j$ is available in the maximum. Any certified upper bounds on the $d_j$ can replace their exact values. For a general oracle, finding the exact maximum may require enumerating many backgrounds.

### Relabel an optimum along the observed prefix

Fix an optimal assignment $O$ and a prefix length $t<K$. In the order $j=1,\ldots,t$, change the label on $e_j$ to $\ell_j$ whenever $O$ assigns that element. At each change, removing this element leaves a background in $\mathcal X_j$. Thus the resulting $R_t$ has the same support as $O$, is compatible with $S_t$, and has value at least $\mathrm{OPT}-E$.

Let $`M=\{j\le t:e_j\in\mathop{\mathrm{supp}}\nolimits(O)\}`$, $`B=[t]\setminus M`$ and $`D=R_t\setminus S_t`$, treating assignments as sets of labeled actions. Write $`F_j`$ and $`G_j`$ for the $`f`$ and $`g`$ contributions to $`a_j`$. Set

$$
X=\sum_{j\in M}F_j+\sum_{o\in D}\Delta_o f(S_t),\qquad
Y=\sum_{j\in M}G_j+\sum_{o\in D}\Delta_o g(S_t).
$$

Adding the $B$ actions to $R_t$ in greedy order gives an $f$ gain of at least $q\sum_{j\in B}F_j$ by the lower marginal bound. Adding $D$ to $S_t$ gives an $f$ gain of at most $\sum_{o\in D}\Delta_o f(S_t)$ by diminishing returns. Both operations reach the same compatible union. It can exceed capacity because the objective is defined on all valid label assignments. Consequently $f(R_t)\le X+\kappa_f\sum_{j\in B}F_j$. Comparing each action of $R_t$ to its singleton value also gives $q f(R_t)\le X$ and $r g(R_t)\le Y$.

If $r\le q$, simply use $rf(R_t)\le X$. If $r>q$, take the weighted average of the first two bounds on $f(R_t)$, with weights $(r-q)/\kappa_f$ and $(1-r)/\kappa_f$, respectively. In either case

$$
r h(R_t)\le X+Y+b\sum_{j\in B}F_j.
$$

Each $o\in D$ is individually feasible at $S_t$ since $t<K$, so its $h$ marginal is at most $a_{t+1}$. Also $|D|\le K-|M|$ and $0\le F_j\le a_j$. Therefore at every $0\le t<K$,

$$
r(\mathrm{OPT}-E)\le
\sum_{j\in M}a_j+b\sum_{j\in B}a_j+(K-|M|)a_{t+1}.
$$

The overlap sets $M$ for successive prefixes are the restrictions of one fixed index set, because the support of $O$ is fixed. The cardinality prefix lemma of Bai and Bilmes applies to these numerical inequalities with their parameters $(\alpha,\beta)$ set to $(b,0)$ and left side $r(\mathrm{OPT}-E)$. For a positive left side it gives $H\ge\rho_K(\mathrm{OPT}-E)$, with the geometric-sum form covering $b=0$ by continuity. For a nonpositive left side the conclusion follows from $H\ge0$. [Bai and Bilmes, supplementary Lemma D.2](https://proceedings.mlr.press/v80/bai18a/bai18a-supp.pdf#page=2)

### Checking the loss

For $s=(e_j,\ell_j)$, let $f_s,g_s$ denote its singleton values. The following sufficient condition for $d_j=0$ only needs singletons:

$$
q f_s+g_s\ \ge\ f_{(e_j,i)}+g_{(e_j,i)}/r
\qquad\text{for every }i\ne\ell_j.
$$

The left side bounds the chosen marginal from below and the right side bounds each alternative from above. Label-independent objectives also give $d_j=0$ directly. In the two-element example of the main note, $d_1=9$. Assigning $v$ already makes switching $u$ to the greedy label cost nine units. The checker enumerates this example and also compares direct background enumeration with an independent calculation for objectives that depend on label counts and additive bonuses. [Exact certificate checks](../code/verify_kbp_relabel.py)
