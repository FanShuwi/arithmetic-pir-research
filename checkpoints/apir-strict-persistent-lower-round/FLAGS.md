# 用嵌套子空间同时计各阶的损失

本节严格加强 [LAYERS 式 (5)](LAYERS.md) 用通用局部维数所得的总通信下界。在接近最优的宽度，原先分给 $k$ 个阶的预算带来每台约 $k\log k$ 的对数损失。这里改为逐层赋权，在一条边上的比值连乘消去。与[旧不等式的数值上限](ENVELOPE.md)相比，两台合计多得 $(2-o(1))\log N$。主阶仍是 $\log^2 N/\log\log N$。

## 1　结果

沿用 [LAYERS §2](LAYERS.md) 的有限带权图、单位差、名字数 $m_s$ 和每台本地秩上界 $B_{s,j}$，含 $B_{s,0}=1$。所有对数取二为底。两台各顶点各目标的边权至多 $p_v/N$，每侧 $\sum_v p_v\le1$，总边权至少 $\rho$。$\Phi_j(x)$ 为 $j$ 个不同坐标乘积的向量，$\Phi_0=1$。对每个阶 $0\le j\le k$，任选一侧 $s_j$，记对侧为 $\bar s_j$。令
$$
 R_j>0,\quad j R_j<1\quad(0\le j<k),\qquad T_j>j\quad(1\le j\le k),
$$
$$
 \delta=\rho-\frac1N\left(
   \sum_{j=0}^{k-1}\frac{B_{s_j,j}}{R_j}
         +\sum_{j=1}^k T_j B_{\bar s_j,j}\right).
$$
**定理。** 任意域、$1\le k\le N$、$\delta>0$ 时，
$$
 \boxed{\displaystyle
  m_{s_k}B_{s_k,k}\ \ge\
  \frac{(\delta N)^k}{k!\prod_{j<k} B_{s_j,j}}
             \prod_{j<k}(1-jR_j)\prod_{j=1}^k(1-j/T_j).}           \tag{1}
$$
末阶可单独指定要压哪台的名字数。先前各阶可以另选较窄的一台。尤其和 [LAYERS 式 (7)](LAYERS.md) 比较，分母里少了一个 $k$ 次幂量级的因子。取参仍须检查 $\delta$。

**总通信。** 记 $L=\log N,\ell=\log L$，$\alpha=\log(\mathrm e/(2\ln 2))$，用 $L=r(\log r+\alpha)$ 确定 $r\ge1$。采用 [ENVELOPE 式 (1)](ENVELOPE.md) 的 $T_s(N,\rho)$，其中 $s=+1$ 用一般域秩界，$s=-1$ 要求见证在 $\mathbb F_2$ 上。名字各至多 $2^{u_L},2^{u_R}$ 个，答案宽度 $d_L,d_R$，$C=u_L+u_R+d_L+d_R$。$\rho$ 为正常数时有
$$
 \begin{aligned}
 C&\ge T_s(N,\rho)+2r\log r-O_\rho(\ell)\\
  &= rL+\tfrac12r^2\log\mathrm e-2L+
   \left(2\alpha+\log(4\pi\ln 2)-2s/3+2\log\rho\right)r-O_\rho(\ell).
 \end{aligned}                                                      \tag{2}
$$
第二行表示同一下界的展开。主模型在二元域取 $s=-1$。即使上传不对称、回答不等宽，也使用**两台合计**的 $C$。参数及模型转移见第 6 节。证明的核心是接下来两个关于子空间的引理。

## 2　向量的权重

有限维空间 $E$ 上的权重 $a$ 在零向量取 $+\infty$，在非零向量取有限非负值。要求所有
$$
                     W_a(t)=\{x:a(x)\ge t\},\qquad t>0
$$
均是子空间。这样 $a(\lambda x)=a(x)$ 对非零标量成立，$a(x-y)\ge\min(a(x),a(y))$。嵌套子空间只有有限个不同维数。定义
$$
                     \|a\|=\int_0^\infty\dim W_a(t)\,dt.
$$
这是有限阶梯函数积分。给一个子空间中的非零向量赋 1，其他非零向量赋 0，得到的量就是它的维数。

我们几次用到一个简单事实。固定子空间 $V$，函数 $A\mapsto\dim(A\cap V)$ 超模，即
$$
 f(A)+f(B)\le f(A+B)+f(A\cap B).
$$
这是因为 $(A\cap V)+(B\cap V)\subseteq(A+B)\cap V$。非负加权和减去任意倍的 $\dim A$ 仍超模。对有限个固定 $V$，这样的函数只取有限个值，有最大化它的子空间，全部最大化者之和是唯一按包含最大的最大化者。这些断言在无限域上也成立。另有
$$
 \dim(B\cap V)-\dim(A\cap V)
    =\dim\operatorname{im}(B\cap V\to B/A),\quad A\subseteq B,     \tag{3}
$$
故该差随 $V$ 的扩大而不减。

记 $E_j$ 为以 $j$ 元子集为坐标的空间，$H_{j,i}$ 为只支撑在含 $i$ 的坐标上的子空间。在 $E_j$ 的任何子空间 $A$ 上有
$$
                     \sum_i\dim(A\cap H_{j,i})\le j\dim A.          \tag{4}
$$
证法为在 $A$ 上选信息坐标，再数每个坐标被覆盖的次数。

## 3　同一阶换侧

**引理 A。** 给定 $E_j$ 上的权重 $a$ 和 $T>j$，存在权重 $\hat a\ge a$，使
$$
                 \|\hat a\|\le\|a\|/(1-j/T).                       \tag{5}
$$
对每个子空间 $U\le E_j$，至多有 $T\dim U$ 个标签 $i$ 满足如下条件。存在 $y\in U$ 和 $x\in E_j$，$x-y\in H_{j,i}$，但 $a(x)>\hat a(y)$。

**证明。** 对每个 $W=W_a(t)$，在包含 $W$ 的子空间中取按包含最大的最大化者 $C(W)$，目标函数为
$$
             f(A)=\sum_i\dim(A\cap H_{j,i})-T\dim A .
$$
由超模性，$W\subset W'$ 推出 $C(W)\subseteq C(W')$。确实，两个最优解的交与和分别可用于较小和较大的约束，超模性迫使两者也最优。由 $f(C(W))\ge f(W)\ge-T\dim W$ 及 (4)，有 $\dim C(W)\le\dim W/(1-j/T)$，特别 $C(0)=0$。用 $C(W_a(t))$ 作新权重 $\hat a$ 的各层，得 (5)。

固定 $U$。分批加入从零到全空间的这条链，必要时在最后补上全空间，对应权重 0。一次从 $A$ 增至 $B$。对见证 $y$ 在这一步首次进入而 $a(x)>\hat a(y)$ 的标签，有 $x\in A$，$y\in U\cap B$ 且 $y\notin A$。于是 $x-y$ 见证
$$
 \dim((A+(U\cap B))\cap H_{j,i})-\dim(A\cap H_{j,i})\ge1 .
$$
由 $A$ 对其原约束最优，所有这些增量之和至多为 $T(\dim(U\cap B)-\dim(U\cap A))$。逐层相加得证。对最后补入的一步同样用前一个 $A$ 的最优性。如果前一个 $A=0$，也因 $T>j$ 而最优。这里一次控制了**所有阈值**，没有按阈值数作并集界。

## 4　从高一阶向下分配权重

令 $D_i:E_j\to E_{j+1}$ 把不含 $i$ 的坐标送到添入 $i$ 的新坐标，其他坐标送到零。它的核为 $H_{j,i}$，像为 $H_{j+1,i}$。同边相差 $e_i$ 的两向量 $x,y$ 满足
$$
       D_i\Phi_j(x)=D_i\Phi_j(y)=\Phi_{j+1}(x)-\Phi_{j+1}(y).       \tag{6}
$$
最后的差按左减右排列。

**引理 B。** 给定 $E_{j+1}$ 上的权重 $a$ 和 $R>0,\ jR<1$，存在 $E_j$ 上的权重 $b$ 满足
$$
                   \|b\|\le\frac{j+1}{1-jR}\|a\|.                 \tag{7}
$$
定义 $q_i(x)=a(D_i x)$。对 $x\ne0$ 令
$$
               r_i(x)=\min(R,q_i(x)/b(x)).
$$
当 $b(x)=0$ 时，$q_i(x)>0$ 取 $R$，两者都为零取 0。另约定 $r_i(0)=0$。对任意 $U\le E_j$ 有
$$
                     \sum_i\max_{x\in U} r_i(x)\le\dim U.          \tag{8}
$$
这里 $q_i$ 在整个核上都是无穷。截断 $R$ 使核产生的损失可控。

**构造。** 记 $V_i(u)=D_i^{-1}W_a(u)$。对 $t>0$ 和 $A\le E_j$ 令
$$
 F_t(A)=\sum_i\int_0^{Rt}\dim(A\cap V_i(u))\,du-t\dim A,\quad
 f(t)=\max_A F_t(A).
$$
设 $W_t$ 为最大的最大化者。$F_t$ 超模。若 $0<s<t$，对 $A\subseteq B$，由 (3)，
$$
 [F_s(B)-F_s(A)]/s\ \ge\ [F_t(B)-F_t(A)]/t .
$$
这是把积分变量改为 $u/s$ 或 $u/t$ 后用 $V_i$ 递减。故 $W_t\subseteq W_s$。具体地，将 $F_s(W_s+W_t)-F_s(W_s)$ 用超模性下界为 $F_s(W_t)-F_s(W_t\cap W_s)$，后者由上述比值和 $W_t$ 的最优性非负。由最大性得包含。

$F_t(A)$ 随 $t$ 连续、分段线性，只涉及有限组维数，故 $f$ 也如此。链在断点处取左极限，因左极限也是该点的最大化者，且 $W_t$ 按包含最大。对每个 $A$，
$$
 \sum_i\dim(A\cap V_i(u))
 \le j\dim A+(j+1)\dim W_a(u).                                    \tag{9}
$$
确实，各项的核按 (4) 计，像在 $H_{j+1,i}\cap W_a(u)$ 内。于是
$F_t(A)\le-(1-jR)t\dim A+(j+1)\|a\|$，故 $t$ 充分大时 $W_t=0$。现在可定义 $W_b(t)=W_t$。

**证明 (7)。** $f(0)=0$ 且 $f$ 最终为零。在有限多个分段端点外直接求斜率，
$$
          f'(t)=R\sum_i\dim(W_t\cap V_i(Rt))-\dim W_t .
$$
积分并用 (9)，得到
$$
 \|b\|\le jR\|b\|+(j+1)\|a\|.
$$
若把 $V_i(u)$ 的核在所有层不加截断地计入，这一步的积分一般发散。

**证明 (8)。** 对链中的正权重 $\lambda$，令 $A=\{b>\lambda\}$，$B=\{b\ge\lambda\}$。两者在 $t=\lambda$ 均为最大化者，前者由右极限得到。比较 $A$ 与 $A+(U\cap B)$，有
$$
 \sum_i\int_0^{R\lambda}
    \big[\dim((A+(U\cap B))\cap V_i(u))-\dim(A\cap V_i(u))\big]\,du
   \le\lambda\big(\dim(U\cap B)-\dim(U\cap A)\big).
$$
若 $x\in U$ 的权重正好是 $\lambda$，则对 $0<u\le\min(R\lambda,q_i(x))$，该标签的维数差至少为 1。故左边除以 $\lambda$ 至少为这一层上各标签的最大比值之和，空层最大值取零。

在零权重层，取 $A=\{b>0\},B=E_j$，用充分小的正 $t$ 重复比较。此时 $A=W_t$，且 $0<u\le Rt$ 时 $V_i(u)=\{q_i>0\}$。除以 $t$ 后恰好对每个有 $b(x)=0,q_i(x)>0$ 的标签至少计 $R$。最后对各层相加，右侧维数差望远镜相消。左侧各层最大值之和支配整体最大值，故得 (8)。

## 5　把比值沿同一条边相乘

在第 $k$ 阶，取 $a_k$ 为侧 $s_k$ 所有 $\Phi_k$ 张成空间的权重 1，其外为零。$\|a_k\|\le m_{s_k} B_{s_k,k}$。从 $l=k$ 依次向下，在第 $l$ 阶先用引理 A 和 $T_l$ 得 $\hat a_l$，再用引理 B 和 $R_{l-1}$ 得 $a_{l-1}$。记 $r_{j,i}$ 为第 $j$ 次从 $j+1$ 向下时的截断比值。则
$$
 \|a_0\|\le
 \frac{k!\,m_{s_k} B_{s_k,k}}{\prod_{j<k}(1-jR_j)\prod_{l=1}^k(1-l/T_l)}.              \tag{10}
$$

每条标签为 $i$ 的边，记 $x_j$ 为该边在 $s_j$ 侧的贡献，$y_j$ 为另一侧的贡献。按引理 A，在第 $l$ 阶删去
$$
          a_l(\Phi_l(x_l))>\hat a_l(\Phi_l(y_l))
$$
的边。对侧每个顶点都可取关联向量 $\Phi_l$ 的线性包为 $U$，至多涉及 $T_lB_{\bar s_l,l}$ 个标签，故所删边重至多为这个数除以 $N$。剩下的边由 (6) 及 $\hat a_l\ge a_l$ 有
$$
     \hat a_l(D_i\Phi_{l-1}(x_{l-1}))\ \ge\ a_l(\Phi_l(x_l)).       \tag{11}
$$
两边的符号约定不影响权重。

按引理 B，在全图上就有
$$
            \sum_e \mathrm{wt}(e)\,r_{j,i(e)}(\Phi_j(x_j))
                     \le B_{s_j,j}/N,                              \tag{12}
$$
因为在每个该侧顶点上对每个标签取最大比值，再用容量。删去任一该比值达到截断值 $R_j$ 的边。由 (12) 及前面的损失，剩余总权重至少 $\delta$。

在一条剩余边上，$a_0(\Phi_0)$ 有限。若 $a_j(\Phi_j(x_j))$ 有限，则 $\Phi_j(x_j)\ne0$，比值未被截断，故由 (11)
$$
 a_{j+1}(\Phi_{j+1}(x_{j+1}))
          \le r_{j,i}(\Phi_j(x_j))\,a_j(\Phi_j(x_j))<\infty .
$$
分母为零时两侧都为零，约定仍正确。这一归纳同时处理了某一高阶平方自由向量可能等于零的情形。末阶权重至少 1，故整条边的各项都严格正，且
$$
                   1\le \|a_0\|\prod_{j<k} r_{j,i}(\Phi_j(x_j)).
$$
这里 $E_0$ 维数为 1。对剩余边按权重归一，取对数期望，用对数凹性和 (12) 得
$$
                   1\le\|a_0\|\prod_{j<k}\frac{B_{s_j,j}}{\delta N}.
$$
代入 (10) 证明 (1)。关键是每个阶的平均比值都对同一次保留边分布成立，没有假设各阶统计独立。

## 6　优化与旧数值上限比较

用 [ENVELOPE](ENVELOPE.md) 的 $B_j(d),F_d(k),d_0,k_0$。只须考虑 $C\le T_s+2r\log r$ 的序列。因为 $r\log r=o(r^2)$，旧证明 §2 已给
$$
             D=\max(d_L,d_R),\quad d=\min(d_L,d_R),\qquad
                         D,d\sim d_0\sim r^2/(2\ln2).
$$
取 $k$ 为使原来的 $F_D(k)$ 取最大值的整数。由原证明 §3，
$$
 k\sim r,\qquad B_k(D)\le\rho N/k^2,\qquad
                  \sum_{j<k} B_j(D)=O(B_k(D)/k).
$$
在 (1) 分别以两台作为 $s_k$，其余各阶选较窄侧。取 $T_k=2k$，先前各阶 $T_j=k^2$，$R_j=k^{-2}$。则 $\delta\ge\rho(1-O(1/k))$，两个乘积的对数损失为 $O(1)$。每台名字位数至少为
$$
 F_D(k)+k\log k+\sum_{j<k}\log\frac{B_j(D)}{B_j(d)}-O(1).
$$
与原式 (9) 比较，多出来的是 $k\log k$。如该文 §3，宽度差的和至少为 $(1-o(1))(D-d)-O(1)$。两侧相加并计入实际下载，有
$$
           C\ge2D+2F_D(k_0)+2k\log k+(1-o(1))(D-d)-O(1).
$$

为控制 $k$ 的移动，写 $x=D/d_0$。在 $k\sim r$ 处，
$$
 \Delta F_D(k)=
   (r-k-3/2)\log r+O_\rho(1+|k-r|+r|x-1|).
$$
这是用 $\log B_k(D)=k\log(\mathrm e D/k)-\frac12\log k+O(1)$ 代入原式 (7)。$\Delta F_D(k)\ge0\ge\Delta F_D(k+1)$，于是
$$
      k\log k=r\log r+O_\rho(\log r+r|x-1|).
$$
再用原式 (10) 下方的估计
$$
 D+F_D(k_0)\ge d_0+F_{d_0}(k_0)+d_0(x-1-\ln x)-O(r|x-1|+1).
$$
正的二次损失可吸收 $O(r|x-1|)$，只损失有界常数。这就给出 (2) 的首行。次行代入 [ENVELOPE 式 (3)](ENVELOPE.md) 及 $r\log r=L-\alpha r$。

[LAYERS §1](LAYERS.md) 的模型转移不变。特别在严格全域、确定性两台的固定日程交互中，[INTERACTION](INTERACTION.md) 在零库把四段宽度原封不动转为二元见证。小错误和有限 TV 损失只要留有常质量即可。若名字已经包含两段下载，仍可用 (1) 分别压名字数，但不得再把下载加一次使用 (2)。[LOCK](LOCK.md) 仍说明局部秩可以很早就大。它对旧不等式的上限不是 (1) 的上限，更没有排除继续强化子空间之间的约束。

## 7　复核

[程序](flags.py)在小二元空间上枚举全部子空间、精确计算最大化链和有理权重。检查 (5)、(7)、(8) 时用到每个子空间内的全部向量，包含权重为零、差为零、跨层不匹配与截断情形。另检查近最优参数的质量和乘积损失，见[输出](flags.log)。
