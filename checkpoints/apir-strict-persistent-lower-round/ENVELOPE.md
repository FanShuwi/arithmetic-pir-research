# 逐阶不等式能推出的总通信，精确到常数项的有界误差

**后续加强。** [FLAGS](FLAGS.md) 通过嵌套子空间同时计各阶的损失。在本文通用维数代入所得的数值上限之上，总通信又可增加 $(2-o(1))\log N$ 的下界项。本文保留作为独立证明和比较基线。

[LAYERS 定理 2](LAYERS.md) 的两侧预算不必平均分。以下同时优化迭代深度、两边回复数及各阶的删边阈值。推论是一般严格模型的一个更精确下界，以及这个**数值不等式本身**的上限。没有构造达到下界的协议。

## 1　记号及主张

均取 $\log=\log_2$，$\ln$ 是自然对数，$\rho\in(0,1]$ 是固定保留质量下限。对一般域写 $s=+1$，对二元域写 $s=-1$，此处 $s$ 不作服务器下标。令 $B_0(d)=1$，$j\ge1$ 时用
$$
 B_j(d)=
 \begin{cases}
  \binom{d+j-1}j,& s=+1,\\
  \sum_{i=1}^{\min(j,d)}\binom di,&s=-1.
 \end{cases}
$$
总是用 $d\ge1$，缺席的那台暂以 1 计秩上界。二元版要求见证向量在 $\mathbb F_2$ 中，只有查询名字为二元还不够。二元界来自均次单项式的展开在布尔自变量上降幂。令
$$
 \begin{aligned}
 L&=\log N,\quad \ell=\log L,\quad
 \alpha=\log(\mathrm e/(2\ln2)),\quad L=r(\log r+\alpha),\quad r\ge1,\\
 d_0&=\operatorname{round}\left(\frac{r^2}{2\ln2}\right),
 \quad k_0=\lfloor r-3/2\rfloor,\\
 F_d(k)&=k\log(\rho N/k)-\log(k!)-\sum_{j=0}^k\log B_j(d)
 \quad(k\ge1),\qquad F_d(0)=0,\\
 T_s(N,\rho)&=2d_0+2 F_{d_0}(k_0).
 \end{aligned}                                                     \tag{1}
$$
只讨论充分大的 $N$，此时 $r$ 唯一，$k_0\ge1$。如 [LAYERS](LAYERS.md)，左、右名字各至多 $2^{u_L},2^{u_R}$，见证本地秩至多实际答案宽度 $d_L,d_R$，$C=u_L+u_R+d_L+d_R$。有
$$
                 \boxed{C\ge T_s(N,\rho)-O_\rho(1)}.                \tag{2}
$$
反过来，在 [LAYERS 式 (4)–(5)](LAYERS.md) 中**仅代入上述通用 $B_j$**，即便允许任选 $k$ 和全部非负预算，得到的全部必要不等式同时允许一组数值 $C\le T_s(N,\rho)+O_\rho(1)$。这里谈的是通信参数满足这些式子，不声称有实现这些参数的图。此限度不适用于使用实际评价秩、刻画剩余图结构或换证明的做法。

为便于把握量级，(1) 还给出
$$
 T_s=rL+\tfrac12 r^2\log\mathrm e-4L+
      \left(4\alpha+\log(4\pi\ln 2)-\tfrac{2s}3+2\log\rho\right)r
      +O_\rho(\ell).                                                \tag{3}
$$
它与 [LAYERS 式 (1)](LAYERS.md) 的分母展开相容。特别是，含 $\ell-\log\ell$ 的分母并未变为常数。逐种子零错、完美隐私的严格全域固定日程协议使用 $s=-1,\rho=1$。这里仍假定名字只计请求，若私币使名字已含回复，则不能把回复重复计入 (2)。

## 2　先看取值及稳定性

以下估计在 $d\asymp r^2,\ k\asymp r$ 的区域都一致成立。二元式相对其最后一项的比例介于 1 与 $1+O(j/d)$，由相邻二项式比例的几何级数界得到。因此
$$
 \sum_{j=0}^k\log B_j(d)=
  \frac{k(k+1)}2\log d-\sum_{j=0}^k\log(j!)
  +s\frac{\log\mathrm e}{6d}k(k+1)(k-1)+O(1).                       \tag{4}
$$
这是把升阶或降阶乘的 $\log(1+s i/d)$ 展开到一阶，余项总和 $O(k^4/d^2)$，二元前缀的额外总和 $O(k^2/d)$。标准 Stirling 估计配合积分求和给出
$$
  \sum_{j=0}^k\log(j!)=
    \tfrac12 k^2\log k-\tfrac34 k^2\log\mathrm e
       + k\log k+\tfrac k2\log(2\pi)-k\log\mathrm e+O(\log k).
                                                                    \tag{5}
$$
例如对 $\sum j\log j$ 用梯形求积，二阶导绝对值和为 $O(\log k)$，再逐项代入 Stirling 即可。代入 (1) 时可在 (4)–(5) 的连续主项中把 $k_0$ 换为 $r$，因组合后的主项对 $k$ 在 $r+O(1)$ 区间导数为 $O_\rho(\log r)$。把 $d_0$ 换为 $r^2/(2\ln2)$ 只影响 $O(1)$。化简得 (3)。

只需对 $C\le T_s+o(r^2)$ 的序列证明下界。先给出此时必须满足的条件
$$
                    d_L,d_R=(1+o(1))d_0.                           \tag{6}
$$
确实，仍用 [LAYERS §4](LAYERS.md) 的较粗选择 $k=\lfloor L/(\ell+2\log\ell)\rfloor$，$m=\min(\max(1,d_L),\max(1,d_R))$，保留原证明中放掉的不平衡项及距最小点的差。记 $z=2(\ln 2)(m+k)/k^2$，$c_*=\frac12\log\mathrm e-\log(2\ln2)$。得到
$$
 C\ge 2kL-k^2(\log k+c_*)+
      |d_L-d_R|+k^2(\log\mathrm e)(z-1-\ln z)-O_\rho(k\ell+L).
$$
因为 $k/r=1+O(\log\ell/\ell)$ 且 $L=r(\log r+\alpha)$，首两项合计 $T_s+o(r^2)$。最后的凸损失函数只在 1 取零，在两端趋于无穷，故 $z\to1$ 且两宽之差为 $o(r^2)$。这就给出 (6)。

## 3　两侧预算不平分

令 $D=\max(d_L,d_R)$，$d=\min(d_L,d_R)$，均满足 (6)。取使 $F_D(k)$ 最大的整数 $k\ge0$。其一阶差为
$$
 \Delta F_D(k)=\log(\rho N)-\log B_k(D)-\log k
                   -k\log k+(k-1)\log(k-1),                       \tag{7}
$$
约定 $0\log0=0$。它递减。由 (6)、(7) 及 $\log B_k(D)=k\log(\mathrm e D/k)+O(\log k+ k^2/D)$ 在 $k\asymp r$ 时的估计，$k\sim r$（比较 $(1\pm\delta)r$）。由 $\Delta F_D(k)\ge0$ 和 $k\log k-(k-1)\log(k-1)\ge\log k$，可得
$$
        B_k(D)\le \rho N/k^2,\qquad
        \sum_{j<k} B_j(D)=O(B_k(D)/k).                              \tag{8}
$$
后者因倒序相邻比均为 $O(k/D)$。

在 [LAYERS 式 (4)](LAYERS.md) 中给两侧末阶各取 $2k$，其余各阶较宽侧取 $k^2$，按 (8) 这部分总花费为 $O(\rho N/k)$。其余各阶较窄侧取
$$
                  h_j=(1-A/k)\rho N/(kB_j(d)),
$$
$A$ 为足够大的固定常数，保证预算和严格小于 $\rho N$。两边同宽时任选一台当较窄侧。由 (8) 各 $h_j=\Omega(k^2)$。所以 (5) 的第 $j$ 个增长因子至少为 $h_j(1-O(1/k))/(j+1)$，末阶换侧因子至少 $1/2$。总对数损失仅 $O(1)$。两台分别得到
$$
       u_s^{\rm name}\ \ge\
         F_D(k)+\sum_{j<k}\log\frac{B_j(D)}{B_j(d)}-O(1).          \tag{9}
$$
这里 $u_s^{\rm name}$ 指任一侧的名字位数。用 (4) 对两宽作差（和只到 $k-1$），由均值定理有
$$
     \sum_{j<k}\log\frac{B_j(D)}{B_j(d)}
              \ge (1-o(1))(D-d)-O(1),
$$
因为 $k(k-1)/(2D\ln2)\to1$，一次修正项的导数量级仅为 $O(1/r)$。故
$$
 C\ge 2D+2F_D(k)+(1-o(1))(D-d)-O(1).                               \tag{10}
$$
将右边 $F_D(k)$ 改用 $F_D(k_0)$ 只会减小。记 $x=D/d_0$，再用 (4)，则
$$
  (D+F_D(k_0))-(d_0+F_{d_0}(k_0))
   = d_0(x-1-\ln x) +O(r|x-1|+1)\ \ge -O(1).
$$
最后一步用 $x\to1$ 及二次项配方。至此得 (2)。还有更精细的稳定性推论，若 $C\le T_s+O(1)$，则 $D-d=O(1)$ 且 $D=d_0+O(r)$。

## 4　只用这些预算不等式的上限

把两侧都设为 $d_0$。对任意可行的 $k$ 和所有阈值，每阶增长因子不超过 $\max(h_{L,j},h_{R,j})/(j+1)$，末阶换侧因子不超过 1。由总预算对 $k$ 个量 $B_j(d_0)\max(h_{L,j},h_{R,j})$ 用均值不等式，[LAYERS 式 (5)](LAYERS.md) 给出的每个名字数的对数下界都不超过 $F_{d_0}(k)$。若乘积为零则无约束。

在 $k=r+O(1)$ 处，由 Stirling 及 $k(k-1)/d_0=O(1)$，
$$
               \Delta F_{d_0}(k)=(r-k-3/2)\log r+O_\rho(1).
$$
$(7)$ 递减，在 $k_0-1$ 处为正，在 $k_0+2$ 处为负。$k_0$ 处即使为负也只负 $O_\rho(1)$，$k_0+1$ 处即使为正也只正 $O_\rho(1)$。故 $\max_k F_{d_0}(k)=F_{d_0}(k_0)+O_\rho(1)$。把这最大值向上取整作为两台各自的名字位数即满足所有不等式，证毕。

数值障碍只针对给定的通用 $B_j$。比如若能在同一张高质量子图上把所有 $j\le c L$ 的两侧局部秩控制到 $N^{1-\delta}$，其中 $c,\delta>0$，则 [LAYERS 式 (7)](LAYERS.md) 直接给出 $\Omega_{\delta,c}(L^2)$。关于为什么不能默认这样的秩上界，见[辅助块构造](../apir-lower-bound-round/wrapper/BARRIER.md)及下文的独立核对。

## 5　有限校准与实际秩

运行 `python3 -B envelope.py | diff -u envelope.log -`。程序在 $\rho=1$ 下求 (7) 的离散峰，按第 3 节分配预算，比较数值下界与 (3) 的误差，并检查 1,248 个含不等宽回复的参数。输出中 gap_F 是最优 $F$ 与固定 $k_0$ 值之差，trial_loss 是每台相对最优 $F$ 的可行预算损失。计算采用浮点，只用于量级校验。关于公共限制后实际秩的另一层障碍见 [LOCK](LOCK.md)。
