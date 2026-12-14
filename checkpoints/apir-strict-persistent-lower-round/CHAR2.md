# 不除以二的选点与临界门数的通信曲线

以下用 [PIVOTS](PIVOTS.md) 的共用 DAG 和一轮模型，允许**任意特征**。在固定域上，对每个目标须有至少一对常数查询使原协议成为关于数据库的**多项式恒等式**。同一套严格门在特征二的所有有限扩域上逐种子正确已经足够，只知道二元函数正确则不够。这里不改变实际查询，也不需要在原协议中执行除法。

## 1　两个零输入

采用 [PIVOTS §2](PIVOTS.md) 的 $B=\binom UW,\ w_0=\operatorname{rank} W,\ H=2m+w_0-N$ 以及 $G,F,a=|F|\le H$。只用其式 (2)–(3)，不使用其中的平均。对每个目标固定查询对，令
$$
  C_j=A_{R,j},\qquad M_j=J(A_{L,j}-A_{R,j}),\qquad
  y_j=\beta_{L,j}+\beta_{R,j},\qquad
  w_j=y_j JC_j+\beta_{L,j} M_j .
$$
对每个 $j\in G$ 处的两个新数据库坐标，$C_j$ 是这对新变量加上只用早先变量的表达式，$M_j$ 只用早先变量。

从前往后令 $A_{R,j,1}=0,\ A_{L,j,2}=0$，其余自由变量任取零。于是 $P_{L,G}=P_{R,G}=0$，所选点上的所有 $M$ 落在维数
$$
 p\le t+a
$$
的固定空间中，来自 $Q_G(q_L-q_R)+D_{G,F}(P_{L,F}-P_{R,F})$ 再逐块交换。而此时 $JC_j=(-M_{j,1},0)$，所以它也是 $M_j$ 的固定线性函数。这一步允许两台在同一数据库上各归零一条不同的输入线。

## 2　临界 $H=0$，所有乘积反向系数成对抵消

此时 $F$ 为空。对给定的目标和查询，$w$ 对数据库恒定，因为 (2) 在任意两个点相减，其第一块落在零空间 $\mathcal K$。这里在多项式环中逐单项式比较，故即使底域有限也得到形式恒定。

**每个 $y_j$ 都恒为零。** 若 $M_j$ 不恒零，
$$
             \det(M_j,w_j)=y_j\det(M_j,JC_j).
$$
左边与这对新变量无关，右边第二因子在这对新变量中的次数恰为一。在多项式整环中，只有 $y_j=0$ 才可能。若 $M_j$ 恒为零，$w_j=y_j JC_j$ 也迫使 $y_j=0$。没有只对特殊点求值。

由 [PIVOTS §6](PIVOTS.md) 应用于全部门，$\operatorname{im}T_G=T_G(\ker B^{\mathsf t})=V^{\mathsf t}\ker W^{\mathsf t}$。选一个列基矩阵 $\Lambda$ 张成 $\ker W^{\mathsf t}$。定义 $M(q)$ 为逐块交换 $Qq$ 后的分块对角列矩阵。对刚才的查询对，在第 1 节的点上
$$
       e_i\in\operatorname{row} W+
       \operatorname{row}\big(\Lambda^{\mathsf t} V
                   (M(q_L)-M(q_R))^{\mathsf t} U\big).             \tag{1}
$$
确实 $w=(M(q_L)-M(q_R))\beta_L$，而 $\beta_L\in\operatorname{im}T_G$。这就从乘法门极值条件推出了一个在**查询差上一次**的行见证。原回答可以是非线性的。若对每条诚实边都有形式恒等式，就对每条边都得到 (1)，不要求不同域选择相同的基。

由 (1) 计维得 $N\le w_0+t(d-w_0)$，并且 $\operatorname{rank}\binom DV\le d-w_0$。由 [ADDITIONS §1](ADDITIONS.md)，总门数 $S\ge 2N-w_0-d$。特别地，令 $W=0,\ 2m=N$ 且两台都收费全宽 $C=2(t+d)$。若给定 $S\le2N-B_0$，$B_0\ge0$，则
$$
 \boxed{\displaystyle
 C\ \ge\
 \begin{cases}
    4\sqrt N,& B_0\le\sqrt N,\\
    2(B_0+N/B_0),& B_0\ge\sqrt N .
 \end{cases}}                                                     \tag{2}
$$
只要最小化 $2(d+N/d)$，并用 $d\ge B_0$。第一段在 $N$ 为偶数的平方时可取等。第二段在 $d=B_0$ 为正整数、$t=N/B_0$ 为正偶数时可取等，均用[成对点乘](PRODUCTS.md)校准。比如 $B_0=N/2$ 时 $S=3N/2,\ C=N+4$，说明固定比例节省门数的线性下界有非空实例。均匀原生掩码在所有有限域上有效。这里不宣称任意整数取整条件都能达到。

## 3　允许多余乘法的特征二版本

仍取第 1 节的点，不再假设 $H=0$。记
$$
 E=2m+d-N,\quad
 \mathcal Z=T_G(\ker B^{\mathsf t}),\qquad \dim\mathcal Z\le E.
$$
方向导数满足 $\dot w\in\mathcal K$，$\dot y_G\in\mathcal Z$。固定该点的 $C_j$ 数值，在各块上考察
$$
             k_j=\dot w_j-\dot y_j JC_j,\qquad j\in G.
$$
若方向只改变第 $j$ 个新变量对，则对 $l<j$ 的 $G$ 位置有 $k_l=\dot\beta_{L,l} M_l$，而
$$
              k_j=\dot\beta_{L,j} M_j+y_j J\dot C_j .
$$
当 $y_jM_j\ne0$，能使 $(\det(M_l,k_l))_{l\in G}$ 在 $j$ 处首次非零。所有这类向量的线性包维数至多
$$
                   pH+\binom{p+1}2 E.                              \tag{3}
$$
第一项来自 $M,\dot w$ 的双线性像。第二项来自 $\dot y_l\det(M_l,JC_l)$，因为 $JC_l$ 在所选点上是 $M_l$ 的固定线性函数，把 $M$ 的 $p$ 个系数的二次单项式展开即可。这里没有用逆二或将平方项消掉。

当 $y_j\ne0,M_j=0$，用两条改变该对新变量的方向。此时 $JC_j=0$，而在较早的 $l$ 上 $\dot w_l$ 未必平行于 $M_l$。要对此付费。逐块取 $\det(k_l^{(1)},k_l^{(2)})$，得到首项为 $j$ 的向量。展开时两项都含 $JC_l$ 的行列式为零，另外各项落在维数合计至多
$$
                         \binom H2+pHE                              \tag{4}
$$
的固定空间里。第一项是 $\mathcal K$ 上取交替积，交叉项都属于同一个由 $M,\dot w,\dot y$ 产生的三线性像的线性包。

故各目标在所选点上 $y_G$ 的支撑并集 $\mathcal P$ 大小至多为 (3) 加 (4)。在 $I=G\setminus\mathcal P$ 上 $w_I=M_I\beta_{L,I}$；再按 [PIVOTS §6](PIVOTS.md) 投影，$\beta_{L,I}$ 的线性包维数至多 $E$。这给出
$$
 N\le w_0+2a+2\left[pH+\binom{p+1}2E+\binom H2+pHE\right]+pE.
$$
所以只保证特征二扩域上的严格正确性时，$m\le N/2+O(C)$ 仍给出 $C=\Omega(N^{1/3})$。这一结论不需解码次数限制。对通用协议，应选奇特征用 [PIVOTS](PIVOTS.md) 的平方根结论。特征二下上式较弱的代价来自 $JC_l$ 不能普遍归零。

[程序](char2.py)在二元域检查两种首项向量所用的空间维数与混合项，另核对临界预算的整数校准，见[输出](char2.log)。
