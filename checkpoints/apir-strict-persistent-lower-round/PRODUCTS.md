# 近最低乘法门数的共享电路

**加强版**见 [PIVOTS](PIVOTS.md)。在相反输入处再微分，直接处理增长的超额量。只限 $m\le N/2+O(C)$ 就有立方根，$H=O(1)$ 有平方根。以下保留原始的超越次数判据、三角递推与例外校准。

这一节在**总通信**与公共回答 DAG 的乘法门数之间作定量比较。允许任意加减、任意扇出、任意乘法深度、任意次数恢复。主结果用到正确性，甚至不需要隐私。它针对查询相同类型、两台共用一个回答电路的模型。计的是电路内所有标量二元乘法，包括只做查询预处理的乘法。另有更细的参数可读出哪些线性相关性产生损失。

## 1　结论

公共回答为 $Y(X,q)$，查询 $q$ 有 $t$ 个域元素，回答有 $d$ 个域元素，数据库有 $N$ 个域元素。两台均发送全宽时 $C=2(t+d)$。只需两者分别由长度至多 $t,d$ 的统一接口补齐且 $t,d=O(C+1)$，即可将下文量级结论用于不对称通信。若向公共接口注入角色常数，可把该常数算作查询的一格。若复制两套不同电路作为同一大电路，必须合计门数和接口，不能直接取较小电路。

把 $m$ 个乘法门输出先当成独立输入 $P_1,\ldots,P_m$。按拓扑序把每个乘法的两条输入线并成 $A\in K^{2m}$，有
$$
 \begin{pmatrix}A\\Y\end{pmatrix}
 =\underbrace{\begin{pmatrix}U\\W\end{pmatrix}}_{B}X
  +\underbrace{\begin{pmatrix}D\\V\end{pmatrix}}_{T^{\mathsf t}}P
  +\begin{pmatrix}Q\\Q'\end{pmatrix}q+c,\qquad
                P_j=A_{j,1}A_{j,2}.                               \tag{1}
$$
$D$ 的第 $j$ 对行只用 $P_{<j}$。在严格全有限域逐种子正确的情形取 $K=\mathbb Q$。对每个 $i$，固定任一合法公平位串，所有原生随机元取零。所有查询和译码参数于是都有整数提升。全域正确性给出关于 $X$ 的整系数多项式恒等式，可在任一固定特征的任意大扩域逐项验证，再让特征变化。以下仅假定在一个特征不为 2 的域 $K$ 上，对每个 $i$ 有一对**常数**查询和多项式译码，使得在 $K[X]$ 中得到 $X_i$。例如在单个奇特征有限域上，若固定查询后合成式每变量次数小于域大小，函数正确性就足够。这里没有让协议实际在 $\mathbb Q$ 上采样。

**定理。** 总有 $\operatorname{rank}B=N$，特别 $E=2m+d-N\ge0$。定义
$$
 H=2m+\operatorname{rank}W-N\ \le E.
$$
对固定 $H$ 有
$$
                  N=O_H\big((d+H+1)(t+H+1)^{H+1}\big).             \tag{2}
$$
第 5 节给出随 $H$ 变化的显式版本。以下是两个容易检验的后果。

* 若 $2m+d\le N+e$，$e\ge0$ 为固定整数，则 $C=\Omega_e(N^{1/(e+2)})$。
* 若 $W=0$ 且 $2m\le N+e$，则同样有 $C=\Omega_e(N^{1/(e+2)})$。此处 $d$ 可随 $N$ 任意增长。在 **$W=0,\ 2m=N$** 时有精确界
$$
                          \boxed{N\le t d}.                          \tag{3}
$$
因而全宽时 $C\ge4\sqrt N$。$W=0$ 的充分条件是每条数据库至输出的路径均经过至少一个乘法门。允许加减后的抵消，真正要求的是矩阵为零。此条件不由严格门集推出。

第二点直接用 $H=2m-N$，不把输出宽度并入指数。

(3) 紧到常数。取 $N=dt$，$t$ 偶数。第 $h$ 行答复为
$$
       \sum_{j=1}^{t/2}(X_{h,2j-1}+q_{2j})(X_{h,2j}+q_{2j-1}).
$$
用原生均匀掩码 $r$ 及 $r+e_{\mathrm{col}}$ 作两份查询。相减时数据库二次项消去，客户端再减去零库差，取对应的行即可。这个例子在特征 2 也成立，使用 $N/2$ 个乘法门，$W=0$。没有从固定宽度公平位推导任意域上的均匀元。

## 2　形式导数及自由度

以下固定目标 $i$ 及其一对查询，下标 $s=L,R$ 表示两次代入。令 $\lambda_s$ 是译码对回答的偏导列向量，代入实际回答，$\beta_s$ 是对每个乘积 $P_{s,j}$ 的反向导数，$z_s$ 是对各乘法输入的反向导数。令 $J$ 表示交换两个分量。链式法则给出
$$
 \beta_s=V^{\mathsf t}\lambda_s+D^{\mathsf t}z_s,\qquad
 z_{s,j}=\beta_{s,j}J A_{s,j},\qquad
 e_i=B^{\mathsf t}\binom{w}{\mu},\qquad
 (w,\mu)=(z_L+z_R,\lambda_L+\lambda_R).                            \tag{4}
$$
均为 $X$ 的多项式。最后一个等式对所有 $i$ 成立，故 $B$ 列满秩。在固定目标下，$(w,\mu)$ 在固定仿射空间中变化，方向空间为 $\mathcal K=\ker B^{\mathsf t}$，维数 $E$。写
$$
           \sigma=\beta_L+\beta_R=T\binom{w}{\mu}.
$$

若 $U$ 的第 $j$ 对行在前面全部行之外增加了 2 维，把 $j$ 放入 $G$，否则放入 $F$。令 $g=|G|$，$a=|F|$。按行序依次添独立行并补成数据库的坐标基，这样第 $j\in G$ 门的两个输入分别是两个新的独立变量加上只含旧变量的多项式。两次代入的新变量相同。由秩增量
$$
              a\le 2m-\operatorname{rank}U\le H.                   \tag{5}
$$
只看 $G$ 上的坐标投影 $T_G$。令
$$
  \mathcal Z=T_G\mathcal K,\qquad r=\dim\mathcal Z,\qquad h=\dim\{w_G:(w,\mu)\in\mathcal K,\ T_G(w,\mu)=0\}.
$$
在 $\mathcal K$ 中投影到 $w$ 的像维数为 $E-(d-\operatorname{rank}W)=H$，故 $h\le H$。只看 $(w_G,\sigma_G)$，其仿射变化空间的维数为 $h+r$。注意 $r\le E\le d+H$。

## 3　每个目标只有很少的例外

记 $S\subseteq G$ 为 $\sigma_j$ 作为多项式**不恒零**的坐标。若 $\Delta_j=A_{L,j}-A_{R,j}\ne0$，则由
$$
              w_j=\beta_{L,j}J\Delta_j+\sigma_j J A_{R,j}           \tag{6}
$$
与 $J\Delta_j$ 取二阶行列式，可从 $w_j,\sigma_j$、早先变量和这对新变量之一解出另一变量。因为 $\Delta_j$ 只含旧变量，且至少一个分量不为零，$\sigma_j$ 在有理函数域内可逆。若 $\Delta_j=0$，直接用 (6) 可解出两个。所有求解仅在证明的函数域中进行。

对每个 $j\in S$ 删去一个可解的新变量。由上述顺序，给定剩下的 $N-|S|$ 个变量和 $(w_G,\sigma_G)$，能依次还原全部 $N$ 个变量。另一方面，约束 $\sigma_{G\setminus S}=0$ 后，$(w_G,\sigma_G)$ 所在仿射空间的维数至多
$$
               h+\dim(\mathcal Z\cap K^{S}),
$$
这里 $K^S$ 表示只支撑在 $S$ 上的坐标空间。比较超越次数即得
$$
                  |S|\le h+\dim(\mathcal Z\cap K^{S}).             \tag{7}
$$
选取 $\mathcal Z$ 的固定信息集 $I\subseteq G$，$|I|=r$。投影到 $I$ 单射，所以 $|S\setminus I|\le h$。若 $h=0$，还有 $K^S\subseteq\mathcal Z$。这些都是对**各自目标**的约束，未假设各目标有相同支持。

## 4　选取两台乘法输入互为相反数的数据库

按第 2 节的坐标顺序，在每个 $j\in G$ 处令
$$
                            A_{L,j}+A_{R,j}=0.
$$
两个新变量的系数都是 2，因此可递归地做到。其余自由变量可取零。这个数据库可随目标及查询对而变。只有这里需要特征不为 2。此时 $P_{L,j}=P_{R,j}$ 对所有 $j\in G$ 同时成立，从 (1) 相减得
$$
     A_{L,G}=\tfrac12\big(Q_G(q_L-q_R)+D_{G,F}(P_{L,F}-P_{R,F})\big).
                                                                    \tag{8}
$$
右端只在一个固定的至多 $p=t+a$ 维空间中变化。令 $M$ 为 $2g$ 行 $g$ 列的分块对角矩阵，第 $j$ 个块是列 $JA_{L,j}$。因此 $M$ 是 $p$ 个固定分块对角矩阵的线性组合。定义
$$
  D_0=D_{G,G},\quad A_0=D_0^{\mathsf t}M,\quad
  \mathcal R=\operatorname{im}V_{*,G}^{\mathsf t}
             +\operatorname{im}D_{F,G}^{\mathsf t},\quad
  r_0=\dim\mathcal R\le d+2a.
$$
下标 $G,F$ 在乘法输入处表示相应的**行对**，在乘法输出处表示单列。$A_0$ 严格上三角，属于至多 $p$ 个固定严格上三角矩阵的线性包 $\mathcal A$。在这一数据库处，记 $y=\sigma_G$，$v=(\beta_L-\beta_R)_G$。由 (4)，
$$
  w_G=Mv,\quad (z_L-z_R)_G=My,\quad
  y=b+A_0v,\quad v=b'+A_0y,\qquad b,b'\in\mathcal R.               \tag{9}
$$
关键是两次相减让 $y$ 和 $v$ 交换位置。把它们合并，
$$
                    y=b+A_0 b'+A_0^2y .                            \tag{10}
$$
第 3 节的恒零坐标在此特殊化仍为零，故 $y$ 在 $I$ 外至多有 $h$ 个非零坐标。至此并未限制任何电路的形式次数。

## 5　稀疏三角方程

对坐标集 $J'$，记 $L(J')=D_0^{\mathsf t} K^{2J'}$，其中 $K^{2J'}$ 只允许这些行对非零。维数至多 $2|J'|$，且 $A_0^2K^{J'}\subseteq\mathcal A L(J')$。矩阵空间与向量空间的乘积指所有乘积的线性包。

令 $\mathcal P$ 为所有目标在各自特殊数据库上取得的 $y$ 所需的一个公共支持集。可取
$$
 |\mathcal P|\le
 \begin{cases}
 r,& h=0,\\
 r+\big((1+p)r_0+(1+2p)r\big)(2+2p)^{h-1},& h\ge1 .
 \end{cases}                                                       \tag{11}
$$
证明如下。$h=0$ 取 $I$ 即可。否则把 $y$ 在 $I$ 上的部分剥去，余项 $\widetilde y$ 满足
$$
 \widetilde y=f+A_0^2\widetilde y,\qquad
 f\in \mathcal V_1=\mathcal R+\mathcal A\mathcal R+K^I+\mathcal A L(I).
$$
按坐标从大到小取主元。记 $J_n$ 为 $\mathcal V_n$ 中非零向量可能出现的**最后**非零坐标的全体，故 $|J_n|=\dim\mathcal V_n$，可按不同的末位逐个消元验证。若 $\widetilde y$ 非零，因 $A_0^2$ 严格上三角，其最后非零坐标就是 $f$ 的最后非零坐标。剥去此项，新的余项仍满足同型方程，只需把右边自由项所在空间扩大为
$$
        \mathcal V_{n+1}=\mathcal V_n+K^{J_n}+\mathcal A L(J_n).
$$
确实，剥去一项 $c e_j$ 使自由项增加 $c(A_0^2e_j-e_j)$。空间单调扩大，主元集也递增，维数每次至多乘 $2+2p$。至多 $h$ 步后全部剥完，取 $\mathcal P=I\cup J_h$ 得证。

令 $R_*=\operatorname{rank}T_G$。各目标在特殊数据库上取得的 $(w,\mu)$ 映到 $B^{\mathsf t}$ 下是全部单位向量，故它们与 $\mathcal K$ 合起来张满整个空间。再应用 $T_G$ 得 $R_*\le r+|\mathcal P|$。若 $h=0$，由 (7) 已有所有 $y\in\mathcal Z$，所以 $R_*=r$。两侧反向向量之差 $v$ 总在 $\operatorname{im}T_G$ 中，$M$ 只用 $p$ 个固定矩阵，故由 (4)、(9)
$$
 \boxed{\begin{aligned}
       N&\le \operatorname{rank}W+2a+pR_*,\\
       R_*&\le
       \begin{cases}
         r,&h=0,\\
         2r+((1+p)r_0+(1+2p)r)(2+2p)^{h-1},&h\ge1 .
       \end{cases}
 \end{aligned}}                                                    \tag{12}
$$
第一行中的 $2a$ 只计 $w_F$ 自由贡献的维数。代入 $a,h\le H$，$r\le d+H$，$r_0\le d+2H$ 给出 (2)。特别地 $W=0$ 且 $2m=N$ 时 $a=h=0$，$p=t$，$r\le d$，从而得 (3)。

即使 $H$ 增长，(12) 仍蕴含
$$
      L\le O(1)+\log(d+H+1)+(H+1)\log(2+2t+2H).
$$
所以 $C=L^{O(1)}$ 强迫 $2m+\operatorname{rank}W-N=\Omega(L/\ell)$。当 $W=0$，这说明除 $N/2$ 个乘法外还至少需要 $\Omega(L/\ell)$ 个。相比一般通信定理，这里额外限制了一个**线性规模**区间，不能从多项式规模得到该假设。

## 6　不能把例外直接删掉

取 $N=3$，$Y=(X_3+X_1(X_2+q),X_2)$，两台总是收到 $0,-1$，与目标无关。设第一分量为 $l,r'$，则 $X_1=l-r'$，$X_2$ 直接读，$X_3=l-X_2(l-r')$。这里 $m=1$，$H=h=1$，$r=0$。恢复第三坐标时，$\beta_L=1-X_2,\ \beta_R=X_2$，所以 $\sigma=1$，而 $w=(0,X_1)$。确实出现 (7) 所准许的一个例外。该例仅用于校准证明，通信本身很大。

运行 `python3 -B products.py | diff -u products.log -`。检查包括临界点乘例子、上述反例、有限域随机三角系统的实际支持和主元递推、含任意例外门的相反输入构造。见[脚本](products.py)及[输出](products.log)。这些计算不能替代特征零恒等式的论证。
