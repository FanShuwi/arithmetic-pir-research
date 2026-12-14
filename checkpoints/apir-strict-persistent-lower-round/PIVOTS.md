# 对相反输入处的反向导数再微分

以下加强 [PRODUCTS](PRODUCTS.md)。与其中用稀疏递推逐层剥离相比，对乘法门数超出最低值的容许量不再有常数限制。这里需要二元算术门和一份共用的回答 DAG，**不**假设线性回复、乘法深度、低次译码或查询结构。甚至只需对每个目标有一对常数查询，能用多项式把两份回答恢复成该数据库变量的形式恒等式。取任意特征不为 2 的域。严格全域协议可在特征零或任选固定奇特征使用此论证，见 [PRODUCTS §1](PRODUCTS.md)。既不要求在该域均匀抽到这些地址，也不要求能在协议里对二作除法。

特征二见[不除以二的选点](CHAR2.md)。该文在临界时也给出总门数预算与总通信之间的精确曲线。

## 1　通信结论

记 $t,d$ 为共同接口的上传和下载宽度，$C$ 为两台实际四段总通信，要求 $t,d=O(C+1)$。$m$ 为一份公共回答电路中的二元标量乘法总数。把所有乘积当成独立量后，从数据库到输出的直达矩阵为 $W$。写 $w_0=\operatorname{rank} W$，
$$
                         H=2m+w_0-N .
$$
则 $H\ge0$，并且
$$
 \boxed{\displaystyle
 N\le w_0+H(H+1)+(t+H)(3H+d-w_0).}                               \tag{1}
$$
特别地，

* **只限乘法门总数。** 若 $m\le N/2+O(C)$，则 $H=O(C)$，有 $C=\Omega(\sqrt N)$。$W$ 可任意，回答宽度可以增长。若令 $E_+=\max(0,2m-N)$，还有 $C+E_++1=\Omega(\sqrt N)$。因此 $m\le N/2+o(\sqrt N)$ 也足够。这个平方根阶由[成对点乘](PRODUCTS.md)校准。
* **临界。** 当 $H=0$，有 $N\le w_0+t(d-w_0)$。$W=0,\,2m=N$ 时还原 $N\le td$，全宽有 $C\ge4\sqrt N$，在 $N=t^2$ 且 $t$ 为偶数时可取等。更一般地，若 $H=o(\sqrt N)$，则全宽有 $C\ge (4-o(1))\sqrt N$。证明只需考虑 $C=O(\sqrt N)$ 的子序列，此时 (1) 给出 $N\le td+o(N)$。
* **门数单列。** $C=o(\sqrt N)$ 时 $m\ge N/2+(1/4-o(1))\sqrt N$。事实上只需看 $H=O(\sqrt N)$ 的子序列，(1) 给出 $N\le4H^2+o(N)$，且 $w_0\le d=o(\sqrt N)$。结合[加减门计数](GATES.md)，若总门数 $a_{\rm add}+m\le3N/2+O(C)$ 或 $\le3N/2+o(\sqrt N)$，同样强迫平方根总通信。成对点乘使用 $N$ 次输入偏移及 $N/2-d$ 次行内相加，故这个总门数推论本身没有在该预算下给出紧例。

这些结论不适用于仅有 $O(N)$ 或一般多项式规模限制的任意电路。尤其不能在调用 [INTERACTION](INTERACTION.md) 的转换后沿用转换前的门数。这里是对原单轮回答门的直接计数。另见[多轮和不同接线](SCHEDULE.md)，在相应因果次序和矩阵秩条件下可直接计交互中的原门数。

## 2　预备等式

复述符号以便单独核对。令 $P_j=A_{j,1}A_{j,2}$ 是第 $j$ 个乘积，按拓扑顺序排列，
$$
             A=UX+DP+Qq+c,\qquad Y=WX+VP+Q'q+c',
                 \qquad B=\binom UW .
$$
$D$ 的第 $j$ 对行只使用前面的乘积。固定一个目标及一对查询，两份代入用下标 $L,R$。令 $\lambda_s,\beta_s,z_s$ 分别为最后解码值对该次调用的输出、乘积、乘法两输入的反向导数。$J$ 交换一对坐标。链式法则给出
$$
 \begin{aligned}
 \beta_s&=V^{\mathsf t}\lambda_s+D^{\mathsf t}z_s,\quad
 z_{s,j}=\beta_{s,j} J A_{s,j},\\
 w&=z_L+z_R,\quad \mu=\lambda_L+\lambda_R,\quad
                        B^{\mathsf t}(w,\mu)=e_i .
 \end{aligned}                                                       \tag{2}
$$
最后一式将两个向量竖叠。所有量是 $X$ 的多项式，使用实际回答处的导数。故 $B$ 列满秩。对任意固定查询对、任意数据库点和方向，
$$
          \dot w\in\mathcal K
           :=\operatorname{pr}_{w}\ker B^{\mathsf t},
               \qquad \dim\mathcal K=2m+w_0-N=H.                   \tag{3}
$$
这里用到 $\ker B^{\mathsf t}$ 中第一块为零的子空间维数是 $d-w_0$。$\mathcal K$ **与目标无关**。

按 $U$ 的行对顺序把增加两维的门列入 $G$，其他门列入 $F$，令 $a=|F|\le 2m-\operatorname{rank}U\le H$。按顺序选出各行对中增加的数据库线性形式作为新变量并补成坐标系。$G$ 中每个乘法输入等于一个新变量加上早先变量的多项式，两个新变量不同。这同样适用于两次代入的平均。写
$$
         C_j=(A_{L,j}+A_{R,j})/2,\quad
         A_j^-=(A_{L,j}-A_{R,j})/2,\quad M_j=JA_j^-,
$$
这里 $C_j$ 是两维向量。$A_j^-$ 只依赖更早的变量。依次选择新坐标，使所有 $j\in G$ 同时满足 $C_j=0$，自由坐标可取零。称该数据库为所选点，它可因目标而异。

令 $M$ 为各 $M_j$ 作列块的分块对角矩阵，只取 $G$。在所选点，$P_{L,G}=P_{R,G}$，所以
$$
        2(A^-_j)_{j\in G}
            = Q_G(q_L-q_R)+D_{G,F}(P_{L,F}-P_{R,F}).               \tag{4}
$$
因此把各 $M_j$ 纵向排列而成的向量属于一个**固定子空间** $\mathcal M$，维数 $p\le t+a$。可取实际张成维数。相应的分块矩阵 $M$ 也在 $p$ 个固定矩阵的线性包中。这里及下文每次提到 $M$ 落入这个小空间，都特指在所选点求值。导数 $\dot M$ 无须落在此空间中。

## 3　一次方向导数给出全局主元

令 $y_j=\beta_{L,j}+\beta_{R,j}$，$v_j=\beta_{L,j}-\beta_{R,j}$。对 $j\in G$ 在**任意数据库**都成立
$$
           w_j=y_j JC_j+v_j M_j .
$$
在所选点求方向导数，得
$$
              \dot w_j=y_j J\dot C_j+\dot v_j M_j+v_j\dot M_j .     \tag{5}
$$
不能先把 $C_j$ 消去后才求导。

设 $P_*$ 是至少在一个目标的所选点有 $y_j M_j\ne0$ 的门 $j\in G$ 的集合。则
$$
                              |P_*|\le pH.                          \tag{6}
$$
事实上，考虑固定的双线性映射
$$
        \Psi(m,k)=\big(\det(m_l,k_l)\big)_{l\in G},
          \qquad m\in\mathcal M,\quad k\in\mathcal K
$$
（$k$ 只取相应的行对）。其值的张成维数至多为 $pH$。对每个 $j\in P_*$，取使 $y_jM_j\ne0$ 的那个目标，选数据库方向只改变第 $j$ 对新变量。对 $l<j$，有 $\dot C_l=\dot M_l=0$，即使 $\dot v_l$ 非零，也有 $\det(M_l,\dot w_l)=0$。在第 $j$ 对，$\dot M_j=0$，可自由选择 $\dot C_j$，于是
$$
                     \det(M_j,\dot w_j)=y_j\det(M_j,J\dot C_j)
$$
可取非零值。此方向的 $\dot w$ 在 (3) 的固定空间内。故每个 $j\in P_*$ 都是某个 $\Psi$ 值的**第一个**非零坐标。这批向量按首项消元即线性无关。这证明 (6)，无须对后续门的变化做任何假设，也无须计算译码 Hessian 的秩。

## 4　回到所有单位向量

令 $D_0=D_{G,G}$。在所选点，
$$
 \begin{aligned}
           w_G&=Mv,\qquad (z_L-z_R)_G=My,\\
            v&=b'+D_0^{\mathsf t}My,\qquad
 b'\in\mathcal R:=\operatorname{im}V_{*,G}^{\mathsf t}
                            +\operatorname{im}D_{F,G}^{\mathsf t}.
 \end{aligned}                                                      \tag{7}
$$
这里 $y,v$ 只取 $G$。$\dim\mathcal R\le d+2a$。**只需** $My$ 的支持，所以 $M_j=0$ 时不必从 (5) 强推 $y_j=0$。每个 $My$ 都在 $P_*$ 的至多 $2pH$ 个标量坐标内。于是全体 $v$ 的张成维数至多 $d+2a+2pH$，全体 $w_G$ 的张成维数至多 $p(d+2a+2pH)$。在 (2) 补回 $w_F,\mu$ 的贡献，所有单位向量张成 $N$ 维，得到更细的
$$
        N\le w_0+2a+p(d+2a+2pH).
$$
代入 $a\le H$ 和 $p\le t+a$，仅这一步就有 $m\le N/2+O(C)$ 时的立方根下界。但这样把 $v$ 的所有方向都乘以 $p$ 会多计。要得到 (1)，还要区分这些方向在门集合上的支撑。

## 5　零块也能单独计数

若要知道哪些 $j$ 在所选点可能有 $y_j\ne0$ **但** $M_j=0$，其并集至多有 $\binom H2$ 项。为每个这种 $j$ 改变两个新变量，分别得到 $\dot w^{(1)},\dot w^{(2)}\in\mathcal K$。在 $j$ 之前两者各块都平行于相应的 $M_l$，在 $j$ 处则组成可逆二阶矩阵，见 (5)。逐块取两向量的行列式，仍以 $j$ 为首个非零坐标。这个交替双线性映射通过 $\bigwedge^2\mathcal K$ 分解，维数至多 $\binom H2$。因此在所有目标上，实际取值的 $y$ 共有不超过 $pH+\binom H2$ 个可能支撑位置。不声称它们作为多项式的支撑也满足此界。

## 6　先投影到主元补集再计维数

取 $\mathcal P$ 为所有指定目标在所选点有 $y_j\ne0$ 的门的并集，取 $I=G\setminus\mathcal P$。上面两个主元论证合给
$$
                   |\mathcal P|\le pH+\binom H2 .
$$
以下一步把总通信的幂次从立方根提高到平方根。令
$$
 T_I(z,\lambda)=(D^{\mathsf t}z+V^{\mathsf t}\lambda)_I,\qquad
 Z_I=T_I(\ker B^{\mathsf t}).
$$
**断言。** $\operatorname{im}T_I=Z_I$。事实上，每个目标 $i$ 取在其所选点上的 $b_i=(w,\mu)$，满足
$$
           B^{\mathsf t}b_i=e_i,\qquad T_I b_i=y_I=0.
$$
因而任意向量 $b$ 都可减去 $\sum_i(B^{\mathsf t}b)_i b_i$ 落到 $\ker B^{\mathsf t}$，$T_I b$ 却不变。所选点可各不相同，矩阵 $T_I$ 和 $B$ 是固定的。于是
$$
 \dim\operatorname{im}T_I\le \dim\ker B^{\mathsf t}=2m+d-N=H+d-w_0 .
$$
对任一目标有 $v_I=T_I(z_L-z_R,\lambda_L-\lambda_R)$。在该点 $w_I=M_Iv_I$，$M_I$ 的线性包维数至多 $p$，故所有 $w_I$ 的线性包维数至多 $p(H+d-w_0)$。在 $\mathcal P$ 上直接数 $w$ 的标量坐标，至多 $2|\mathcal P|$ 个，**不乘 $p$**。再补上 $F$ 和 $W$ 的贡献，由 (2)
$$
 \begin{aligned}
 N&\le w_0+2a+2|\mathcal P|+p\dim Z_I\\
  &\le w_0+2a+H(H-1)+p(3H+d-w_0).
 \end{aligned}                                                     \tag{8}
$$
用 $a\le H,\ p\le t+a$ 即得 (1)。此处不能仅取 $\mathcal P=P_*$，因为 $M_j=0$ 时 $y_j$ 仍可能非零，导致 $T_I b_i=0$ 这一步失去依据。也不能直接断言 $v_I=0$。即使所有 $y$ 在 $I$ 上都为零，两次代入的反向系数之差仍能在 $Z_I$ 中变化。

## 7　主元并集 $pH$ 可以取等

令 $a,b$ 为任意正整数，这一段单独用它们表示行数和列数。数据库由三张 $a\times b$ 矩阵 $X,B,Z$ 组成。每台在收到两向量 $u,v$ 后回复
$$
          Y_{hl}=Z_{hl}+(X_{hl}+u_l)(B_{hl}+v_l),\qquad
          S_h=\sum_l B_{hl}.
$$
只用 $ab$ 个乘法，全是增加两维的门。$W$ 秩为 $ab+a$，故 $H=a$。对第 $j$ 列任何一项的请求，用独立均匀原生掩码作左查询，右侧增量为 $(\mathbf1-e_j,e_j)$。两台完整边缘均匀。取右减左，在列 $j$ 减去 $u_j$ 得到 $X_{hj}$，其余列 $l$ 减去 $v_l$ 得到 $B_{hl}$。由 $S_h$ 补回 $B_{hj}$，从 $Y_{hj}$ 减去乘积即得 $Z_{hj}$。所有有限域上逐种子成立。

取回 $Z_{hj}$ 时，仅左输出的 $Y_{hj}$ 直接加一次，重建中其余 $Y$ 的出现都经由两台之差。因此两次调用的乘积反向系数之和 $y$ 恰为该门的单位向量。相反输入处 $M_{hl}$ 由对应列的增量交换再乘 $-1/2$ 得到，每块非零，所有 $b$ 种增量线性独立，$p=b$。于是 $|P_*|=ab=pH$。例子有很长的下载，只校准 (6)，不说明 (8) 的其余项紧。

[复核程序](pivots.py)使用精确模素数运算，检查不同目标的方向主元、零块情形以及相反输入处的线性包。另见[原输出](pivots.log)。[补集检查](complement.py)对各目标选不同的系数提升，核算整空间和核在 $T_I$ 下的像、支撑块与剩余块的维数分账，并在含两类主元及普通点乘块的直和协议上检查实际参数，见[日志](complement.log)。
