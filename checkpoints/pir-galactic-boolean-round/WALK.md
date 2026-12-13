# 合并许多求值路径时，额外的任意比特能替代多少次测量

想把许多虚拟服务器的求值叠在一起。每台先给一组不同维数的仿射子空间和，再给少量不受任何限制的稠密校正值。客户端可以联合使用全部子空间和，校正值也可以随库非线性变化。以下给出这种合并的一个障碍。[应用和确切算例](FLATS.md)在另一文件。它**不排除**一般合并，也不是一般双服务器通信下界的改进。

## 1　有两类信息的单轮协议

库 $X\in\mathbb F_2^N$，下标 $i\in[N]$。一轮两台，查询与库无关，完整视图的单台两两 TV 上界为 $\delta_L,\delta_R$。取独立服务器私币或确定性回复。每台至多 $2^u$ 个查询名。给每个本地名字 $q$ 固定一个二元行空间 $A_q\le\mathbb F_2^N$，把它的一组基对库做内积，所得列表记作 $l_q(X)$。在下界中放宽回复如下。

1. 直接给出 $l_q(X)$。这里不限制原方案是如何压缩或使用它的。
2. 再给一个任意字母 $z_q$，字母表大小不超过 $D$。可依全库和本地查询选这个字母。若用 $t$ 位，取 $D=2^t$。

若实际回复可由这两项产生，就可以研究上述放宽。免费给第一项只用于下界，若要实现协议，两部分发出的所有位都要收费。给定完整客户端种子 $e$，选中的边为 $(q,r)$，右端名字用 $r$ 表示。分数是 $[-1,1]$ 内的任意函数
$$
 B_e(l_q,z_q,l_r,z_r).
$$
输出位 $b$ 记作 $(-1)^b$，可识别的擦除记作零。设逐库逐目标期望乘上 $(-1)^{X_i}$ 后至少为 $\beta_0$，令 $\beta=\beta_0-\delta_L-\delta_R>0$。例如逐点错误 $\epsilon$、无擦除时取 $\beta_0=1-2\epsilon$。也允许只在均匀库、均匀目标上有这个平均优势。

在任意特征二的域 $K$ 上选两族列 $v_i,w_i\in K^d$，分别满足平衡性。即对任意子空间 $S\le K^d$，
$$
  \Pr_{i\ \mathrm{uniform}}[v_i\in S]\le\dim S/d,\qquad
  \Pr_{i\ \mathrm{uniform}}[w_i\in S]\le\dim S/d.                \tag{1}
$$
令
$$
 M(a)=\sum_{i=1}^N a_i v_i w_i^\top\qquad(a\in\mathbb F_2^N).
$$
在左名字取 $S_q=\sum_{a\in A_q}\operatorname{im} M(a)$，右名字取 $S_r=\sum_{a\in A_r}\operatorname{im} M(a)^\top$。全部 $\dim S_q,\dim S_r$ 至多 $R$。和只需对基取。注意一侧管列，另一侧管行。测试的秩与子空间都在 $K$ 上，下面关于分数的矩阵、内积及特征值则在实数上。

令 $m\le 2^{u+1}D$ 为两个参考边缘支持的名字总数乘 $D$。用自然对数定义
$$
 k=\left\lceil \sqrt{2D/\beta}\,\ln(256 mD^2/\beta^2)\right\rceil,\qquad
 k_0=\lceil\ln(2m)\rceil .
$$

**定理。** 对任意联合译码，
$$
 \boxed{ d < 20D\,[R+(2R+1)k]/\beta^2 .}                      \tag{2}
$$
若分数是左右两个本地值之积，两个值都在 $[-1,1]$，可各自依赖完整客户端种子、目标及各自的 $(l,z)$，则
$$
 \boxed{ d < 144D\,[R+(2R+1)k_0]/\beta^2 .}                   \tag{3}
$$
允许随机混合这些乘积。两边比特各自任意处理后异或属于此例，即使每边把列表的所有位都读完。第 5 节还有更一般的条件。式 (2) 约付 $D^{3/2}$，式 (3) 约付 $D$。没有证明这个差别必要。$R=0$ 时一般分数请直接用 [READOUT](READOUT.md)，那时也只付一次 $D$。

与 [TESTSPACE](../pir-tensor-transfer-round/TESTSPACE.md) 相比，这里两台都可以加上任意非线性字母，代价对额外**位数**指数增长。若一侧根本没有额外字母，那里可直接限制另一侧的实际总回复长度，往往更强。两者都以标签上的乘法作检验。若不把额外字母分开，一条稠密测量就可能使 $R=d$。

## 2　实矩阵和它的二阶矩

按 [READOUT 第 2.1 节](READOUT.md) 先取一个参考目标的两个查询分布 $\pi$，左名和右名分开标记，故各侧 $\pi$ 的和分别为一。去掉零质量名字。每个目标按比例删去超过左边缘的质量，再删去超过右边缘的质量，保留次概率测度 $\mu_i$，损失至多 $\delta_L+\delta_R$。只保留未删掉的真实实验。给每条边权重 $\lambda_e=\mu_i(e)/N$，这里及以下也可用积分。给定 $X$，把 $B_e$ 看成 $D\times D$ 的实矩阵，两个列表已代入，行列仍分别以两台的额外字母编号，空缺位置补零。

定义对称矩阵 $H(X)$，同侧块为零，左右块是
$$
 H_{qr}(X)=\frac1{\sqrt{\pi_q\pi_r}}
       \sum_{e:q,r}\lambda_e\,(-1)^{X_i}B_e .
$$
定义块对角矩阵 $V(X)$，
$$
 V_q=\pi_q^{-1}\sum_{e:q}\lambda_e B_e B_e^\top,\qquad
 V_r=\pi_r^{-1}\sum_{e:r}\lambda_e B_e^\top B_e .              \tag{4}
$$
取 $\phi_X(q)=\sqrt{\pi_q/2}\,\mathbb E[\mathbf e_{z_q}\mid X,q]$，右端同样。由独立私币、边缘支配、凸性和逐项有界，
$$
 \|\phi_X\|\le1,\quad
 \mathbb E_X\phi_X^\top H\phi_X\ge\beta,\quad
 \phi_X^\top V\phi_X\le D .                                    \tag{5}
$$
确实，(4) 的每个对角元至多 $D$，取基向量凸组合即可。又有 $0\preceq V\preceq D^2 I,\ \|H\|\le D$。后者把每个分量先除以 $\sqrt{\pi_q}$，在各边用 $2ab\le a^2+b^2$，再用两边的边缘支配。

## 3　短乘积的频率与一步估计

把向量 $f(X)$ 放入均匀库的实 $L^2$ 空间，内积 $\langle f,g\rangle=\mathbb E_X f^\top g$，相应范数写 $\|f\|$。令 $\mathcal F_h$ 是只用二元 Walsh 频率 $a$ 满足 $\operatorname{rk} M(a)\le h$ 的子空间。任意只看 $l_q(X),l_r(X)$ 的函数，其频率在 $A_q+A_r$，因为在这两个表的公共核陪集上为常数。因此乘 $H$ 使 $h$ 最多增加 $2R+1$，乘 $V$ 最多增加 $2R$。这是逐项的秩次可加性，不需要不同步之间独立。

在块 $q$ 和目标 $i$ 上取正交投影 $P_{iq}$，保留满足
$$
 v_i\in S_q+\operatorname{im} M(a)
$$
的频率。右块 $r$ 的 $P_{ir}$ 则用 $w_i\in S_r+\operatorname{im} M(a)^\top$。若左频率 $a$ 和右频率 $b$ 在乘 $(-1)^{X_i}B_e$ 时有非零矩阵元，必有
$$
 v_i w_i^\top=M(a)+M(b)+M(c_q)+M(c_r),\qquad
 c_q\in A_q,\quad c_r\in A_r .                                \tag{6}
$$
所以**至少一个投影保留了它的一端**。否则对左、右各选一个线性泛函，分别杀掉对应的两个空间，在 $v_i,w_i$ 上都非零。对 (6) 左右收缩即矛盾。这是需要秩一目标的地方。

记 $\sigma=(h+R)/d$。在 $f\in\mathcal F_h$ 上，按 Parseval 和 (1)，
$$
 \sum_e\lambda_e\left(\|P_{iq}f_q\|^2/\pi_q+
                       \|P_{ir}f_r\|^2/\pi_r\right)
             \le\sigma\|f\|^2 .                                \tag{7}
$$
这里每个目标的每个名字权重至多 $\pi_q/N$，并未声称给定一整条边后目标仍均匀。

在每条边用 (6) 把双线性型展开成保留左端、保留右端、减去两端都保留的三项。前两项用 Cauchy–Schwarz，一组因子是 (7)，另一组是 (4) 测得的 $\langle f,V f\rangle$。最后一项用 $\|B_e\|\le D$ 和 (7)。包括对称块的系数二，得到
$$
 |\langle f,H f\rangle|
 \le 2\sqrt{\sigma}\|f\|\sqrt{\langle f,V f\rangle}
                     +D\sigma\|f\|^2 .                         \tag{8}
$$
投影只作用于输入或输出频率。不能假设它与一般的 $B_e$ 交换，也不能假设真实的 $\phi_X$ 属于 $\mathcal F_h$。

## 4　从逐点优势到任意联合译码的界

令 $T=H-\beta V/(4D)$，则所有特征值在 $[-2D,D]$ 内。由 (5) 得 $\mathbb E_X\phi_X^\top T\phi_X\ge 3\beta/4$，故
$$
 \Pr_X[\lambda_{\max}(T)\ge\beta/2]\ge\beta/(4D).
$$
这只需平均优势。即使最大特征值为负，二次型仍非正。

取 $h=(2R+1)k$。若 $\sigma\le\beta^2/(20D)$，则由 (8) 配方可得
$$
 \langle f,T f\rangle\le (D+4D/\beta)\sigma\|f\|^2
                       \le(\beta/4)\|f\|^2\quad(f\in\mathcal F_h).
$$
任意实多项式 $p$ 次数不超过 $k$ 时，$p(T)$ 的各列均属 $\mathcal F_h$，从常向量开始逐次乘即可。对各列求和，
$$
 \mathbb E_X\operatorname{tr}\big((T-\beta I/4)p(T)^2\big)\le 0. \tag{9}
$$
取 $p(x)=\mathcal T_k(1+(x-\beta/4)/(2D))$，$\mathcal T_k$ 为第一类 Chebyshev 多项式。$[-2D,\beta/4]$ 上 $|p|\le1$，故全部负项绝对值合计至多 $3Dm$。在 $x\ge\beta/2$ 上
$$
 p(x)\ge\tfrac12\exp(k\sqrt{\beta/(8D)}).
$$
这里 $\operatorname{arcosh}(1+y)\ge\sqrt y$ 对 $0\le y\le1$ 成立，从 $\cosh s$ 的级数即得。因此正项期望至少为
$$
 \frac{\beta^2}{64D}\exp(2k\sqrt{\beta/(8D)})\ge 4Dm,
$$
与 (9) 矛盾，证明 (2)。若直接把每个分数矩阵都按算子范数 $D$ 处理，所得 $D^2$ 会大于这里的 $D^{3/2}$。

## 5　本地可控制二阶矩时

假如有正半定块 $W_q(X)$，只依赖本地 $l_q(X)$，满足
$$
       V\preceq W,\qquad \phi_X^\top W\phi_X\le D              \tag{10}
$$
（第二式也可逐个本地对角元至多 $D$ 来保证），就可在乘矩阵之前归一化。对乘积分数写 $B_e=b_e(l_q)c_e(l_r)^\top$。由 $\|c_e\|^2\le D$，左块可取
$$
 W_q=\frac D{\pi_q}\sum_{e:q}\lambda_e b_e(l_q)b_e(l_q)^\top .
$$
右块对称。各坐标绝对值至多一，故 (10) 成立。即使 $V$ 自身并非本地函数，这些上界仍是本地的。

令 $P=(I+W/D)^{-1/2}$，$J=PHP$。取的是逐库实正定平方根。每块 $P_q$ 仍只看本地列表。故乘 $J$ 使频率秩至多增加 $2R+1$，不需再加两次 $R$，因为同一块上的频率可合并。又 $P_q$ 与 $P_{iq}$ 交换，原因是对 $c\in A_q$，
$$
 S_q+\operatorname{im}M(a+c)=S_q+\operatorname{im}M(a)
$$
（右端同理换成转置）。所以将 $f$ 换成 $P f$ 时，(7) 的右边仍可取原来的 $\sigma\|f\|^2$。由 $PVP\preceq D I$ 及 (8) 的证明，
$$
 |\langle f,Jf\rangle|\le (2\sqrt{D\sigma}+D\sigma)\|f\|^2
 \qquad (f\in\mathcal F_h).
$$
取 $h=(2R+1)k_0$。上式限制了 $J$ 压缩到 $\mathcal F_h$ 的自伴算子范数。从各常列开始的前 $k_0$ 次乘法均未离开该空间，故
$$
 \mathbb E_X\operatorname{tr} J^{2k_0}
     \le m (2\sqrt{D\sigma}+D\sigma)^{2k_0}.
$$
另一方面 $\|P^{-1}\phi_X\|^2\le2$，由 (5) 和 Jensen，左端至少 $(\beta/2)^{2k_0}$。因 $m^{1/(2k_0)}<2$，若 $\sigma\le\beta^2/(144D)$ 则两式冲突。这证明 (3)。对一般联合分数直接取 $W=V$ 并不行，邻居的列表也出现在 (4)，矩阵求逆可能产生长乘积。

## 6　额外字母很长但只读其中少数位

还可以把 $D$ 换成实函数空间的维数上界。对每个本地 $q,l_q$ 固定实函数空间 $E_{q,l_q}$，定义在额外字母上，维数介于 $1,D$。对任意两份列表，要求分数作为两个额外字母的函数属于相应的张量积，并且在两份额外字母的笛卡尔积上绝对值至多一。

按 [READOUT 第 2.2 节](READOUT.md) 选取基，令评价列归一化为 $p(z)$，$\|p(z)\|\le1$，对设计分布有 $\mathbb E pp^\top=I/D$，补零前只在实际维数上取恒等阵。写分数为 $p(z_q)^\top B_e p(z_r)$。在相应两个设计分布上先对一个字母取平方均值，再对另一个取，得
$$
 \|B_e p(z_r)\|^2,\ \|B_e^\top p(z_q)\|^2\le D,\qquad
 \|B_e\|_{\mathrm F}^2\le D^2 .
$$
矩阵可能依赖两个列表，但没有别的库依赖。用 $p$ 代替 $\mathbf e_z$ 就有 (5) 及所需范数界，故 (2) 不变。若每个乘积的两个因子本身分别在相应空间内且各自绝对值至多一，系数向量 $b_e,c_e$ 的范数至多 $\sqrt D$，在实际 $p$ 上的值至多一，(10) 的同一构造成立，故 (3) 也不变。

例如每边另发 $b$ 位，容许客户端读完两份列表之后继续两边交错自适应读，每边额外至多 $j$ 位，则 (2) 可取 $D=\sum_{\ell=0}^{\min(j,b)}\binom b\ell$。把每个叶路径按读到的位及其补展开即可。若仅诚实路径有这个限制，先在超限时截断为零。这里只涉及单轮收齐回复后的自适应读位。所有这些下界都不允许把用库相关信息挑选的下一轮上传当作一条独立于库的边。
