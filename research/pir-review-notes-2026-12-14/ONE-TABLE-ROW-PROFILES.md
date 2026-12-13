# 通过｜双服务器 PIR 的单表等价与非线性行函数下界

**ONE-TABLE 通过。** 在同时单轮、两份完整副本、只保护用户目标、允许非一致公开表和无限本地计算的模型里，删标记检验与目标通信阶的存在性**双向等价**。可以同时要求常数阈值、所有例子未被标记、计数目标及其验证站点在例子之外、单独观察的偏差极小。加强版成立于渐近的存在性层面，不能原地加强一张指定的表。

**ROW-PROFILES 通过。** 共同子集和编码能同时约束不同目标行选取的不同伙伴，原式 (3) 的常数成立。方阵上的 $\Omega_g(N^{1/8})$ 是一条有条件的真实下载下界。直接的位数推论适用于一端在每个查询处用**同一个行函数配不同行的整数权重**，并按群字母表位宽支付原始群值的情形。任意逐行函数须回到 $s,d,R$ 三个预算。把压缩后的答长代入原始位宽一般会得到错误结论。

**需要澄清的地方。** 固定宽度时两条主证明无需改参数。若把短串自身的长度也作为免费可见信息，熵的位数上界须按字母表修正。仓内小例的日志没有列出单点表的整份流，算子断言也没有直接验证等式的全部内容。下文给出补法、独立复跑和反例。两条结果都没有给出达到目标阶的新正例。本报告只评估证明与最接近的公开文献，不作首创性认定。

## 1. 版本、模型与结论的精度

复核日期为 2026-12-14。固定 [提交 b6ab6f438c30333d93135388bf344ce129eebcad](https://github.com/FanShuwi/arithmetic-pir-research/commit/b6ab6f438c30333d93135388bf344ce129eebcad)，[目录](https://github.com/FanShuwi/arithmetic-pir-research/tree/b6ab6f438c30333d93135388bf344ce129eebcad/checkpoints/pir-tensor-transfer-round) 为 `checkpoints/pir-tensor-transfer-round/`。按提交 SHA 直接读取 GitHub 文件对象，完整阅读 [ONE-TABLE.md 第 1–88 行](https://github.com/FanShuwi/arithmetic-pir-research/blob/b6ab6f438c30333d93135388bf344ce129eebcad/checkpoints/pir-tensor-transfer-round/ONE-TABLE.md#L1-L88) 和 [ROW-PROFILES.md 第 1–139 行](https://github.com/FanShuwi/arithmetic-pir-research/blob/b6ab6f438c30333d93135388bf344ce129eebcad/checkpoints/pir-tensor-transfer-round/ROW-PROFILES.md#L1-L139)，包括最后的线性情形、校准例和 Walsh 频谱例。该提交的增量只涉及 CHOICE、RESULT、ROW-PROFILES，单看增量会漏掉整篇 ONE-TABLE 和大部分 ROW-PROFILES。

| 取回文件 | 行数 | 字节 | 重算并与 GitHub 比对相符的 Git blob SHA-1 |
|---|---:|---:|---|
| ONE-TABLE.md | 88 | 10957 | `306ff4347b4d93caffef3cbcf919879da48929af` |
| ROW-PROFILES.md | 139 | 15141 | `346b20fafe26beb149c53b88783f13afae5fa02c` |
| PRIOR.md | 297 | 114442 | `c793943e74b2d563fd4e7b8b852c121bcfaccde9` |
| CHOICE.md | 47 | 7491 | `03ef4afad34d9aca3b26e96b3ad8eee0db402842` |
| REPLAY.md | 186 | 33231 | `ffd41103ae832a41c1fe6859abc4ec141fef9ff1` |
| rowprofiles_check.py | 141 | 6409 | `0c6358ff168acadd8e2dd3bb2a0207d8977f64bb` |
| rowprofiles.log | 9 | 555 | `68ffe9383debdac234cae18b80dcc64952b6f014` |
| SIMULTANEOUS.md | 114 | 16476 | `a867a22e5077fb06862f1d537bc5885b4ac25ce7` |

两份正文按原始字节计算的 SHA-256 如下。

- ONE-TABLE.md　`eb19dc69502e9b4857ae949088193f14373f05101c8dcdd59d4159aef1721401`
- ROW-PROFILES.md　`4e7c01d5a5ac60e43e728094809f19c3143c38721d9757f878ed0fdb39edf4ba`

伴随材料中通读 CHOICE、检查程序和日志，按题核对 PRIOR 第 292–297 行、REPLAY 第 3–15、186 行及复跑脚本。调用 [SIMULTANEOUS §1](https://github.com/FanShuwi/arithmetic-pir-research/blob/b6ab6f438c30333d93135388bf344ce129eebcad/checkpoints/pir-tensor-transfer-round/SIMULTANEOUS.md#L3-L18) 的已核结论。其 blob 与 [bcc3f6e9 版本](https://github.com/FanShuwi/arithmetic-pir-research/blob/bcc3f6e96a1e997cbfb2c1e4e1b0707d46743cd5/checkpoints/pir-tensor-transfer-round/SIMULTANEOUS.md) 完全相同，本次未重证该定理。

### 1.1 统一约定

两台诚实、不串通、无通信的服务器各存 $X\in\{0,1\}^N$，用户无库相关提示，在收到任一回复前发出两条请求。服务器联合随机带独立于输入和用户带，彼此可相关。允许用户看到附加库位。公开描述与本地时间、空间不计入通信。以四个方向各自最坏位数求和为 $C$，若只给出单次最坏总长则相差至多常数因子。除 $\ln$ 外用二进制对数，熵和互信息以位计，KL 散度另注明单位。

写 $n=\lceil\log_2 N\rceil,\ a=\log_2 n$。目标为 $\log_2 C=o(a^2)$。在独立均匀的库、目标上设平均错误为 $\epsilon$，单端查询分布的最大两两 TV 上界为 $\zeta_A,\zeta_B$，定义 $g=1-2\epsilon-\zeta_A-\zeta_B$。完整视图的 TV 上界可投影到请求。以下将“$v$ 位”按至多 $2^v$ 种值理解，变长例外见 §3.3。对固定目标位 $X_i$ 及观察 $Y$，令

$$
b_i(Y)=\mathbb E\left|\mathbb E[(-1)^{X_i}\mid Y]\right|.
$$

最优预测成功率为 $(1+b_i(Y))/2$。写 $p(Y)=\Pr(X_i=1\mid Y)$，逐条件值应用二元 Pinsker，再用 Jensen。二元熵的两条弦给出 $H_2(p)\ge1-|1-2p|$。故

$$
\frac{b_i(Y)^2}{2\ln2}\le I(X_i;Y)
=1-\mathbb E H_2(p(Y))\le b_i(Y). \tag{A}
$$

若 $Y$ 含 $Y'$ 的全部信息，互信息和最优偏差均不会降低。对独立公平位还有 $\sum_i I(X_i;Y)\le I(X;Y)\le H(Y)$。

## 2. ONE-TABLE 的量词与必要性

### 2.1 一张表和一份例子

取 $M\ge1$ 个函数 $B_q$，每个值宽 $w$ 位，$u=\lceil\log M\rceil$。列表 $L=((j_1,h_1),\ldots,(j_k,h_k))$，$0\le k\le t$，规定

$$
T_L(X)=((X_{j_r}, B_{h_r}(X)))_{r=1}^k.
$$

记 $h_0=\lfloor\lambda N\rfloor$。基本检验的精确形式为

$$
\forall(D_q)_{q=1}^M,\quad |D_q|\le h_0,\quad
\exists L,\quad
\left|\{i:\exists q,\ i\notin D_q,\ b_i(T_L,B_q)\ge\gamma\}\right|
\ge h_0+1. \tag{B}
$$

对手看完表后可以协调所有标记。标记针对站点和目标的关联，不能按真实库变化。$L$ 可以依赖整套标记，不能按库、目标或验证站点分别重选。验证站点可以依赖目标。计的是不同目标的个数。基本版允许例子本身被标记。$T_L(X)$ 是执行时要传输的回答，用户没有预先得到它。

**待证等价。** 在上述模型下，以下三条对随 $N$ 增长的族等价。

1. 有完美私密、所有库和目标及每条有限公平随机带都正确的同时单轮协议，$\log C=o(a^2)$。
2. 有满足 (B) 的表，且 $\log(2+u+w+t+1/\lambda+1/\gamma)=o(a^2)$，其中 $0<\lambda,\gamma<1$。
3. 有满足同样量级的表，取 $\lambda=1/4,\gamma=1/2$，还可同时要求每个例子 $j_r\notin D_{h_r}$，计数的 $i$ 不在 $\{j_r\}$，相应验证 $q$ 不在 $\{h_r\}$，并且 $b_i(T_L), b_i(B_q)\le N^{-1/6}$。

以下证明 $1\Rightarrow3\Rightarrow2\Rightarrow1$，并复核原文在有噪起点下给出的定量必要条件。

### 2.2 从实际请求得到同一 A 名字

对应 ONE-TABLE 第 35–37 行。按联合分布固定两台服务器的随机带，使均匀输入上的平均有符号分数至少为 $1-2\epsilon$。同时请求且用户带独立保证查询律不变。此处只用一次平均，不要求固定后逐库维持成功率。

固定请求 $\ell,q$ 和目标 $i$ 后，用户剩余随机性与库无关。对每个可能的用户读出，最优确定性读出都至少同样好。令 $Z=b_i(A_\ell,B_q)$，则 $\mathbb E Z\ge1-2\epsilon$。由于 $Z\le1$，好边 $E=\{Z\ge g/2\}$ 满足

$$
\Pr(E)\ge1-2\epsilon-g/2=g/2+\zeta_A+\zeta_B. \tag{C}
$$

这里有一个反复用到的估计。若端点 $s$ 的每个名字 $y$ 分别关联集合 $U_y$，各至多 $h$ 个目标，取任一参考目标对应的边缘律 $\nu_s$，则

$$
\Pr(i\in U_{Q_s})
\le \frac1N\sum_i\nu_s\{y:i\in U_y\}+\zeta_s
\le h/N+\zeta_s. \tag{D}
$$

任意给定右端标记后，用 (D) 去掉 B 端至多 $\lambda+\zeta_B$ 的概率质量。剩余好边质量至少为 $g/2-\lambda+\zeta_A$。对每个 $\ell$ 取其存在未标记好伙伴的目标合集，再用 (D) 于 A，得到某个 $\ell$ 覆盖至少 $(g/2-\lambda)N$ 个目标。全程未使用“已知对方请求后的隐私”。也没有对每条边分别挑最有利的服务器币。

### 2.3 互信息增量如何同时替代所有好伙伴

固定这一个 $A=A_\ell$，以及全部待保留的 $(i,q)$。只需它们满足 $I(X_i;A,B_q)\ge2\rho$。从空列表开始，若仍有一对满足 $I(X_i;T,B_q)<\rho$，追加 $(X_i,B_q)$。选择过程只读取分布及公开函数。每步都有

$$
\begin{aligned}
I(A;T,B_q,X_i)-I(A;T)
&=I(A;B_q\mid T)+I(A;X_i\mid T,B_q)\\
&\ge I(X_i;A,T,B_q)-I(X_i;T,B_q)\\
&\ge I(X_i;A,B_q)-I(X_i;T,B_q)>\rho .
\end{aligned} \tag{E}
$$

总增量至多 $H(A)\le v$，可取 $t\le\lfloor v/\rho\rfloor$。若 $v/\rho$ 为正整数，严格增量实际还排除了正好这么多步。停止时对所有原有好伙伴都成立 $b_i(T,B_q)\ge I(X_i;T,B_q)\ge\rho$。被选过的目标已经明文在 $T$ 中，后来增加的观察也不会破坏先前的结论。

对有噪起点，$Z\ge g/2$ 由 (A) 给出 $I\ge g^2/(8\ln2)>g^2/8$。取

$$
\rho=\gamma=g^2/16,\qquad \lambda=g/8,
$$

则 $(g/2-\lambda)N=3gN/8>\lambda N$，得到严格的 (B)。取整不会吞掉右侧的严格差距。只从未标记的好边中追加，故例子本身亦可未标记。

### 2.4 完美起点的四个加强条件可以并存

固定完美协议的服务器带。对有正概率的请求三元组，读出能逐库正确，故互信息为一。若以概率一正确为起点，有限个库和目标的满测度事件可先取交，且同一对请求上的任一适用读出规则都可固定。此处取 $\rho=1/2$，不沿用有噪估计中的 $1/16$。

令 $\eta=N^{-1/6}$。先在每个 $D_q$ 之外额外屏蔽 $b_i(B_q)>\eta$ 的目标。由 (A) 和各库位独立，每个站点新增目标数至多

$$
2(\ln2) H(B_q)\eta^{-2}\le 2(\ln2)wN^{1/3}.
$$

把所有实际出现的边都视为好边，用两次 (D) 且 $\zeta_A=\zeta_B=0$。某个 A 名字至少覆盖 $N-\lfloor N/4\rfloor-2(\ln2)wN^{1/3}$ 个剩余目标。从这些边用 (E) 选至多 $2v$ 个未标记例子，使这些边的偏差同时达到至少 $1/2$。共同列表满足 $H(T)\le2v(w+1)$。再删掉 $b_i(T)>\eta$ 的目标，最终目标数至少为

$$
N-\lfloor N/4\rfloor
-2(\ln2)\big(w+2v(w+1)\big)N^{1/3}. \tag{F}
$$

目标阶下 $v,w\le2^{o(a^2)}=N^{o(1)}$，所以 (F) 为 $(3/4-o(1))N$，充分大时严格超过 $N/4$。每个例子目标在 $T$ 中可直接读出，故已被删除。若验证站点在例子中，$B_q$ 已由 $T$ 决定，因而 $b_i(T,B_q)=b_i(T)\le\eta<1/2$，矛盾。此处要用充分大的 $N$，特别是 $N>64$。每个保留目标的所选验证站点还通过了第一道低偏差筛选。

保留原 B 表时 $u$ 不超过其定宽请求位数，$t\le2v$，给出 $1\Rightarrow3$。去掉附加约束立即给出 $3\Rightarrow2$。

**加强的边界。** 一站直接回全库、$t=0$ 的表在常数阈值下通过基本检验，但 $b_i(B_q)=1$，不通过低偏差条件。它只说明对指定表不能逐字加强。固定阈值也不能随意提高，例如偶数 $N$ 且 $\lambda\ge1/2$ 时，所有站点同禁一半目标便使严格门槛不可达。原文的结论允许先从弱表构造协议，再从协议取新表。


## 3. ONE-TABLE 的充分性、成本与线性情形

### 3.1 从不可覆盖到严格正质量

对应 ONE-TABLE 第 58–72 行。图的左顶点为所有长度至多 $t$ 的列表，右顶点为全部站点。若 $b_i(T_L,B_q)\ge\gamma$ 就放一条 $i$ 色边。对右侧任一禁色方案，未被右侧覆盖的边迫使左顶点 $L$ 禁止的最小集合，恰是余下邻边的不同颜色集合。因此 (B) 等价于不存在一种双侧禁色方案，使每顶点至多禁 $h_0$ 色而覆盖所有边。这里用的是**基本检验**。即使最初拿到加强版，也先忘掉额外限制，尤其不能把随标记变化的可选列表直接当作一张固定图。

令 $r,s$ 为左右两个概率分布，$z_{Lqi}\ge0$ 只在有边处取值。原规划为

$$
P=\max\sum_{L,q,i} z_{Lqi},\qquad
\sum_qz_{Lqi}\le r_L\quad(\forall L,i),\qquad
\sum_Lz_{Lqi}\le s_q\quad(\forall q,i). \tag{G}
$$

约束对每个颜色单独成立，但 $r,s$ 在所有颜色间共用。定价 $c_{Li},d_{qi}\ge0$ 后，拉格朗日式为

$$
\sum_{L,q,i}(1-c_{Li}-d_{qi})z_{Lqi}
+\sum_Lr_L\sum_i c_{Li}+\sum_qs_q\sum_i d_{qi}.
$$

对无上界的非负 $z$ 取上确界要求每条边 $c_{Li}+d_{qi}\ge1$。再在两个单纯形上分别取最大值。因此

$$
P=\min_{c,d}\left(\max_L\sum_i c_{Li}+\max_q\sum_i d_{qi}\right). \tag{H}
$$

图有限，零流可行，每色总流至多一，故 $P\le N$。由有限线性规划强对偶，最优值一致且可取到。若右式至多 $\lambda N/2$，每侧每个顶点的价格和都至多 $\lambda N/2$。将价格**至少** $1/2$ 的颜色标出，每个顶点数量至多 $\lfloor\lambda N\rfloor$，每条边都被覆盖。等号时仍能覆盖，故检验通过必有 $P>\lambda N/2$。

两个取整细节可分别检查。

- 价格等于 $1/2$ 时必须计入，否则两端各 $1/2$ 的边可能漏掉。
- 检验中的“超过”也有作用。取 $N=4,\lambda=1/4,t=0$，一站只发 $(X_1,X_2)$。最坏标记后恰有一个目标可用，若准许“至少一个”便通过，但左右各禁一个颜色确实能覆盖。这反驳的是改写后的覆盖等价。

交叉校验还可不用固定半阈值。记 (H) 两个最大值为 $A_*,B_*$。若 $0<A_*+B_*<h_0+1$ 且两者都正，按 $A_* /(A_*+B_*)$ 与 $B_* /(A_*+B_*)$ 取阈值，每顶点的标记数仍至多 $h_0$。若一侧最大值为零，只在另一侧按价格一标记即可。空图不能通过。因此甚至有 $P\ge h_0+1$。原文的较弱严格界足够使用。

### 3.2 补全共同边缘，恢复四向最坏界

对每个 $i$ 写 $p_i=\sum_{L,q}z_{Lqi}$、$a_{Li}=r_L-\sum_qz_{Lqi}$、$b_{qi}'=s_q-\sum_Lz_{Lqi}$。两份非负缺口总量均为 $1-p_i$。当 $p_i<1$ 时定义

$$
\mu_i(L,q)=z_{Lqi}+\frac{a_{Li}b_{qi}'}{1-p_i}. \tag{I}
$$

若 $p_i=1$ 则直接取 $z$。对 $q$ 求和得到 $r_L$，对 $L$ 求和得到 $s_q$。用户私下保留抽到哪一部分的标志，即使同一对请求在两部分都有质量也无歧义。第一部分用最优读出，第二部分公平猜测。两端分别只看到自己的请求和确定性库函数，固定库下的完整视图均与目标无关。含标志的联合请求分布无须对两个服务器的合谋保密。

中间协议的平均有符号分数满足

$$
g_{\mathrm{mid}}=\frac1N\sum_{i,L,q}z_{Lqi}b_i(T_L,B_q)
\ \ge\ \gamma P/N\ >\lambda\gamma/2 .
$$

可能有 $p_i=0$，所以这里只保证均匀平均。取固定阈值 $1/4,1/2$ 时，原证明已给出 $g_{\mathrm{mid}}>1/16$，即成功率严格大于 $1/2+1/32$。不能把见证边上的 $3/4$ 直接当成所有目标的成功率。

列表数至多 $\sum_{k=0}^t (NM)^k\le(1+NM)^t$。中间两上传可用 $\lceil\log((1+NM)^t)\rceil$ 与 $u$ 位，两个下载用 $t(w+1)$ 与 $w$ 位。列表长度和顺序由名字确定，短列表的答案可填充。用户自行生成列表名，服务器发实际例子值。故两上传较小者至多 $u$，即使列表名非常长也成立。

SIMULTANEOUS 接受一般的中间概率分布、均匀平均正优势和各端的查询 TV 上界，结论使用有限公平位。以 $u_{\min}\le u$ 和上述 $g_{\mathrm{mid}}$ 代入，得到

$$
\boxed{
\begin{aligned}
U_A,U_B&=O\left(\frac{n(u+n)}{(\lambda\gamma)^2}\right)
       &&\text{各自成立},\\
V_A&=O\left(\frac{n(t(w+1)+1)}{(\lambda\gamma)^2}\right),\\
V_B&=O\left(\frac{n(w+1)}{(\lambda\gamma)^2}\right).
\end{aligned}} \tag{J}
$$

令 $P_0=2+u+w+t+1/\lambda+1/\gamma$。由 (J) 有 $\log C=O(1+\log n+\log P_0)=o(a^2)$。两条请求仍先发，每台完整视图 TV 为零，每个库、目标和最终种子都正确。由此得到 $2\Rightarrow1$。该结论不保证对原表原封不动地采样，不给出交互协议的逆向归约，也不保 SPIR、局部计算效率或线性。

### 3.3 两项容易混用的附加结论

**线性表。** 若值均由二元线性行给出，对 $T_L,B_q$ 的联合矩阵，$e_i$ 在行空间中就能精确恢复。否则核中存在第 $i$ 位为一的方向，沿它平移使每条纤维中两种位值等多，偏差为零。这说明所有正偏差边都有全库证书。

[同版 MATCHING §1](https://github.com/FanShuwi/arithmetic-pir-research/blob/b6ab6f438c30333d93135388bf344ce129eebcad/checkpoints/pir-tensor-transfer-round/MATCHING.md#L5-L30) 的入口要求每个目标都有一定认证质量，(G) 只给平均。取 $\delta=\lambda/4$，则至少 $\delta N$ 个目标满足 $p_i\ge\delta$，否则总质量小于 $2\delta N$。保留这些坐标、其余填零，已有每目标受共同边缘支配的认证流。把原库切成至多 $\lceil1/\delta\rceil$ 块，末块补零，每块映到这批坐标。按块内目标使用同一套私密查询，两端对所有块回答，用户读所需块。通过 MATCHING 的拼接回复，线性得以保留，量级仍达标。这就从平均认证质量得到了每目标的保证。它只用到列表上传本身也是目标阶，不能凭这一句引用就把 (J) 中独立于 $t$ 的上传界也归给线性化步骤。

**变长计费。** $H(A)\le v$、$H(B_q)\le w$ 按固定宽度或相应字母表容量理解。若长度至多一位的空串、0、1 可免费区分，概率 $(1/2,1/4,1/4)$ 已有 $1.5$ 位熵。最小修法为先用 $\lceil\log(2^{v+1}-1)\rceil$ 位编码所有长度至多 $v$ 的串，其余方向同理。零位仍为零，其余至多两倍。再把 $v,w$ 理解成编码宽度，(J) 和目标阶不变。对有噪增量还可直接保住原 $t=\lfloor v/\rho\rfloor$。因 (A) 结合 (E) 给出的每步增量严格超过 $(2/\ln2-1)\rho$，而对整数 $v\ge1$ 有 $\log(2^{v+1}-1)\le v\log 3<(2/\ln2-1)v$。这个余量也适用于下文 ROW-PROFILES 的 $t$。完美版“至多 $2v$ 条”按固定宽度引用最简明。

### 3.4 校准例的精确含义

当 $B_q=X_q$ 且只许一条例子 $(j,k)$ 时，标记 $D_q=\{q\}$ 后，公共例子最多留下 $\{j,k\}$ 两个目标。无标记时每个目标都可由本站直接读出。这说明删标记确实增加了约束。

对 $N\ge3$，(G) 的最优总值恰为 3。对偶在左侧标记 $j,k$、右侧标记 $q$，价格都取一，总成本至多 3。原规划取 $j\ne k$ 的有序对均匀、右站均匀，每色 $i$ 取

$$
z_{(j,k),q,i}=
\begin{cases}
1/(N(N-1)^2),& i\in\{j,k\},\ q\ne i,\\
1/(N(N-1)(N-2)),& i\notin\{j,k\},\ q=i,\\
0,&\text{其他}.
\end{cases}
$$

两部分质量分别为 $2/N$ 与 $1/N$。左侧每对负载至多 $1/(N(N-1))$，右侧 $q=i$ 为 $1/N$，其余为 $2/(N(N-1))\le1/N$。因此达到 3。固定脚本对 $N=12$ 核实了可行流，日志只报结论，公式在脚本里。上界来自对偶覆盖。

三位非线性表取 $B_q=q\cdot X+X_1X_2X_3$，运算在 $\mathbb F_2$ 上。$B_h+B_{h+e_i}=X_i$。每个右站最多禁一色时，24 条指定边中至多删除 8 条。某个 $h$ 至少剩两色，任取一个例子 $(j,h)$ 即可，读出时甚至可以忽略 $X_j$。所有站点同禁一色可达到最坏值 2。这里的删除预算是 $\lfloor3\lambda\rfloor=1$，例如 $\lambda=1/3$。若在 $N=3$ 直接取 $\lambda=1/4$，预算是零。此例不能提供随规模增长的短表。


## 4. ROW-PROFILES 的主引理

### 4.1 三个预算测量什么

令库为 $m$ 个独立均匀的 $l$ 位行，$N=ml$，目标为 $(a,j)$。本节 $a$ 表示物理行号。A 端回任意 $v$ 位。B 端在站点 $q$ 回答 $B_q=\beta_q(S_q)$，其中

$$
 S_q=\sum_{b=1}^m f_{qb}(X_b)\in G_q .
$$

$G_q$ 为交换群，允许随 $q$ 变化。把各 $f_{qb}(0)$ 减掉并在 $\beta_q$ 中补回。用一个独立均匀试验行 $Z$ 定义 $\Psi_q(z)=(f_{q1}(z),\ldots,f_{qm}(z))$。下表给出预算的准确对象，$s,d,R$ 分别为对所有站点及所用服务器带的共同上界。

| 量 | 定义 | 需要区分的对象 |
|---|---|---|
| $s_q$ | $H(\Psi_q(Z))$ | 把**同一个**行值输入全部行函数的联合熵 |
| $d_q$ | $H(S_q)$ | 给各物理行独立输入，再取未压缩总和的熵 |
| $R_q$ | $\log_2\#\{\sum_{b\in J} f_{qb}(\cdot):J\subseteq[m]\}$ | 在全部可能行输入上相同才算同一个函数，先去重再取对数 |

为证明共同界，暂固定 $F_b:\{0,1\}^l\to G$，令

$$
T=\sum_b F_b(X_b),\quad D=H(T),\quad
K=\log_2\#\left\{\sum_{b\in J}F_b(\cdot):J\subseteq[m]\right\}.
$$

对任意给定的行映射 $\psi$，置 $C=(\psi(X_1),\ldots,\psi(X_m))$。称行 $a$ 例外，如果存在 $j$ 和 $\psi$ 使

$$
b_{aj}(T,C)-b_{aj}(C)\ge\rho/2,\qquad 0<\rho\le1.
$$

要证的计数为

$$
\#\{\text{例外行}\}\le \frac{16(\ln2)(1+D)K}{\kappa^2},
\qquad \kappa=\rho^2/32. \tag{K}
$$

每一例外行可以选不同的 $j,\psi$。同一次测试内各行必须用同一 $\psi$。下面不将不同 $\psi$ 下的互信息直接相加。

### 4.2 一个可辨的平移

固定一条例外行和它的见证。给定 $C=c$ 后，行分布仍是乘积，因为原分布是乘积，而每个条件只涉及自己那一行。令 $U=\sum_{b\ne a}F_b(X_b)$，$P$ 为 $U$ 在 $C_{-a}$ 下的条件分布。条件于同一个 $C_a$ 独立重抽 $x,x'$。这个试验对与 $C_{-a}$ 独立，不要求 $x,x'$ 无条件独立。记

$$
(L_zP)(y)=P(y-z),\quad
\Delta_b=F_b(x)-F_b(x'),\quad
D_b=1-\langle\sqrt P,L_{\Delta_b}\sqrt P\rangle .
$$

所有 $b$ 都使用同一对 $x,x'$。写 $P_x=L_{F_a(x)}P$，$\sigma(x)=(-1)^{x_j}$，$\bar P=\mathbb E_xP_x$。固定 $c$ 后，新观察的偏差是 $\|\mathbb E_x\sigma(x)P_x\|_1$，旧偏差是 $\|(\mathbb E_x\sigma(x))\bar P\|_1$。两者之差至多

$$
\left\|\mathbb E_{x,x'}\sigma(x)(P_x-P_{x'})\right\|_1
\le\mathbb E_{x,x'}\|P_x-P_{x'}\|_1 .
$$

对两概率向量 $p,q$，令 $\mathcal A(p,q)=\sum_y\sqrt{p_yq_y}$ 为亲和度。把 $p-q$ 分解为平方根的和乘差，Cauchy–Schwarz 给出

$$
\|p-q\|_1\le2\sqrt{1-\mathcal A(p,q)^2}\le2\sqrt{2(1-\mathcal A(p,q))}.
$$

平移不改内积，$1-\mathcal A(P_x,P_{x'})=D_a$。再对 $C$ 平均、用 Jensen，得到 $\rho/2\le2\sqrt{2\mathbb E D_a}$，故 $\mathbb E D_a\ge\kappa$。这里用的是整个 $\ell_1$ 距离，没有少乘或多乘 TV 的因子二。

### 4.3 其余平移的总损失

固定 $b\ne a$。记 $P_0$ 为排除 $a,b$ 两行之和在 $C_{-\{a,b\}}$ 下的条件律，$Q_b$ 为 $F_b(X_b)$ 给定 $C_b$ 的条件律。有 $P=P_0*Q_b$。两个分布经过同一随机核后，亲和度不减，逐输出坐标用 Cauchy–Schwarz 再求和即可。平移与卷积可交换，因而

$$
D_b\le 1-\mathcal A(L_{F_b(x)}P_0,L_{F_b(x')}P_0).
$$

**换条件的顺序不可颠倒。** 右侧已不含 $Q_b$。$P_0$ 与 $C_a,C_b$ 均独立，且 $C_a,C_b$ 同分布。所以在求右侧期望时，可以改成先抽 $C_b$，再在这个共同条件下独立抽两个第 $b$ 行的候选值。若还保留依赖 $C_b$ 的原 $P$，直接把试验对的条件从 $C_a$ 换成 $C_b$ 会改变联合律。这里也只对单个 $b$ 的期望做替换，后面的编码仍对所有行共用同一试验对。

固定其余条件，令 $p_x=L_{F_b(x)}P_0$，$\bar p=\mathbb E_xp_x$，$u=\mathbb E_x\sqrt{p_x}$。两次条件独立抽样给出

$$
\begin{aligned}
\mathbb E_{x,x'}(1-\mathcal A(p_x,p_{x'}))
 &=1-\|u\|_2^2\\
 &\le 2(1-\langle u,\sqrt{\bar p}\rangle)\\
 &\le\mathbb E_x D_{\mathrm{KL}}^{\mathrm{nat}}(p_x\Vert\bar p).
\end{aligned} \tag{L}
$$

第一步不等式的余量是 $\|u-\sqrt{\bar p}\|_2^2$。第二步对每个 $x$ 用 $D_{\mathrm{KL}}^{\mathrm{nat}}(p\Vert q)\ge-2\ln\mathcal A(p,q)\ge2(1-\mathcal A(p,q))$。混合律包含实际出现的成分，零概率坐标按通常约定处理。$\bar p$ 恰为 $U$ 给定 $C_{-a}$ 的条件律。由此

$$
\mathbb E D_b\le(\ln2)I(X_b;U\mid C_{-a}).
$$

给定 $C_{-a}$ 后相关行独立，故

$$
\begin{aligned}
\sum_{b\ne a}I(X_b;U\mid C_{-a})
&\le I(X_{-a};U\mid C_{-a})\\
&=H(U\mid C_{-a})\le H(U)\\
&=H(U+F_a(X_a)\mid F_a(X_a))\le D .
\end{aligned}
$$

最后一行用的是无条件独立及平移双射。总计得到原式 (6) 的两端

$$
\mathbb E D_a\ge\kappa,\qquad \sum_{b\ne a}\mathbb E D_b\le(\ln2)D. \tag{M}
$$

### 4.4 编码整个子集和函数

以概率 $\alpha=\kappa/(2(1+D))$ 独立选择各行得到 $J$。给定 $J$，再独立抽公平位 $(Z_b)_{b\in J}$，仅把函数

$$
R_J(\cdot)=\sum_{b\in J} Z_b F_b(\cdot)
$$

作为码字。$J$ 作为共同分析条件，固定后 $H(R_J)\le K$。既没有把 $J$ 的描述算成原协议免费发送的信息，也没有把某个目标的 $\psi$、真实库或伙伴站点写进码字。只存一个试验点上的函数值，一般无法供不同见证重复使用。

以下 $I_J$ 表示固定 $J$ 时的互信息。固定 $a\in J$ 和见证试验的 $P,x,x'$，它们与选择位独立。令 $u_0=\sqrt P$，并定义

$$
V=\mathbb E_Z(-1)^{Z_a}L_{R_J(x)-R_J(x')}u_0.
$$

给定码字时，平移后的单位向量已经确定。先条件于码字再取范数，由 Jensen 和公平位的逐后验 Pinsker 形式，

$$
\|V\|^2\le\mathbb E_Z\left(\mathbb E[(-1)^{Z_a}\mid R_J]\right)^2
\le2(\ln2) I_J(Z_a;R_J). \tag{N}
$$

第二步需要的是**后验均值的平方再取平均**。只用 (A) 中平均绝对偏差的平方会给出较弱的式子。具体地，对每个后验 $p$ 先写 $(1-2p)^2\le2\ln2(1-H_2(p))$ 即得。

### 4.5 正算子的乘积为什么给下界

令 $U_b=L_{\Delta_b}$，$B_b=(U_b+U_b^*)/2$。选择位独立且群交换，所以

$$
V=\frac{I-U_a}{2}\prod_{b\in J\setminus\{a\}}\frac{I+U_b}{2}u_0 .
$$

各平移为酉算子，与彼此的伴随也交换。$B_b$ 是自伴压缩，未必正。真正的正压缩是 $A_a=(I-B_a)/2$ 与 $E_b=(I+B_b)/2$。利用 $(I\pm U_b)^*(I\pm U_b)/4=(I\pm B_b)/2$，精确得到

$$
\begin{aligned}
\|V\|^2
&=\left\langle u_0,A_a\prod_{b\in J\setminus\{a\}} E_b\,u_0\right\rangle\\
&\ge \tfrac12\left(D_a-\sum_{b\in J\setminus\{a\}}D_b\right).
\end{aligned} \tag{O}
$$

证明不等式时，按任意顺序展开 $I-\prod E_b=\sum_b(\prod_{c<b}E_c)(I-E_b)$。各因子交换且位于 $[0,I]$，故 $0\preceq A_a(I-\prod E_b)\preceq\sum_b(I-E_b)$。再用 $\langle u_0,B_bu_0\rangle=1-D_b$。无限群只需取有限个行函数值生成的可数子群，在其 $\ell_2$ 空间上同样成立。

不能把上一步换成确定性平移的平方损失三角不等式。在 $\mathbb Z/5$ 上取单位向量 $(3,2,1,1,2)/\sqrt{19}$，平移一步和两步的损失分别为 $2/19$ 和 $5/19$，后者严格大于前者两倍。

### 4.6 只对同一个码取直接和

给定 $a\in J$，其他每行仍以概率 $\alpha$ 入选。对 (O) 取见证试验和随机 $J$ 的平均，用 (M) 得

$$
\mathbb E[\|V\|^2\mid a\in J]\ge
(\kappa-\alpha(\ln2)D)/2\ge\kappa/4.
$$

由 (N)，每个例外行都有 $\mathbb E_J[I_J(Z_a;R_J)\mid a\in J]\ge\kappa/(8\ln2)$。此时右侧的互信息只涉及共同的编码分布，见证已经消失。对固定 $J$，选择位独立保证

$$
\sum_{a\in J} I_J(Z_a;R_J)
\le I_J((Z_a)_{a\in J};R_J)=H_J(R_J)\le K .
$$

设有 $M_*$ 个例外行。平均后 $M_*\alpha\kappa/(8\ln2)\le K$，即 (K)。这一步支付了被选中的概率 $\alpha$，没有给每个例外行重抽一张独享的码。

**必要限制的反例。** 若允许同一次测试对不同物理行选择不同映射，取每行一位、$F_b(x)=x$、群为 $\mathbb F_2$，则 $T$ 为全体异或，$D=K=1$。测试行 $a$ 时只隐藏该行，把其余行全公开。每行的偏差增量都是一。固定 $\rho$ 后 (K) 的右端是常数，左端可任意大。因此“每个测试内部共用映射”不可删。


## 5. 从行引理回到协议和单表

### 5.1 两侧分别覆盖好边

对应 ROW-PROFILES 第 121–129 行。与 §2.2 相同，先固定一对服务器带，要求预算对每个实现成立。令 $\rho=g^2/16,\ t=\lfloor v/\rho\rfloor,\ \kappa=\rho^2/32$。好边定义为原来的一对答复使 $b_{aj}(A_\ell,B_q)\ge g/2$。

**B 端的例外列。** 在证明中暴露 $C_q=(\Psi_q(X_b))_{b=1}^m$。从每行元组取出该物理行对应的分量可算出 $S_q$ 和 $B_q$。由于行独立，预测 $X_{aj}$ 时只有 $\Psi_q(X_a)$ 起作用，相同 $j$ 的偏差与 $a$ 无关。对每个 $q$，标记所有该偏差至少 $\rho/2$ 的列。由 (A) 每列消耗至少 $\rho^2/(8\ln2)$ 位互信息，总数至多

$$
c_B=\frac{8(\ln2)s}{\rho^2}.
$$

**A 端的例外行。** 同一个 $\ell$ 下对所有好边运行 (E)，本次用完整的 $S_h$ 替代 $\beta_h(S_h)$，连同示例位一起加入。数据处理保证增量前提仍成立。至多 $t$ 次后，对每条好边都有 $b_{aj}(T,S_q)\ge\rho$，从而 $b_{aj}(T,C_q)\ge\rho$。

设列表内第 $r$ 条为 $((a_r,j_r),h_r)$。把各站点群及每例一个 $\mathbb F_2$ 分量组成直积群，取

$$
F_b(z)=\left(f_{h_rb}(z),\,\mathbf 1_{\{b=a_r\}}z_{j_r}\right)_r .
$$

则 $T=\sum_bF_b(X_b)$。熵次可加给出 $D\le t(d+1)$。选择任意物理行子集时，每个群分量的函数和至多 $2^R$ 种，每个指定位分量至多两种。投影计数相乘就是上界，无需不同分量独立，故 $K\le t(R+1)$。

若 $j$ 不在 B 的例外列，则 $b_{aj}(C_q)<\rho/2$，好边迫使偏差增量大于 $\rho/2$。在 (K) 中以 $\psi=\Psi_q$ 为见证，因此该行属于同一 $\ell$ 的例外行集合。所有可能的 $q$ 已在引理的存在量词中统一处理，总行数至多

$$
c_A=\frac{16(\ln2)(1+t(d+1))\,t(R+1)}{\kappa^2}.
$$

**把 TV 扣一次。** 每个 A 名字的例外行覆盖至多 $c_A l$ 个目标，每个 B 名字的例外列覆盖至多 $c_B m$ 个目标。由 (C)、(D) 和并合界，

$$
g/2+\zeta_A+\zeta_B\le\Pr(E)
\le c_A/m+\zeta_A+c_B/l+\zeta_B .
$$

恰好还原原式 (3)，

$$
\boxed{\displaystyle
\frac g2\le
\frac{8(\ln2)s}{\rho^2 l}
+\frac{16(\ln2)(1+t(d+1))\,t(R+1)}{\kappa^2 m}.} \tag{P}
$$

两台请求无须相互独立。证明只用单端边缘，且用户请求不依赖库。若请求能根据先前的库相关答复生成，固定历史后很可能失去行独立和均匀性。这一证明不覆盖该起点。

**直接排除单表。** 对 (B) 不用重新做熵增量。给定任意至多 $t$ 条例子的 $L$，把其中的站点值全部扩大成原始和。取 $\rho=\gamma$，按此重算 $\kappa$ 与 $c_A,c_B$。若 $c_B/l\le\lambda$ 且 $c_A/m\le\lambda$，先在每个站点禁掉例外列的全部目标。这个标记与列表无关。接下来无论选哪个 $L$，余下通过的目标都在它的例外行内，至多 $\lambda N$，检验失败。这里恰用到严格的成功数门槛。不能把每个 $L$ 自己的例外行事先并到各站点的删除预算中。

### 5.2 真正的下载下界与三个不同模型

固定正下界 $g\ge g_0>0$。若 $s=o(l)$，则 (P) 的第一项趋于零。$t\le v/\rho$，从第二项得到

$$
(v+1)^2(d+1)(R+1)=\Omega_{g_0}(m). \tag{Q}
$$

若 $v=0$，第二项直接为零，小 $s/l$ 时已矛盾，无需除以 $t$。

| B 端表示 | 可以证明的参数 | 可以引用的结论 |
|---|---|---|
| 每个 $q$ 固定一个 $\phi_q$，回复 $\sum_b c_{qb}\phi_q(X_b)$，$c_{qb}$ 为整数，按 $\lceil\log_2\lvert G_q\rvert\rceil\le w$ 付费 | $s,d,R\le w$ | 方阵、常数净优势时 $v+w=\Omega_g(N^{1/8})$ |
| 各行可以使用任意 $f_{qb}$，仍然直接回同一群的和 | 由群大小得 $d\le w$，一般只有 $s\le l,\ R\le m$ | 用 (P) 或 (Q)，不能直接取得上行的普遍位数下界 |
| 在求和后另行压缩或后处理 | (P) 使用**处理前**的 $s,d,R$ | 原始群的位宽可能远大于发出的串长，不能按压缩后的位数替换 |

第一行中，$\Psi_q(Z)$ 是 $\phi_q(Z)$ 的函数。$S_q$ 至多取 $|G_q|$ 个值。对于函数子集和，唯一相关的系数为 $\sum_{b\in J} c_{qb}$ 模群的指数。有限交换群的指数整除群阶，因此不同函数数目至多 $2^w$。负权重、零权重、按查询更换群或更换 $\phi_q$ 都不影响这三步。

在 $m=l=\sqrt N$ 时可逐规模分两种情况，无须假设 $w/\sqrt N$ 有极限。若 $w\ge g\rho^2 l/(32\ln2)$，直接得到 $w=\Omega_g(\sqrt N)$。否则第一项严格小于 $g/4$，代入 $d,R\le w$ 得

$$
(v+1)^2(w+1)^2=\Omega_g(m),\qquad
(v+1)(w+1)=\Omega_g(N^{1/4}).
$$

由 $v+w+2\ge2\sqrt{(v+1)(w+1)}$，两种情况均推出 $v+w=\Omega_g(N^{1/8})$。这里 $w$ 是付费的原始群字母表位宽。若实际传输的是某个较短的编码，须另证三项预算仍由该长度控制。

**多个共用函数。** 若一个站点在同一群上使用 $r$ 个行函数 $\phi_{qk}$ 与整数权重 $c_{qbk}$，则 $s,R\le rw,\ d\le w$。对 $\mathbb F_2^w$ 值的任意行映射，$R_q$ 恰为这些向量值函数在整个函数空间的二元张成维数，$s_q$ 可用基函数在同一随机行上的联合熵计算。在 $m,l=N^{1/2+o(1)}$ 且 $v,s,d,R,1/g=N^{o(1)}$ 时，(P) 两项均至多 $N^{-1/2+o(1)}$，与左侧矛盾。故小位宽与 $r=N^{o(1)}$ 同时成立的这一族也被排除。

### 5.3 两个不能省略的反例

**任意逐行函数。** 在 $m=l$ 时取 $G=\mathbb F_2$，$f_b(z)=z_b$。回复仅是对角线异或，$w=d=1$，但 $\Psi(Z)=Z$，所以 $s=l$，不同子集给出全部不同的奇偶校验，$R=m$。这已反驳由原始答长一位推出三个小预算。

还可直接排除对任意逐行函数声称 $\Omega(N^{1/8})$ 的加强版。任一域上线性答复 $L_q X$ 都可以把矩阵按物理行拆块，令 $f_{qb}(z)=L_{qb}z$，然后原样返回向量加法群的和。[Ball–Podolskii–Prior，Theorem 22](https://arxiv.org/pdf/2612.15483v1#page=27) 给出完全私密、完全正确的单轮双服务器 PIR，两答都线性，总通信 $2^{O((\log\log N)^2)}=N^{o(1)}$。沿平方库长亦然。这直接违反上述无条件加强版，同时不触及 (P)，因为 $s$ 或 $R$ 可以很大。此处用作模型反例，不需要该上界达到更严的 $2^{o((\log\log N)^2)}$。

**压缩后的回复。** 即使每个站点共用同一行函数，也可取 $G=\mathbb Z/2^N\mathbb Z$，将行串解释为整数 $\phi(z)\in[0,2^l)$，并取 $c_b=2^{l(b-1)}$。原始和就是整库的可逆拼接。改用任意固定的非线性行置换再解释为整数也一样。后处理能实现任意实际 B 答复，包括上述短协议中的答复。取恒等版本可直接算出 $s=l,d=N,R=m$。将处理后位数代入原始预算会错误地排除任意协议。

### 5.4 与短奇偶校验列表的分界

对应 ROW-PROFILES 第 135–139 行。取 $l=2h$，$f(x,y)=x\cdot\pi(y)$，$\pi$ 为 $h$ 位串的置换，使用所有行的异或。此时 $s,d,R\le1$。例如 $h\ge3$ 时将 $y_2\cdots y_h$ 加进 $y_1$，得到的行函数可有次数 $h$。在归一化 Walsh 变换下，

$$
\widehat{(-1)^f}(u,v)
=2^{-2h}\sum_y(-1)^{v\cdot y}\sum_x(-1)^{x\cdot(\pi(y)+u)}
=2^{-h}(-1)^{v\cdot\pi^{-1}(u)} .
$$

行间相乘后全库每个系数的绝对值为 $2^{-N/2}$。固定 $r$ 个二元奇偶校验，其生成的频率空间至多有 $2^r$ 个元素。条件期望正交投影到这些字符，Parseval 给出均方后验偏差至多 $2^{r-N}$。再由 Cauchy–Schwarz 和二元熵的弦界，

$$
H(\text{答复位}\mid\text{这 }r\text{ 个奇偶校验})\ge 1-2^{(r-N)/2}.
$$

这一步用逐后验熵不等式，答复位本身不必完全均匀。于是即便三项预算都至多一，也未必存在逆多对数熵缺口的多对数长奇偶校验列表。它分离的是假设，未构造 PIR。


## 6. 有限检查、证据强度和复跑

### 6.1 固定脚本实际做了什么

在 CPython 3.12.16 下开启断言，运行 [rowprofiles_check.py](https://github.com/FanShuwi/arithmetic-pir-research/blob/b6ab6f438c30333d93135388bf344ce129eebcad/checkpoints/pir-tensor-transfer-round/rowprofiles_check.py)。9 行标准输出与 [rowprofiles.log](https://github.com/FanShuwi/arithmetic-pir-research/blob/b6ab6f438c30333d93135388bf344ce129eebcad/checkpoints/pir-tensor-transfer-round/rowprofiles.log) 逐字节一致，SHA-256 为 `be7f584cd67597ee1917c4c263616860f8a682c852a35b36d96313c90ad0bf59`。本项只用标准库。

| 原脚本行号 | 实际检查 | 不能据此声称的结论 |
|---|---|---|
| 7–28 | 在三位表上核对异或恒等式、各色排列和全部 $4^8$ 种标记的指定配对 | 没有枚举带明文例子后全部可能读出 |
| 30–47 | $N=12$ 的具体非负流、每色左右容量及质量 $3/12$ | 没有调用通用 LP 求解器，日志也不含每条流的数值。最优性还用到 §3.4 的对偶上界 |
| 55–90 | 计算 16 个函数子集和的去重数、每个活动选择位的后验二阶矩、四种条件下的真实偏差增量 | 输出的 14 是去重后的个数，$K=\log_2 14$ |
| 91–111、129–133 | 对真实条件分布的平方根向外取整，检验目标损失下界和其他损失的数值上界 | 代码中的 $8/5<\ln5$ 不能单独推出 $8/5<(\ln2)D$，因为 $D$ 可能小于 $\log_2 5$。本例下界另算见下 |
| 112–128、134–138 | 对 1,848 个整数向量及活动集合组合检验原式 (7) 的第一个不等式和 (8) 的最后一个不等式，另核对 $5>2\cdot2$ | 没有显式构造 (8) 中间的算子乘积来验证等式，也没有验证一般群上的谱结论 |

具体而言，给定其余三行的条件类，类内三元组数为 $s_0$，总和计数为 $n_y$。真实亲和度为 $\sum_y\sqrt{n_y n_{y-t}}/s_0$。原脚本对五项分别按 $10^{10}$ 倍向下取整后，所得损失是上界，再减 $5/(10^{10}s_0)$ 给下界。试验对 $x,x'$ 落在同一类 $G$ 时，单个有序对与其余三行条件联合的权重是 $s_0/(8^4 |G|)$，不是按条件类等权。脚本核对了总质量一。

### 6.2 独立复核程序

随附 `ONE-TABLE-ROW-PROFILES-replay.zip` 的 SHA-256 为 `27dc0a095c8045d60a08f8dfa08bbdaa7ab4f7c8c8b3bc563833092f9cc4cfec`。包内 `check_one_row.py` 不导入仓内代码。它从定义重建相同小例，以下数字均为实际运行结果。

- 取 $N=3,\gamma=1/2$。枚举空列表与全部 24 份单条例子，直接按观察值分组计算最优偏差。65,536 种删除中，65,533 种可在同一份至多一条的列表下覆盖三位，另 3 种只能覆盖两位。只准空列表时有 1,024 种甚至零覆盖。
- 对单点表逐一检查 $N=3,\ldots,12$，共 75 个颜色实例，精确核对总质量 3、对偶覆盖及按 (I) 补齐后的两个边缘，包括零缺口分支。
- 以 4 个三位行和原脚本的 $\mathbb Z/5$ 上四个函数为输入。总和计数依次为 $(782,824,858,828,804)$，共 4096 个库。故 $(\ln2)D=H_{\mathrm{nat}}(T)$ 在 $[1.60895807,1.60895808]$ 内，确实大于 $8/5$。即使用最大概率 $858/4096<1/4$ 导出的 $D>2$ 位，也有 $(\ln2)D>2\ln2>1$，足以超过下表最大的非目标损失之和。
- 验证 14 个不同函数和、32 对 $(J,a)$ 的后验平方与互信息、固定活动集合的直接和。遍历 1,088 个条件试验和 8,704 个含活动掩码的组合。按 $(a,J,\Delta)$ 去重后有 384 组算子检查。

下表依脚本从零编号。两个区间列都使用 **$10^8$ 倍**的外包整数端点，未四舍五入成等式。

| 行 | 真实偏差增量 | $10^8\mathbb E D_a$ | $10^8\sum_{b\ne a}\mathbb E D_b$ |
|---:|---:|---:|---:|
| 0 | $33/1024$ | [118280, 118281] | [381125, 381126] |
| 1 | $65/512$ | [1006045, 1006046] | [2072584, 2072585] |
| 2 | $105/1024$ | [903569, 903570] | [1889728, 1889729] |
| 3 | $5/32$ | [2323382, 2323383] | [4289321, 4289322] |

**独立算子检查的做法。** 直接由全部选择位和存储函数求带符号的平移和 $H$，暂不除以 $2^{|J|}$。逐系数检验 $H^*H$ 等于 $(2I-L_{\Delta_a}-L_{-\Delta_a})$ 乘其余所有 $(2I+L_{\Delta_b}+L_{-\Delta_b})$。将 (N) 第一个界与 (O) 下界分别移项、清分母。对称五阶循环核 $(c_0,c_1,c_2,c_2,c_1)$ 的特征值为各项之和，以及

$$
\frac{2c_0-c_1-c_2\ \pm\sqrt5(c_1-c_2)}2 .
$$

用有理数比较和平方即可判半正定。这样在这批位移和编码上同时检验了所有试验向量。384 与原日志的 1,848 是不同的去重对象。对熵区间，先把整数对数约到 $[1,2]$ 的自变量，再用 $2\operatorname{atanh} z$ 的正项级数和几何余项上界。直接和若遇等号，则逐码字核实该纤维是各选择位投影的直积。程序还核对对角校验、可逆分块拼接和八位 Walsh 谱，均属有限例子。

**证据边界。** 本次只重跑与两条命题相关的检查，没有运行整个目录的无关项目。这两条主定理的证据是上面的纸笔推导。固定 [REPLAY 第 186 行](https://github.com/FanShuwi/arithmetic-pir-research/blob/b6ab6f438c30333d93135388bf344ce129eebcad/checkpoints/pir-tensor-transfer-round/REPLAY.md#L186) 给出小例的范围。该目录的 Lean 复跑清单没有这两条全定理，本报告也未进行 Lean 形式化。

### 6.3 可复现命令

在已有该提交对象的仓库内，把随附复现包解出的 `evidence` 目录的绝对路径设为 `EVIDENCE`。以下只读仓库，输出写入新临时目录。也可仅在 `evidence` 内单独执行 `env -u PYTHONOPTIMIZE PYTHONHASHSEED=0 python3 -B check_one_row.py`。

```bash
set -eu
rev=b6ab6f438c30333d93135388bf344ce129eebcad
dir=checkpoints/pir-tensor-transfer-round
work=$(mktemp -d)
for f in ONE-TABLE.md ROW-PROFILES.md PRIOR.md CHOICE.md REPLAY.md \
         rowprofiles_check.py rowprofiles.log SIMULTANEOUS.md
do
  git show "$rev:$dir/$f" > "$work/$f"
  actual=$(git hash-object --no-filters "$work/$f")
  test "$actual" = "$(git rev-parse "$rev:$dir/$f")"
  printf '%s  %s\n' "$actual" "$f"
done
(
  cd "$work"
  wc -lc ONE-TABLE.md ROW-PROFILES.md
  sha256sum ONE-TABLE.md ROW-PROFILES.md rowprofiles_check.py rowprofiles.log
  env -u PYTHONOPTIMIZE PYTHONHASHSEED=0 python3 -B rowprofiles_check.py > rerun.log
  diff -u rowprofiles.log rerun.log
  diff -u "$EVIDENCE/rowprofiles.rerun.log" rerun.log
  env -u PYTHONOPTIMIZE PYTHONHASHSEED=0 python3 -B "$EVIDENCE/check_one_row.py" > own.log
  diff -u "$EVIDENCE/check_one_row.log" own.log
)
```

本次取源走固定 SHA 的 GitHub 文件接口，重算 Git 对象后在本地副本直接运行上述两个 Python 检查。命令中的 `git show` 是持有仓库对象时的等价取源方式。两个输出均已再次复跑比对。


## 7. 最接近的先例和可引用判断

按固定 [PRIOR 第 292–297 行](https://github.com/FanShuwi/arithmetic-pir-research/blob/b6ab6f438c30333d93135388bf344ce129eebcad/checkpoints/pir-tensor-transfer-round/PRIOR.md#L292-L297) 逐项回查，另用 `two-server PIR one unrestricted server`、`smooth code fractional matching private information retrieval`、`PIR nonlinear row aggregation abelian group`、`Hellinger subset sums random access codes` 做定向检索。范围包括论文原站、arXiv、Hexagon、ePrint 及 ECCC 的公开检索结果。本节只比较直接相关的假设和结论。

### 7.1 单表检验

| 原始文献 | 本次核对的界线 |
|---|---|
| Ragavan，[Doubly-Efficient 2-Server PIR with Quasi-Polylogarithmic Communication](https://hexagonmath.org/pdf/2612.01006v2#page=121)，v2，Remark 11.10 及后页证明 | 固定一台任意回复，让另一端的短二元线性测量近乎决定它的回答。反复加伙伴测量及目标方向，以互信息增量限制次数。这是 (E) 的直接先例。其起点有给定协议及线性测量条件 |
| 同提交 [ONEQUAD §2](https://github.com/FanShuwi/arithmetic-pir-research/blob/b6ab6f438c30333d93135388bf344ce129eebcad/checkpoints/pir-galactic-boolean-round/ONEQUAD.md) | 已将增量论证用于任意函数列表和带错误的边。应将这个步骤与删标记检验的双向等价分开归属 |
| Briët–Dvir–Gopi，[Outlaw distributions and locally decodable codes](https://arxiv.org/pdf/1609.06355v2#page=7)，Definition 1.10、Lemma 1.11 | 已有均匀消息和目标平均下的光滑码及其到 LDC 的转换。该处已有编码和满足光滑性的探测，转换也可改变消息长度。这里先由一张表和禁色条件推出共同边缘 |
| Brakensiek 等，[Upper Bounds for CSP Non-redundancy via Locally Decodable Codes](https://arxiv.org/pdf/2610.38664v1#page=7)，Definition 2.7、Lemma 2.9 | 简单两查询线性 LDC 对每个坐标预设大匹配并要求差向量关系。与任意非线性表、逐站删目标关联、看标记后选公共例子有别 |
| Byrne–Calderini，[Error Correction for Index Coding With Coded Side Information](https://arxiv.org/pdf/1506.00785v2#page=7)，Definition III.8、Lemma III.9 及证明 | 固定编码旁信息时已有共同广播空间加旁信息空间的线性恢复判据。单表问题还须处理标记后的选择及最后生成两台的私密查询，用户没有免费旁信息 |

### 7.2 非线性行函数与共同试验

| 原始文献 | 本次核对的界线 |
|---|---|
| 同提交 [EDGES §1，式 (3)](https://github.com/FanShuwi/arithmetic-pir-research/blob/b6ab6f438c30333d93135388bf344ce129eebcad/checkpoints/pir-tensor-transfer-round/EDGES.md) | 用两端可访问的线性行空间及目标分解的低秩条件得到行列覆盖。这里以函数总和的熵和不同子集和函数数目计费，并允许另一端任意回复 |
| Razborov–Yekhanin，[An Ω(n¹ᐟ³) Lower Bound for Bilinear Group-Based Private Information Retrieval](https://theoryofcomputing.org/articles/v003a012/v003a012.pdf#page=8)，Definitions 3.6、3.8、Theorem 4.5 | 约束基于群的查询分享、群相容表示和双线性恢复。这里的群只出现在一个服务器的行聚合内部，不能直接比较两个指数的强弱 |
| Madiman–Kontoyiannis，[Entropy bounds on abelian groups and the Ruzsa divergence](https://arxiv.org/pdf/1508.04089v2#page=10)，Theorems 3、6 | 研究交换群上独立和的熵不等式。这里还要在不同目标所选的条件下同时计数，(M) 单独不能完成这一步 |
| Impagliazzo–Moore–Russell，[An Entropic Proof of Chang’s Inequality](https://arxiv.org/pdf/1205.0263v2)，Lemmas 1、2 | 共同来源上独立字符的平方偏差和与熵预算已有先例。条件映射随行改变时，需要先证明可归到同一来源 |
| Nayak，[Optimal lower bounds for quantum automata and random access codes](https://arxiv.org/pdf/quant-ph/9904093v3#page=2)，Theorem 2.3 | 随机访问编码的信息下界是成熟工具。本证明只用经典独立位的直接和，另须证明不同见证都能给同一函数码字提供信息 |
| Ball–Podolskii–Prior，[Quasipolynomial-size Private Simultaneous Messages, Improved PIR and LDC](https://arxiv.org/pdf/2612.15483v1#page=27)，Theorem 22 | 线性回答的具体短协议排除了将本下界推广到任意逐行函数的想法。它也不蕴含单表检验已达到目标小阶 |

### 7.3 建议引用的两条结论

> 在允许非一致公开表和任意本地函数的同时单轮双副本比特 PIR 模型下，$\log C=o((\log\log N)^2)$ 的完美协议存在，当且仅当存在同量级的单表删关联检验见证。可取每站至多禁 $N/4$ 个目标，并要求同一例子列表使严格多于 $N/4$ 个不同目标各以至少 $3/4$ 的成功率读出。这里对每套禁令都要成功，读出概率按均匀数据库计算。

> 若一端的回答由任意逐行函数在交换群中的和经后处理得到，另一端任意，则有 (P) 的三预算限制。尤其在方阵库与常数净优势下，一端对每个查询使用同一行函数和逐行整数权重、按原始有限群字母表位宽返回总和时，两端下载和为 $\Omega_g(N^{1/8})$。该位数结论不向任意逐行映射或任意压缩后的实际答长延伸。

**文献判断。** 在所核的近邻里，未找到已经给出同一删关联双向等价，或给出允许逐目标改变条件映射的同一函数子集和计数界的原文。最值得进一步查重的分别是把不可禁色还原为共同私密边缘的完整检验，以及用同一选择位编码吸收不同条件的论证。短查支持这个范围内的区别，不能证明文献首创性。

