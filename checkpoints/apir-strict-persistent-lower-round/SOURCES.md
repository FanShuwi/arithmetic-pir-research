# 双服务器 PIR 下界的模型与版本

2026-12-14。起读 [main 2e8352a](https://github.com/FanShuwi/arithmetic-pir-research/tree/2e8352aacc59622fbb7c5b3d839a80d340528dce)。记录直接核对过的原文与适用边界，不作首创声明。$N$ 为记录数，$L=\log_2 N$，四段固定宽度为 $(u_L,u_R,d_L,d_R)$，$C=\sum_s(u_s+d_s)$，$b=\max(1,d_L,d_R)$。此处下标 $L$ 表示左台。原生元素计费时，在 $\mathbb F_2$ 上一元素恰为一位。若只在 $\mathbb F_q$ 上证明位下界 $B$，固定宽度逐字编码只推出 $C\ge B/\lceil\log_2q\rceil$。证明里扩域计算的系数不收费。

## 直接比较线

* [Applebaum–Ishai–Shechter，ePrint 2026/1224](https://eprint.iacr.org/2026/1224)，[可读 PDF](https://opencryptology.org/2026/1224.pdf#page=9)，定义 2.2–2.3、第 5.1 节。统一多项式大小、二进制目标、独立原生均匀采样与公平比特、公共回答算法。原始定义还允许除法、判零、可忽略错误和较弱隐私。定理 5.1 在次数小于域大小的条件下用零库 Jacobian；定理 5.2 在足够大素域去控制门会引入损失。定理 5.3 的短描述生成与抽取要分开。这里严格模型直接在**合成后**作形式微分，保留同一套门，毋须在协议里解一般线性方程。另核读作者所列[公开实现](https://github.com/arithmetic-pir/breaking-arithmetic-pir/tree/887974ef3a5235a1536af538a00466133ff684cc)的 README，其定位是具体单服务器实例，未把该实现当作双服务器定理的证明。
* [Ragavan，Hexagon 2612.01006v2，§11](https://hexagonmath.org/pdf/2612.01006v2#page=116)，正文页 112–119。定义 11.1 允许任意相关的查询对、任意回复函数和依整条边的仿射恢复。引理 11.2 用单位库减零库。引理 11.3–11.6 对质量 $\delta$ 的单侧名字集 $H$，由 $\binom dk>|H|\binom{b+k}k$ 推出 $\delta N\le k(2dk+1)\binom{b+k}k$。曲线指数从 $d$ 起，故单次替换与多次替换不混；本地系数包的超越次数控制每次由零到非零的目标数。推论 11.7 与定理 11.9 给出总位数 $\Omega(L^2/\log L)$，当 $L\ge c\log(b+2)$ 时分别给出上传熵和期望长度 $\Omega(L^2/\log(2+b/L))$。注 11.10 允许一台任意，另一台的回复在给定少量二元线性测量后条件熵至多 $1-\gamma$，可只在部分名字上满足。§12 明列平方对数问题。
* 据[作者主页](https://sragavan99.github.io/)和论文查得[形式化仓，59de19a](https://github.com/sragavan99/design-pir-quasipolylog/tree/59de19a7a0bd0fc98e7eee8120588fba75cb1a64)。核对 README、STATUS、CORRESPONDENCE、DesignPIR/Proofs 下的 [lem_transcendence_bound](https://github.com/sragavan99/design-pir-quasipolylog/blob/59de19a7a0bd0fc98e7eee8120588fba75cb1a64/DesignPIR/Proofs/lem_transcendence_bound.lean#L70) 的目标覆盖步骤及 thm_linear_lb_1 的参数代入。144/144 是该表标签数；注记、群代数一节等有范围说明。未重建 Lean 依赖。
* [Wang，Hexagon 2612.01306v1，§16 推论 1](https://hexagonmath.org/pdf/2612.01306v1#page=32) 已经把该阶转到一轮严格全域、每个种子正确、完美隐私的原生元素。固定真实二元种子，在大二元扩域取形式恒等式，在两个**真实零库答复值**求译码偏导，沿用原二元查询分布。§16.1 中带判零的子域例外说明对允许错误的完整门集不能直接这样做。定理 2 的严格上界为 $\log C=O((\log L)^2\log\log L)$，仅作尺度比较。
* [Lee，ePrint 2026/1959](https://opencryptology.org/2026/1959.pdf)，定义 1、5 与定理 4、8。对称一轮比特接口可得 $C\ge6L-6\log L-O(1)$，容错版本需要固定正确优势超过隐私误差。[Sun–Jafar，1611.02257v1](https://arxiv.org/pdf/1611.02257v1)，式 (12) 和定理 1 的多轮容量按长记录的**下载**定义，不给四段总通信结论。

## 近邻与限制

* [GKST，作者原稿定理 1.8](https://lucatrevisan.github.io/pubs/ldc-pir.pdf)、[Wehner–de Wolf，定理 8](https://arxiv.org/pdf/quant-ph/0403140) 对短比特回答有强界，后者不要求回复线性。[Dvir–Shpilka，推论 2.9](https://www.cs.princeton.edu/~zdvir/papers/DvirShpilka06.pdf) 对任意域**标量**配对给出 $\sum_i|M_i|\le m\log m+m$。[Dvir，2512.19638v1，定理 1.7](https://arxiv.org/pdf/2512.19638v1) 处理特殊差向量。把多列的本地行空间认成扩域一个标量会丢掉任意局部线性取法。
* [Razborov–Yekhanin，定义 3.6、3.8 和定理 4.5](https://theoryofcomputing.org/articles/v003a012/v003a012.pdf) 的 $N=O(tr^2)$ 要求群上的完整补全和内积型回答关系。仅有查询平移、依边线性恢复或严格门集均未给出这些条件。
* [Ball–Podolskii–Prior，2612.15483v1，定理 11、22](https://arxiv.org/pdf/2612.15483v1#page=27) 以置换及余项给出一轮 $2(n+L'w)+(1+|\mathcal T|)w$ 位的基线，$L'$ 为该文的参数。[Bhattacharyya，Hexagon 2612.01538v1，引理 2、命题 3](https://hexagonmath.org/pdf/2612.01538v1#page=6) 有二元前缀表示及三探针制表。不能把探针数直接视为两台总位数。
* [Ghasemi–Kopparty，定理 2.4](https://arxiv.org/pdf/2512.09941)、[Beimel–Lasri](https://opencryptology.org/2026/1211.pdf)、[Gupte–Ragavan v2](https://arxiv.org/pdf/2607.22033v2) 讨论匹配向量、解码多项式稀疏度、份额转换或服务器数。[Alman–Huang–Yeo，2026/3307，定理 6.3](https://opencryptology.org/2026/3307.pdf) 含 $t=1$ 的上界。这些模型的限制不能从一般严格门集推出。

## 归档中直接用到或需要排除的推理

* [cross-field](../apir-cross-field-lower-round/RESULT.md) 的仿射余维、坏特征及局部环判据分别约束查询、特定回复和整数行模。多项式正确性可以代入环，查询隐私未必能。另见 [full AIS](../apir-full-ais-round/generic/RESULT.md) 的二元名字与泛库技巧及 [robust](../apir-relaxed-ais-round/robust/RESULT.md) 的部分边计数。
* [strict-lower 固定版](https://github.com/FanShuwi/arithmetic-pir-research/blob/cf481d960e073827ab04e4623081657d47a2838c/checkpoints/apir-strict-lower-round/RESULT.md) 的固定成功种子、仿射小立方体及同一行空间采样要求单个**贡献**能在误差 $2^{-D-3}$ 内由次数 $D$ 逼近。$D=2$ 有立方根，辅助块反例排除从短通信直接推低次。[NATIVE](../apir-strict-lower-round/NATIVE.md) 的两端 Hermite 估计另需形式贡献次数，不能把二元函数次数减半。
* [CONTACT 固定版](https://github.com/FanShuwi/arithmetic-pir-research/blob/be355b1f46aaa0c8352c4c5593cec123441347f0/checkpoints/apir-two-front-round/lower/CONTACT.md) 中对左点固定的导子稳定化、代数常数提升和右侧导数矩阵保秩，均用到联合闭包中两侧分别泛型的公共点。平移图未必相交。秩一下的单位论证与[稠密反例](../apir-two-front-round/lower/DENSE.md) 有别。另对照[交空间外维数](../apir-lower-bound-round/RESULT.md)、[公共限制障碍](../apir-public-restriction-round/RESULT.md)、[条件系数](../apir-shared-symbolic-round/symbolic/COEFFICIENTS.md)。
* [短扩域](../apir-short-extension-round/RESULT.md) 的 $V=O_\delta(\lceil L/s\rceil)$ 是承诺 $|F|\ge2^s$ 的完整门集方案，有不同的错误与隐私版本。另在并行分支 8ac5a27 核读 [CUTS](https://github.com/FanShuwi/arithmetic-pir-research/blob/8ac5a27df74eb0a11b376edc3fab4d7af0ac6027/checkpoints/apir-short-shift-round/CUTS.md)、[HANKEL](https://github.com/FanShuwi/arithmetic-pir-research/blob/8ac5a27df74eb0a11b376edc3fab4d7af0ac6027/checkpoints/apir-short-shift-round/HANKEL.md) 与 PRIOR。前者限制每个字使用的低秩测量。后者用秩一更新、删边和相邻两阶齐次评价维数，对 $1\le V\le L$ 得逐台 $\Omega(V^2N^{1/V})$ 位。仿射重建单轮计实际回复，交互版计含隐藏测试的仿射叶维数，独立服务器私币时计双向。不能直接套到任意交互短回复。
* [ADAPTIVE](../pir-shared-stage-round/ADAPTIVE.md) 通过固定路径的仿射纤维压平交互。[FEEDBACK](../pir-tensor-transfer-round/FEEDBACK.md) 允许一台任意，另一台要有低余维非负仿射分解，还需控制分组、补全或回流。强制重放不保证隐私。[FIBRES](../pir-tensor-transfer-round/FIBRES.md) 的坐标子立方体分拆与向下闭包计数排除固定多项式**表项**成本，不能向未发送的基底单项式收费。

## 检索记录

在 arXiv 搜索页和 export API 查 private information retrieval、two-server PIR、lower bounds、arithmetic PIR、locally decodable codes、multiround 与 interactive。Hexagon 以 PIR、private information retrieval、two-server、linear reconstruction、arithmetic PIR、locally decodable、multiround PIR 等复查。IACR 直连 403，改读 Open Cryptology 的 2026 各月索引、交互检索和存档 PDF。ECCC 两个入口 503，改用作者 PDF。GitHub 以 arithmetic PIR、2-server PIR、locally decodable Lean、private information retrieval lower bound 及作者仓查找。检索可能漏掉异名、刚更新或未索引的工作。

本次取得的 AIS、Ragavan v2、Wang v1 的 PDF SHA-256 依次为

    8a6053190cf0221ab77a129cbf6651f4c2075a90b42d20ac8ae723fd8c2644f3
    3c1a76d86404cfafbd9ad8dd58d8b9b799c4a57b966e7e7e00c8d7bbc8457b41
    e3d7bcc58cf53d3b2d8db2bbce7aeefd7341f8e18b96db2be1b14d856d2575af

## 复查扩展

* 再查 Hexagon 的 Ragavan 最新 PDF，取得的仍是上列 v2 哈希。arXiv 另查电路大小、公式、上传长度与近期两探针代码。[Brakensiek 等，2610.38664v1，定义 2.7](https://arxiv.org/pdf/2610.38664v1#page=6) 的每个位置是一条向量，匹配边给方向差。[Block 等，2602.20278v3，定理 1](https://arxiv.org/pdf/2602.20278v3) 允许自适应两探针但码字为比特串。[Briët–Dvir–Gopi，1609.06355v2，定义 1.10、引理 1.11](https://arxiv.org/pdf/1609.06355v2) 处理平均情形的二元光滑码。三者都不能把同一台的多行任意选系数直接当一个标量探针。
* 回查 [Lee 定理 3](https://opencryptology.org/2026/1959.pdf#page=5) 的任意二元回复下界 $u=\Omega(N/2^d)$，用于 [CUTS](CUTS.md) 的虚拟短回答，线性见证情况另有自含证明。对照[既有同图应用](../apir-shared-reply-lower/RESULT.md)、[特征零控制轨迹](../apir-size-lower-round/TRACE.md)及[复核](../apir-size-lower-review/RESULT.md)。[公共限制](../apir-public-restriction-round/seeded/SEEDED.md) 的短种子矩阵用于 [LOCK](LOCK.md)。[频率字典的门](../pir-galactic-boolean-round/GATES.md) 按每个门内收集同类项后的和集支撑计，不是本文 [PIVOTS](PIVOTS.md) 所计的实际原生标量乘法门。
* 各文献只用列出的版本和相应模型作比较。本文的比较以原不等式直接优化为准，不等同于证明这些文献的所有可能推论均较弱。

## 有界次数补充

[Applebaum–Nir 2023/1378](https://opencryptology.org/2023/1378.pdf#page=16) 定义 2.7、定理 3.7、4.3 与推论 4.7、4.9，§4.4–4.5，PDF SHA-256 为 2967588ffa66bbbfa45824d99b58e73db57428db0d574bec23c0d5fcbaf2c06d。[DEGREES](DEGREES.md) 直接对照变量、位和原生宽度。另查 arXiv、Open Cryptology 及 Hexagon 中的 multilinear PIR、arithmetic servers、query degree 等。Itoh 2001 仅通过上述引文和 Razborov–Yekhanin §1.2 对照，IEICE 入口返回 403，J-STAGE 对应入口未取得正文。[一维曲线参数](FACES.md)使用 [Ollivier–Sadik 定理 2](https://arxiv.org/pdf/2201.11733v2#page=3) 的经典一元 Lüroth 结论。
