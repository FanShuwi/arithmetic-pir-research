# 版本、原证明和比较口径

查阅日为 2026-12-13。下面是用于推导和排除误认的公开材料，非完整优先权检索。$N$ 指数据库位数，$n$ 指索引位数。

## 本仓的起点

[四行五位置](../pir-packet40-round/RESULT.md)达到其局部问题 $b=5$ 的最优值，中段斜率 $13/4$。实际四段总和 $(2+o(1))\binom nJ$，$J=\lceil\log_2((n+1)/(1+\lfloor2a^2/35\rfloor))\rceil$。证明依赖[共享阶段](../pir-shared-stage-round/RESULT.md)的[不变量](../pir-shared-stage-round/PACKETS.md)、[整纤维](../pir-shared-stage-round/FIBER-PASS.md)和[协议与计费](../pir-shared-stage-round/UPPER.md)。相对旧调度是真实的比特节省。不能把一次降阶的行数限制当作一般下界。

[逐库分布式求值](../private-distributed-evaluation-round/RESULT.md)第 5–6 节把一个方向的单比特解码改写为异或预测，再差分与学习。$\log K$ 控制平移方向的向量 ANF 支撑，短向量不保证小 $K$。其验证程序 `python3 ../private-distributed-evaluation-round/verify-pair-pir.py` 在起点复跑通过，包括 2,097,152 对输入/掩码与 5,649 列、秩 5,628 的证书。[前缀检查](../pir-shared-stage-round/PREFIX.md)依赖本地能取得虚拟查询名或一阶矩。本轮 READOUT 的分数检查不需要这项假设，另需关于译码的条件。

## 原文

* [Ball、Podolskii、Prior，arXiv:2612.15483v1](https://arxiv.org/pdf/2612.15483v1)，第 3.1–3.7、5.1、5.2、5.5 节。定理 11 给出前缀置换及低次余项，定理 22 把这两份量直接用作查询，通信 $2(n+Lw)+(1+|\mathcal T|)w=2^{O(a^2)}$ 比特。PSM 还要向不知道输入的裁判隐藏中间信息。只拿一般 PSM 的定义不能直接作这种拆分。
* [Ragavan，Hexagon 2612.01006v2](https://hexagonmath.org/pdf/2612.01006v2)，第 4–7、11、12 节。二元平移、奇环提升、行多项式和参数调度给出定理 5.23，主系数小于 3.777。定理 7.17 的多项式通信使用 $O(\log n)$ 台。定理 11.9 对有限域仿射恢复且完美正确隐私的单轮协议给出 $\Omega(n^2/\log n)$，证明先取零库与单位库之差，再对代数独立的点用曲线与导数。论文标注的 Lean 版本为 `ef69ab761191ca6a28ec4439e2357c3e62c84927`。从[作者主页](https://sragavan99.github.io/)及论文链接追到 [12 月 11 日代码 0e62746](https://github.com/sragavan99/design-pir-quasipolylog/tree/0e627460f1e86a8e00265892c238e3de821da0ce)，查看了最近提交、README、CORRESPONDENCE 和证明文件。它扩展至定理 1.1 和线性下界等，未覆盖第 4.4 节、第 9 节。此处没有重建 Lean 依赖。
* [Bhattacharyya，Hexagon 2612.01538v1](https://hexagonmath.org/pdf/2612.01538v1)，第 3–5 节。引理 9 的多数前缀差、引理 10 的 Frobenius 填充使引理 4 的行次数至多 $D+2h$。引理 2 本身可直接给出一轮 $(L,L,1,b)$ 位的两台协议。命题 3 把第二个点积拆为两次读取，得到三探针、线性、零错的码。探针数的进展不能直接折算成两台总比特的降阶。
* [Lee，ePrint 2026/1959](https://eprint.iacr.org/2026/1959)，[公开存档](https://opencryptology.org/2026/1959/versions/20260918T235238Z.pdf)与[作者主页副本](https://keewoolee.github.io/assets/pdf/papers/P04.pdf)的 SHA-256 同为 `e2013ede8bb87a0d55c33fe24c42dbb12e7851489da49b557eb513dd3bf0a325`。定理 4、8 的 $(6-o(1))\log_2 N$ 使用其对称固定宽度单轮定义，定理 8 要求固定正确优势大于隐私误差。引理 1–2 的实值读出和对称子空间压缩用于本轮。参照 [Kerenidis–de Wolf](https://arxiv.org/abs/quant-ph/0208062)。
* [Bogner、Verduyn Lunel，Hexagon 2612.01087v1](https://hexagonmath.org/pdf/2612.01087v1) 第 3 节的环闭合及 [Lean 仓 f65bd82](https://github.com/kevinbogner/polynomial-CDS/tree/f65bd8221368b464374057172aa88dca8561a1ce) 的 `CDS/Approximate.lean` 明列解码所用的两个输入。另见 [May，ePrint 2026/3254](https://opencryptology.org/2026/3254) 第 5 节。用到多服务器 PIR 的 CDS 与客户端不知道库的两台经典 PIR 有不同的信息条件。
* [Wang，Hexagon 2612.01306v1](https://hexagonmath.org/pdf/2612.01306v1) 以原生域元素计费。去掉多项式规模后布尔与全域算术之间的常数因子转换，不能把长字按一比特计。
* [Dujmovic、Lai、Wichs，ePrint 2026/3179](https://opencryptology.org/2026/3179/versions/20261207T152044Z.pdf) 第 2.5、7 节的多数构造用接近正交的符号向量和可检测的不确定位置。单服务器客户端预处理需要私有提示，完整协议约平方根的总通信；其中小的在线量不能替代本题的四段长度。
* [Henzinger、Ragavan，arXiv:2611.11859v1](https://arxiv.org/abs/2611.11859) / [ePrint 2026/2836](https://opencryptology.org/2026/2836) 优化 $N+1$ 位存储下的服务时间。作者主页还链接[前作的有限差分代码](https://github.com/ahenzinger/finite-diffs-pir/tree/4574a4f8c52eeda165e110cbb64f834397d7c049)，含实际参数脚本。研究对象与只计总通信的目标不同。
* 其他约束与替代构件包括 [Dvir–Gopi](https://arxiv.org/abs/1407.6692)、[Ghasemi–Kopparty](https://arxiv.org/abs/2512.09941)、[Gupte–Ragavan v2](https://arxiv.org/abs/2607.22033v2)、[Beimel–Lasri 2026/1211](https://opencryptology.org/2026/1211)、[Peng–Wu 2612.00564v1](https://hexagonmath.org/2612.00564v1) 与[存档 v1.2.0](https://zenodo.org/records/24895373)。解码多项式的稀疏度、给定模数的份额转换和匹配向量族大小各有限定条件。[Razborov–Yekhanin](https://theoryofcomputing.org/articles/v003a012/v003a012.pdf) 定义 3.8 要求整个群的自然分享。[Dvir，2512.19638v1](https://arxiv.org/abs/2512.19638) 的秩间隔依赖不可约表示。这些限制未被当作任意查询耦合下的障碍。

## 检索范围

Hexagon 同时检查无版本号入口、PIR、private information retrieval、locally decodable、disclosure、cs.CC 及引用。arXiv 检索相关标题、双服务器、私密同时消息、局部解码、自适应、多轮及作者文献。IACR ePrint 年表、检索页和 RSS 直接返回 HTTP 403，另用 [Open Cryptology](https://opencryptology.org/) 从 ePrint OAI-PMH 同步的元数据和可用 PDF。按最新顺序检索 PIR、private information retrieval、locally decodable、distributed point function、private simultaneous messages、matching vector、conditional disclosure、decomposable randomized、作者及组合条件，并在 2026 PDF 全文检索三个主编号、many-server PIR 等。可复核的两个入口为 [时间顺序](https://opencryptology.org/api/search?q=PIR&sort=new)和[全文](https://opencryptology.org/api/fulltext?q=year%3A2026+%22many-server+PIR%22)。镜像抓取时间不等于作者修订时间。不能保证覆盖当日未同步条目或其他未公开稿。

## 实数近似与几何编码

* [Briët、Dvir、Hu、Saraf，arXiv:1402.6952v1](https://arxiv.org/abs/1402.6952v1)，[ICALP 2014](https://doi.org/10.1007/978-3-662-43948-7_22)。核对了定义 1.2、定理 1.3 后的猜想、1.4、1.7 和第 2–3 节的化简与切割。[Dvir 主页稿](https://www.cs.princeton.edu/~zdvir/papers/BDHS14.pdf)与 [Saraf 主页稿](https://www.math.toronto.edu/ssaraf/approxLDCs.pdf) 的 SHA-256 均为 `45b8a23179a3189cce220e7a800238a02242d2d8e732ad2d4fac71102a399ac2`。[Briët 主页稿](https://homepages.cwi.nl/~jop/ApproxLDCs.pdf) 的相同段落也列出该猜想。
* [Guo、Shamai、Verdú，arXiv:cs/0412108v1](https://arxiv.org/abs/cs/0412108v1)，第 II.B 节定理 2、(22) 及 (47) 的面积形式。AREA 在有限支撑情形重证了所用公式。另核对 [Arunachalam、Doriguello，2109.02600v3](https://arxiv.org/abs/2109.02600v3) 的大字母 LDC 与 [2411.14361](https://arxiv.org/abs/2411.14361) 的奇数探针约束，定义有别。
* 在 arXiv、Hexagon、ePrint 镜像、上述作者主页、Crossref 以及可访问的引用入口继续检索 approximate LDC、approximate locally decodable codes、real、Gaussian、I-MMSE、geometric、entropy、作者组合和相邻引文。未据此确认是否已有等价证明。部分引用接口限流，搜索无结果不是首创性证据。

## 交互、纠错与隐式图表示

* [Ishai、Shi、Wichs，ePrint 2024/976](https://opencryptology.org/2024/976)，第 3.1 节、第 5 节定义 1、定理 5.1 和附录 B。用于下界的是带一个提示、合并 $t$ 个目标的通信条件。不能把 $t$ 取成一以后仍使用 $t=\sqrt N$ 的推论。另对照 [Bitansky、Couteau、Mazor，ePrint 2026/2101](https://opencryptology.org/2026/2101) 的秘密钥匙、随机预言机和交互，以及 [SPIDER，2605.21857v1](https://arxiv.org/abs/2605.21857v1) 的客户端状态。
* [Block 等，2602.20278v3](https://arxiv.org/abs/2602.20278v3)，第 1.2 节、定理 1 及命题 1。二元两探针松弛码中的擦除与未损坏码字的完美恢复有特定要求。猜第一份回复的办法在长回复时不便宜。另查 [Goldberg、Gur、Saraogi，2611.04678v2](https://arxiv.org/abs/2611.04678v2) 的自适应松弛码，以及 [Bhattacharyya、Gopi、Tal，1611.06980v2](https://arxiv.org/abs/1611.06980v2) 的大字母零错 LCC；后者要求能纠正编码坐标。
* [Hatami、Hatami，2111.13198v2](https://arxiv.org/abs/2111.13198v2)，定理 1.4 与第 3 节构造，说明遗传类的计数界本身不总能转换为短标记。[Bonnet 等，2409.04821v1](https://arxiv.org/abs/2409.04821v1)，定理 1.1 及 [Sylvester、Zamaraev、Zhukovskii，2611.15299v1](https://arxiv.org/abs/2611.15299v1) 定理 1 用到更强的类条件。还检查了 [Cardinal、Sharir，2602.10922v2](https://arxiv.org/abs/2602.10922v2) 的半代数假设与 [Rotbart，2612.16638v1](https://arxiv.org/abs/2612.16638v1) 的最大度数代价。后者若直接给所有允许边作任意标记，会丢失同一目标上大量重复的结构。

## 整数进位与常值子空间

* [Cohen、Tal，arXiv:1404.0654v1](https://arxiv.org/abs/1404.0654v1) 第 3.1–3.2 节、附录 B 的二元证明，特别是式 (B.1) 的门槛及 (B.2) 的延伸计数。这里的证明在补空间上对解数取模二，所需的是按奇数次覆盖，和原文的互不相交划分有别。另查 [Boyar、Find，1410.1318v2](https://arxiv.org/abs/1410.1318v2) 的代数厚度与正规度。该文的稀疏度计二元多项式，不等于这里用的有理 Walsh 支撑。

## 高重数插值

* [Sidman、Sullivant，math/0611696v3](https://arxiv.org/abs/math/0611696v3) 的定义 1.1、引理 2.2 和极化讨论给出用高阶导数约束齐次式的相关框架。原文在特征零，不能把含 $p!$ 分母的同构用于这里的特征 $p$、次数 $p$。
* [Ghorbani 等，0709.3144v1](https://arxiv.org/abs/0709.3144v1) 推论 3 的 Wilson 包含矩阵对角形说明若干完整集合上的秩。HOLE 只用到相邻层的两个情形，给出直接容斥证明。加入间隔并按平移合并后的线性方程另作推导。

## 跨一次进位的关联

* [Kühne、Pendavingh、Yashfe，arXiv:2012.07361v1](https://arxiv.org/abs/2012.07361v1) 第 2.2、3.1–3.2 节与图 1、2 给出用射影关联编码运算的 von Staudt 方法。[三维恢复](PLANE.md) 使用其加法思想，把局部环上的唯一性和双服务器的恢复条件另行证明。[Dewar 等，arXiv:2610.01854v1](https://arxiv.org/abs/2610.01854v1) 中的 liftability 针对截断与实现空间，和此处从特征 $p$ 到 $p^2$ 保持既有关联有区别。
* 对照了 [Gupte–Ragavan，ePrint 2026/1515 的 2026-11-13 存档](https://opencryptology.org/2026/1515/versions/20261113T033218Z.pdf)和上列 arXiv v2。前者 PDF 的 SHA-256 为 `ca199c6a80dccd22e65493e582826dccd8544d57e6bea3b45701864fc8ede31c`。定理 1.2、推论 1.3 和多服务器应用涉及特殊合数与稀疏解码多项式，不能把服务器总数的改善计成这里的三维回复协议或普通两台总位数降阶。

## 乘法角色与迹的检验

* [Katagiri，arXiv:2611.25978v2](https://arxiv.org/pdf/2611.25978v2#page=10) 第 3.2 节命题 3.3、3.5 和 [Kramer-Miller，arXiv:2404.06968v1](https://arxiv.org/abs/2404.06968v1) 引言。二进整系数和形式乘积是经典 Artin–Hasse 性质。[TRACE](TRACE.md) 直接用 Möbius 乘积和有限精度证明所需版本。稀疏支撑检验另需选择窗口、截断系数、处理循环进位和补集反演。
* [Marin–Mogilnykh，arXiv:2408.12154v1](https://arxiv.org/abs/2408.12154v1) 式 (1) 引述 Wilson 的固定层秩公式。[De Concini–Procesi，arXiv:2611.32315v1](https://arxiv.org/abs/2611.32315v1) 第 4 节介绍除幂。[TRACE-BALL](TRACE-BALL.md) 对并层包含矩阵直接归纳，在整数外代数中作一次换基后再约化，未使用特征零分解或需要排除特征二的不变式结论。

## 有序对轨道与实际作用在点上的置换

* [Lansdown，arXiv:2206.08663v2](https://arxiv.org/abs/2206.08663v2)，定理 1.1、推论 1.2 及第 2–4 节。[作者软件页](https://jesselansdown.com/Software/)所列 [AssociationSchemes](https://github.com/jesselansdown/AssociationSchemes/tree/0f071cdbdbd101b456615a0afc899ad226c1d2a8) 的 [GraphsAndAutomorphsims.gi](https://github.com/jesselansdown/AssociationSchemes/blob/3aa372712ee4dfe3f7ed5c39c2018d43129a4e2d/gap/GraphsAndAutomorphsims.gi#L94-L218) 分别处理固定各颜色的点自同构与代数自同构。[这里](ORBITAL.md)另建图直接取能提升到点的颜色置换。原作者公开的 [Zenodo 补充数据 8025982](https://doi.org/10.5281/zenodo.8025982)（Jesse Lansdown，CC BY 4.0）给出关系矩阵，复算了其中 47 个文件的 24,678 个方案，未重做分类。
* [Morris、Morris，arXiv:2303.04085v1](https://arxiv.org/abs/2303.04085v1) 定理 2.6 和 [arXiv:1403.4557v1](https://arxiv.org/abs/1403.4557v1) 第 2 节引述 Babai 的正则子群共轭判据。这里直接对全套有序对关系计数，不把结论外推给单张无色图。另对照了 [Tracey，arXiv:1601.02561v1](https://arxiv.org/abs/1601.02561v1) 关于传递群生成元数与群阶的界。这里要大的是正规化子模掉保色群之后的商。
* 同期 [dc8987e](https://github.com/FanShuwi/arithmetic-pir-research/tree/dc8987ece541d2d2dc80d7867a2179d25719daad/checkpoints/pir-tensor-transfer-round) 的 [ROUTING](../pir-tensor-transfer-round/ROUTING.md)、[NEIGHBOURS](../pir-tensor-transfer-round/NEIGHBOURS.md) 和 [TRANSVERSALS](../pir-tensor-transfer-round/TRANSVERSALS.md) 用到交互计划、改变上传串与一组标记横截面的同轨关系。这里群和全部测试预先公开，与库无关，库只选一个置换代表。两台各自收到一个点，回传该点的像。没有给客户端一组供选择的备选标签。

## 原库探测、回复证书与近似次数

* [Yeo，ePrint 2022/828](https://opencryptology.org/2022/828)，第 1.2、3.1–3.2 节，特别是引理 3 后的模型说明、引理 4、5 和定理 6。该文对多服务器、私有预处理、原条目的复制给出查询探测数与提示位数的乘积下界，允许交互和错误。另见 [Persiano–Yeo，ePrint 2022/235](https://opencryptology.org/2022/235) 的单服务器公开提示模型。[本轮](CERTIFICATE.md) 只约束一台在强制路径上的分数证书，另一台可任意访问库并与客户端交错，计其实际总通信。没有把第一台回传的真实交互记录直接当作目标无关的离线提示。
* [Henzinger–Ragavan，ePrint 2025/2008](https://opencryptology.org/2025/2008) 2026-07-02 稿，定理 3.2。对预处理后编码逐格计实际时间和存储，与一条路径需要多少原库位才能证实有别。 [Holmgren–Wu，2609.18020v1](https://arxiv.org/abs/2609.18020v1) 定理 1.5、1.8 的通信下界需要分解编码的设定。另对照同期 [9d7eca1](https://github.com/FanShuwi/arithmetic-pir-research/tree/9d7eca1a66c1dc997a6dc8a5465c77ba36f6c7dd/checkpoints/pir-tensor-transfer-round) 的幂零类、字母作用与掩码乘积，不限制于这类交互。
* [Chakraborty 等，2211.03396v3](https://arxiv.org/abs/2211.03396v3) 定义 4.4、[Kayal 等，2609.26757v1](https://arxiv.org/abs/2609.26757v1) 定义 34 和定理 6、[Anshu、Ben-David、Kundu，CCC 2021](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.CCC.2021.30) 第 2.3.1 节及引理 28。式 (9) 复用最后一篇的分母放大和 Chebyshev 多项式，末步直接对独立选块的期望求端点导数。分数证书与有界近似次数的二次关系已有先例。[Balodis，2608.30351v1](https://arxiv.org/abs/2608.30351v1) 的四次间隔说的是整数证书。

## 有限域直线、加权分布及角色掩码

* [Chao、Hunter、Pohoata、Yu、Zhang，arXiv:2612.02415v1](https://arxiv.org/abs/2612.02415v1) 定理 1.1–1.3、第 2 节的整条证明，尤其引理 2.5–2.9。另查 [Hunter 等，2601.19879v1](https://arxiv.org/abs/2601.19879v1) 的点线匹配、[Chao–Yu，2601.20851](https://arxiv.org/abs/2601.20851) 的代数分散条件以及 [Zhang 的研究页](https://shengtongz.github.io/research.html)。在这些题目上还查了 Palomar 公开数据和 GitHub。
* [Palomar 登记 2026-09-06-000002 v1](https://palomar-registry.org/entry?id=PALOMAR-2026-09-06-000002&version=1) 的[原始记录](https://data.palomar-registry.org/entries/PALOMAR-2026-09-06-000002-v1.json) 固定于 [0cd3550](https://github.com/shengtongz/Nikodym/tree/0cd3550000630f4653fac67db43c2d264a0ca426)，也有[存档](https://github.com/PalomarArchive/ShengtongZhang-alt--Nikodym--ff803761ed4e/tree/0cd3550000630f4653fac67db43c2d264a0ca426)。作者仓 [38d16dc](https://github.com/shengtongz/Nikodym/tree/38d16dcdbaef04f6f85e5dee92905b7db2eba930) 相对登记版本只改了 README。Lean 文件最近实质提交 [c43fd4a](https://github.com/shengtongz/Nikodym/commit/c43fd4a4bfb695894d7bac8a01cbcbc17627a5d4)。对读 [9 月插值证明](https://github.com/shengtongz/Nikodym/blob/0cd3550000630f4653fac67db43c2d264a0ca426/docs/Nikodym_sharp_power_saving.tex)、[InterpolationCut](https://github.com/shengtongz/Nikodym/blob/0cd3550000630f4653fac67db43c2d264a0ca426/Nikodym/LowerBound/InterpolationCut.lean#L75-L116) 和 [CarrierBound](https://github.com/shengtongz/Nikodym/blob/0cd3550000630f4653fac67db43c2d264a0ca426/Nikodym/LowerBound/CarrierBound.lean#L96-L143)。其 $8d^2+1$ 常数证明用更强的 Hilbert 函数上界。未本地重建 Lean。[相对版本](RELATIVE.md) 的多例外、限制支持、切片插值和最大算子以及 [PIR 应用](LINES.md) 都没有借用登记结论的形式化保证。
* [Sombra，alg-geom/9610006v1](https://arxiv.org/abs/alg-geom/9610006v1) 命题 2.11 的 Veronese 证明给出 arXiv 版使用的上界。[Walsh，1811.07865v2](https://arxiv.org/abs/1811.07865v2) 定义 2.4 和定理 2.6 提供复数域上按定义次数的下界。[Ellenberg、Oberlin、Tao，0903.1879v2](https://arxiv.org/abs/0903.1879v2) 定理 1.6、2.1 处理有限域曲线最大算子，参数点与曲线的条件不同。
* [Shinagawa、Eriguchi、Satake、Nuida，2209.01859v2](https://arxiv.org/abs/2209.01859v2) 定理 2.8、3.3 的 Peralta 素数与二次特征值偏移，[Eriguchi，ePrint 2025/1959](https://opencryptology.org/2025/1959) 附录 B.1 图 10、命题 B.2，[ePrint 2025/1815](https://opencryptology.org/2025/1815) 第 3.2 节及 [Ball 等，2610.21216](https://arxiv.org/abs/2610.21216) 的对称函数比较。这里在单个较大域上取参数，扩域中乘均匀非零元并向客户端额外发送一位，全部付费。

## 多层合并与含结构化测量的频率检验

* [Ragavan v2](https://hexagonmath.org/2612.01006v2) 定义 7.9、引理 7.15–16 和定理 7.17。前缀查询与末台查询用于多台模型。[FLATS](FLATS.md) 重建较长的差分路径，检查把这些路径压到两台时的实际测量。另对照同期 [d851b14](https://github.com/FanShuwi/arithmetic-pir-research/tree/d851b1466832d0709bfa06b8adf03241c20f36fd/checkpoints/pir-tensor-transfer-round) 的 [HADAMARD](../pir-tensor-transfer-round/HADAMARD.md)，那里要求从选定字母恢复掩码值。本轮 [WALK](WALK.md) 不需要出现这类掩码，用的是 [TESTSPACE](../pir-tensor-transfer-round/TESTSPACE.md) 的乘法矩阵及两端额外的任意字母。
* [Ben-Aroya、Regev、de Wolf，0705.3806v2](https://arxiv.org/abs/0705.3806v2) 定理 11、[Briët，1611.06385v2](https://arxiv.org/abs/1611.06385v2) 引理 4.1、定理 4.2 及推论 4.4 和 [Kothari、Manohar，2311.00558v1](https://arxiv.org/abs/2311.00558v1) 第 3.1 节、4.2 节。原文分别用矩阵超压缩、Banach 空间嵌入及长链的谱反证。此处统一库上的不同块还可取决于各自整组测量，不能把块系数同目标符号直接视作独立。WALK 第 3–5 节用短矩阵乘积的秩支撑、两端析取和二阶矩修正。额外字母的二阶矩选择受上列 Lee 引理 1、2 启发。

## 主子式与算子秩

* [van Geemen、Marrani，1903.01228v2](https://arxiv.org/abs/1903.01228v2) 定理 2.3、第 3 节与 [Al Ahmadieh、Vinzant，2105.13444v1](https://arxiv.org/abs/2105.13444v1) 推论 5.5。特征二的对称主子式与 Pfaffian 坐标有关，主子式展开可以只留不交配对和单点。另核对了 [Rincón，1004.4950v1](https://arxiv.org/abs/1004.4950v1) 第 2 节 Wick 关系及 [Ding、Kim，2601.19830v2](https://arxiv.org/abs/2601.19830v2) 的正交拟阵框架。
* [Wei 等，2610.02172v1](https://arxiv.org/abs/2610.02172v1) 附录式 (B8)–(B17)、引理 13 与 [Reardon-Smith，2610.03699v1](https://arxiv.org/abs/2610.03699v1) 式 (25)–(37)。其矩阵按 Majorana 作用列出，利用秩的次可加性。论文处理复向量和量子态。[SPIN](SPIN.md) 的 (10) 直接在特征二给出次数估计，(9) 选择定数目的翻转和补集上的低次测试，(6)–(8) 用双边缘控制行、列交空间，缺一面就算不出该 PIR 界。该文中的实数近似论证未用于比特库。
* 核对 [or1426/Gaussian-rank-magic-states 3455963](https://github.com/or1426/Gaussian-rank-magic-states/tree/34559637312fc934dd09a06ed38e891e43849c6e)，实质提交 [927068b](https://github.com/or1426/Gaussian-rank-magic-states/blob/927068b7f4fc4e596c1a5de22ce60ef7ff1ef519/gaussian-rank-bounds-plot.py)。只截取从 `def count_cosets_for_all_p` 到 `def finite_lower_bound` 之前的函数跑了原逻辑和将 `math.pow` 替换为内建 `pow` 的整数逻辑。$0\le k\le30$ 有 1,072 个中间计数不同，首例 $(k,p)=(14,18)$ 为 16117058069986310 与 16117058069986308。该范围 `find_info_for_table` 的最终三元组没有变化。此观察不否定原论文的不等式。[Cudby、Strelchuk，2307.12654v4](https://arxiv.org/abs/2307.12654v4) 附录 E 所指 [JoshCudby/GaussianDecomposition 0454344](https://github.com/JoshCudby/GaussianDecomposition/tree/0454344ae11b9f15be76c15768f5efd0736c33f4)，[a283334](https://github.com/JoshCudby/GaussianDecomposition/tree/a283334636259e0f02f09491d87e1b8aa2db733b/rank_decomposition) 的递推、局部拟合与退火代码是复系数数值寻解，不作为这里二元精确证书。

### 任意域的短描述和次数

* [Dvir、Gutfreund、Rothblum、Vadhan，On Approximating the Entropy of Polynomial Mappings](https://people.seas.harvard.edu/~salil/research/poly-entropy-ics.pdf)，核读定理 5.7、引理 5.9–5.11 与推论 5.12。作者 PDF 的 SHA-256 为 `e7769ddb3292a0b1989541a2b7f6d863d327ed2443e9cd63dff0da76386907a9`。二元仿射限制保持特征二的次数。特征零可比较整数约束的两个核，奇特征一般不能比较。[Zhong 2609.06371v1 §3 前的随机仿射立方体](https://arxiv.org/pdf/2609.06371v1) 也在二元域使用两两独立和保次，关注的是采样分布相距多远。
* [O'Donnell，Analysis of Boolean Functions，2105.10386v1 §9.5 第 264 页](https://arxiv.org/pdf/2105.10386v1)，核读小集合扩张定理及其超收缩形式。[CUBE](CUBE.md) 先条件在两组新变量上，使每个原变量的联合分布独立，再控制代换的命中概率。这里没有假设两点独立。
* [并行提交 baa98ea 的 DEGREERANK](https://github.com/FanShuwi/arithmetic-pir-research/blob/baa98ea145482dbbc18dfc9a051742159fb32326/checkpoints/pir-tensor-transfer-round/DEGREERANK.md) 使用 Shannon 熵，这一条件下不能直接消去二次次数损失。本文用实际传输 $v$ 位的条件，并继承该文把逐个读数预测接入 PIR 的步骤。

### 按整库选说明与差分的法向量

* [Hanneke–Yang 1410.0996v1，定义 2](https://arxiv.org/pdf/1410.0996v1) 给出星数。这里需要带方向的正见证替换为负标签，还要保持其余位置的**见证**。核读 [Hongmin Li，2608.21793v1，定理 3.1、引理 4.1](https://arxiv.org/pdf/2608.21793v1)，其抽取固定整个检验表，这里只固定除当前坐标外的一个随机子表，不以剩余条件熵仍然线性大为前提。另对照 [Goldberg–Gur–Saraogi 2611.04678v2](https://arxiv.org/pdf/2611.04678v2) 处理的放宽型局部译码半径，不在 PIR 中假设码字受到破坏。
* [Beierle、Leander、Perrin 2108.13280v3，定义 2](https://arxiv.org/pdf/2108.13280v3) 的二次 APN 映射有唯一差分法向量。[Carlet、Thornburgh 2608.23888v2，第 3 节命题 3.1](https://arxiv.org/pdf/2608.23888v2) 说明强平台函数与差分在仿射像上平衡的等价。这里只取“是否存在某个非零法向量”作测试，不假设这两类特别性质。另查十二月 [2612.15617v1](https://arxiv.org/abs/2612.15617v1) 的二元变量 APN 族，参数放宽没有提供任意位型的打散。

### 随机乘积和相对广义汉明重量

* 核读 [Geil–Martin 1407.6185v4，定义 2.2](https://arxiv.org/pdf/1407.6185v4) 和 [San-José 2503.17764v2，定义 2.7](https://arxiv.org/pdf/2503.17764v2)。[GHWs 仓库 3af90be](https://github.com/RodrigoSanJose/GHWs/tree/3af90be10ed712592f9a75cdb731e29741783266) 的 [1.3.0 核心实现](https://github.com/RodrigoSanJose/GHWs/blob/da8a49f98f1d106ed8495011430f68f61b846c98/GHWs/core.py#L1437) 使用信息集、上下界和子空间搜索，核对了 [40e6dd1](https://github.com/RodrigoSanJose/GHWs/commit/40e6dd1583632d8d8a83b4ccfa134d16a88954a9) 后的相对重量入口。未运行 Sage 包，本文直接逐商基和提升枚举。对照 [Alfarano 等 2606.16669v1 定义 2.1–2.3](https://arxiv.org/pdf/2606.16669v1)，广义覆盖半径的最坏陪集不局限于给定商子空间。
* [Chen–Ye 2409.04034v4 命题 4.4](https://arxiv.org/pdf/2409.04034v4) 比较固定阶的解析秩与几何秩。[THIN](THIN.md) 利用二元布尔环的对角结构直接计每一层切片的秩，所需阶数可以增长。

### 低拒绝概率的奇偶测试

* 核读 [Bhattacharyya、Kopparty、Schoenebeck、Sudan、Zuckerman，0910.0641v2 定理 1、引理 8–10 与 12](https://arxiv.org/pdf/0910.0641v2)。用的是随机独立方向生成的均匀仿射平坦集上的检验。引理 12 的应用处 $K>72\cdot 2^j$，$j$ 为所测次数，缝合时可取至少 $j+2$ 个独立超平面，故在另一超平面上未覆盖比例至多 $2^{1-\ell}<2^{-j}$。应用处不需要边界 $\ell=j+1$ 的更强覆盖估计。本文稀疏指示的次数 $d$ 和所测次数 $j=N-d-1$ 差得很远。
* 对照 [Sanders 1011.0107v2 §6](https://arxiv.org/pdf/1011.0107v2) 的 Chang 界。[DUST](DUST.md) 用的是初等二元熵证明和偶数次卷积，不调用四次和集中包含大子空间的强定理。

## 2026-12-14 结卷复核

* 再查 arXiv 的 private information retrieval、locally decodable codes 和上述论文的 Hexagon 入口，本轮用的版本仍为 [Ball–Podolskii–Prior v1](https://arxiv.org/abs/2612.15483v1)、[Ragavan v2](https://hexagonmath.org/2612.01006v2)、[Bhattacharyya v1](https://hexagonmath.org/2612.01538v1)。检索截点不保证覆盖未收录或未公开的修订。
* Ragavan 的仓库在前述 0e62746 后有 [12 月 13 日的 1413d6e](https://github.com/sragavan99/design-pir-quasipolylog/tree/1413d6e79247205cc6a10150345bb5dd14fd33f0)。README 开头的未覆盖说明滞后于文件。核读新版 [STATUS](https://github.com/sragavan99/design-pir-quasipolylog/blob/1413d6e79247205cc6a10150345bb5dd14fd33f0/STATUS.md)、对应表和 [9.1 证明文件](https://github.com/sragavan99/design-pir-quasipolylog/blob/1413d6e79247205cc6a10150345bb5dd14fd33f0/DesignPIR/Proofs/thm_depir_two.lean)，已有 `thm_depir_two`。状态表自报 144/144 个标签已证，这个数字只指所列标签。此轮没有重建 Lean、Mathlib 与 cslib-frontier。
* [Alman、Huang、Yeo，ePrint 2026/3307](https://eprint.iacr.org/2026/3307)，[镜像 PDF](https://opencryptology.org/2026/3307.pdf) 署期 12 月 10 日，SHA-256 为 `f8f75eefa6426c337134813e690087211d2bab97a256bd57b13dc2b51da863c7`。核对定理 3.2 的请求与回复、5.8 的非线性份额转换和 6.3 的代入。主要进展是固定 $t\ge2$ 时仅需 $t+1$ 台即有次多项式通信。正式定理 6.3 **也包括** $t=1$，但此时给出的 $2^{O(\sqrt{\log N\log\log N})}$ 不改进双服务器比较线。IACR 直连的 HTTP 403 限制见上文，版本判断依赖可读存档。
* [Sotnikova–Valyuzhenich 的综述](https://arxiv.org/abs/2102.11142v1)、[Krotov–Mogilnykh–Potapov](https://arxiv.org/abs/1412.3792v3)、[Shi–Krotov–Özbudak](https://arxiv.org/abs/2211.00298v1) 的定理范围及未能直接取得的文献已列在 [RANK-TRADES 第 1 节](RANK-TRADES.md)。[BASE-FAMILY](BASE-FAMILY.md) 说明与 Nelson–Norin 计数的关系。
* 更新至主线 [e17fe85](https://github.com/FanShuwi/arithmetic-pir-research/commit/e17fe85d6359a00a45290b821af4b4f313ab3733) 核对并行工作。[REPAIR](../pir-tensor-transfer-round/REPAIR.md) 的交互转换与 [SIMULTANEOUS](../pir-tensor-transfer-round/SIMULTANEOUS.md) 的单轮转换各有独立假设，不能由单轮耦合直接推到交互。两者都是把已有协议转成精确协议的结果。另见未并入该主线的 [8ac5a27 中的 TOTAL](https://github.com/FanShuwi/arithmetic-pir-research/blob/8ac5a27df74eb0a11b376edc3fab4d7af0ac6027/checkpoints/apir-short-shift-round/TOTAL.md)，其稿件写出主系数 $1/(2\log_2(3/2))$，仍为 $a^2$ 量级。只记录该快照的声称，不将它作为本轮已证结论。
