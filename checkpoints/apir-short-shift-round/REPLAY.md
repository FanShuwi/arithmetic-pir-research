# 核验与来源

在该目录用 CPython 3.12 运行，只有标准库。使用 LF 行尾，不要打开 Python 优化。复跑器分别生成标准输出，与所附日志逐字节比较，并打印 SHA-256。

~~~sh
python3 -B replay.py
~~~

## 核验内容

* [reciprocal.py](reciprocal.py) 用截断卷积从 $1$ 开始逐项计算倒数，检验求逆与数字抽取，三个参数组合合计 28,352 次抽取。再展开小奇环，按数据库单位列平行计算，真的生成掩码系数和按位置合并的回复。空位保留在计费中。见 [reciprocal.log](reciprocal.log)。
* $n=2$ 时每台上传全部 12 位。每个目标枚举所有 4,096 个种子，检查两台完整查询的频数、16,384 对查询、65,536 个单位列等式。$n=3$ 时把 8 个可能的完整偏移作为生成元，改传一个 8 位组合向量，右台翻转目标对应位。程序确认此例中生成元独立，且线性展开为相应的完整偏移。这里是单独的有限维版本，逐目标枚举 256 个种子与 16,384 个单位列等式。两例删去 $|J|>1$ 的项后，每对查询至少一个单位列错误。另测 $n=3$ 的完整 256 位版，48 对查询与 384 次单位列检查。这后一项是抽样。
* [wires.py](wires.py) 实传逻辑上的域字，$\mathbb F_8=\mathbb F_2[g]/(g^3+g+1)$。每个八进制数字是一个字，低位在前依次是 $1,g,g^2$ 的系数，记录序号从零起。每张系数表按 $(k,c_1,\ldots,c_h)$ 字典序列出，在查询内按行相连，每三位装一字，末字空位补零。回复按选择器的整数掩码升序、$k$ 升序、$c$ 字典序填满。客户独立地按 $k$ 的二进制数位展开 Frobenius 乘积，并和逐次卷积法交叉检查。三个实例用了固定的库和种子，分别遍历全部 4、8、32 个目标。详细收发见 [wires.log](wires.log)。脚本内部直接把逻辑字列交给两台独立函数，无外部网络。
* [translations.py](translations.py) 检查幂零乘积恒等式、全体小二元实例的有限消元、素数 2、3、5 上的核计算、达到二次维数的例子以及六变量二次方向的见证。最后一项在 $2^{15}$ 个掩码上逐一检查全部 64 点的代数正规形，见 [translations.log](translations.log)。这些检查对应 [TRANSLATIONS](TRANSLATIONS.md) 的纯平移定理。
* 四条记录及更大的数值例只取小奇环，不声称生成了渐近规模的原始设计。通用构造、复杂度和一般下界是数学证明。这些实验没有证明最优性。

## 共享进位

[carries.py](carries.py) 按原递归 (6) 展开整个多项式，独立于证明中的误差递推 (7)。先按多数函数的真值表作变换，再逐行做形式替换，将移位前后相加，检查每个系数。对 9 个参数组，普通点幂的二进制重量与遗漏位次数之和达到高次阈值的项都恰有目标一项，每行移位差均为零。还核对了 2,460 组递归宽度。在 $\mathbb F_4,\mathbb F_{16}$ 上检查所有点和所有行数据，在 $\mathbb F_{64}$ 上检查 8 份行数据的全部点，包含分母为零的特化。见 [carries.log](carries.log)。本轮新上界依赖 [CARRIES](CARRIES.md) 的数学证明。

## 输入归档

已读取本轮补传的 `APIR-short-extension-full-handoff.md`，含 Work 原始指令、完整回答和五份正文。附件 79,332 字节，SHA-256 为 `acf35b1780a7b64475c75b5bc4f1b94bf3b7abec26861fa63b4ec9c4a8f39413`。下表中的正文也分别从已授权私仓按指定版本读取，逐份核对了去掉首尾空白后的正文与附件内对应文本一致。引用的旧指令作为历史材料。Work 的分段上界是对照，本目录的证明不调用该上界。

| 版本和文件 | Git blob |
|---|---|
| [bea3624 · RESULT](https://github.com/FanShuwi/arithmetic-pir-research/blob/bea36240dd1b26d4387ec765d1049897e049bb98/checkpoints/apir-short-extension-round/RESULT.md) | `b37f26b9725602a9ddbe1b71ef6e371582fb63dd` |
| [bea3624 · TERMINAL](https://github.com/FanShuwi/arithmetic-pir-research/blob/bea36240dd1b26d4387ec765d1049897e049bb98/checkpoints/apir-short-extension-round/native/TERMINAL.md) | `5229555024589fbe8884b6d7e49a2a0e411a2afb` |
| [bea3624 · LIMITS](https://github.com/FanShuwi/arithmetic-pir-research/blob/bea36240dd1b26d4387ec765d1049897e049bb98/checkpoints/apir-short-extension-round/native/LIMITS.md) | `94bbfba4689fd938d1438f38542c8c80bb7ef0d4` |
| [be355b1 · RESULT](https://github.com/FanShuwi/arithmetic-pir-research/blob/be355b1f46aaa0c8352c4c5593cec123441347f0/checkpoints/apir-two-front-round/RESULT.md) | `fc91c100cc52f9e8990cd3be61e282c31e8cc252` |
| [c8aaa6b · RESULT](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/RESULT.md) | `c993bba62a1ee12f9b00df104dba869621946795` |

## 对照输入的先前有限证书

先前上界用到了 `c8aaa6bb754167e3cfeb634486389d9e20dc95c4` 的 [local 文件夹](https://github.com/FanShuwi/arithmetic-pir-research/tree/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/local)。在含该对象的私仓中可另外执行以下命令。它无需切换分支和改写已有文件。

~~~sh
d="$(mktemp -d)"
for f in p20.txt p21.txt p30.txt verify.py
do
  git show "c8aaa6bb754167e3cfeb634486389d9e20dc95c4:checkpoints/pir-shared-stage-round/local/$f" > "$d/$f" || exit 1
done
python3 -B "$d/verify.py"
~~~

本轮直接以该版本四个原文件重跑得到以下输出。只重跑了这三张表的代数正规形证书，没有重跑旧分支的全部搜索、真值表或 Lean。

~~~text
d=2 b=3 q=0 reps=72 terms=72 by_x_degree=[(1, 35), (2, 36), (3, 1)] row_degree=4 derivatives=[0, 0]
d=2 b=5 q=1 reps=298 terms=1486 by_x_degree=[(1, 210), (2, 380), (3, 895), (5, 1)] row_degree=6 derivatives=[0, 0]
d=3 b=4 q=0 reps=13454 terms=119182 by_x_degree=[(1, 8883), (2, 57777), (3, 52521), (4, 1)] row_degree=7 derivatives=[0, 0, 0]
~~~

## 多服务器的独立核验

[chain.py](chain.py) 用整数幂比较核对 [CODE-CHAIN](CODE-CHAIN.md) 的四组对数不等式。三组小码逐一检查乘法、线性和最小非零块数。把移位回复写成全部掩码位的布尔多项式，对所有点作 Möbius 变换，直接检验 $w=4,7,8$ 时每个需要处理的次数，最大一例涉及 63 位掩码。最后用 $n=4$、二次方向的三服务器完整协议，逐目标用完 $2^{20}$ 份种子。每个单位数据库是一条并行测试位，共 268,435,456 个等式。两块 10 位掩码独立，程序逐目标核对每块平移都是置换。第一台只读第一块的平移，第二台读第一块原文和第二块的平移，第三台读两块原文，联合计数因此完全确定。结果见 [chain.log](chain.log)。

## 反复配对的独立核验

[pairs.py](pairs.py) 逐次卷积构造 $L_x(Z)$ 的幂和倒数，对三个不同的 $n,D$ 核对两个系数的乘积是否等于选出的倒数系数。接着对 1 至 7 对输入穷举配对值、余项值和二元中心值，对比 [PAIRS](PAIRS.md) 的式 (8) 与 (9)。负对照故意略去偶数组的平票修正，2、4、6 对时分别出现 6、50、420 个错误。

完整的二次连续变换测试取 $n=3$，初始方向为 $(1,x_0,x_1)$，移位多项式为
$$
        X_x\big(y_0+(y_1+x_0 y_0)(y_2+x_1 y_0)\big).
$$
两个括号的乘积为不变量。程序按单位库展开 $X_x$ 的布尔多项式，保留非线性项，用实际系数位置把目标因子数从 3 降到 2 再降到 1。每台发送 $3\cdot703^2$ 位并回 9 位，共 2,965,272 位。通信开销在此小例中远超直接发送全库，目的是交叉检查组合。每个实发的完整数组都用随机位逐位填充。末字的字节填充只在脚本内存中使用。三组种子遍历全部目标，另检查两层常数项的偏移是否都逐位正确。日志见 [pairs.log](pairs.log)。

## 反向交换检验

[transpose.py](transpose.py) 直接验证 [TRANSPOSE](TRANSPOSE.md) 中九记录的四位查询例。穷举 512 个库、9 个目标和 16 个种子，另核对反向九式异或的冲突证书。对两端共用、两端可不同两种回复形式各自做二元秩计算。最后对 2、4、8 列的若干矩阵比较子式和与成对收缩，合计 39,374 个矩阵。见 [transpose.log](transpose.log)。一般的交换下界和有条件的通信归约由纸笔证明给出。

## 三元标量与另一端的系数表

[ternary.py](ternary.py) 枚举 28 组基并计算每个基的对偶，按实际标签合并。直接展开 $b=1,2,3,4$ 的全部移位三次式，逐一检验每个字符的每项抵消。$b=1$ 时遍历全部 $3^8$ 份种子与 8 个目标，核对 419,904 个字符分量，并核对每个偏移是置换。分别在 $\mathbb F_3$、$\mathbb F_9$ 上按完整列表测试 8、57 条记录，包含后者补零到 64 后的所有目标。$\mathbb F_9$ 可用 $g^2=-1$，整数 $u+3v$ 表示 $u+vg$。只用基域倍数和加减。另按布尔支集并集检查五个单步次数降幅，最大 $301$ 到 $101$。日志见 [ternary.log](ternary.log)。

## 两行一组后的形式幂次

[find_groups.py](find_groups.py) 搜索二元列轨道，强制每个扩域幂次位置在一个单项式中恰好属于点或一行。程序逐字节重建 [row20.txt](row20.txt) 和 [row21.txt](row21.txt)。[搜索日志](find_groups.log)给出列数和消元基大小。两份新证书都是完整单项式列表，和旧三张表的规格不同。

[groups.py](groups.py) 从两份证书检验每个形式位置、次数门槛和全部移位差。接着按 [GROUPS](GROUPS.md) 式 (4) 完整展开 10 组组合，包含两组都调用双行公式的情形、奇数尾行、精度 2 的通用构造和三组共用同一幂次。最大一例 140,608 项，逐项清除分母后直接施加行移位，检验了所有高次项和差分。另检验 3,570 组整数宽度。在 $\mathbb F_8,\mathbb F_{32}$ 上分别用不可约式 $T^3+T+1,T^5+T^2+1$，遍历点、掩码、两行移位，包括 $X=0$，投影到常数项后检查 65,536 和 4,194,304 次。详见 [groups.log](groups.log)。

## 两端恢复方向的路径计数

[walks.py](walks.py) 分别枚举两组参数下所有低于维数门槛的 2,824 与 11,051 个子空间，逐点计数。用整数 Walsh 变换计算 5 组乘积方向、14 组步数的最大原像占比。另构造两端 TV 和恢复错误各为 $1/16$ 的非均匀图，按 [WALKS](WALKS.md) 删去错误和过多质量，用有理数检验每步的边缘分布与端点异或。日志中的熵打印近似值，见 [walks.log](walks.log)。

## 三行一组

[triples.py](triples.py) 解码 [row22](row22.txt)、[row30](row30.txt)、[row31](row31.txt)，展开 5,020、7,132、317,212 个不同的完整项，检查形式位置、次数与八个移位差。每行是 6 个六位数字，最高位先写，字母表见 [TRIPLES](TRIPLES.md)。三张表是独立证书，复核无需搜索器。对最大一张另在 $\mathbb F_{64}$ 上取八组扩域数据，模 $T^6+T+1$，每组穷举全部 4,096 种布尔低列，包括扩域点为零的情形。共做 98,304 次投影移位检查。还核对了 3,570 组宽度。在不超过四组三行、精度不超过三的范围内，按每层所有允许的共享位置选择合并同一指数和，逐个检验 28,420 项进位后的重量与宽度。见 [triples.log](triples.log)。

## 任意相关查询的独立核验

[couplings.py](couplings.py) 用左右两种函数、一对非均匀查询和同时取自两端的译码信息检验[相关查询归约](COUPLINGS.md)。每组遍历 4 个目标、32 份基本种子和 4 个单位列，每边的 360 个额外随机位抽样三次。每组 1,536 次等式检验。基本边缘作精确计数，新增位在固定旧样本时是双射。另两组分别刻意产生右台 TV 为 $1/16$ 和正确性错误为 $1/32$ 的情形。见 [couplings.log](couplings.log)。

## 地址拆分和矩阵证书

[find_matrices.py](find_matrices.py) 通过 (4) 的化简列重建 $5\times4$ 和 $6\times3$ 的两份证书。再用 [matrices.py](matrices.py) 直接将每项中的矩阵元逐一替换，对三种长宽分别验证两个方向的完整二元多项式恒等式及两边次数。[搜索日志](find_matrices.log)和[协议日志](matrices.log)均可复跑。协议测试枚举 $3^9$ 对不交支集，对 512 个目标各抽一份 81 位完整种子。每个回复位置用一条 512 位向量并行模拟 512 个单位数据库的值，共 262,144 个解码检查。若只读常数位，512 个目标都至少有一列错误。另有完整的三位字实例。九位极限只针对 [MATRICES](MATRICES.md) 中规定的地址拆分、非对角矩阵和对侧仿射次数。

## 分块编码后配对

[coded_pairs.py](coded_pairs.py) 在 $\mathbb F_4$ 上取四点评价，把四位编成四个两位块。逐一计算 16 个消息平移下 256 个形式单项式的系数，检查块支集和总次数。取八位地址，每个目标抽一份完整的两台查询，服务器在不读目标的情况下算出 247 个位置的回复，验证全部 65,536 个单位列等式，另在三位字稠密库上核查三个目标。末尾五行只计算假设参数下的整数长度递推。见[日志](coded_pairs.log)和[证明](CODED-PAIRS.md)。

## 扩域点上的插值

[packed.py](packed.py) 在 $\mathbb F_{32}$ 上枚举 15 个相关数字集，对确定的 32 个五维点检查全行秩，并在独立求值后核对所有插值数据。每份单位库通过一个五位域值参与中间计算，输出只保留常数坐标。左台只用自己的输入，遍历全部虚标签计算剩余函数，验证高次数为零。遍历所有首掩码和目标，每个首掩码抽一份后续完整掩码，合计 32,768 次单位列核验。三个三位字样例另列两边消息，见[日志](packed.log)和[证明](PACKED.md)。

## 一层的精确门槛

[half.py](half.py) 检查 [HALF](HALF.md) 中独立位置的插值系数、随机仿射映射下的两份相同右查询及其错误计数。四位地址完全枚举，六位取 25 个完整种子，十位取一个。用数据库的布尔单项式基同时验证所有地址，并检查三位字数据库收发结果。见[日志](half.log)。

## 张量访问与交互

[cuts.py](cuts.py) 用有理数证书核对 255 种支集、每个张量的 216 组基和 31,875 次覆盖判定，并在四条记录上核对完整本地分布。[adaptive.py](adaptive.py) 在九条记录上检验非线性双射、先读一位才确定的目标矩阵、条件化前后可见的所有输入。它对两次运行的 14,112 组条件、目标和种子对比较叶子概率，正交补测试中没有依靠张量不等式。见[原理](CUTS.md)、[张量日志](cuts.log)、[交互日志](adaptive.log)。

## 两个冗余位

[extra.py](extra.py) 将 7 位数据库加两位非线性校验，再用交互算例的逆编码。完整地遍历了 128 个库和 7 个目标，并对 10,976 组条件、目标和种子对比较了真实分布与所在仿射空间的均匀分布。独立性和 TV 用精确计数，熵差用浮点数核对。见[证明](EXTRA.md)和[日志](extra.log)。

## 重排坐标后取幂和

[mellin.py](mellin.py) 用有理数逐一核对循环进位矩阵及加权计数，再换小扩域直接求和，核对非线性置换和射影重排的消去等式。[inverse.py](inverse.py) 从八个二元矩阵生成 120 份查询，对每个目标逐边找完美匹配，再让两台仅凭自己的查询实际回复，穷举所有查询种子和单位记录。见[证明](MELLIN.md)、[计数日志](mellin.log)和[协议日志](inverse.log)。

## 穷举点对和线性投影

[five.py](five.py) 在 65 条记录上检查归一化的 64 个系数、幂次轨道、三个边界消去证书、所有 2,080 份查询的完整左右回复，以及每个目标下的全部配对。包含无穷远点，见[日志](five.log)和[证明](FIVE.md)。[frames.py](frames.py) 另取 8 条记录的任意稠密模板，检验 512 个单位列和全部 4,680 个投影，检查 10,752 种仿射变换与目标的秩修正。最后独立构造 256 点平移版本的二元测量空间，逐个核对所有相对位置的单位向量。见[日志](frames.log)和[证明](FRAMES.md)。

## 有理函数和秩一更新

[curves.py](curves.py) 用 $\mathbb F_8$ 完整测试双端非线性标量回答的恢复、左右视图 TV 和注入的错误，另在 $\mathbb F_{4096}$ 上验证清除分母后的幂次支集，在 $\mathbb F_{2^{64}}$ 直接做迹基线性组合。见[日志](curves.log)及[证明](CURVES.md)。

[hankel.py](hankel.py) 在特征二与十一分别检查秩一更新、迭代差分与行列式乘积，穷举 4,374 个删边选基实例，检查 120 位库上的交互协议及三个地址位时的私有随机数条件分布。见[日志](hankel.log)及[证明](HANKEL.md)。

## 列表插值

运行 `python3 lists.py`。对 $n=4$ 穷举全部种子和所有单位向量，共 16,777,216 项。对 $n=6$ 核对全码本所有短列表的插值、所有 64 个隐藏地址各一个掩码的全目标和全库基向量，共 262,144 项。另作稠密记录核算。见[日志](lists.log)和[计费](LISTS.md)。

## 嵌套树掩码

[pivots.py](pivots.py) 生成所有树，按森林消元，并独立复核两端的按位展开、逐点逆置换、固定对侧查询时的变化坐标。三组分别做 32,768、12,800、81,920 个库基向量检查，第一组穷举所有掩码。见[日志](pivots.log)和[证明](PIVOTS.md)。

## 任意奇素数的单侧标量

运行 [odd.py](odd.py) 会从头求出特征五的两份非平凡权重，逐个系数复核四种保留数，再在 32 条 $\mathbb F_{25}$ 记录上核算 96 次两端通信与恢复。见[证明](ODD.md)与[日志](odd.log)。

## 多行的频率分配

[rows.py](rows.py) 对四组插值参数检查全部删除边际，对三组树参数检查删除和不交性，再复用 [odd.py](odd.py) 的模五权重做 160 次联合平移检验。见[日志](rows.log)和[证明](ROWS.md)。

## 任意特征配对和齐次检验

[prime_pairs.py](prime_pairs.py) 对整列形式扰动展开多数函数递推，并逐项比较特征三、五下的张量投影公式，见[日志](prime_pairs.log)。[orbit.py](orbit.py) 在特征七从头求权重，再展开到未取轨道的所有删除系数。在特征十一逐列核对独立[对偶证书](dual8.txt)，见[日志](orbit.log)。[齐次检验](ORBIT.md)只约束指定次数与支撑的多项式。

## 同素数高位提取

[digit.py](digit.py) 用布尔 Möbius 反演独立求两边的因子，核验 8、256、512 三种规模上的完整提取矩阵。第一组枚举全部库、目标和种子共 32,768 次。其余两组各取两份库与五个目标做端到端恢复。另检查整除多项式、超出地址宽度的组合数式与不同参数的[通信账](digit.log)。见[证明](DIGIT.md)。

## 循环群查询

[cyclic.py](cyclic.py) 逐项展开 1 到 6 元的奇子集乘积，和二幂分拆枚举比较。二元查询组穷举种子，另两组在模四上检查零、全回绕及抽样掩码。三组以库基向量并行核验实际回复，共 9,364 项。另有三组只计数。见[日志](cyclic.log)及[证明](CYCLIC.md)。

## 形式行多项式

[row_poly.py](row_poly.py) 在 $\mathbb Q(\sqrt2)$ 精确检查分段函数的各个顶点和无界部分的斜率，独立求三个布尔逐行不变量，插值后逐项检查全部布尔中心。见[转换证明](ROW-POLY.md)及[日志](row_poly.log)。[row_min.py](row_min.py) 通过总次数有序的列消元求 11 个最小次数，验证每个肯定证书，见[日志](row_min.log)。

## 外积平移的二元幂次系统

[grid.py](grid.py) 解压 [grid.txt](grid.txt) 的 12 个矩形证书，显式展开每个子集，检验三组含零轴条件。另用全部 4,096 个矩阵单项式作带附加限制的独立消元，并直接在 $\mathbb F_{4096}$ 穷举 $4\times3$ 的 524,288 个输入。见[证明](GRID.md)和[日志](grid.log)。

## 分块域的指数约化

[blocks.py](blocks.py) 读取各矩形的自由列，按 [BLOCKS §2–3](BLOCKS.md) 做全域展开和轨道奇偶检查。校验所有分割，包括需要用 Hasse 插值的边界数值。见[日志](blocks.log)。

[center.py](center.py) 在 $3\times2$ 和转置的饱和边上逐个测试所有一维核，并从全函数消元重建反例的对偶表。另检查 196 种可用不相交格子的参数共 4,350,600 组输入及 141 个指定伪随机核，最后一步直接查指定值图的秩。见[日志](center.log)。

[four.py](four.py) 对 $p\le h,\ p\le3,\ h\le2p,\ ph\le12$ 将第一个矩阵按秩正规化，再对每个第二矩阵按全部候选中心求秩球交。另检验 [FOUR §5](FOUR.md) 的五种局部块、10,201 种参数的配置与次数、四元域 Hasse 插值和十二张完整真值表。见[日志](four.log)。

[sparse.py](sparse.py) 调用 [find_matrices.py](find_matrices.py) 的可禁用格子参数，先核最小有向表，再编译成只读本端查询的实际指令。四位地址查遍全部种子，五至八位逐目标抽一份种子并核所有单位库。见[日志](sparse.log)和[证明](SPARSE.md)。

[pencil.py](pencil.py) 直接解向量插值方程并抽查秩公式，对全部 4,096 组零点为零的四元域 $2\times2$ 矩阵族与全部 4,096 组八元域线性 $2\times2$ 矩阵族检验转置和二元中心的交维数和。五例另逐项检查完整 Hasse 插值、局部求值与次数。见[日志](pencil.log)和[证明](PENCIL.md)。

[layers.py](layers.py) 检验五个特征的层矩阵和二项式，另在二、三、五元域把受限或不受限的两份本地函数都直接求秩，与[导数判据](LAYERS.md)核对，见[日志](layers.log)。[one_more.py](one_more.py) 在两组参数逐目标逐种子核验所有单位库，另核实三位字的两份实传答案，见[实例](ONE-MORE.md)与[日志](one_more.log)。

[residues.py](residues.py) 在两个乘法子群上遍历短一字的不同列表，给出两个实际域的最小总字数，并逐种子计算两份查询和下行记录。见[说明](RESIDUES.md)与[日志](residues.log)。

[planes.py](planes.py) 在 125 个地址逐矩阵频率合并 400 组投影，使用四次辅助扩域求出实传所需的素域坐标，三份完整掩码逐目标还原九元库。另在特征 5、7、11 抽取投影组并逐对检验所有补全。见[说明](PLANES.md)与[日志](planes.log)。

[support.py](support.py) 在七组参数直接求所有投影多重集的边际方程秩，特征三、五、七、十一另对每个非空支撑实际替换两条线并核独立性。见[门槛](ORDER.md)、[方向数下界](SUPPORT.md)及[日志](support.log)。

[rays.py](rays.py) 按原文核九组基和 54 个不同平面，检查两份比特查询与实际下行的共轭打包，并枚举 59,049 个二层选择的前三阶重数。见[说明](RAYS.md)与[日志](rays.log)。

* [stripes.py](stripes.py) 与 [stripes.log](stripes.log) 为五个二元码上的多列译码多项式，穷举 11,218,096 项。命令为 python3 -B stripes.py。

* [towers.py](towers.py) 与 [towers.log](towers.log) 为嵌套穿孔的两个小码，穷举 21,873,920 项。命令为 python3 -B towers.py。

* [diagonal.py](diagonal.py) 与 [diagonal.log](diagonal.log) 核验十组张量消元、七槽列表和八条记录两端物理查询的 512 项单位库等式。命令为 python3 -B diagonal.py。

* [quadratic.py](quadratic.py) 检查通用二次群的 35 位矩空间商、全体布尔单项式与 131,072 个收发单位库等式。见[日志](quadratic.log)。[affine.py](affine.py) 核对 1,280 个交换算子等式、低位回绕以及五个参数的原生回复，含两个参数的全部种子。见[日志](affine.log)。

* [cosets.py](cosets.py) 对两个标量群模型和三步群的两端坐标变换做穷举，含 2,048 点的低次面检验。见[日志](cosets.log)。

* [flow.py](flow.py) 分别消去所有允许边界和它们的一级投影，核对七组余维与临界换元的系数。见[日志](flow.log)。

* [truncation.py](truncation.py) 检查按行截断、共 606,208 个取等实例基测试和 Hermite 矩形的六次项。见[日志](truncation.log)。

* [defect.py](defect.py) 穷举四组域值的 148,544 次逐行平移。另直接展开十组不变量，含一次从线性方程出发的逆向转移，并逐项核到 $J=16\,384$ 的七个调度参数。见[日志](defect.log)和[证明](DEFECT.md)。

* [joint.py](joint.py) 对两行独立平移做三个维数的判定。七位解核 2,097,152 个单行平移、65,536 个单位数据库等式和八份密集数据库查询。见[日志](joint.log)和[证明](JOINT.md)。

## 逐位置平坦

[slots.py](slots.py) 在两行时按 (2) 消元，并把每个更小的位置集合的边际也逐项核对。对两行、三行和递归得到的四、五行式逐个中心检查扰动。三行七位置生成 1,535 项证书，SHA-256 为 95aa45cd9691be2c89037fad5ee83bee592360c386106ce7f736cc5d69decfb8，输入为每个单项式位置行号（未用为 0）按词典序排列后逐字节连接。实际 256 条记录测试在固定左询问下取 16 个目标，遍历 256 个单项式数据库。见 [slots.log](slots.log)。

## 循环重量

[wrap.py](wrap.py) 逐列重建 [WRAP](WRAP.md) 的循环重量判据，做八次消元。另取 $\mathbb F_4$ 上三行乘积，逐点对比正确延拓和强行把零点值清零的情况。共 2,048 次求值，错误延拓在 216 个固定位串和矩阵的切片上破坏次数界。见 [wrap.log](wrap.log)。

## 一轮共同寄存器与两份参考库

[anchors.py](anchors.py) 验证 [OPERATORS](OPERATORS.md) 和 [ANCHORS](ANCHORS.md) 中的有限例。含 111,537 组三元域真值表与错误模式、9,020,160 次归一化比值比较、五元域 46,875 次实际协议的完整视图计数、非交换乘法的次序反例、互斥置换零上传反例和矩形矩阵偶矩检查。[日志](anchors.log) 的 SHA-256 为 208bf1a55e2eb6ee1b55aabc79fa4071298000799079cff833d2212d6a3462d5。可单独复验这项。

~~~sh
python3 -B -c 'from replay import replay; replay("anchors")'
~~~
