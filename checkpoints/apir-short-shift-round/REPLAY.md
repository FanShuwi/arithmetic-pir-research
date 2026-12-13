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
