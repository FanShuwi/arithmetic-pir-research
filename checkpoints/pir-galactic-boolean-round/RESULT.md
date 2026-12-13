# 任意真值表的双服务器随机局部求值

2026-12-13。研究笔记，未作独立同行复核或首创性判断。起点 [5894c4c](https://github.com/FanShuwi/arithmetic-pir-research/tree/5894c4c814b0f8c7cf53c945e4af7aaafb71f099/checkpoints)。两台不通信，各有同一个 $N$ 位库，客户端没有与库相关的初始提示。对每库每索引计错，每台看固定库上的完整视图。通信计两边所有上传和下载，$n=\lceil\log_2 N\rceil,\ a=\lceil\log_2(n+2)\rceil$。

## 进展 1　把环闭合变成两个局部答案的尝试

[定理与证明](READOUT.md)给出两种约束，均允许逐库变化的成功集合、非线性回复和任意单轮查询耦合。记 $u,b$ 为每边查询和回复的公共宽度上限，$\beta$ 为有符号正确优势扣掉 TV 损失和截断误差后的余量。若客户端自适应地每边只读 $t$ 位，或使用两侧各自实次数至多 $t$ 的有界分数，则
$$
 N\beta^2 < 50 (u+3)\sum_{j=0}^{\min(t,b)}\binom bj .
$$
若按整对标签给分，每一行、列的分数平方和至多 $R\ge1$，则 $N\beta^2<50R(u+b+3)$。两者对分别检查的认证列表给出限制。证明把 Lee 的单轮读出改为随本地查询固定的实函数空间或稀疏矩阵，并核算可识别擦除。不能从这些结论推出一般下界。

[文献与版本](SOURCES.md)区分普通 PIR、三探针码、CDS、PSM 和预处理。当前未得到比[固定起点协议](../pir-packet40-round/RESULT.md)更低的总通信上界。其对数为 $a^2-3a\log_2 a+O(a)$。

## 进展 2　有向秩一掩码

[证明与完整计费](GRID.md)。在
$$
 P(y,z,W+yz^\top)+Q(y,z,W)=y^{[m]}z^{[l]},
 \quad \deg_z P\le t,\quad\deg_y Q\le r
$$
下，$m=r+1$ 时的精确条件是 $l<(t+1)2^m$。当 $r=t=1$ 时，所有 $m+l\le9$ 的分割均可解，十位置有不可解分割。[$3\times6$ 证书](grid-36.txt)、[$4\times5$ 证书](grid-45.txt)与任意参数的多数分割递归给出九块普通 PIR。每块 $q$ 个取值，四段位数为 $(U,U,B,B)$，$U=9(q-1)+72(q-1)^2,\ B=1+9(q-1)$。零错、完美隐私。总通信 $\Theta(N^{2/9})$ 高于起点。在这个有向查询和仿射系数回复下九个独立目标位达到极限。对不限次数的完整低次表，分组代入阻止把通信对数降到次二次。

## 进展 3　近似二探针码的熵界与逐库擦除

[实数几何定理及证明](AREA.md)按 Briët、Dvir、Hu、Saraf 的定义 1.2，给出 $M$ 个点、维数 $d$、密度 $\delta$、投影长度至少 $\alpha$ 时
$$
        \log_2(2M)\ge 2\delta\alpha^2d .
$$
这达到其定理 1.3 后所提的猜想量级。符号半立方体取等。用高斯信道的条件方差积分，逐方向告知匹配边，即可控制所有长度尺度。没有优先权认定。该界还允许非均匀的查询耦合。

[逐库失败的有限比特构造和适用范围](NOISY.md)给出一个没有通用正确种子的布尔多数表示，和一个可识别擦除版本。后者两台均为完美隐私，$k$ 为奇数块长、$g=\lceil N/k\rceil$，四段为 $(g+k,g+k,1024k,1024k)$。最坏擦除率至多 $ke^{-3\sqrt k}$，成功必对。$k\asymp\sqrt N$ 时仍是平方根通信。瓶颈是固定目标块以后联合查询不随块内位置变化。另给出上述几何定理在两个实标量及联合高斯观测中的限制。这些都不构成一般 PIR 下界。

## 复现

本目录使用 Python 3.10+ 标准库。原样运行下列命令，各条带 diff 的命令无输出即通过。

~~~bash
python3 readout.py
python3 readout.py | diff -u readout.log -
python3 grid.py | diff -u grid.log -
python3 -B grid-search.py | diff -u grid-search.log -
python3 -B area.py | diff -u area.log -
~~~

[脚本](readout.py)的精确算例和[输出](readout.log)只核验有限表、读出恒等式和整数估计，不用于推断一般结论。

[grid.py](grid.py) 直接核验两个有限证书、一般公式的小参数和局部求值。[grid-search.py](grid-search.py) 自行重建两个证书并比较。输出分别见 [核验日志](grid.log)和[搜索日志](grid-search.log)。

[area.py](area.py) 枚举几何等号、正交分解、弱正确性、分离概率和真实擦除。见[复算日志](area.log)。
