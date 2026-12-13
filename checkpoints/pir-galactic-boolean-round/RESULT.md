# 任意真值表的双服务器随机局部求值

2026-12-13。研究笔记，未作独立同行复核或首创性判断。起点 [5894c4c](https://github.com/FanShuwi/arithmetic-pir-research/tree/5894c4c814b0f8c7cf53c945e4af7aaafb71f099/checkpoints)。两台不通信，各有同一个 $N$ 位库，客户端没有与库相关的初始提示。对每库每索引计错，每台看固定库上的完整视图。通信计两边所有上传和下载，$n=\lceil\log_2 N\rceil,\ a=\lceil\log_2(n+2)\rceil$。

## 进展 1　把环闭合变成两个局部答案的尝试

[定理与证明](READOUT.md)给出两种约束，均允许逐库变化的成功集合、非线性回复和任意单轮查询耦合。记 $u,b$ 为每边查询和回复的公共宽度上限，$\beta$ 为有符号正确优势扣掉 TV 损失和截断误差后的余量。若客户端自适应地每边只读 $t$ 位，或使用两侧各自实次数至多 $t$ 的有界分数，则
$$
 N\beta^2 < 50 (u+3)\sum_{j=0}^{\min(t,b)}\binom bj .
$$
若按整对标签给分，每一行、列的分数平方和至多 $R\ge1$，则 $N\beta^2<50R(u+b+3)$。两者对分别检查的认证列表给出限制。证明把 Lee 的单轮读出改为随本地查询固定的实函数空间或稀疏矩阵，并核算可识别擦除。不能从这些结论推出一般下界。

[文献与版本](SOURCES.md)区分普通 PIR、三探针码、CDS、PSM 和预处理。当前未得到比[固定起点协议](../pir-packet40-round/RESULT.md)更低的总通信上界。其对数为 $a^2-3a\log_2 a+O(a)$。

## 复现

本目录使用 Python 3.10+ 标准库。原样运行下列命令，第二条无输出即通过。

~~~bash
python3 readout.py
python3 readout.py | diff -u readout.log -
~~~

[脚本](readout.py)的精确算例和[输出](readout.log)只核验有限表、读出恒等式和整数估计，不用于推断一般结论。
