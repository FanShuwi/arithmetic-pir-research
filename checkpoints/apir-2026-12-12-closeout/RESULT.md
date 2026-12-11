# 2026-12-12：双服务器算术 PIR 互审收尾

同一无除法、无零测试算术电路覆盖所有有限域；一轮两服务器、逐诚实种子零误差、完整单台查询完美私有。四段通信总长为 $C$（原生域元素）；$a\asymp\log\log N$。

**裁定：上界和下界都未改阶。** 全域仍有 `log C = O(a² log a)`；一般总通信下界仍为 `Ω(log² N / log log N)`。

## 上界：Work 探索，Codex 复核

- 图割共享回复成立，各段 $s,s,w,w$，总长 `Θ(√N)`。完整掩码平移保留单台均匀分布，割上整数左逆给出逐种子恢复。$K_4$ 的六个割名仅有三个不同的支撑；重复支撑可共用左逆，不影响正确性或费用。
- 矩阵换元的低次标签和公共频率菜单虽能把候选四段对数都写成 `O(a²)`，但两答无法总是恢复。指定的 $N=2^{48}$ 实例在每个有限域都有碰撞（包括八个例外素特征；不同域可用不同种子）；渐近排除的是该类菜单的**全域**保证，不是每个指定特征的渐近下界，也不是所有共享回复的下界。
- [原报告](https://github.com/FanShuwi/arithmetic-pir-research/blob/2b4e2f377234560ecd57c020337a2e2f805796c9/checkpoints/apir-common-readout-round/RESULT.md) · [Codex 复核](https://github.com/FanShuwi/arithmetic-pir-research/blob/edbeaf725f006d7f917e2eacfec6172db370c652/checkpoints/apir-common-readout-review/RESULT.md) · [独立复跑](https://github.com/FanShuwi/arithmetic-pir-research/blob/edbeaf725f006d7f917e2eacfec6172db370c652/checkpoints/apir-common-readout-review/replay.py)

## 下界：Codex 探索，Work 复核

- 在原生二元域、均匀目标及真实诚实查询边上，用单位行分解 `U+V=e_I` 得到 `1+C/2 ≥ N·2^(-J_L-J_R+I(I;K))`，其中两项 `J` 是给定本机完整查询的目标条件互信息，$K$ 为左行奇偶。非均匀先验将 $N$ 换成 `2^H(I)`；若引入共同余项，两侧信息量也必须用增广变量。
- 每台附加 `O(log N)` 个域元素，就能保留完整查询隐私与全域逐种子恢复，同时迫使**给定两份回复空间里的每种合法分解**的两边投影各自识别普通目标。保留位置不保证识别；译码仍覆盖所有位置。识别发生在客户端选行，不是服务器查询泄漏。重写两端回复得到新的行空间，不受这个反例直接排除；反例也没有构造假设中的极短协议。
- [原报告](https://github.com/FanShuwi/arithmetic-pir-research/blob/16caae7d15a96d7ff1e60468afdb7d3998aa819b/checkpoints/apir-shared-symbolic-round/RESULT.md) · [信息不等式](https://github.com/FanShuwi/arithmetic-pir-research/blob/16caae7d15a96d7ff1e60468afdb7d3998aa819b/checkpoints/apir-shared-symbolic-round/readout/SHARES.md) · [共享数据与量词](https://github.com/FanShuwi/arithmetic-pir-research/blob/16caae7d15a96d7ff1e60468afdb7d3998aa819b/checkpoints/apir-shared-symbolic-round/shared-data/IDENTIFICATION.md) · [Work 复核原文](https://chatgpt.com/c/6b1846ae-8884-83ea-a1d9-c77142caa3af)

## 重启条件

暂停，不给现有菜单调参。上界若能写出对**每个诚实种子**都成立的联合系数恒等式，再重开按完整本地掩码选择少量读数、或单行高次交互的方向；下界若能提出允许重写两端回复且保持通信量级的规范化，再试推 `Ω(log² N)`。这两处目前都是重启条件，不是已出现的强正向证据。
