# 只读核验

在本目录运行以下命令；Python 检查仅依赖随环境已有的 Python 和各脚本载明的模块，核对已保存的逐字输出。replay.py 同时最多运行三份小检查。执行器不会更新参考日志。

    python3 -B replay.py

归档提升引理，可在已固定的环境重跑：

    cd /workspace/pir-dec03/pir-mathlib
    ./lakew env lean /workspace/apir-dense-research/archive/TableLift.lean

本轮统一生成与每个种子的主结论是数学证明，使用的公开技术输入见 REPORT.md 引用与对应附录。可执行文件验证其中的局部代数、缩小阈值的完整小读出、若干反例及精确最优宽度；它们并未执行超大参数下的完整电路生成。工作区复核时十二份 Python 输出均逐字匹配，Lean 编译成功且 compatible_lift 仅列出 propext。父工作区已有的归档源码或工具链不包含在本小包内。
