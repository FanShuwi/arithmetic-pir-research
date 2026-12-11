# 重放说明

从压缩包解压会得到两个相邻目录。apir-char3-round/independent/row_check.py 是上轮归档实际有限降阶求值器的原样副本；apir-char3-round/codes/TERNARY.md 给出原渐近设计。新结果在 apir-indicator-round。以下命令从后者运行。需要 NumPy，精确有理秩的两份脚本另外使用 python-flint；其余标为 python3 的独立小证明程序使用标准库或已有 NumPy。此工作区已经安装，未重新安装工具。

    cd /workspace/apir-indicator-round
    /workspace/pir-dec03/rank-tools-v11/bin/python -B finite/audit.py
    /workspace/pir-dec03/rank-tools-v11/bin/python -B cosets/check.py
    python3 -B finite/selected.py
    python3 -B honest/check.py
    python3 -B bernoulli/check.py
    python3 -B cosets/spare.py
    python3 -B unwrapped-test/exact.py
    python3 -B honest/integer_orbits.py
    python3 -B unwrapped-linear/check.py
    python3 -B unwrapped-linear/honest_embedding.py
    python3 -B unwrapped-linear/variable.py

分别补查两种达到全相等归一化的论证、四元补表和可见子字母右逆：

    python3 -B matrix/check.py
    python3 -B decoder/check.py
    python3 -B lift/cleanup_check.py

Lean 核：

    /workspace/pir-dec03/pir-mathlib/lakew env lean /workspace/apir-indicator-round/formal/XorSquare.lean

各脚本的同目录 .log、JSON 为实际运行记录。finite/audit.py、cosets/check.py、unwrapped-linear/check.py 会重写各自生成的 JSON。恢复包不含 Lean/Mathlib 或 Python 依赖目录。在已有相同版本的其他环境，用具有所需模块的本地 Python 与 lake env lean 替代前缀即可。所有核验均本地运行。
