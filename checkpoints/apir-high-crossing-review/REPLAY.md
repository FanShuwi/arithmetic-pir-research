# 私有重放

在解压目录使用 Python 3。脚本均只在本机运算；目录中的 log 是实际输出。

    python3 -B verify_high_crossing.py
    python3 -B middle_boundary.py
    python3 -B central_projector.py
    python3 -B systematic_cover.py
    python3 -B grid/audit.py
    python3 -B grid/incidence.py
    python3 -B bilinear/confirm.py
    python3 -B global/check.py
    python3 -B factor/full_offsets.py
    python3 -B factor/cell_audit.py
    python3 -B joint/check.py
    python3 -B offset/check_grid.py
    lean Boundary.lean

Lean 4.19.0，import Std，无外部 Lean 包。工作区可执行路径 /workspace/pir-dec03/toolchain/lean-4.19.0-linux/bin/lean。总核对状态见 replay-status.txt。主证明在 AUDIT.md；原件在 proof.md。仓库根目录 quadratic-upload/ 内为复用的二次方上传审计。其余目录给出局部推导和测试；其中 joint/ 的零额外通信近满系统编码用于主报告。

原输入的内容校验值见本目录的 SHA256SUMS。

试验不枚举渐近规模的整份协议。整库的严格改阶尚未得到。上轮工作树及手稿本轮均未写入。
