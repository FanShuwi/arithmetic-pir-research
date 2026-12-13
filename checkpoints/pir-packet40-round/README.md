# 四行五位置证书复现

[RESULT.md](RESULT.md) 给出局部条件、五个位置的最优性证明、共享位置组合和四段通信推导。[pir-p40-certificate.zip](pir-p40-certificate.zip) 是完整原始复现包。以下命令从本目录运行，使用 Bash、Python 3.10+、GNU coreutils、unzip 和支持 C++17 的 g++。

~~~bash
printf '%s  %s\n' fecdbb873515fc612b019b3b65f0fc411b982a6d0e37aee6f5bccb95a46acb5d pir-p40-certificate.zip | sha256sum -c -
work=$(mktemp -d)
unzip -q pir-p40-certificate.zip -d "$work"
bash "$work/packet40/replay.sh" check
~~~

`check` 核对包内 `SHA256SUMS`，运行 `check_anf.py`、`check_values.cpp` 和 `parameters.py`，并逐字节核对两份验证日志。预期为 1,773,376 个 ANF 项、唯一指定高次项、行总次数 8 和四个零移位差。独立核验无需联网、原仓或求解器。

| 包内路径（相对 `packet40/`） | 内容 |
|---|---|
| `p40.txt` | 118,228 个轨道代表，编码见 RESULT 第 1 节 |
| `discover.cpp`、`discovery.log` | 二元线性系统求解器和原始求解记录 |
| `check_anf.py`、`anf.log` | ANF 移位展开和次数检验 |
| `check_values.cpp`、`values.log` | 独立按值核验 |
| `parameters.py`、`calibration.log` | 参数检验程序和三张旧证书的校准记录 |
| `README.md`、`replay.sh`、`SHA256SUMS` | 原始说明、命令入口和文件校验值 |

可选的 `discover` 从零重建并比对证书，需要 GNU C++17、OpenMP 和约 5 GiB 可用内存。`calibrate` 需要同仓 [固定版本的 local/](https://github.com/FanShuwi/arithmetic-pir-research/tree/de92e18f419434816deca099fec999cf8f6bc947/checkpoints/pir-shared-stage-round/local)，只读入旧文件，复制到临时目录后执行。

~~~bash
bash "$work/packet40/replay.sh" discover
bash "$work/packet40/replay.sh" calibrate "$(realpath ../pir-shared-stage-round/local)"
~~~

`p40.txt` 的 SHA-256 为 `f8167fbda4c0b1caf13c028eefc7b1704fafc83ef4f4d99a8b79f377851a0677`。
