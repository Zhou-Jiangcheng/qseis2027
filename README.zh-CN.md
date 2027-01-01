<p align="center">
  <img src="Manual/receiver-depths.svg" alt="QSEIS2027 · 分层半空间示意图，震源深度 10 km，接收深度为 0、3、7、13、20 和 24 km" width="100%">
</p>

<p align="center">
  <a href="SourceCode/Makefile"><img src="https://img.shields.io/badge/Fortran-gfortran-164960" alt="GNU Fortran"></a>
  <a href="InputFile/qseis_multi.inp"><img src="https://img.shields.io/badge/receivers-multiple_depths-087d7a" alt="Multiple receiver depths"></a>
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/zh/qseis2027.html"><img src="https://img.shields.io/badge/waveforms-float32-335c89" alt="float32 waveforms"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-GPLv3-654783" alt="GNU GPL v3"></a>
</p>

<h2 align="center">QSEIS2027 &mdash; 分层弹性半空间中的格林函数与合成地震图</h2>

<p align="center">
  <a href="README.md">English</a> · <strong>简体中文</strong><br />
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/zh/qseis2027.html">在线手册</a> ·
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/zh/qseis2027-derivation.html">数学推导</a> ·
  <a href="Manual/QSEIS2027-en.pdf">English PDF</a> ·
  <a href="Manual/QSEIS2027-zh.pdf">中文 PDF</a> ·
  <a href="Manual/QSEIS2027-zh.md">源码导读（Markdown）</a>
</p>

10 km 深处的震源会在地表引起怎样的运动，又会在地下断层上产生多大的应力？[随附示例](InputFile/qseis_multi.inp)一次计算 6 个接收深度、3 个水平距离处的响应，可直接比较地表与震源上下两侧的波形。

## 主要功能

- **多接收深度计算。** 对每个频率和水平波数，同组接收点共享边界解的传播与源面匹配。程序再反向逐层计算，按各深度的材料参数恢复位移和牵引力。
- **矩张量源和单力源。** 可计算六种基源的响应，也可指定震源机制合成地震图。输出包括地面运动、体积应变、应变、应力和旋转。
- **文本和二进制输出。** 可直接查看文本时程，也可将格林函数写入二进制库。内部传播与变换采用双精度，波形样点采用 `float32`。
- **按需分配时间数组。** 频谱和 FFT 工作区随记录长度分配。[采样测试](test_sampling.py)包含 16,385 点的长记录。
- **面源与有限断层。** 可施加固定尺度的水平圆盘或高斯谱窗，也可对倾斜矩形断层积分，逐块指定地震矩和破裂时刻。详见[手册第 12C 节](Manual/QSEIS2027-zh.md#12c--面源与有限断层)和[双子断层示例](InputFile/qseis_fault.inp)。

## 快速安装

安装 GNU Make 和 GNU Fortran（`gfortran`）后即可独立运行，无需 Python。在仓库根目录按系统选择一组命令。请使用新的 `run/` 目录，以免覆盖已有结果。

**Linux 或 WSL**

```sh
make -C SourceCode && mkdir run && (
  cd run && printf '%s\n' ../InputFile/qseis_multi.inp | ../SourceCode/qseis2027.bin
)
```

<details>
<summary><strong>Windows PowerShell 命令</strong></summary>

```powershell
make -C SourceCode
if ($LASTEXITCODE -ne 0) { throw 'Build failed' }
New-Item -ItemType Directory -Path .\run -ErrorAction Stop | Out-Null
Push-Location -LiteralPath .\run
try {
    '../InputFile/qseis_multi.inp' | & '..\SourceCode\qseis2027.exe'
} finally {
    Pop-Location
}
```

</details>

程序从标准输入读取**输入文件路径**，最多 160 个字符。相对路径从运行目录算起。只算一个接收深度时，可将文件名改为 [qseis.inp](InputFile/qseis.inp)。

### 核对六深度示例

日志末尾应出现 `End of computations with qseis2027`。`run/` 中应有 **558 个文本波形文件**和 `layered_model.dat`。打开 `ss_z0002.szz` 可查看走滑基源（`ss`）在第 2 个接收深度（`0002`，3 km）处产生的垂向正应力。跳过表头后，第一列为 0–63.5 s 的 128 个时间点，间隔 0.5 s。后三列依次对应 10、45 和 80 km 的水平距离。

### 写入二进制格林函数库

默认模式和 `--text` 输出文本表格。建库时可用 `--binary` 直接写波形，任意震源合成和已有基响应文件回放使用文本模式。

```sh
mkdir library && (
  cd library && printf '%s\n' ../InputFile/qseis_multi.inp | ../SourceCode/qseis2027.bin --binary
)
```

在 PowerShell 中，新建 `library/` 目录并进入该目录，再在前面示例的 `'..\SourceCode\qseis2027.exe'` 后加 `--binary`。本例有 6 个深度、19 个分量，共写出 **114 个二进制文件**，模型文件 `layered_model.dat` 仍是文本。

<details>
<summary><strong>用 NumPy 读取二进制波形与 pygrnwang 建库选项</strong></summary>

以 `grn_z0002_szz.bin` 为例，它包含 3 km 深度处六个基源的垂向正应力响应。数据采用本机字节序的 `float32`，**无表头、时间列和记录标记**。时间变化最快，其次为基源，最外层为距离。本例该文件有 `3 × 6 × 128` 个数。

```python
import numpy as np

szz = np.fromfile("library/grn_z0002_szz.bin", dtype=np.float32).reshape(3, 6, 128)
strike_slip = szz[:, 1, :]      # 走滑基源的三个距离，每道 128 个采样点
seconds = np.arange(128) * 0.5  # 本例没有时间归算
```

基源顺序为 `ex ss ds cl fz fh`，只计入已启用且对该分量有贡献的基源。例如本例的 `.szt` 仅含 `ss ds fh`。单深度文件省略深度编号，例如 `grn_szz.bin`。请与二进制文件一同保存输入文件，以便恢复各维度的含义。

[pygrnwang](https://github.com/Zhou-Jiangcheng/pygrnwang) 建库时选用四个矩张量基源，默认由 Fortran 直接写出二进制波形。各震源深度、接收深度下的距离分组仍使用 `grn_<component>.bin`。指定 `convert_pd2bin=False` 只保留文本，指定 `convert_pd2bin=True, remove_pd=False` 可同时保留两种格式。

</details>

## 输入设置与验证

多深度新建库可从 `MULTI` 开始。若需复核已有的逐深度结果，优先试用 `GROUPED`，并检查各深度实际采用的波数间隔。

<details>
<summary><strong>示例输入、深度组合、距离和应力开关</strong></summary>

建议复制完整示例再修改。前八条数据记录依次给出震源深度、接收深度、距离网格和时间轴。

```text
10
MULTI 6
0 3 7 13 20 24
0 1
3
10 45 80
0 63.5 128
1 0
```

震源深度为 10 km，六个接收深度分布在震源上下两侧。时间记录的三个数依次为起点、时窗长度（秒）和采样点数。`1 0` 表示不做时间归算。连续读取的数值列表中间不要插入注释。

### 选择深度计算方式

| 接收深度记录 | 适用情形 |
| --- | --- |
| `3.0` | 只算 3 km 深度。用这一行替换关键字和深度列表两行，文件名不含深度编号。 |
| `MULTI N`，下一行写 N 个深度 | 常规公里距离输入共用各深度所需的最深模型和最细波数间隔。改变接收深度组合后，应复核数值收敛性。 |
| `GROUPED N`，下一行写 N 个深度 | 保留各深度的模型截断和波数间隔，仅在网格相容时共享传播。与逐深度计算对照时建议先用此模式。 |

接收点与震源等深时取上侧解，水平距离必须大于零。按角度输入距离时保留各自网格。启用路径过滤、部分波过滤、地表修正模式 2、独立接收端模型或已有基响应文件回放时，程序逐个深度处理。

### 设置距离

`0 1` 表示共用一组公里距离，`1 1` 表示共用等间距区间的两个端点。使用 `2 1` 时，先写各深度共用的道数，再为每个深度各写一对公里距离端点。只有一道时，两端取相同值。

下面这段可替换接收深度和距离记录。两个深度各有三道，为覆盖相同的角距范围，第二个区间的端点已乘以 `(6371 − 7) / 6371`。程序直接使用输入的公里数。

```text
GROUPED 2
0 7
2 1
3
15.000000 45.000000
14.983519 44.950557
```

### 零震中距

震源和接收点深度不同时，可以只计算一道 $r=0$ 的记录。取计算模型中的深度差 $d=|z_r-z_s|$，单位为米。启用地球展平时用展平后的深度。设波数为 $k$，波数差分阶数为 $p_d$（`ndtrans`）。

- 当 $p_d=0$ 时，几何因子为 $g(0)=1$。
- 当 $p_d>0$ 且 $d>0$ 时，几何因子为 $g(0)=d^{-2p_d}$。
- 两种情况下均有 $\lim_{r\to 0}\frac{J_1(kr)}{r}=\frac{k}{2}$。

使用独立接收端模型时，将 $z_r$ 设为该模型底界的深度。若底界与震源等深，包含零震中距的剖面应设 `ndtrans=0`。

水平应变核只乘一次 $g(0)$。法向应力中的体积应变项已包含该因子。各角向阶数的公式见[手册第 18 节式（47）](Manual/QSEIS2027-zh.md)。检验连续性时，可在同一次计算中加入一个很小的正震中距，并保持差分阶数不变。检验积分精度时，另需加密波数网格，并与 $p_d=0$ 时的直接积分结果对比。

### 只输出应力

保留六个基源开关和名称 `ex ss ds cl fz fh`，将名称之后的**五个物理量开关**从 `1 1 1 1 1` 改为 `0 0 0 1 0`，保留子波记录 `5 2`。本例在文本模式下输出 **180 个应力文件**，在二进制模式下输出 **36 个应力文件**。两种模式都写出 `layered_model.dat`。

| 开关位置 | 子波类型 2 对应的物理量 | 文件后缀 |
| --- | --- | --- |
| 1 | 位移 | `.tz .tr .tt` |
| 2 | 体积应变 | `.tv` |
| 3 | 应变 | `.ezz .ezr .ezt .ett .err .ert` |
| 4 | 应力 | `.szz .szr .szt .stt .srr .srt` |
| 5 | 旋转 | `.oz .or .ot` |

子波类型 2 为平滑阶跃，类型 1 为归一化脉冲，后者输出速度、应力率等对应的时间导数。轴对称源会省略由对称性决定为零的分量。基源定义、方位角和单位见[手册](Manual/QSEIS2027-zh.md)第 12–14 节和第 19 节。

</details>

<details>
<summary><strong>采样、精度与内存</strong></summary>

- `0 4096 16385` 表示采样间隔 0.25 s，共 16385 个点。FFT 补至 32768 点。频谱和 FFT 工作数组动态分配，补齐后的长度受有符号 32 位索引和可用内存约束。1024 点的限制仅适用于自定义子波。
- 最多可设置 500 个接收深度、每个深度 101 个距离，材料层细分后最多 500 层。每批频谱缓冲区的目标是 1 GiB，单个深度也可能超过该值。贝塞尔函数缓存最多占用 256 MiB。内存紧张时可先减少每组距离数或并发任务数。
- 内部传播和变换采用双精度。文本模式下，时间、波形与模型表按 `float32` 写出，保留 9 位有效数字。可用 `numpy.loadtxt(path, skiprows=1, dtype=numpy.float32)` 读取波形。较大的起始时间可能使相邻时间标签相同，此时可按起点、间隔和采样序号重建时间轴。
- **旧版仅有 4 位有效数字的波形需要重算**才能提高精度。复用已有基响应文件时，请保留文件名、距离顺序和深度顺序，回放合成会继承已有的舍入误差。

</details>

<details>
<summary><strong>运行验证脚本与查阅历史测试</strong></summary>

在仓库根目录用 Python 3 运行 `python test_sampling.py SourceCode/qseis2027.bin`，Windows 下改用 `SourceCode/qseis2027.exe`。[测试脚本](test_sampling.py)只依赖标准库，检查 16,385 点长记录、波形回放和索引溢出。

[历史性能测试](Manual/benchmarks.md)对比了六组算例与[原单深度 QSEIS2025](https://github.com/Zhou-Jiangcheng/QSEIS_2006_STRESS/tree/3f0a27ce05c18687d26c9fe89940681111d8fbb6/SourceCode)。这些结果测于动态采样和输出精度更新之前。有关 [pygrnwang](https://github.com/Zhou-Jiangcheng/pygrnwang) 的建库与读取方法，请参阅[手册](Manual/QSEIS2027-zh.md)第 15–16 节。

</details>

## 联系方式

有关 QSEIS2027 的问题，请提交至 [GitHub Issues](https://github.com/Zhou-Jiangcheng/qseis2027/issues) 或联系 [Zhou Jiangcheng](mailto:zhou-jiangcheng@outlook.com)。Python 建库或读取问题请提交至 [pygrnwang Issues](https://github.com/Zhou-Jiangcheng/pygrnwang/issues)，并附上输入文件、编译器版本及核对的分量。

## 引用与许可

QSEIS 由 GFZ 的 Rongjiang Wang 开发。北京大学的 Zhou Jiangcheng 扩展了 2025 版。独立的 2027 版在多接收深度实现的基础上继续开发，采用 [GNU GPL v3](LICENSE) 许可证。

- Wang, R. (1999). [A simple orthonormalization method for stable and efficient computation of Green’s functions](https://doi.org/10.1785/BSSA0890030733).
- Wang, R. & Wang, H. (2007). [A fast converging and anti-aliasing algorithm for Green’s functions in terms of spherical or cylindrical harmonics](https://doi.org/10.1111/j.1365-246X.2007.03385.x).
- Zhou, J., Wang, R., & Zhang, Y. (2026). [DynCFS: a program for modelling dynamic Coulomb failure stress changes in layered elastic media](https://doi.org/10.1093/gji/ggaf534). *Geophysical Journal International*, 244(3), ggaf534.
