# QSEIS2027 accuracy and speed

These measurements describe the historical solver before dynamic sampling and nine-digit float32 output. They remain a record of that version. For current comparisons use the appropriate numeric precision for each file.

The reference is the [original single-depth QSEIS2025 source](https://github.com/Zhou-Jiangcheng/QSEIS_2006_STRESS/tree/3f0a27ce05c18687d26c9fe89940681111d8fbb6/SourceCode) at commit `3f0a27c`.

The six cases compare **2367 waveform files** per pass. Each run checked filenames, trace counts, time grids, finiteness and repeatability. A separate scalar-depth regression within each case used the first nonzero depth. For all six cases the 2027 scalar run reproduced every 2025 numeric sample in both output formats. The two standard executables used identical flags on the same machine.

## Wall time and stress error

Times are median seconds for all requested depths. The batch column shows depths per shared propagation. The last two columns are relative L2 errors in stress, expressed as fractions. The high-precision pass supplies the errors and the production output supplies the timing.

| Case | Depths | Batches | Files | 2025 (s) | 2027 (s) | Speedup | Moment | Force |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| full | 6 | 6 | 558 | 10.302 | 3.829 | 2.69× | 2.044e-6 | 1.109e-5 |
| stress | 10 | 10 | 300 | 19.624 | 5.500 | 3.57× | 2.145e-6 | 1.221e-5 |
| fixed | 6 | 6 | 558 | 6.609 | 2.344 | 2.82× | 1.832e-14 | 9.961e-15 |
| grouped | 10 | 1+2+2+2+1+1+1 | 300 | 19.657 | 14.304 | 1.37× | 2.223e-14 | 8.003e-15 |
| window | 4 | 4 | 372 | 0.114 | 0.071 | 1.61× | 7.973e-15 | 6.963e-15 |
| near | 3 | 3 | 279 | 0.068 | 0.041 | 1.65× | 7.574e-15 | 6.147e-15 |

The `stress` and `grouped` runs differ only in the grid policy. MULTI uses a common model with 83 layers and the finest required spacing. GROUPED retains each depth's original truncation and spacing, giving seven solves for ten depths. The larger speedup comes with a change to the numerical grid. Use GROUPED when matching a previous library matters. The `fixed` case uses the same model bottom for all depths.

## Accuracy by observable

For each row, concatenate the sample vectors across components, traces and depths within each source family. Calculate the L2 norm of the difference divided by the 2025 norm using float64 samples. Combining unit moments (EX, SS, DS, CL) with unit forces (Fz, Fx) would mix units. The worst file column reports the largest nonzero-reference file ratio in each row. The changed count uses standard formatted samples, where rounding can hide differences.

| Case | Observable | Files | Moment | Force | Worst file | Changed samples (E12.4) |
|---|---|---:|---:|---:|---:|---:|
| full | displacement | 90 | 3.851e-5 | 3.291e-4 | 6.857e-4 | 9972 |
| full | volume | 36 | 2.430e-6 | 1.328e-5 | 3.150e-5 | 1578 |
| full | strain | 180 | 2.049e-6 | 1.105e-5 | 9.965e-5 | 5818 |
| full | stress | 180 | 2.044e-6 | 1.109e-5 | 1.160e-4 | 7052 |
| full | rotation | 72 | 2.095e-6 | 9.851e-6 | 6.537e-5 | 2914 |
| stress | stress | 300 | 2.145e-6 | 1.221e-5 | 1.082e-4 | 14102 |
| fixed | displacement | 90 | 9.717e-15 | 6.311e-15 | 8.365e-14 | 0 |
| fixed | volume | 36 | 1.862e-14 | 9.917e-15 | 4.280e-14 | 0 |
| fixed | strain | 180 | 1.960e-14 | 9.293e-15 | 7.787e-14 | 0 |
| fixed | stress | 180 | 1.832e-14 | 9.961e-15 | 6.187e-14 | 0 |
| fixed | rotation | 72 | 1.456e-14 | 1.008e-14 | 5.001e-14 | 0 |
| grouped | stress | 300 | 2.223e-14 | 8.003e-15 | 1.313e-13 | 0 |
| window | displacement | 60 | 6.034e-15 | 5.758e-15 | 5.153e-14 | 0 |
| window | volume | 24 | 5.834e-15 | 8.685e-15 | 2.985e-14 | 0 |
| window | strain | 120 | 8.264e-15 | 6.879e-15 | 1.070e-13 | 0 |
| window | stress | 120 | 7.973e-15 | 6.963e-15 | 1.068e-13 | 0 |
| window | rotation | 48 | 8.457e-15 | 4.779e-15 | 4.354e-14 | 0 |
| near | displacement | 45 | 6.333e-15 | 2.475e-15 | 1.867e-14 | 0 |
| near | volume | 18 | 4.565e-15 | 5.765e-15 | 3.016e-14 | 0 |
| near | strain | 90 | 8.190e-15 | 5.716e-15 | 5.113e-14 | 0 |
| near | stress | 90 | 7.574e-15 | 6.147e-15 | 5.365e-14 | 0 |
| near | rotation | 36 | 6.744e-15 | 4.205e-15 | 2.269e-14 | 0 |

The largest relative error for a nonzero reference file was 6.857e-4 for `full / fh_z0001.tt`. These results measure agreement with the earlier discretization. They do not establish absolute accuracy for other frequencies, models or receiver grids. For zero-reference signals, inspect absolute differences. Peak absolute differences in the raw data are diagnostic values across basis sources, with source-dependent units.

## Inputs and timing protocol

- All six cases use a 10 km source, a tapered step of five samples, 0.5 s sampling, all six basis sources and a wavenumber sampling factor of 4. The cases use [qseis.inp](../InputFile/qseis.inp) as a template. The test script selects the first model rows given below. The final row becomes the half-space.
- `full` and `fixed` use depths 0, 3, 7, 13, 20 and 24 km. They use 30 and 10 model rows, respectively. Both include all five observables at 10, 45 and 80 km, with 128 samples.
- `stress` and `grouped` use 30 model rows and only stress at depths 0, 2, 4, 6, 8, 12, 14, 16, 20 and 24 km. Distances and sampling match `full`.
- `window` uses receiver depths 22, 10, 2 and 15 km. It includes the source plane, unsorted depths, Earth flattening, a first-order wavenumber difference and a tapered slowness window of 0.02, 0.04, 0.35 and 0.45 s/km. The case has five model rows, 64 samples and distances 5, 25 and 45 km.
- `near` uses depths 1, 6 and 14 km and distances 0, 2 and 4 km. It has five model rows and 32 samples.
- WSL2 Linux x86-64 on an AMD Ryzen 9 9955HX. GNU Fortran 14.2.0 used `-O3 -std=legacy -ffixed-line-length-none -fPIC -Wl,--no-relax`. Runs were serial. Three trials alternated the execution order. Timing includes startup, computation and ASCII writes in temporary directories. It excludes input creation, parsing, verification and library conversion. Speedup divides the 2025 median by the 2027 median. The shortest cases are sensitive to filesystem and startup costs.
- The normal binaries use E12.4 waveform output. A diagnostic pair changed only the two amplitude formats in `qsfftinv.f` from `E12.4` to `1X,ES26.17E3` for a separate pass. The time column was unchanged. Diagnostic timing is not used above.
- The supplied [multi-depth example](../InputFile/qseis_multi.inp) was also run with independent Windows and Linux builds. Both produced the same numeric samples in all 558 waveform files and a layered model file.

## Run the comparison with the current solver

Run the following commands from the QSEIS2027 root with Python 3 and NumPy. Use the same compiler for both programs and a new directory for the reference source. This compares the current QSEIS2027 build with the original single-depth solver. Changes to sampling and output precision affect the differences and timings.

```sh
git clone https://github.com/Zhou-Jiangcheng/QSEIS_2006_STRESS.git ../reference-qseis
git -C ../reference-qseis checkout --detach 3f0a27ce05c18687d26c9fe89940681111d8fbb6
make -C ../reference-qseis/SourceCode
make -C SourceCode
python3 benchmark_depths.py ../reference-qseis/SourceCode/qseis2025.bin SourceCode/qseis2027.bin --repeat 3
```

To run only the ten-depth stress test, add `--case stress`. The diagnostic format changes described above apply to the historical E12.4 writers. The current solver rounds waveforms to `float32` before formatting, so printing more digits cannot recover the internal double-precision samples.

[Production runs](benchmark-results.json) · [High-precision comparison](precision-results.json) · [Benchmark script](../benchmark_depths.py)

## 中文摘要

原始单深度 QSEIS2025 取自独立仓库提交 `3f0a27c`。两版在同一台机器上采用相同编译选项。表中用时为三轮串行测试的中位数，包括程序启动、求解和 ASCII 写出。每轮交替运行顺序，排除输入准备、结果解析和 Python 建库开销。

十深度应力算例中，MULTI 一次求解全部深度，耗时由 19.624 s 降至 5.500 s，加速 3.57 倍。GROUPED 保留逐深度计算的分层截断和波数间隔，共求解七次，加速 1.37 倍。前者适合已检查公共网格收敛的计算，后者适合复核旧库。

误差表采用额外一轮高精度写出的结果，按物理量和震源类型分别计算相对 L2 误差，以 2025 结果为分母。表内数值是比例。单位矩源和单位力源分开统计。历史版本的四位有效数字输出可能掩盖小差异，所以只用标准输出评估速度。以上命令比较当前版本与单深度基准，结果会受采样方式和输出精度的影响。独立的 Windows 与 Linux 程序运行六深度示例，558 个波形文件逐值一致。
