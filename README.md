<p align="center">
  <img src="Manual/receiver-depths.svg" alt="QSEIS2027 · Layered half-space with a source at 10 km and receivers at 0, 3, 7, 13, 20 and 24 km" width="100%">
</p>

<p align="center">
  <a href="SourceCode/Makefile"><img src="https://img.shields.io/badge/Fortran-gfortran-164960" alt="GNU Fortran"></a>
  <a href="InputFile/qseis_multi.inp"><img src="https://img.shields.io/badge/receivers-multiple_depths-087d7a" alt="Multiple receiver depths"></a>
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/backends/qseis2027.html"><img src="https://img.shields.io/badge/waveforms-float32-335c89" alt="float32 waveforms"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-GPLv3-654783" alt="GNU GPL v3"></a>
</p>

<h2 align="center">QSEIS2027 &mdash; Green’s functions and synthetic seismograms<br />for a layered elastic half-space</h2>

<p align="center">
  <strong>English</strong> · <a href="README.zh-CN.md">简体中文</a><br />
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/backends/qseis2027.html">Online manual</a> ·
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/backends/qseis2027-derivation.html">Mathematical derivation</a> ·
  <a href="Manual/QSEIS2027-en.pdf">English PDF</a> ·
  <a href="Manual/QSEIS2027-zh.pdf">中文 PDF</a> ·
  <a href="Manual/QSEIS2027-en.md">Code guide (Markdown)</a>
</p>

How does a source at 10 km affect ground motion at the surface and stress on a buried fault? The [example](InputFile/qseis_multi.inp) computes both responses at six depths and three horizontal distances in a single run.

## Features

- **Multiple receiver depths.** At each frequency and horizontal wavenumber, compatible receivers share boundary propagation and source matching. A reverse sweep recovers the displacement and traction at each depth using the local material properties.
- **Moment tensors and point forces.** Compute the six elementary sources or synthesize a specified mechanism. Request ground motion, volumetric strain, strain, stress and rotation.
- **Two waveform formats.** Inspect a time series in a text table or write a binary Green’s function library. Propagation and transforms use double precision. Waveform samples use `float32`.
- **Flexible time sampling.** Spectra and FFT work arrays grow with the requested record length. The [sampling test](test_sampling.py) includes a 16,385-sample record.
- **Finite sources.** Apply a fixed horizontal disk or Gaussian window, or integrate dipping rectangles with patch-specific moments and rupture times. See [Section 12C](Manual/QSEIS2027-en.md#12c--finite-sources) and the [two-patch example](InputFile/qseis_fault.inp).

## Quick install

Install GNU Make and GNU Fortran (`gfortran`). The standalone solver needs no Python environment. From the repository root, choose the commands for your platform. Start with a new `run/` directory to avoid overwriting an earlier run.

**Linux or WSL**

```sh
make -C SourceCode && mkdir run && (
  cd run && printf '%s\n' ../InputFile/qseis_multi.inp | ../SourceCode/qseis2027.bin
)
```

<details>
<summary><strong>Windows PowerShell</strong></summary>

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

The solver reads the **input file path** from standard input. Keep it within 160 characters. Relative paths start in the working directory. For one receiver depth, use [qseis.inp](InputFile/qseis.inp).

### Check the six-depth example

Look for `End of computations with qseis2027` and **558 text waveforms** plus `layered_model.dat` in `run/`. Open `ss_z0002.szz` to see the vertical normal stress from the strike-slip basis (`ss`) at the second depth (`0002`, 3 km). Skip the header. The first column gives 128 times from 0 to 63.5 s in 0.5 s steps. The next three columns correspond to 10, 45 and 80 km horizontal distance.

### Write a binary library

The default and `--text` produce text tables. Use `--binary` for Green’s functions. Keep text mode for arbitrary-source synthesis and replay of saved basis files.

```sh
mkdir library && (
  cd library && printf '%s\n' ../InputFile/qseis_multi.inp | ../SourceCode/qseis2027.bin --binary
)
```

In PowerShell, run the solver in a new `library/` directory and append `--binary` after `'..\SourceCode\qseis2027.exe'` in the example. The example writes **114 binary files** across six depths and 19 components. `layered_model.dat` remains a text file.

<details>
<summary><strong>Read binary waveforms with NumPy and choose pygrnwang options</strong></summary>

For example, `grn_z0002_szz.bin` contains all six enabled sources at 3 km. Values are native-endian `float32` with **no header, time column or record markers**. Time varies fastest, then source, then distance. The six-source example has `3 × 6 × 128` values in this file.

```python
import numpy as np

szz = np.fromfile("library/grn_z0002_szz.bin", dtype=np.float32).reshape(3, 6, 128)
strike_slip = szz[:, 1, :]      # three distances, 128 samples each
seconds = np.arange(128) * 0.5  # no time reduction in this example
```

Source order follows the input switches (`ex ss ds cl fz fh`). Count only the active sources that contribute to the component. For example, `.szt` uses `ss ds fh` in the six-source example. Single-depth files omit the depth index, e.g. `grn_szz.bin`. Save the input with the binary files to recover the axes.

[pygrnwang](https://github.com/Zhou-Jiangcheng/pygrnwang) requests the four moment sources and writes the final binary layout directly by default. Each distance group retains `grn_<component>.bin` under its source and receiver depths. Use `convert_pd2bin=False` for text only, or `convert_pd2bin=True, remove_pd=False` to keep both formats.

</details>

## Input and verification

Start with `MULTI` for a new library. To reproduce separate single-depth runs, try `GROUPED` first and check the wavenumber grid used at each depth.

<details>
<summary><strong>Depth groups, distance grids and stress output</strong></summary>

Copy the complete example. Its first eight data records define the source depth, receiver depths, distance grid and time axis.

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

The source is 10 km deep. The six receivers lie above and below it. The time record gives start time, window length in seconds and sample count. `1 0` disables time reduction. Keep numeric lists together without intervening comments.

### Choose how to share propagation

| Receiver-depth record | When to use it |
| --- | --- |
| `3.0` | One receiver depth in km. Replace both the keyword and depth list with this one line. Output names omit the depth index. |
| `MULTI N` followed by N depths | For ordinary kilometre profiles, use the deepest required model and the finest required wavenumber spacing together. Check convergence after changing the set of depths. |
| `GROUPED N` followed by N depths | Preserve each profile’s truncation and wavenumber spacing. Only compatible profiles share a solve. Start here when comparing with separate single-depth runs. |

A receiver at the source depth uses the upper solution and requires a nonzero horizontal distance. Angular inputs retain individual grids. Path filters, partial-wave filters, surface correction mode 2, separate receiver structures and replay of saved basis files are processed one profile at a time.

### Set the distances

`0 1` reads a shared list in km. `1 1` reads shared endpoints for equally spaced distances. With `2 1`, give a common trace count and one pair of endpoints in km for each depth. For a single trace, use identical endpoints.

This replacement for the receiver and distance records samples three distances at each of two depths. The second interval is scaled by `(6371 − 7) / 6371` to cover the same angular range. The solver uses the supplied distances directly.

```text
GROUPED 2
0 7
2 1
3
15.000000 45.000000
14.983519 44.950557
```

### Zero epicentral distance

A single trace at $r=0$ is valid when the source and receiver are at different depths. Let $d=|z_r-z_s|$ in metres in the computational model, using flattened depths when applicable. Let $k$ be the wavenumber and $p_d$ the difference order (`ndtrans`).

- For $p_d=0$, the geometric weight is $g(0)=1$.
- For $p_d>0$ and $d>0$, the weight is $g(0)=d^{-2p_d}$.
- In both cases, $\lim_{r\to 0}\frac{J_1(kr)}{r}=\frac{k}{2}$.

With a separate receiver model, use its base depth for $z_r$. If that base lies at source depth, set `ndtrans=0` for a profile containing zero range.

The horizontal strain kernels include $g(0)$ once. The volumetric strain in the normal stresses already contains this factor. See [Section 18, Eq. (47)](Manual/QSEIS2027-en.md) for each azimuthal order. To check continuity, include a small positive distance in the same run and keep $p_d$ fixed. Check integration accuracy separately by refining the wavenumber grid and comparing with direct integration ($p_d=0$).

### Request stress only

Keep the six basis switches and the names `ex ss ds cl fz fh`. Change the **five** switches immediately after the names from `1 1 1 1 1` to `0 0 0 1 0`. Keep the wavelet record `5 2`. The example writes **180 text stress files** or **36 binary stress files**. Both modes also write `layered_model.dat`.

| Switch | Output with wavelet type 2 | File suffixes |
| --- | --- | --- |
| 1 | Displacement | `.tz .tr .tt` |
| 2 | Volumetric strain | `.tv` |
| 3 | Strain | `.ezz .ezr .ezt .ett .err .ert` |
| 4 | Stress | `.szz .szr .szt .stt .srr .srt` |
| 5 | Rotation | `.oz .or .ot` |

Wavelet type 2 is a tapered step. Type 1 is a normalized pulse and gives the corresponding rates, including velocity and stress rate. Symmetry removes some components for axisymmetric sources. See the [manual](Manual/QSEIS2027-en.md), sections 12–14 and 19, for source conventions, azimuths and units.

</details>

<details>
<summary><strong>Sampling, precision and memory</strong></summary>

- `0 4096 16385` requests 16,385 samples at 0.25 s. The FFT pads to 32,768 points. Spectra and FFT work arrays are allocated dynamically. The padded transform must fit signed 32-bit indices and available memory. The 1,024-point limit applies only to a user-supplied wavelet.
- Allow up to 500 receiver depths, 101 distances per profile and 500 material layers after subdivision. The spectral buffer targets 1 GiB per batch. One depth can exceed that target. The Bessel cache uses up to 256 MiB. Reduce distances or concurrent jobs first if memory is tight.
- Internal propagation and transforms use double precision. In text mode, time, amplitudes and the model table are written as `float32` with nine significant digits. Read waveform columns with `numpy.loadtxt(path, skiprows=1, dtype=numpy.float32)`. If a large start time causes repeated time labels, reconstruct the axis from the start, step and sample index.
- **Recompute older four-digit waveforms** to recover the available precision. When reusing basis files, preserve their names, distance order and depth order. Replay includes the rounding already present in those files.

</details>

<details>
<summary><strong>Run the checks and inspect earlier benchmarks</strong></summary>

From the repository root, run `python test_sampling.py SourceCode/qseis2027.bin` with Python 3. On Windows use `SourceCode/qseis2027.exe`. The [test](test_sampling.py) uses only the standard library and checks sampling through 16,385 points, waveform replay and index overflow.

The [historical benchmarks](Manual/benchmarks.md) compare six cases with [single-depth QSEIS2025](https://github.com/Zhou-Jiangcheng/QSEIS_2006_STRESS/tree/3f0a27ce05c18687d26c9fe89940681111d8fbb6/SourceCode). They predate dynamic sampling and the current output precision. For Python library construction and reading with [pygrnwang](https://github.com/Zhou-Jiangcheng/pygrnwang), see sections 15–16 of the [manual](Manual/QSEIS2027-en.md).

</details>

## Contact

Report QSEIS2027 problems on [GitHub Issues](https://github.com/Zhou-Jiangcheng/qseis2027/issues) or contact [Zhou Jiangcheng](mailto:zhou-jiangcheng@outlook.com). For Python library issues, use [pygrnwang Issues](https://github.com/Zhou-Jiangcheng/pygrnwang/issues). Include the input file, compiler version and the output component you checked.

## Citation and license

Rongjiang Wang developed QSEIS at GFZ. Zhou Jiangcheng extended the 2025 implementation at Peking University. This standalone 2027 version builds on that multi-depth implementation. Distributed under the [GNU GPL v3](LICENSE).

- Wang, R. (1999). [A simple orthonormalization method for stable and efficient computation of Green’s functions](https://doi.org/10.1785/BSSA0890030733).
- Wang, R. & Wang, H. (2007). [A fast converging and anti-aliasing algorithm for Green’s functions in terms of spherical or cylindrical harmonics](https://doi.org/10.1111/j.1365-246X.2007.03385.x).
- Zhou, J., Wang, R., & Zhang, Y. (2026). [DynCFS: a program for modelling dynamic Coulomb failure stress changes in layered elastic media](https://doi.org/10.1093/gji/ggaf534). *Geophysical Journal International*, 244(3), ggaf534.
