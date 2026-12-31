"""Exercise QSEIS2027 time grids, axial limits and optional previous builds.

Run python test_sampling.py SourceCode/qseis2027.bin --old old.bin --wide wide.bin
where old is the unmodified release build at 9fdd516 and wide
is the same build with only nfmax changed from 4096 to 16384. No dependencies.
"""
import argparse
from math import dist, hypot, isfinite
import re
from struct import pack, unpack
from pathlib import Path
import subprocess
import tempfile


def deck(nt, *, replay=False, force=False, start=0, library=False,
         receivers="MULTI 2\n1 3", ranges="5 7", order=0, site=False):
    # Homogeneous half-space and a fixed slowness band.
    # A unit isotropic moment or vertical force must reproduce the chosen basis.
    selection = "1 1 1 1 0 0"
    mechanism = "1 1 1 1 0 0 0 'iso'"
    if force:
        selection = "0 0 0 0 1 1"
        mechanism = "3 0 0 1 'vertical'"
    if replay:
        selection = "0 0 0 0 0 0"
    if library:
        selection = "1 1 1 1 1 1" if force else "1 1 1 1 0 0"
        mechanism = "0"
    flags = "1 1 1 1 1" if nt < 200 else "0 1 0 0 0"
    material = "5.80 3.46 2.60 927.34 599.99"
    model = f"1\n1 0.0 {material}\n0"
    if site:
        # The path filter needs a main-model node below the matching plane.
        model = (f"2\n1 0.0 {material}\n2 60 {material}\n"
                 f"2\n1 0.0 {material}\n2 10 {material}")
    return f"""10
{receivers}
0 1
{len(ranges.split())}
{ranges}
{start} {2 * (nt - 1)} {nt}
1 0
{order}
1e-6 0.05
0.01 0.02 0.30 0.40
4
0.01
0
0 0
0
5 2
(1.0, 0.0)
0
# no roots
0
# no poles
{selection}
'ex' 'ss' 'ds' 'cl' 'fz' 'fh'
{flags}
{mechanism}
0
30
0
0 0 0
{model}
"""


def execute(exe, folder, text, reject=None, *, options=()):
    (folder / "case.inp").write_text(text, encoding="ascii")
    run = subprocess.run([str(exe), *options], cwd=folder, input=b"case.inp\n",
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
    if reject is not None:
        if not run.returncode or reject not in run.stdout:
            raise RuntimeError(f"{exe} expected rejection {reject!r}, got {run.stdout[-600:]!r}")
        return
    if run.returncode or b"End of computations" not in run.stdout:
        raise RuntimeError(f"{exe} failed {run.stdout[-1000:]!r}")
    return run.stdout


def as_f32(x):
    return unpack("=f", pack("=f", float(x)))[0]


def waveforms(exe, nt, force=False, start=0, *, legacy=False):
    with tempfile.TemporaryDirectory(prefix="qseis-grid-") as tmp:
        folder = Path(tmp)
        execute(exe, folder, deck(nt, force=force, start=start))
        traces = {p.name: p.read_bytes() for p in folder.iterdir() if "_z" in p.name}
        mechanism, basis = ("vertical", "fz") if force else ("iso", "ex")
        for depth in ("0001", "0002"):
            key = f"{mechanism}_z{depth}.tv"
            header, *lines = traces[key].splitlines()
            if header.split() != [b"T_sec", b"Uv0001", b"Uv0002"]:
                raise ValueError(f"Bad header for {key}")
            if len(lines) != nt or traces[key] != traces[f"{basis}_z{depth}.tv"]:
                raise ValueError(f"Bad synthesis or sample count for {key}")
            active = False
            for i, line in enumerate(lines):
                if not legacy and not re.fullmatch(rb"(?: +-?\d\.\d{8}E[+-]\d{3}){3}", line):
                    raise ValueError(f"Expected nine significant digits at {key}, row {i}")
                t, first, last = map(as_f32, line.split())
                if t != as_f32(start + 2 * i) or not (isfinite(first) and isfinite(last)):
                    raise ValueError(f"Invalid data in {key} at {i}")
                active |= bool(first or last)
            if not active:
                raise ValueError(f"Zero signal in {key}")
        # Replay must create new files, including the last unpaired sample.
        replay = deck(nt, replay=True, force=force, start=start)
        execute(exe, folder, replay.replace(f"'{mechanism}'", "'replay'"))
        for depth in ("0001", "0002"):
            if (folder / f"replay_z{depth}.tv").read_bytes() != traces[f"{basis}_z{depth}.tv"]:
                raise ValueError(f"Replay mismatch at depth {depth}")
        return traces


def check_binary(exe, nt, mode, force=False):
    """Compare native [distance, source, time] bytes against text round trips."""
    text = deck(nt, library=True, force=force, start=0.123456789)
    if mode == "single":
        text = text.replace("MULTI 2\n1 3", "3")
        suffixes = ("",)
    else:
        text = text.replace("MULTI", mode)
        suffixes = ("_z0001", "_z0002")
    with tempfile.TemporaryDirectory(prefix="qseis-binary-") as tmp:
        ref, raw = Path(tmp) / "ref", Path(tmp) / "raw"
        ref.mkdir()
        raw.mkdir()
        execute(exe, ref, text, options=("--text",))
        log = execute(exe, raw, text, options=("--binary",))
        if b"Waveform output: float32 (binary)" not in log:
            raise ValueError("Missing binary output marker")
        names = {"case.inp", "layered_model.dat"}
        components = {p.suffix[1:] for p in ref.iterdir() if p.suffix not in (".dat", ".inp")}
        if len(components) != (19 if nt < 200 else 1):
            raise ValueError("Missing text reference components")
        for z in suffixes:
            for component in components:
                name = f"grn{z}_{component}.bin"
                names.add(name)
                expected = bytearray()
                for column in (1, 2):
                    for source in ("ex", "ss", "ds", "cl", "fz", "fh"):
                        path = ref / f"{source}{z}.{component}"
                        if path.exists():
                            rows = path.read_bytes().splitlines()[1:]
                            if len(rows) != nt:
                                raise ValueError(f"Incomplete reference {path}")
                            expected.extend(pack(f"={nt}f", *(float(r.split()[column]) for r in rows)))
                if (raw / name).read_bytes() != expected:
                    raise ValueError(f"Wrong binary layout or samples in {name}")
        if {p.name for p in raw.iterdir()} != names:
            raise ValueError("Unexpected binary output files")
        print(mode, nt, len(names) - 2, "binary files matched exactly", flush=True)


def check_axis(exe):
    """Check the vertical ray and the horizontal strain and stress limits."""
    nt = 127
    with tempfile.TemporaryDirectory(prefix="qseis-axis-") as tmp:
        folder = Path(tmp)
        execute(exe, folder, deck(nt, library=True, receivers="10", ranges="0"),
                b"Receiver coincides with source", options=("--binary",))
        execute(exe, folder, deck(nt, library=True, receivers="1", ranges="0"),
                options=("--binary",))
        signal = unpack(f"={nt}f", (folder / "grn_srt.bin").read_bytes()[:4 * nt])
        if not all(map(isfinite, signal)) or not any(signal):
            raise ValueError("Invalid single axial trace")
        # A separate site's matching plane can coincide with the source.
        for order in (0, 1):
            run = folder / f"site-{order}"
            run.mkdir()
            text = deck(nt, library=True, receivers="1", ranges="0", order=order, site=True)
            execute(exe, run, text, b"use ndtrans=0" if order else None, options=("--binary",))
            if order == 0:
                stress = unpack(f"={2 * nt}f", (run / "grn_srt.bin").read_bytes())
                if not all(map(isfinite, stress)):
                    raise ValueError("Nonfinite direct integral at the matching plane")
        for order in (0, 1, 2):
            # The 1 mm offset shares the axis trace's integration grid.
            run = folder / str(order)
            run.mkdir()
            text = deck(nt, library=True, ranges="0 0.000001", order=order)
            execute(exe, run, text, options=("--binary",))
            for depth in ("0001", "0002"):
                for comp in ("err", "ett", "ert", "srr", "stt", "srt"):
                    sources = ("ss", "ds") if comp.endswith("rt") else ("ex", "ss", "ds", "cl")
                    width = nt * len(sources)
                    file = run / f"grn_z{depth}_{comp}.bin"
                    data = unpack(f"={2 * width}f", file.read_bytes())
                    for i, source in enumerate(sources):
                        j = nt * i
                        axis = data[j:j + nt]
                        near = data[width + j:width + j + nt]
                        if source == "ds":  # m=1 vanishes on the axis.
                            valid = not any(axis)
                        else:
                            scale = hypot(*near)
                            valid = 0 < scale and dist(axis, near) <= 1e-5 * scale
                        if not valid or not all(map(isfinite, axis + near)):
                            raise ValueError(f"Axial limit failed for {order=} {file.name} {source}")
    print("Single axial ray and difference orders 0, 1, 2 validated", flush=True)


def compare_legacy(actual, baseline):
    """Check the previous E12.4 rounding envelope, excluding signed zero."""
    if actual.keys() != baseline.keys():
        raise ValueError("Output filenames changed")
    for name, data in actual.items():
        rows = data.splitlines()[1:]
        old = baseline[name].splitlines()[1:]
        if len(rows) != len(old):
            raise ValueError(f"Bad row count for {name}")
        for i, (new_row, old_row) in enumerate(zip(rows, old)):
            t, *values = map(as_f32, new_row.split())
            t0, *ref = map(float, old_row.split())
            if t != t0 or len(values) != len(ref):
                raise ValueError(f"Bad time or column count for {name} at {i}")
            for x, y in zip(values, ref):
                if not isfinite(x) or abs(x - y) > 5.01e-4 * abs(y) + 1e-45:
                    raise ValueError(f"Legacy precision mismatch for {name} at {i}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--old", type=Path)
    parser.add_argument("--wide", type=Path)
    args = parser.parse_args()
    exe = args.exe.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="qseis-limit-") as tmp:
        execute(exe, Path(tmp), deck(2**30 + 1), b"FFT length exceeds integer range")
        if args.old:
            execute(args.old.resolve(strict=True), Path(tmp), deck(8193), b"time sampling no")
        execute(exe, Path(tmp), deck(127), b"Use --text", options=("--binary",))
        execute(exe, Path(tmp), deck(127), b"Usage:", options=("--unknown",))
    check_axis(exe)
    check_binary(exe, 127, "single")
    check_binary(exe, 127, "MULTI", force=True)
    check_binary(exe, 8193, "GROUPED")
    # Confirm both fine offsets and time increments above float32 resolution.
    waveforms(exe, 127, start=0.123456789)
    waveforms(exe, 16385, start=999999)
    for nt, force in ((127, False), (127, True), (8192, False), (8193, False), (16385, False)):
        actual = waveforms(exe, nt, force)
        baseline = args.old if nt <= 8192 else args.wide
        if baseline:
            compare_legacy(actual, waveforms(baseline.resolve(strict=True), nt, force, legacy=True))
        print(nt, "force" if force else "moment", len(actual), "files",
              "within E12.4 rounding" if baseline else "validated", flush=True)


if __name__ == "__main__":
    main()
