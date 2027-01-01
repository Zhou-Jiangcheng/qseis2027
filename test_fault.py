"""Cross-check finite faults against explicit point runs (requires NumPy).

Usage: python test_fault.py SourceCode/qseis2027.bin [--old path/to/previous.bin]
"""
import argparse
from pathlib import Path
import subprocess
import tempfile
from time import perf_counter

import numpy as np


DECK = (Path(__file__).parent / "InputFile/qseis_fault.inp").read_text()
FIELDS = "tz tr tt tv ezz ezr ezt ett err ert szz szr szt stt srr srt oz or ot".split()
RANGE = np.array([4., 12., 21.])
AZIMUTH = np.array([325., 70., 140.])
PATCHES = DECK.split("4 2 'fault'\n")[1].splitlines()[:2]


def execute(exe, root, deck, fail=False, binary=False):
    root.mkdir(exist_ok=True)
    (root / "case.inp").write_text(deck)
    start = perf_counter()
    run = subprocess.run([exe, "--binary" if binary else "--text"], cwd=root,
                         input="case.inp\n", text=True, stdout=subprocess.DEVNULL,
                         stderr=subprocess.PIPE, timeout=180)
    elapsed = perf_counter() - start
    assert (run.returncode != 0) == fail, run.stderr
    return elapsed


def read(root, stem="fault"):
    return np.stack([[np.loadtxt(root / f"{stem}_z{z:04}.{ext}", skiprows=1)[:, 1:]
                      for ext in FIELDS] for z in (1, 2)])


def reference(exe, root):
    """Build the reference in Cartesian coordinates with independent point jobs."""
    stations = RANGE * np.exp(1j * np.radians(AZIMUTH))
    total = np.zeros((2, 19, 64, 3))
    cost = 0.
    for row in PATCHES:
        n, e, z, l, w, strike, dip, rake, moment, t0, nx, ny, vr, ah, bh = map(float, row.split())
        axis = np.exp(1j * np.radians(strike))
        for a in (np.arange(nx) + .5) * l / nx:
            for b in (np.arange(ny) + .5) * w / ny:
                source = complex(n, e) + axis * (a + 1j * b * np.cos(np.radians(dip)))
                depth = z + b * np.sin(np.radians(dip))
                offset = stations - source
                order = np.argsort(abs(offset))
                angle = np.angle(offset, deg=True)
                delay = t0 + (np.hypot(a - ah, b - bh) / vr if vr else 0.)
                point = DECK.replace("\n10\n", f"\n{depth}\n", 1)
                point = point.replace("4 12 21", " ".join(map(str, abs(offset)[order])))
                point = point.replace("325 70 140", " ".join(map(str, angle[order])))
                point = point.replace("0 31.5 64", f"{-delay} 31.5 64")
                point = point.replace("0 0 0 0 0 0", "1 1 1 1 0 0").replace(" point 0", "")
                point = point[:point.index("4 2 'fault'")] + (
                    f"2 0 0 {moment/nx/ny} {strike} {dip} {rake} 'dc'\n"
                ) + point[point.index("# One azimuth"):]
                cost += execute(exe, root, point)
                values = read(root, "dc")[..., np.argsort(order)]
                for ir, theta in enumerate(np.radians(angle - AZIMUTH)):
                    c, s = np.cos(theta), np.sin(theta)
                    rot = np.array([[1., 0., 0.], [0., c, -s], [0., s, c]])
                    v = values[..., ir]
                    for i in (0, 16):
                        v[:, i:i+3] = rot @ v[:, i:i+3]
                    for i in (4, 10):
                        mat = v[:, i + np.array([[0,1,2], [1,4,5], [2,5,3]]), :]
                        result = np.einsum("ij,zjkt,lk->zilt", rot, mat, rot)
                        v[:, i:i+6] = result[:, [0,0,0,2,1,1], [0,1,2,2,1,2], :]
                total += values
    return total, cost


def spatial_check(exe, tmp):
    # Integrate a common point mechanism over a horizontal footprint. Keep
    # the same model-controlled span for every offset in the quadrature.
    for shape in ("gaussian", "disk"):
        radius = 0.8
        if shape == "disk":
            x, w = np.polynomial.legendre.leggauss(4)
            x, w = np.sqrt((x + 1.) / 2.), w / 2.
        else:
            x, w = np.polynomial.laguerre.laggauss(6)
            x = np.sqrt(2. * x)
        az = np.arange(16) * 2 * np.pi / 16
        patches = []
        for r, weight in zip(radius * x, w):
            for t in az:
                n, e = r * np.cos(t), r * np.sin(t)
                patches.append(f"{n} {e} 9 0 0 20 42 75 {1e16*weight/len(az)} 0 1 1 0 0 0")
        base = DECK.replace("4 12 21", "4 8 12").replace("0 31.5 64", "0 31 32")
        base = base.replace("\n0 0 0 0\n4\n", "\n0.01 0.02 0.45 0.65\n4\n")
        prev = "4 2 'fault'\n" + "\n".join(PATCHES)
        nodes = base.replace(prev, f"4 {len(patches)} 'fault'\n" + "\n".join(patches))
        fixed = base.replace(prev, "4 1 'fault'\n0 0 9 0 0 20 42 75 1e16 0 1 1 0 0 0")
        fixed = fixed.replace("point 0", f"{shape} {radius}")
        tnodes = execute(exe, tmp, nodes)
        ref = read(tmp)
        tfixed = execute(exe, tmp, fixed)
        result = read(tmp)
        scale = np.linalg.norm(ref, axis=(2, 3))
        diff = np.linalg.norm(result - ref, axis=(2, 3)) / np.maximum(scale, 1e-30)
        print(shape, "polar cubature relative L2 by component:", diff.max(axis=0),
              "times", tnodes, tfixed, flush=True)
        assert diff.max() < 5e-6


def check(exe, old, tmp, repeat):
    spatial_check(exe, tmp)
    for text in ("gaussian -1", "disk 0", "unknown 1"):
        execute(exe, tmp, DECK.replace("point 0", text), fail=True)
    for text in ("1.5 2 2.5", "0 2 2.5"):
        execute(exe, tmp, DECK.replace("2 2 2.5", text), fail=True)
    execute(exe, tmp, DECK, binary=True, fail=True)
    ref, _ = reference(old, tmp)
    execute(exe, tmp, DECK)
    actual = read(tmp)
    error = np.linalg.norm((actual - ref).reshape(2, 19, -1), axis=-1)
    scale = np.linalg.norm(ref.reshape(2, 19, -1), axis=-1)
    rel = error / np.maximum(scale, 1e-30)
    print("max component relative L2:", rel.max(), rel.max(axis=0), flush=True)
    assert rel.max() < 1e-5
    for shape in ("disk", "gaussian"):
        for radius in ("1e-9", "2"):
            execute(exe, tmp, DECK.replace("point 0", f"{shape} {radius}"))
            wave = read(tmp)
            difference = np.linalg.norm(wave - actual) / np.linalg.norm(actual)
            print(shape, radius, "relative L2 to points:", difference, flush=True)
            assert np.all(np.isfinite(wave))
            assert difference < 1e-6 if radius == "1e-9" else difference > 1e-4
    if repeat:
        points, faults, legacy, current = [], [], [], []
        deck = (Path(__file__).parent / "InputFile/qseis_multi.inp").read_text()
        for i in range(repeat):
            for engine, times, sub in ((old, legacy, "legacy"), (exe, current, "current"))[::(-1)**i]:
                times.append(execute(engine, tmp/sub, deck, binary=True))
            points.append(reference(old, tmp)[1])
            faults.append(execute(exe, tmp, DECK))
        for key, series in zip(("baseline", "current", "point jobs", "finite"),
                               (legacy, current, points, faults)):
            print(key, "median seconds:", np.median(series), series, flush=True)
        files = [f.name for f in (tmp/"legacy").iterdir() if f.name.endswith(".bin")]
        assert len(files) == 114
        assert all((tmp/"legacy"/f).read_bytes() == (tmp/"current"/f).read_bytes() for f in files)
        print(len(files), "identical binary files")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("exe", type=Path)
    parser.add_argument("--old", type=Path)
    parser.add_argument("--repeat", type=int, default=0)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        check(args.exe.resolve(), (args.old or args.exe).resolve(), Path(work), args.repeat)
