"""Compare QSEIS2025 scalar runs with QSEIS2027 MULTI or GROUPED, including waveform I/O."""

import argparse
import json
import re
import subprocess
import tempfile
from dataclasses import asdict, dataclass
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np


@dataclass(frozen=True)
class Case:
    depths_km: tuple
    nt: int = 128
    distances_km: tuple = (10, 45, 80)
    model_rows: int = 30
    stress_only: bool = False
    window: bool = False
    mode: str = "MULTI"


CASES = {
    "full": Case((0, 3, 7, 13, 20, 24)),
    "stress": Case((0, 2, 4, 6, 8, 12, 14, 16, 20, 24), stress_only=True),
    "fixed": Case((0, 3, 7, 13, 20, 24), model_rows=10),
    "grouped": Case((0, 2, 4, 6, 8, 12, 14, 16, 20, 24), stress_only=True, mode="GROUPED"),
    "window": Case((22, 10, 2, 15), 64, (5, 25, 45), 5, window=True),
    "near": Case((1, 6, 14), 32, (0, 2, 4), 5),
}
GROUPS = {
    "displacement": ("tz", "tr", "tt"),
    "volume": ("tv",),
    "strain": ("ezz", "ezr", "ezt", "ett", "err", "ert"),
    "stress": ("szz", "szr", "szt", "stt", "srr", "srt"),
    "rotation": ("oz", "or", "ot"),
}
SOURCES = ("ex", "ss", "ds", "cl", "fz", "fh")
TOROIDAL = {"tt", "ezt", "ert", "szt", "srt", "oz", "or"}
TEMPLATE = Path(__file__).resolve().parent / "InputFile" / "qseis.inp"


def input_text(case, depth=None):
    # Only index data records. The zero-pole and zero-root reads consume placeholders.
    lines = TEMPLATE.read_text(encoding="utf-8").splitlines()
    rows = [i for i, s in enumerate(lines) if s.strip() and not s.lstrip().startswith("#")]
    if len(rows) != 59 or lines[rows[27]].strip() != "30" or lines[rows[58]].strip() != "0":
        raise ValueError(f"Unexpected model layout in {TEMPLATE}")
    receiver = str(depth) if depth is not None else (
        f"{case.mode} {len(case.depths_km)}\n" + " ".join(map(str, case.depths_km))
    )
    changes = {
        0: "10", 1: receiver, 2: "0 1", 3: str(len(case.distances_km)),
        4: " ".join(map(str, case.distances_km)), 5: f"0 {(case.nt - 1) / 2} {case.nt}",
        7: str(int(case.window)), 9: "0.02 0.04 0.35 0.45" if case.window else "0 0 0 0",
        10: "4", 19: "1 1 1 1 1 1", 20: " ".join(f"'{s}'" for s in SOURCES),
        21: "0 0 0 1 0" if case.stress_only else "1 1 1 1 1",
        22: "0", 25: str(int(case.window)), 27: str(case.model_rows),
    }
    for index, value in changes.items():
        lines[rows[index]] = value
    for i in rows[28 + case.model_rows:58]:
        lines[i] = "# " + lines[i]
    return "\n".join(lines) + "\n"


def waveforms(case):
    for group, extensions in GROUPS.items():
        if case.stress_only and group != "stress":
            continue
        for src in SOURCES:
            for ext in extensions:
                if src in ("ex", "cl", "fz") and ext in TOROIDAL:
                    continue
                yield src, ext


def run(exe, case, indices, multi=False, batches_info=None):
    """Return wall seconds and arrays keyed by the corresponding MULTI filename."""
    data, seconds = {}, 0.0
    times = np.arange(case.nt) * 0.5
    batches = [indices] if multi else [[i] for i in indices]
    for batch in batches:
        with tempfile.TemporaryDirectory(prefix="qseis-") as tmp:
            root = Path(tmp)
            depth = None if multi else case.depths_km[batch[0]]
            (root / "case.inp").write_text(input_text(case, depth), encoding="utf-8")
            start = perf_counter()
            proc = subprocess.run([str(exe)], cwd=root, input=b"case.inp\n",
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            seconds += perf_counter() - start
            if multi and batches_info is not None:
                matches = re.findall(rb"Depth batch:\s+(\d+) receivers, layers:\s+(\d+)", proc.stdout)
                batches_info.extend((int(n), int(layers)) for n, layers in matches)
            expected = {}
            for i in batch:
                for src, ext in waveforms(case):
                    key = f"{src}_z{i + 1:04d}.{ext}"
                    expected[key if multi else f"{src}.{ext}"] = key
            found = {p.name for p in root.iterdir()} - {"case.inp", "layered_model.dat"}
            if proc.returncode or found != expected.keys():
                diff = sorted(found.symmetric_difference(expected))
                log = proc.stdout[-1400:].decode(errors="replace")
                raise RuntimeError(f"{exe}, depth={depth}, exit={proc.returncode}, "
                                   f"expected {len(expected)}, found {len(found)}, "
                                   f"mismatches {diff[:8]}\n{log}")
            for name, key in expected.items():
                values = np.loadtxt(root / name, skiprows=1, encoding="latin1")
                if (values.shape != (case.nt, len(case.distances_km) + 1)
                        or not np.isfinite(values).all() or not np.array_equal(values[:, 0], times)):
                    raise ValueError(f"Bad shape, time axis or nonfinite data in {exe} {key}")
                data[key] = values[:, 1:]
    return seconds, data


def errors(ref, new):
    result = {}
    for group, extensions in GROUPS.items():
        names = [name for name in new if name.split(".")[-1] in extensions]
        if not names:
            continue
        # A unit moment and a unit force have different dimensions.
        totals = {"moment": [0.0, 0.0], "force": [0.0, 0.0]}
        peak = 0.0
        changed = 0
        relative = {}
        for name in names:
            a = ref[name]
            diff = new[name] - a
            changed += int(np.count_nonzero(diff))
            den, num = float(np.sum(a*a)), float(np.sum(diff*diff))
            family = "force" if name.startswith(("fz_", "fh_")) else "moment"
            totals[family][0] += den
            totals[family][1] += num
            peak = max(peak, float(np.max(np.abs(diff))))
            if den:
                relative[name] = (num / den) ** 0.5
        worst = max(relative, key=relative.get, default=None)
        rel = {key: (num / den) ** 0.5 if den else None
               for key, (den, num) in totals.items()}
        result[group] = dict(files=len(names), changed_samples=changed, nonzero_files=len(relative),
                             relative_l2=rel,
                             worst_file=worst, worst_relative_l2=relative.get(worst),
                             max_abs=peak)
    return result


def benchmark(case, old, new, repeat):
    indices = range(len(case.depths_km))
    elapsed = {"original": [], "multi": []}
    first = {}
    batches = []
    for j in range(repeat):
        order = ("original", "multi") if j % 2 == 0 else ("multi", "original")
        for mode in order:
            multi = mode == "multi"
            seconds, data = run(new if multi else old, case, indices, multi,
                                batches if j == 0 else None)
            elapsed[mode].append(seconds)
            if j == 0:
                first[mode] = data
            elif any(not np.array_equal(a, first[mode][k]) for k, a in data.items()):
                raise ValueError(f"Non-reproducible {mode} output at repetition {j + 1}")
    med = {mode: median(samples) for mode, samples in elapsed.items()}
    i = next(i for i in indices if case.depths_km[i] != 0)
    _, single = run(new, case, [i])
    ref = first["original"]
    if sum(n for n, _ in batches) != len(indices):
        raise ValueError(f"Incomplete receiver groups: {batches}")
    return dict(**asdict(case), batches=batches, seconds=elapsed, median_seconds=med,
                speedup=med["original"] / med["multi"], files=len(ref),
                groups=errors(ref, first["multi"]),
                single_regression=dict(depth_km=case.depths_km[i],
                                       identical=all(np.array_equal(ref[k], a) for k, a in single.items()),
                                       groups=errors(ref, single)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("new", type=Path)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--case", choices=CASES)
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    cases = [args.case] if args.case else CASES
    results = {key: benchmark(CASES[key], args.original.resolve(), args.new.resolve(), args.repeat)
               for key in cases}
    print(json.dumps(results, indent=2, allow_nan=False))
