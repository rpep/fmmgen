"""Solve times of each method at several sizes: uniform random charges in a cube, order 6.

    uv run benchmarks/sizes.py [particles ...]

Writes benchmarks/results/<cpu>-sizes.csv. Each time is the median of 7 solves with a tree already built.
"""
import platform
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

import fmmgen

BACKENDS = ("cartesian", "spherical", "kernel-independent", "interpolation")


def cpu_name():
    if sys.platform == "darwin":
        return subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout
    lines = Path("/proc/cpuinfo").read_text().splitlines()
    return next((line.split(":", 1)[1] for line in lines if line.startswith("model name")), platform.machine())


def main():
    sizes = [int(a) for a in sys.argv[1:]] or [10_000, 50_000, 100_000, 500_000, 1_000_000]
    targets = [target for target, found in fmmgen.available_targets().items() if found]
    rows = ["target,method,particles,median_ms"]
    print(rows[0])
    for n in sizes:
        rng = np.random.default_rng(0)
        x, q = rng.uniform(-1, 1, (n, 3)), rng.uniform(-1, 1, n)
        for target in targets:
            for backend in BACKENDS:
                tree = fmmgen.FMM(order=6, backend=backend, target=target).build(x)
                tree(q)
                times = []
                for _ in range(7):
                    start = time.perf_counter()
                    tree(q)
                    times.append(time.perf_counter() - start)
                rows.append(f"{target},{backend},{n},{1000 * np.median(times):.1f}")
                print(rows[-1], flush=True)
    name = re.sub(r"[^a-z0-9]+", "-", cpu_name().lower()).strip("-")
    file = Path(__file__).resolve().parent / "results" / f"{name}-sizes.csv"
    file.parent.mkdir(exist_ok=True)
    file.write_text("\n".join(rows) + "\n")
    print(f"Written to {file}")


if __name__ == "__main__":
    main()
