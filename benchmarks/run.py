"""Time fmmgen on this machine, with settings that are the same on every machine.

    uv run benchmarks/run.py            # everything
    uv run benchmarks/run.py --quick    # smaller problems, to see that it works

Writes benchmarks/results/<name>.json, for compare.py. See README.md.
"""
import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CACHE = HERE / ".cache"
# Before fmmgen is imported: libraries of its own, with the stored shaders.
os.environ["FMMGEN_CACHE_DIR"] = str(CACHE)
os.environ.setdefault("FMMGEN_REAL_GLSLC", os.environ.get("GLSLC") or shutil.which("glslc") or "")
os.environ["GLSLC"] = str(HERE / "glslc.py")
sys.path.insert(0, str(HERE.parent))

import numpy as np   # noqa: E402
import sympy   # noqa: E402

import fmmgen   # noqa: E402
from fmmgen import runtime   # noqa: E402

# name: options of FMM, options of build. ncrit is always given: the default of some depends on the machine.
METHODS = {
    "Cartesian": (dict(backend="cartesian", order=5), dict(theta=0.5, ncrit=64)),
    "Cartesian, dipoles": (dict(backend="cartesian", order=5, source_order=1), dict(theta=0.5, ncrit=64)),
    "spherical": (dict(backend="spherical", order=8), dict(theta=0.5, ncrit=64)),
    "spherical, dipoles": (dict(backend="spherical", order=8, source_order=1), dict(theta=0.5, ncrit=64)),
    "kernel-independent": (dict(backend="kernel-independent", order=6), dict(ncrit=128)),
    "kernel-independent, dipoles": (dict(backend="kernel-independent", order=6, source_order=1), dict(ncrit=128)),
    "interpolation": (dict(backend="interpolation", order=6), dict(ncrit=128)),
}
GPU_NCRIT = {"cartesian": 128, "spherical": 128, "kernel-independent": 400, "interpolation": 400}

# name: precision, FAST, GUARD. See direct_sums.comp.
SHADERS = {
    "single": (32, 0, 0),
    "emulated double, guarded by mode": (6432, 0, 1),
    "emulated double, guarded by precise": (6432, 0, 2),
    "emulated double, not guarded": (6432, 0, 0),
    "fewer operations, guarded by mode": (6432, 1, 1),
    "fewer operations, guarded by precise": (6432, 1, 2),
    "fewer operations, not guarded": (6432, 1, 0),
    "double": (64, 0, 0),
    "double, corrected single root": (64, 1, 0),
}


def digest(data):
    return hashlib.sha256(data).hexdigest()[:16]


def keep_hashes():
    """Have fmmgen note, next to each library, the hashes of what it was compiled from."""
    compile_ = runtime._compile

    def compile_and_note(d, *arguments):
        compile_(d, *arguments)
        files = sorted(f for f in Path(d).iterdir() if f.suffix in (".cpp", ".h", ".hpp", ".comp", ".inc"))
        (Path(d) / "hashes.json").write_text(json.dumps({f.name: digest(f.read_bytes()) for f in files}))
        compile_and_note.last = json.loads((Path(d) / "hashes.json").read_text())

    compile_and_note.last = None
    runtime._compile = compile_and_note
    return compile_and_note


def hashes_of(fmm, noted):
    library = Path(fmm._library.lib._name)
    record = CACHE / f"{library.stem}.json"
    if noted.last is not None:
        record.write_text(json.dumps(noted.last))
        noted.last = None
    return json.loads(record.read_text()) if record.exists() else None


def repeat(call, seconds, least=3):
    call()   # a warm-up
    times = []
    while len(times) < least or sum(times) < seconds:
        start = time.perf_counter()
        call()
        times.append(time.perf_counter() - start)
    return times


def machine():
    def output(*command):
        try:
            return subprocess.run(command, capture_output=True, text=True).stdout.strip()
        except OSError:
            return ""

    if sys.platform == "darwin":
        cpu = output("sysctl", "-n", "machdep.cpu.brand_string")
        system = f"macOS {platform.mac_ver()[0]}"
        # Levels go from the fastest cores to the slowest.
        cores = " + ".join(f"{output('sysctl', '-n', f'hw.perflevel{i}.physicalcpu')} "
                           f"{output('sysctl', '-n', f'hw.perflevel{i}.name').lower()}"
                           for i in range(int(output("sysctl", "-n", "hw.nperflevels") or 0)))
        memory = int(output("sysctl", "-n", "hw.memsize") or 0)
        first = output("pmset", "-g", "batt").split("\n")[0]
        power = first.split("'")[1].lower() if "'" in first else ""
    else:
        lines = Path("/proc/cpuinfo").read_text().splitlines() if Path("/proc/cpuinfo").exists() else []
        cpu = next((line.split(":", 1)[1].strip() for line in lines if line.startswith("model name")), "")
        release = platform.freedesktop_os_release() if Path("/etc/os-release").exists() else {}
        system = f"{release.get('PRETTY_NAME', platform.system())}, kernel {platform.release()}"
        ids = [dict(re.findall(r"^(physical id|core id)\s*: (\d+)", block, re.M))
               for block in "\n".join(lines).split("\n\n")]
        found = {tuple(i.items()) for i in ids if i}
        cores = str(len(found)) if found else ""
        memory = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") if hasattr(os, "sysconf") else 0
        governor = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor")
        power = f"{governor.read_text().strip()} governor" if governor.exists() else ""
    targets = fmmgen.available_targets()
    package = Path(fmmgen.__file__).parent
    source = [*sorted(package.rglob("*.[ch]pp")), *sorted(package.glob("*.py")),
              *sorted(p for p in (HERE.parent / "examples").rglob("*.[ch]pp") if not p.name.startswith("operators"))]
    return {
        "cpu": cpu or platform.processor() or platform.machine(), "system": f"{system}, {platform.machine()}",
        "cores": cores, "logical_cores": os.cpu_count(), "memory_gb": round(memory / 2**30, 1), "power": power,
        # Work of other programs while this ran would show here.
        "load_at_start": round(os.getloadavg()[0], 1), "date": time.strftime("%Y-%m-%d"),
        "python": platform.python_version(),
        "nvidia": output("nvidia-smi", "--format=csv,noheader", "--query-gpu=name,driver_version,memory.total,"
                         "power.limit,pcie.link.gen.max,pcie.link.width.max"),
        "threads": int(os.environ.get("OMP_NUM_THREADS") or os.cpu_count()), "compiler": targets["cpu"].detail,
        "vulkan": targets["vulkan"].detail,
        "code": {"commit": output("git", "-C", str(HERE), "rev-parse", "--short", "HEAD"),
                 "fmmgen": digest(b"".join(p.read_bytes() for p in source)),
                 "sympy": sympy.__version__, "numpy": np.__version__},
    }


def direct_sums(quick):
    """Direct sums on the GPU, in each precision."""
    cc, (vulkan, flags, link) = runtime._find_compiler(), runtime._find_vulkan()
    if not vulkan:
        return {"problem": vulkan.detail}
    CACHE.mkdir(exist_ok=True)
    program, arguments, hashes = CACHE / "direct_sums", [], {}
    subprocess.run([cc.path, *cc.flags, *flags, f"-I{HERE.parent / 'examples'}", str(HERE / "direct_sums.cpp"),
                    "-o", str(program), *link], check=True)
    for i, (name, (precision, fast, guard)) in enumerate(SHADERS.items()):
        file = CACHE / f"direct_sums_{i}.spv"
        subprocess.run([os.environ["GLSLC"], "-O", f"-DPRECISION={precision}", f"-DFAST={fast}", f"-DGUARD={guard}",
                        str(HERE / "direct_sums.comp"), "-o", str(file)], check=True)
        hashes[name] = digest(file.read_bytes())
        arguments.append(f"{name}:{precision}:{file}")
    print(f"\n{'direct sums on the GPU':38}{'Gpairs/s':>10}{'potential':>11}{'field':>10}  relative error")
    gpu, rows = {}, {}
    with subprocess.Popen([str(program), "32768" if quick else "131072", "0.3" if quick else "1.5", *arguments],
                          stdout=subprocess.PIPE, text=True) as process:
        for line in process.stdout:
            row = json.loads(line)
            if "gpu" in row:
                gpu = row
                continue
            name = row.pop("name")
            rows[name] = {**row, "shader": hashes[name]}
            print(f"{name:38}" + (f"{row['problem']:>10}" if "problem" in row else
                                  f"{row['gigapairs_per_second']:10.1f}{row['potential_error']:11.1e}"
                                  f"{row['field_error']:10.1e}"), flush=True)
    return {"gpu": gpu, "rows": rows, **({} if process.returncode == 0 else {"problem": "it stopped early"})}


def solves(quick, only, targets, noted):
    """Whole solves with each method."""
    rows = []
    print(f"\n{'':44}{'compile':>9}{'build':>9}{'solve':>10}{'potential':>12}{'field':>10}\n"
          f"{'solves':32}{'particles':>12}{'s':>9}{'ms':>9}{'ms':>10}{'relative error':>22}")
    for target in targets:
        for name, (options, tree) in METHODS.items():
            if only and not any(o in name for o in only):
                continue
            tree = dict(tree)
            if target == "vulkan" and options["backend"] in GPU_NCRIT:
                tree["ncrit"] = GPU_NCRIT[options["backend"]]
            row = {"method": name, "target": target, "options": {**options, **tree}}
            title = f"{name}, {'GPU' if target == 'vulkan' else 'CPU'}"
            start = time.perf_counter()
            fmm = fmmgen.FMM(target=target, **options)
            compiled = time.perf_counter() - start
            row["hashes"] = hashes_of(fmm, noted)
            for n in ((10_000, 50_000) if quick else (50_000, 1_000_000) if target == "vulkan" else (50_000, 500_000)):
                random = np.random.default_rng(1)
                x = random.uniform(-1, 1, (n, 3))
                q = random.uniform(-1, 1, n) if not options.get("source_order") else random.uniform(-1, 1, (n, 3))
                seconds = 0.3 if quick else 1.5
                built = repeat(lambda: fmm.build(x, **tree), seconds / 3)
                t = fmm.build(x, **tree)
                times = repeat(lambda: t(q), seconds)
                errors = {k: float(v.whole) for k, v in t.errors(q, samples=200).items()}
                rows.append({**row, "n": n, "build_ms": 1e3 * min(built), "solve_ms": 1e3 * min(times),
                             "solve_median_ms": 1e3 * float(np.median(times)), "errors": errors})
                print(f"{title:32}{n:12,}{compiled:9.1f}{1e3 * min(built):9.1f}{1e3 * min(times):10.1f}"
                      f"{errors['potential']:12.1e}{errors['field']:10.1e}", flush=True)
                compiled = 0.0
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--quick", action="store_true", help="smaller problems and fewer repeats")
    parser.add_argument("--name", help="of the file with the results; by default that of the GPU or CPU")
    parser.add_argument("--only", action="append", help="methods with this in their name; can be repeated")
    parser.add_argument("--target", choices=("cpu", "vulkan"), help="only this one")
    parser.add_argument("--precision-only", action="store_true", help="only the direct sums in each precision")
    options = parser.parse_args()

    noted = keep_hashes()
    result = {"format": 1, "quick": options.quick, "machine": machine()}
    m = result["machine"]
    print(f"{m['cpu']}, {m['cores'] or '?'} cores, {m['threads']} threads, {m['memory_gb']} GB, {m['system']}\n"
          f"{m['compiler']}\nVulkan: {m['vulkan']}")
    if m["load_at_start"] > 0.1 * m["logical_cores"]:
        print(f"Other programs are busy here (load {m['load_at_start']}), which will slow this down.")
    available = [t for t in ("cpu", "vulkan") if fmmgen.available_targets()[t] and options.target in (None, t)]
    if "vulkan" in available:
        result["direct_sums"] = direct_sums(options.quick)
    if not options.precision_only:
        result["solves"] = solves(options.quick, options.only, available, noted)

    gpu = result.get("direct_sums", {}).get("gpu", {}).get("gpu")
    name = options.name or "-".join(re.findall("[a-z0-9.]+", (gpu or m["cpu"]).lower().split("(")[0]))
    file = HERE / "results" / f"{name}{'-quick' if options.quick else ''}.json"
    file.parent.mkdir(exist_ok=True)
    file.write_text(json.dumps(result, indent=1) + "\n")
    print(f"\nWritten to {file}")


if __name__ == "__main__":
    main()
