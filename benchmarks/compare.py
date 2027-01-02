"""Compare what run.py measured on several machines, after checking that they ran the same code.

    uv run benchmarks/compare.py benchmarks/results/a.json benchmarks/results/b.json ...

Times are followed by how many times faster than the first machine that is.
"""
import json
import sys
from pathlib import Path


def differences(first, other):
    """What the two did not have in common, as a list of sentences."""
    out = []
    a, b = first["machine"]["code"], other["machine"]["code"]
    out += [f"{key}: {a[key]} and {b[key]}" for key in ("fmmgen", "sympy", "numpy") if a[key] != b[key]]
    if first["quick"] != other["quick"]:
        out.append("one of them ran with --quick")
    sums = [r.get("direct_sums", {}).get("rows", {}) for r in (first, other)]
    out += [f"shader of the direct sums, {k}" for k in sums[0]
            if k in sums[1] and sums[0][k]["shader"] != sums[1][k]["shader"]]
    a, b = ({(s["method"], s["target"]): s for s in r.get("solves", [])} for r in (first, other))
    for key in a:
        if key not in b:
            continue
        title = f"{key[0]} ({key[1]})"
        if a[key]["options"] != b[key]["options"]:
            out.append(f"{title}: settings")
        h, k = a[key]["hashes"], b[key]["hashes"]
        if not h or not k:
            out.append(f"{title}: its hashes are missing")
        else:
            changed = [f for f in sorted({*h, *k}) if h.get(f) != k.get(f)]
            if changed:
                out.append(f"{title}: {', '.join(changed[:4])}{' ...' if len(changed) > 4 else ''}")
    return out


def table(title, unit, names, rows, faster_is_more):
    """rows: {label: [value or None for each machine]}"""
    width = max(14, *(len(n) + 2 for n in names))
    print(f"\n{title:46}" + "".join(f"{n:>{width}}{'':9}" for n in names) + f"\n{unit}")
    for label, values in rows.items():
        line = f"{label:46}"
        for v in values:
            if v is None:
                line += f"{'-':>{width}}{'':9}"
                continue
            first = values[0]
            ratio = "" if first is None or v is first else f"({v / first if faster_is_more else first / v:.2f}x)"
            line += f"{v:{width}.4g}{ratio:>9}"
        print(line)


def main(files):
    if len(files) < 2:
        sys.exit(__doc__)
    results, names = [json.loads(Path(f).read_text()) for f in files], [Path(f).stem for f in files]
    for name, r in zip(names, results):
        m, gpu = r["machine"], r.get("direct_sums", {}).get("gpu", {})
        busy = f"\n  other programs were busy: load {m['load_at_start']}" * (
            m["load_at_start"] > 0.1 * m["logical_cores"])
        print(f"{name}: {m['cpu']}, {m['cores'] or '?'} cores, {m['threads']} threads, {m['memory_gb']} GB; "
              f"{m['system']}; {m['compiler']}; {gpu.get('gpu', 'no GPU')}, driver {gpu.get('driver', '-')}{busy}")
    same = True
    for name, r in zip(names[1:], results[1:]):
        found = differences(results[0], r)
        same = same and not found
        print(f"\n{names[0]} and {name}: " + ("the same generated code, shaders and settings" if not found else
              "NOT THE SAME CODE\n  " + "\n  ".join(found)))

    sums = [r.get("direct_sums", {}).get("rows", {}) for r in results]
    labels = list(dict.fromkeys(k for s in sums for k in s))
    # A guard that the driver ignores leaves the errors of single precision: its speed says nothing then.
    def right(name, row):
        return row.get("field_error", 1) < (1e-3 if name == "single" else 1e-9)

    wrong = [f"{k} on {name}" for k in labels for name, s in zip(names, sums)
             if "field_error" in s.get(k, {}) and not right(k, s[k])]
    table("Direct sums on the GPU", "10^9 pairs per second", names, {
        k: [s[k]["gigapairs_per_second"] if right(k, s.get(k, {})) else None for s in sums] for k in labels}, True)
    if wrong:
        print("Left out, as their errors are too large for doubles: " + "; ".join(wrong))

    solves = [{(s["method"], s["target"], s["n"]): s for s in r.get("solves", [])} for r in results]
    labels = list(dict.fromkeys(k for s in solves for k in s))
    for key, title in (("solve_ms", "Solves"), ("build_ms", "Building the tree")):
        table(title, "ms", names, {f"{'GPU' if k[1] == 'vulkan' else 'CPU'} {k[0]}, {k[2]:,}":
                                   [s[k][key] if k in s else None for s in solves] for k in labels}, False)
    return 0 if same else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
