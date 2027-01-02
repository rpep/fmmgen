"""How accurate a solve is, against direct sums at a sample of the points, and what that costs."""
import itertools
import time
from dataclasses import dataclass, field

import numpy as np

_BUILD = ("theta", "ncrit", "targets", "tree")
_EXACT = ("kernel", "source_order", "domain", "potential", "field", "gradient", "targets")   # change the result


@dataclass(frozen=True)
class Errors:
    """Of the potential, of the field as a vector, or of its gradient as a matrix.

    whole: root mean square of the error, relative to that of the exact values.
    mean, median, p99, max: of the error at each point relative to the exact value there. p99 is what 99% of the points
        are below. These are large where the exact value happens to be close to 0.
    worst: the largest error at any point, relative to the root mean square of the exact values.
    points: how many points this is from. With a sample of them, `max` and `worst` can miss the worst ones.
    """
    whole: float
    mean: float
    median: float
    p99: float
    max: float
    worst: float
    points: int

    @classmethod
    def between(cls, got, exact):
        got, exact = (v.reshape(len(v), -1) for v in (got, exact))
        error, size = np.linalg.norm(got - exact, axis=1), np.linalg.norm(exact, axis=1)
        rms = np.sqrt(np.mean(size**2))
        if not rms > 0:
            raise ValueError("the exact values are all 0, so there is no relative error")
        some = size > 0
        each = error[some] / size[some]
        return cls(float(np.sqrt(np.mean(error**2)) / rms), float(each.mean()), float(np.median(each)),
                   float(np.quantile(each, 0.99)), float(each.max()), float(error.max() / rms), len(got))


def errors_of(fmm, got, exact):
    """{"potential": Errors, "field": Errors, "gradient": Errors}, of those that `fmm` gives."""
    names = [name for name in ("potential", "field", "gradient") if getattr(fmm, name)]
    if len(names) == 1:
        got, exact = (got,), (exact,)
    return {name: Errors.between(g, e) for name, g, e in zip(names, got, exact)}


def pick(n, samples, seed):
    if samples is None or samples >= n:
        return np.arange(n)
    if samples < 1:
        raise ValueError("samples must be at least 1, or None for every point")
    return np.sort(np.random.default_rng(seed).choice(n, samples, replace=False))


def at(result, chosen):
    return tuple(v[chosen] for v in result) if isinstance(result, tuple) else result[chosen]


@dataclass(frozen=True)
class Result:
    """One combination of settings. build, solve: seconds. problem: why it could not be run, if it could not."""
    settings: dict
    build: float = None
    solve: float = None
    errors: dict = field(default_factory=dict)
    problem: str = None


class Comparison(list):
    """A list of `Result`, which prints as a table."""

    def __str__(self):
        names = list(self[0].settings) if self else []
        kinds = next((list(r.errors) for r in self if r.errors), [])
        columns = [(k, e) for k in kinds for e in ("whole", "mean", "p99", "max")]
        rows = [[*names, "build", "solve", *(f"{k} {e}" for k, e in columns)]]
        for r in self:
            row = [str(getattr(v, "name", v)) for v in r.settings.values()]
            if r.problem:
                rows.append([*row, r.problem])
                continue
            rows.append([*row, f"{1e3 * r.build:.1f} ms", f"{1e3 * r.solve:.1f} ms",
                         *(f"{getattr(r.errors[k], e):.1e}" for k, e in columns)])
        widths = [max(len(row[i]) for row in rows if len(row) == len(rows[0])) for i in range(len(rows[0]))]
        for row in rows:
            for i in range(len(names)):
                widths[i] = max(widths[i], len(row[i]))
        return "\n".join("  ".join(v.ljust(w) if i < len(names) else v.rjust(w) if len(row) == len(rows[0]) else v
                                   for i, (v, w) in enumerate(zip(row, widths))).rstrip() for row in rows)


def compare(positions, sources, *, samples=1000, seed=0, repeats=3, **settings):
    """Solve with every combination of some settings, and measure the errors and the time of each.

        print(fmmgen.compare(x, q, order=[4, 6, 8], theta=[0.5, 0.4, 0.3]))

    positions, sources: as for calling an `FMM`.
    settings: any options of `FMM` and `FMM.build`. For each that is a list its values are tried in turn, with every
        value of the others.
    samples: at how many points, picked at random, to compare with direct sums. None for all of them, which takes a time
        that grows as the square of their number.
    repeats: solves to time, of which it gives the median.
    Returns a list of `Result`. A combination that does not exist, such as `theta` with the interpolation backend, says
    so in `problem`. Operators are compiled for each order, which takes some seconds the first time.
    """
    from .runtime import FMM
    if repeats < 1:
        raise ValueError("repeats must be at least 1")
    varied = [name for name, v in settings.items() if isinstance(v, list)]
    out, exact = Comparison(), {}
    first = None
    for values in itertools.product(*(settings[name] for name in varied)):
        chosen = dict(zip(varied, values))
        every = {**settings, **chosen}
        options = {name: v for name, v in every.items() if name not in _BUILD}
        build = {name: v for name, v in every.items() if name in _BUILD}
        try:
            fmm = FMM(**options)
            tree = fmm.build(positions, **build)
            result = tree(sources)
        except (ValueError, NotImplementedError) as e:
            first = first or e
            out.append(Result(chosen, problem=str(e)))
            continue
        start = time.perf_counter()
        tree = fmm.build(positions, **build)
        tree._prepare(sources)
        built = time.perf_counter() - start
        times = []
        for _ in range(repeats):
            start = time.perf_counter()
            result = tree(sources)
            times.append(time.perf_counter() - start)
        sample = pick(tree.targets, samples, seed)
        key = tuple(id(every.get(name)) if name in ("kernel", "targets") else every.get(name) for name in _EXACT)
        if key not in exact:
            exact[key] = tree._direct(sample, sources)
        out.append(Result(chosen, built, float(np.median(times)), errors_of(fmm, at(result, sample), exact[key])))
    if first is not None and all(r.problem for r in out):
        raise first
    return out
