"""split=True in every C and C++ generator, through `generate`: same functions, one file per operator, all of
them listed in the manifest, compiled separately and linked."""
import ctypes
import re
import subprocess

import numpy as np
import pytest

from fmmgen import generate
from fmmgen.kernel import power_law, yukawa

CASES = {
    "laplace": dict(kernel=power_law(1), compress=True, planar=True),
    "generic": dict(kernel=yukawa(1.0), planar=True),
    "generic-some-operators": dict(kernel=yukawa(1.0), operators=("S2M", "M2L", "P2P")),
    "spherical": dict(kernel=power_law(1), backend="spherical", unroll=True, planar=True),
    "spherical-dipoles": dict(kernel=power_law(1), backend="spherical", unroll=True, source_order=1, field=False),
}


def emit(path, **kw):
    path.mkdir(exist_ok=True)
    return generate(kw.pop("kernel"), 3, "ops", orders=[2, 3], src_dir=str(path), include_dir=str(path), **kw)


def functions(text):
    """{name: definition} of the exported functions."""
    parts = re.split(r"\n(?=void |static |#define |/\*)", "\n" + text)
    return {re.match(r"void (\w+)", p).group(1): p.strip() for p in parts if p.startswith("void ")}


@pytest.mark.parametrize("language", ["c", "c++"])
@pytest.mark.parametrize("prefix", ["", "pre_"])
@pytest.mark.parametrize("case", CASES)
def test_split_writes_the_same_functions(tmp_path, case, prefix, language):
    kw = dict(CASES[case], language=language, prefix=prefix)
    ext = "c" if language == "c" else "cpp"
    whole, split = emit(tmp_path / "whole", **kw), emit(tmp_path / "split", split=True, **kw)
    assert (tmp_path / "whole" / "ops.h").read_text() == (tmp_path / "split" / "ops.h").read_text()
    assert len(split.files) == len(set(split.files)) > len(whole.files) == 2
    assert set(split.files) == {p.name for p in (tmp_path / "split").iterdir()} - {"ops.json"}
    found = {}
    for name in split.files[1:]:
        got = functions((tmp_path / "split" / name).read_text())
        assert not set(got) & set(found)
        if name != f"ops.{ext}":
            assert list(got) == [name[len("ops_"):-len(ext) - 1]]
        found.update(got)
    assert f"{prefix}M2L" in functions((tmp_path / "split" / f"ops.{ext}").read_text())  # dispatch wrapper
    assert found == functions((tmp_path / "whole" / f"ops.{ext}").read_text())
    # splitting again without split leaves no operator defined twice
    assert emit(tmp_path / "split", **kw).files == whole.files
    assert {p.name for p in (tmp_path / "split").iterdir()} == {"ops.h", f"ops.{ext}", "ops.json"}


@pytest.mark.parametrize("case", CASES)
def test_split_files_compile_alone_and_link(tmp_path, case):
    results = []
    for split in (False, True):
        path = tmp_path / str(split)
        man = emit(path, split=split, **CASES[case])
        objects = []
        for source in man.files[1:]:
            objects.append(str(path / source) + ".o")
            subprocess.run(["gcc", "-O1", "-fPIC", "-c", str(path / source), "-o", objects[-1]], check=True)
        so = str(path / "ops.so")
        subprocess.run(["gcc", "-shared", "-o", so] + objects + ["-lm"], check=True)
        M, L = np.linspace(-1, 1, 80), np.zeros(80)
        dp = ctypes.POINTER(ctypes.c_double)
        f = ctypes.CDLL(so).M2L
        f.argtypes = [ctypes.c_double] * 3 + [dp, dp, ctypes.c_int]
        f(3.0, 1.0, -2.0, M.ctypes.data_as(dp), L.ctypes.data_as(dp), 3)
        assert np.abs(L).max() > 0
        results.append(L)
    assert np.array_equal(*results)


def test_mixed_build_splits_what_it_can_and_keeps_the_other_parts(tmp_path, caplog):
    kw = dict(kernel=power_law(1), backend={2: "cartesian", "default": "spherical"}, split=True)
    with caplog.at_level("WARNING"):
        man = emit(tmp_path / "out", **kw)
    assert "split is ignored" in caplog.text  # the spherical loop code stays in one file
    assert {p.name for p in (tmp_path / "out").iterdir()} - {"ops.json"} == set(man.files)
    assert "ops_cartesian_cartesian_M2L_2.c" in man.files and "ops_spherical.c" in man.files


def test_split_is_refused_for_fortran(tmp_path):
    with pytest.raises(NotImplementedError, match="split"):
        emit(tmp_path, kernel=yukawa(1.0), language="fortran", split=True)
