"""GCC 15.1 and 15.2 miscompile vectorised FMA code on x86, which the generated headers have to avoid."""
import os
import shutil
import subprocess

import pytest

import fmmgen
from fmmgen.kernel import power_law
from fmmgen.runtime import _find_compiler

VERSIONS = [((15, 2), True), ((15, 1), True), ((15, 3), False), ((14, 3), False), ((16, 1), False)]


@pytest.mark.parametrize("backend, language", [
    ("cartesian", "c"), ("cartesian", "c++"), ("spherical", "c++"), ("kernel-independent", "c++"),
    ("interpolation", "c++")])
def test_headers(tmp_path, backend, language):
    fmmgen.generate(power_law(1), 4, "ops", orders=[4], backend=backend, language=language, gradient=True,
                    src_dir=str(tmp_path), include_dir=str(tmp_path))
    header, = tmp_path.glob("*.h")
    # Without the system's headers, which are not for this pretended processor.
    text = "\n".join(line for line in header.read_text().splitlines() if not line.startswith("#include"))
    (tmp_path / "alone.h").write_text(text)
    for (major, minor), affected in VERSIONS:
        for fma in (True, False):
            r = subprocess.run(
                ["g++", "-E", "-x", "c++", "-U__clang__", "-U__GNUC__", "-U__GNUC_MINOR__", "-U__FMA__", "-U__x86_64__",
                 f"-D__GNUC__={major}", f"-D__GNUC_MINOR__={minor}", "-D__x86_64__", *["-D__FMA__"] * fma, "alone.h"],
                cwd=tmp_path, capture_output=True, text=True)
            assert r.returncode == 0, r.stderr
            assert ("PR124802" in r.stderr) == ("fp-contract=off" in r.stdout) == (affected and fma)


def test_warning(tmp_path, monkeypatch):
    """The runtime hides what the compiler prints, but not this."""
    compiler = _find_compiler()
    script = tmp_path / "g++"
    script.write_text(f'#!/bin/sh\necho "warning: PR124802" >&2\nexec {shutil.which(compiler.path)} "$@"\n')
    script.chmod(0o755)
    monkeypatch.setenv("CXX", str(script))
    monkeypatch.setenv("FMMGEN_CACHE_DIR", str(tmp_path / "cache"))
    os.mkdir(tmp_path / "cache", 0o700)
    _find_compiler.cache_clear()
    try:
        with pytest.warns(UserWarning, match="turned FMA off.*CXX"):
            fmmgen.FMM(order=3).build([[0.0, 0, 0], [1, 0, 0]])([1.0, 1.0])
    finally:
        _find_compiler.cache_clear()
