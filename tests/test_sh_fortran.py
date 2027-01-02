"""The Fortran output of the spherical backend against its C++ output."""
import os
import re
import shutil
import subprocess

import pytest

from fmmgen import generate
from fmmgen.kernel import power_law, softened_power
from fmmgen.sh import rot_size
from fmmgen.sh_math import planar_size
from fmmgen.utils import output_size, source_size

gfortran = shutil.which("gfortran")
if gfortran is None and os.environ.get("FMMGEN_REQUIRE_FORTRAN"):
    pytest.fail("FMMGEN_REQUIRE_FORTRAN is set but gfortran was not found", pytrace=False)
pytestmark = pytest.mark.skipif(gfortran is None or shutil.which("g++") is None, reason="needs gfortran and g++")


def _driver(fortran, p, source, out, size, suffix, rotation):
    """The same calls in both languages, printing every array."""
    z = 0.0 if suffix else 1.0
    calls = [("S2M", (0.3, -0.2, 0.1), "S", "M"), ("M2M", (-0.5, 0.4, 0.2), "M", "Ms"),
             ("M2L", (2.0, -1.5, 3.0), "Ms", "L"), ("L2L", (0.4, 0.1, -0.3), "L", "Ls"),
             ("L2P", (0.2, -0.1, 0.3), "Ls", "F"), ("M2P", (2.1, 1.7, -1.9), "Ms", "G")]
    text = ["call " * fortran + f"{f}{suffix}({x}, {y}, {w * z}, {a}, {b}, {p})" for f, (x, y, w), a, b in calls]
    if rotation:
        text += ["call " * fortran + f"M2Lrot(2.0, -1.5, 3.0, Ms, V, {p})",
                 "call " * fortran + f"M2Lrot(0.0, 0.0, -3.0, Ms, V, {p})"]
        text += [f"call M2Lrot_setup(1.0, 2.0, 3.0, Dt, {p})", f"call M2Lrot_apply(Dt, Ms, V, {p})"] if fortran else [
            f"M2Lrot_setup_{p}(1.0, 2.0, 3.0, Dt)", f"M2Lrot_apply_{p}(Dt, Ms, V)"]
    text += ["call " * fortran + f"P2P{suffix}(1.1, 0.7, {-0.9 * z}, S, H)",
             "call " * fortran + f"P2P_batch{suffix}(0.1, 0.2, {0.3 * z}, sx, sy, sz, W, {int(fortran)}, 3, H)"]
    arrays = {"S": source, "M": size, "Ms": size, "L": size, "Ls": size, "V": size, "F": out, "G": out, "H": out}
    points = [[1.1, -0.7, 0.4], [0.6, 0.9, -1.2], [z * v for v in (0.8, -0.5, 1.3)]]
    if fortran:
        text = [re.sub(r"(\d\.\d+)", r"\1d0", line) for line in text]
        return "\n".join(["program d", "use s_f90", "implicit none", "integer :: i",
                          *(f"real(wp) :: {a}({n})" for a, n in arrays.items()),
                          f"real(wp) :: Dt({rot_size(p)}), W({3 * source}), sx(3), sy(3), sz(3)",
                          *(f"{a} = 0" for a in arrays), f"S = (/ (0.7d0 - 0.3d0*i, i = 1, {source}) /)",
                          f"W = (/ (1.0d0 - 0.2d0*i, i = 1, {3 * source}) /)",
                          *(f"{a} = (/ {', '.join(f'{v}d0' for v in vs)} /)"
                            for a, vs in zip(("sx", "sy", "sz"), points)),
                          *text, *(f"print '(es24.16)', {a}" for a in arrays), "end program"]) + "\n"
    return "\n".join(["#include <cstdio>", '#include "s_cpp.h"', "int main() {",
                      *(f"double {a}[{n}] = {{0}};" for a, n in arrays.items()),
                      f"double Dt[{rot_size(p)}], W[{3 * source}];",
                      f"for (int i = 0; i < {source}; i++) S[i] = 0.7 - 0.3*(i + 1);",
                      f"for (int i = 0; i < {3 * source}; i++) W[i] = 1.0 - 0.2*(i + 1);",
                      *(f"double {a}[3] = {{{', '.join(map(str, vs))}}};" for a, vs in zip(("sx", "sy", "sz"), points)),
                      *(line + ";" for line in text),
                      *(f'for (double v : {a}) std::printf("%24.16e\\n", v);' for a in arrays), "}"]) + "\n"


@pytest.mark.parametrize("source_order, field, planar, options", [
    (0, True, False, {}), (0, False, False, {"trunc": "total"}), (1, True, False, {"m2l": "rotation"}),
    (0, True, True, {}), (1, True, True, {}), (1, True, "in-plane", {}), (0, True, True, {"gradient": True}),
    (1, True, "in-plane", {"gradient": True}), (0, True, True, {"far_kernel": power_law(1)}),
    (1, True, False, {"far_kernel": power_law(1), "gradient": True}),
    (2, True, False, {}), ((0, 1, 2), True, False, {}), ((0, 1), True, "in-plane", {"gradient": True})])
def test_agrees_with_cpp(tmp_path, source_order, field, planar, options):
    for language, ext in (("fortran", "f90"), ("c++", "cpp")):
        kernel = softened_power(0.3) if "far_kernel" in options else power_law(1)
        man = generate(kernel, 5, f"s_{ext}", backend="spherical", orders=[3, 5], source_order=source_order,
                       field=field, planar=planar, language=language, src_dir=str(tmp_path),
                       include_dir=str(tmp_path), **options)
    assert man.layouts[5]["multipole"] == 36
    source, out = source_size(source_order, planar), output_size(3, True, field, options.get("gradient", False))
    for suffix in ["", "xy"][:1 + bool(planar)]:
        size = planar_size(5) if suffix and (source_order == 0 or planar == "in-plane") else 36
        for ext in ("f90", "cpp"):
            (tmp_path / f"d{suffix}.{ext}").write_text(_driver(
                ext == "f90", 5, source, out, size, suffix, not suffix))
        subprocess.run([gfortran, "-std=f2008", "-O1", "s_f90.f90", f"d{suffix}.f90", "-o", "df"], cwd=tmp_path,
                       check=True)
        subprocess.run(["g++", "-O1", "-I.", "s_cpp.cpp", f"d{suffix}.cpp", "-o", "dc"], cwd=tmp_path, check=True)
        f90, cpp = (list(map(float, subprocess.run([f"./{e}"], cwd=tmp_path, capture_output=True, text=True,
                                                   check=True).stdout.split())) for e in ("df", "dc"))
        assert len(f90) == len(cpp) > 100 and sum(v != 0 for v in cpp) > 50
        assert f90 == pytest.approx(cpp, rel=1e-10, abs=1e-12)
