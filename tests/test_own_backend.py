"""A method that is not part of fmmgen, run by `FMM` next to the built-in ones."""
import os

import numpy as np
import pytest

import fmmgen
from fmmgen import Backend, register_backend
from fmmgen.backend import Layout, Manifest, _is_laplace
from fmmgen.kernel import power_law, yukawa

pytestmark = pytest.mark.skipif(not fmmgen.available_targets()["cpu"], reason="no C++ compiler")

HEADER = """
#pragma once
#include <cstddef>
#define FMMGEN_MINORDER {order}
#define FMMGEN_MAXORDER {order} + 1
#define FMMGEN_SOURCEORDER 0
#define FMMGEN_SOURCESIZE 1
#define FMMGEN_OUTPUTSIZE 4
#define FMMGEN_OWN_SIZES
static const size_t FMMGEN_MULTIPOLESIZE[] = {{{multipole}}}, FMMGEN_LOCALSIZE[] = {{{local}}};
void S2M(double x, double y, double z, double *S, double *M, int);
void M2M(double x, double y, double z, double *M, double *Ms, int);
void M2L(double x, double y, double z, double *M, double *L, int);
void L2L(double x, double y, double z, double *L, double *Ls, int);
void L2P(double x, double y, double z, double *L, double *F, int);
void M2P(double x, double y, double z, double *M, double *F, int);
void P2P_batch(double tx, double ty, double tz, const double *sx, const double *sy, const double *sz,
               const double *S, size_t begin, size_t end, double *F);
"""

CODE = """
#include "{name}.h"
#include <cmath>

// (x, y, z) is where the output is from where the input is: the child from its parent, or the target from the cell.
static void charge(double x, double y, double z, double q, double *F) {{
  const double r2 = x*x + y*y + z*z, value = q / std::sqrt(r2), slope = value / r2;
  F[0] += value; F[1] += slope*x; F[2] += slope*y; F[3] += slope*z;
}}
// A cell is its total charge; what arrives is a potential, and a field that is the same everywhere in the cell.
void S2M(double, double, double, double *S, double *M, int) {{ M[0] += S[0]; }}
void M2M(double, double, double, double *M, double *Ms, int) {{ Ms[0] += M[0]; }}
void M2L(double x, double y, double z, double *M, double *L, int) {{ charge(x, y, z, M[0], L); }}
void L2L(double x, double y, double z, double *L, double *Ls, int) {{
  Ls[0] += L[0] - (x*L[1] + y*L[2] + z*L[3]);
  for (int i = 1; i < 4; i++) Ls[i] += L[i];
}}
void L2P(double x, double y, double z, double *L, double *F, int order) {{ L2L(x, y, z, L, F, order); }}
void M2P(double x, double y, double z, double *M, double *F, int) {{ charge(x, y, z, M[0], F); }}
void P2P_batch(double tx, double ty, double tz, const double *sx, const double *sy, const double *sz,
               const double *S, size_t begin, size_t end, double *F) {{
  for (size_t i = begin; i < end; i++) charge(tx - sx[i], ty - sy[i], tz - sz[i], S[i], F);
}}
"""


class TotalCharge(Backend):
    """The simplest FMM: far away, a cell is its total charge at its centre."""

    name = "total-charge"
    loops = True

    def supports(self, problem, order=None, target=None):
        if not _is_laplace(problem.kernel) or problem.source_order:
            return False, "charges with 1/r only"
        return target != "vulkan", "no shaders"

    def outputs(self, potential, field, gradient):
        return True, True, False

    def layout(self, problem, p, variant="full"):
        return Layout(multipole=1, local=4, source=1, output=4)

    def generate(self, problem, order, name, orders=None, language="c++", src_dir=".", include_dir=".", **options):
        sizes = [self.layout(problem, p) for p in range(order + 1)]
        text = dict(name=name, order=order, multipole=", ".join(str(s.multipole) for s in sizes),
                    local=", ".join(str(s.local) for s in sizes))
        for folder, ext, code in ((include_dir, "h", HEADER), (src_dir, "cpp", CODE)):
            with open(os.path.join(folder, f"{name}.{ext}"), "w") as fh:
                fh.write(code.format(**text))
        return Manifest(self.name, problem.kernel.name, language, orders, 0, 1, ["operator"],
                        [f"{name}.h", f"{name}.cpp"], [], {order: sizes[-1].__dict__})


@pytest.fixture
def total_charge():
    register_backend(TotalCharge())
    yield
    fmmgen.backend._REGISTRY.pop("total-charge")


def test_it_runs_like_the_others(total_charge):
    rng = np.random.default_rng(0)
    x, q = rng.uniform(-1, 1, (3000, 3)), rng.uniform(0, 1, 3000)
    error = {}
    for backend in ("total-charge", "cartesian"):
        tree = fmmgen.FMM(order=2, backend=backend).build(x, theta=0.3, ncrit=32)
        (phi, field), (exact_phi, exact_field) = tree(q), tree(q, method="direct")
        error[backend] = np.linalg.norm(phi - exact_phi) / np.linalg.norm(exact_phi)
        assert np.linalg.norm(field - exact_field) < 0.05 * np.linalg.norm(exact_field)
    assert error["cartesian"] < error["total-charge"] < 1e-2
    # only one of the two outputs, and targets of its own
    fmm = fmmgen.FMM(order=2, backend="total-charge", potential=False)
    assert fmm(x, q, targets=x[:5]).shape == (5, 3)


def test_it_says_what_it_cannot_do(total_charge):
    with pytest.raises(ValueError, match="total-charge.*charges with 1/r only"):
        fmmgen.FMM(order=2, kernel=yukawa(1.0), backend="total-charge")
    assert fmmgen.recommend(fmmgen.Problem(power_law(1)), [2])[2]
    with pytest.raises(ValueError, match="backend must be one of .*total-charge"):
        fmmgen.FMM(order=2, backend="another")
