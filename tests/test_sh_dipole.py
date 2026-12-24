"""Dipole sources and potential-only output in the spherical-harmonic backend."""
import ctypes
import re

import numpy as np
import pytest

from fmmgen import generate
from fmmgen import sh_math as sm
from fmmgen.kernel import power_law
from fmmgen.sh import generate_sh_code
from sh_util import SHLib, cluster, rel_err

VARIANTS = [dict(), dict(m2l="rotation"), dict(trunc="total"), dict(unroll=True), dict(unroll=True, trunc="total")]


def direct(targets, sources, mu):
    """phi = -mu.r/r^3 and F = -grad phi, r = target - source: the Cartesian dipole convention."""
    d = targets[:, None, :] - sources[None]
    r = np.linalg.norm(d, axis=2)[..., None]
    dot = np.sum(mu[None] * d, axis=2)[..., None]
    return -np.sum(dot / r**3, axis=(1, 2)), np.sum(mu[None] / r**3 - 3 * dot * d / r**5, axis=1)


def problem(rng, n=15):
    mu = rng.standard_normal((n, 3))
    return cluster(rng, np.zeros(3), n, 0.5), mu, cluster(rng, np.array([3.0, 1.0, -2.0]), 6, 0.5)


def chain(lib, p, src, mu, tgt, nout):
    """S2M, M2M, M2L, L2L, L2P with offset child cells; also M2P. Returns (L2P output, M2P output)."""
    N, off, ct = (p + 1) ** 2, np.array([0.1, -0.2, 0.15]), np.array([3.0, 1.0, -2.0])
    Mc, M, L, Lc = (np.zeros(N) for _ in range(4))
    for s, m in zip(src, mu):
        lib.call(f"S2M_{p}", off - s, m, Mc)
    lib.call(f"M2M_{p}", -off, Mc, M)
    lib.call(f"M2L_{p}", ct, M, L)
    lib.call(f"L2L_{p}", off, L, Lc)
    F, G = np.zeros((len(tgt), nout)), np.zeros((len(tgt), nout))
    for i, t in enumerate(tgt):
        lib.call(f"L2P_{p}", t - ct - off, Lc, F[i])
        lib.call(f"M2P_{p}", t, M, G[i])
    return F, G


def test_reference_s2m_is_the_gradient_of_the_charge_s2m():
    x, h = np.array([0.3, -0.7, 0.4]), 1e-5
    for i in range(3):
        e, mu = np.eye(3)[i], np.eye(3)[i]
        M, up, dn = (np.zeros(49) for _ in range(3))
        sm.S2M(6, *x, mu, M)
        sm.S2M(6, *(x + h * e), [1.0], up)
        sm.S2M(6, *(x - h * e), [1.0], dn)
        assert np.abs(M - (up - dn) / (2 * h)).max() < 1e-9


@pytest.mark.parametrize("opts", VARIANTS, ids=str)
def test_compiled_s2m_matches_the_reference(tmp_path, opts):
    lib = SHLib(tmp_path, 8, source_order=1, **opts)
    rng = np.random.default_rng(1)
    for p in range(1, 8):
        x, mu = rng.standard_normal(3), rng.standard_normal(3)
        M, ref = np.zeros((p + 1) ** 2), np.zeros((p + 1) ** 2)
        lib.call(f"S2M_{p}", x, mu, M)
        sm.S2M(p, *x, mu, ref)
        assert np.abs(M - ref).max() < 1e-14 * max(1.0, np.abs(ref).max())


@pytest.mark.parametrize("field", [True, False])
@pytest.mark.parametrize("opts", VARIANTS, ids=str)
def test_dipole_chain_converges_to_the_direct_sum(tmp_path, opts, field):
    lib = SHLib(tmp_path, 11, source_order=1, field=field, **opts)
    src, mu, tgt = problem(np.random.default_rng(2))
    phi, F = direct(tgt, src, mu)
    errors = []
    for p in (3, 6, 10):
        out = chain(lib, p, src, mu, tgt, 4 if field else 1)
        errors.append(max(rel_err(o[:, 0], phi) for o in out))
        if field:
            assert all(rel_err(o[:, 1:], F) < 60 * errors[-1] for o in out)
    assert errors[0] > 10 * errors[1] > 100 * errors[2] and errors[2] < 1e-5


@pytest.mark.parametrize("field", [True, False])
@pytest.mark.parametrize("source_order", [0, 1])
def test_p2p_and_batch_match_the_cartesian_operators(tmp_path, source_order, field):
    """Same values, argument layout and header constants, so a driver can switch backend."""
    import subprocess

    lib = SHLib(tmp_path, 3, source_order=source_order, field=field)
    generate(power_law(1), 2, "cart", source_order=source_order, field=field, orders=[2], src_dir=str(tmp_path),
             include_dir=str(tmp_path))
    so = str(tmp_path / "cart.so")
    subprocess.run(["gcc", "-O1", "-shared", "-fPIC", "-o", so, str(tmp_path / "cart.c"), "-lm"], check=True)
    cart, dp = ctypes.CDLL(so), ctypes.POINTER(ctypes.c_double)
    rng, nout, size = np.random.default_rng(3), 4 if field else 1, 3 if source_order else 1
    src, S, t = rng.standard_normal((9, 3)), rng.standard_normal((9, size)), np.array([4.0, 5.0, -3.0])
    results = []
    for L in (lib.lib, cart):
        one, batch, xyz = np.zeros(nout), np.zeros(nout), np.ascontiguousarray(src.T)
        L.P2P.argtypes = [ctypes.c_double] * 3 + [dp] * 2
        L.P2P_batch.argtypes = [ctypes.c_double] * 3 + [dp] * 4 + [ctypes.c_size_t] * 2 + [dp]
        for s, q in zip(src, S):
            L.P2P(*(t - s), np.ascontiguousarray(q).ctypes.data_as(dp), one.ctypes.data_as(dp))
        L.P2P_batch(*t, *(c.ctypes.data_as(dp) for c in xyz), S.ctypes.data_as(dp), 0, 9, batch.ctypes.data_as(dp))
        results += [one, batch]
    for r in results[:3]:
        assert np.abs(r - results[3]).max() < 1e-13 * np.abs(results[3]).max()
    for macro in ("SOURCEORDER", "SOURCESIZE", "OUTPUTSIZE"):
        values = {re.search(rf"FMMGEN_{macro} (\d+)", (tmp_path / f).read_text()).group(1) for f in ("sh.h", "cart.h")}
        assert len(values) == 1, macro


@pytest.mark.parametrize("unroll", [False, True])
def test_potential_only_equals_the_potential_of_the_full_output(tmp_path, unroll):
    rng, p = np.random.default_rng(4), 5
    full = SHLib(tmp_path, 6, name="a", unroll=unroll)
    pot = SHLib(tmp_path, 6, name="b", unroll=unroll, field=False)
    c, x = rng.standard_normal((p + 1) ** 2), rng.standard_normal(3)
    for op in ("L2P", "M2P"):
        F, G = np.zeros(4), np.zeros(1)
        full.call(f"{op}_{p}", x, c, F)
        pot.call(f"{op}_{p}", x, c, G)
        assert abs(F[0] - G[0]) < 1e-13 * max(1.0, abs(F[0]))


def test_backend_manifest_and_refusals(tmp_path):
    kw = dict(backend="spherical", orders=[3], src_dir=str(tmp_path), include_dir=str(tmp_path))
    with pytest.raises(ValueError, match="planar"):
        generate(power_law(1), 3, "s", source_order=1, planar=True, **kw)
    with pytest.raises(ValueError, match="source_order"):
        generate_sh_code(4, "s", source_order=2, include_dir=str(tmp_path))
    assert not list(tmp_path.glob("s.*"))
    man = generate(power_law(1), 3, "s", source_order=1, field=False, **kw)
    assert man.source_order == 1
    assert man.layouts[3] == {"multipole": 16, "local": 16, "source": 3, "output": 1}
