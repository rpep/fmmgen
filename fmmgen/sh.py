"""
C code generation for the spherical-harmonic Laplace FMM operators.

The mathematics, layouts and sign conventions are documented in
`fmmgen.sh_math` (the numpy reference). This module emits

    S2M_p  M2M_p  M2L_p  L2L_p  L2P_p  M2P_p  P2P  P2P_batch

for p = pmin..order-1, with the same argument lists as the Cartesian operators
from `fmmgen.generate_code` (expansion arrays have (p+1)^2 reals, see
`fmmgen.sh_math.sizes`; the header carries FMMGEN_MULTIPOLESIZE/LOCALSIZE).
`order` follows the generate_code convention: degrees p = pmin..order-1 are
emitted and FMMGEN_MAXORDER = order is an exclusive bound (so the example tree
driver, which loops `order < FMMGEN_MAXORDER`, runs unchanged).

In addition to M2L_p the file always provides both M2L variants:

    M2Lplain_p(x,y,z,M,L)       O(p^4) double sum
    M2Lrot_p(x,y,z,M,L)         O(p^3) rotate-shift-rotate, rotation built on the fly
    M2Lrot_setup_p(x,y,z,Dt)    build the rotation tables for one direction
    M2Lrot_apply_p(Dt,M,L)      apply them (Dt holds 1/rho then the rotation blocks;
                                its length is FMMGEN_ROTSIZE[p]); in a uniform tree
                                the same table serves every box pair with the same
                                offset, so this is the realistic per-pair cost

`source_order=1` takes dipoles instead of charges, 2 quadrupoles, and (0, 1) a charge and a dipole per source, with the
numbers of one after those of the other: only S2M, P2P and P2P_batch differ. The dipole potential is
S . grad 1/r = -S . r / r^3, r = target - source, as in the Cartesian operators. `field=False` makes L2P, M2P,
P2P and P2P_batch compute the potential alone (FMMGEN_OUTPUTSIZE 1), and `gradient=True` adds the gradient of the field
(FMMGEN_OUTPUTSIZE 10: the potential, the field, and xx, xy, xz, yy, yz, zz).

`m2l="plain"|"rotation"` selects what M2L_p calls (default plain: with the rotation built on the
fly it only wins above p of about 20, use the setup/apply pair). `trunc="box"` keeps all
(j, n) <= p in M2L, `trunc="total"` keeps j + n <= p.

unroll=False: compact loop code, runtime-p generic routines plus static const
coefficient tables (Z-shift, Ivanic-Ruedenberg u/v/w, basis scales); scales to
any order (code size grows like p^3 for the tables only).
unroll=True: straight-line code with every index and coefficient resolved at
generation time, like the Cartesian output. Code size grows like p^5 for the
plain M2L; `max_unroll` (default 10) refuses larger orders. The rotation
builder (Ivanic-Ruedenberg recurrence) stays a loop in both modes.
"""
import logging
import os

import numpy as np

from . import sh_math as sm
from .generator import in_plane_sources
from .utils import (GCC_15, batch_kinds, batch_kinds_macro, check_planar, output_size, source_degrees_macro,
                    source_orders, source_size)

logger = logging.getLogger(name="fmmgen")

DEFAULT_MAX_UNROLL = 10

_RESTRICT = """\
#if defined(__cplusplus)
#  define FMMGEN_RESTRICT __restrict
#elif defined(__STDC_VERSION__) && __STDC_VERSION__ >= 199901L
#  define FMMGEN_RESTRICT restrict
#else
#  define FMMGEN_RESTRICT
#endif
"""


def rot_size(p):
    """Doubles in one rotation table: 1 (1/rho) + sum_{n<=p} (2n+1)^2."""
    return 1 + sum((2 * n + 1) ** 2 for n in range(p + 1))


def _num(v):
    r = repr(float(v))
    return r


def _carray(ctype, name, vals, per=6):
    items = [_num(v) if ctype == "double" else str(int(v)) for v in vals]
    lines = []
    for i in range(0, len(items), per):
        lines.append("    " + ", ".join(items[i:i + per]))
    return f"static const {ctype} {name}[{len(items)}] = {{\n" + ",\n".join(lines) + "\n};\n"


# ---------------------------------------------------------------------------
# Tables (loop variant)
# ---------------------------------------------------------------------------
def _tables(P, full=True):
    out = []
    if full:
        sb, sa = sm.basis_scales(P)
        out.append(_carray("double", "SH_SB", sb))
        out.append(_carray("double", "SH_SAI", 1.0 / sa))
        Z = sm.zshift_table(P)
        # index (n*(P+1) + j)*(P+1) + m
        out.append(_carray("double", "SH_ZT", Z.reshape(-1)))
    # IR coefficients by (l, |m|, |n|)
    off = [0] * (P + 2)
    U, V, W = [], [], []
    for l in range(P + 1):
        off[l] = len(U)
        if l < 2:
            continue
        for am in range(l + 1):
            for an in range(l + 1):
                m, n = am, an
                d = 1 if m == 0 else 0
                den = (2 * l) * (2 * l - 1) if n == l else (l + n) * (l - n)
                U.append(np.sqrt((l + m) * (l - m) / den))
                V.append(0.5 * np.sqrt((1 + d) * (l + m - 1) * (l + m) / den) * (1 - 2 * d))
                W.append(-0.5 * np.sqrt((l - m - 1) * (l - m) / den) * (1 - d))
    off[P + 1] = len(U)
    out.append(_carray("int", "SH_IROFF", off[: P + 2]))
    out.append(_carray("double", "SH_IRU", U))
    out.append(_carray("double", "SH_IRV", V))
    out.append(_carray("double", "SH_IRW", W))
    roff = [0]
    for l in range(P + 1):
        roff.append(roff[-1] + (2 * l + 1) ** 2)
    out.append(_carray("int", "SH_ROTOFF", roff))
    return "\n".join(out)


_LOOP_CODE = r"""
#define SH_NS ((SH_PMAX + 1) * (SH_PMAX + 1))
#define SH_IRE(n, m) ((n) * (n) + (n) + (m))
#define SH_IIM(n, m) ((n) * (n) + (n) - (m))
#define SH_MAX(a, b) ((a) > (b) ? (a) : (b))
#define SH_MIN(a, b) ((a) < (b) ? (a) : (b))

/* Solid harmonics, flat layout. irr = 0: regular R_n^m, irr = 1: irregular I_n^m. */
static void sh_solid(int p, int irr, double x, double y, double z, double *A) {
    double r2 = x * x + y * y + z * z;
    double rinv2 = 1.0 / r2;
    A[0] = irr ? sqrt(rinv2) : 1.0;
    for (int m = 0; m <= p; m++) {
        if (m > 0) {
            double pre = A[SH_IRE(m - 1, m - 1)];
            double pim = (m > 1) ? A[SH_IIM(m - 1, m - 1)] : 0.0;
            double f = irr ? -(2 * m - 1) * rinv2 : -1.0 / (2 * m);
            A[SH_IRE(m, m)] = f * (x * pre - y * pim);
            A[SH_IIM(m, m)] = f * (x * pim + y * pre);
        }
        if (m + 1 <= p) {
            double f = irr ? (2 * m + 1) * z * rinv2 : z;
            A[SH_IRE(m + 1, m)] = f * A[SH_IRE(m, m)];
            if (m > 0) A[SH_IIM(m + 1, m)] = f * A[SH_IIM(m, m)];
        }
        for (int n = m + 2; n <= p; n++) {
            double a = (2 * n - 1) * z;
            double b = irr ? (double)((n - 1) * (n - 1) - m * m) : r2;
            double c = irr ? rinv2 : 1.0 / (double)(n * n - m * m);
            A[SH_IRE(n, m)] = (a * A[SH_IRE(n - 1, m)] - b * A[SH_IRE(n - 2, m)]) * c;
            if (m > 0) A[SH_IIM(n, m)] = (a * A[SH_IIM(n - 1, m)] - b * A[SH_IIM(n - 2, m)]) * c;
        }
    }
}

/* Expand to full complex rows k = -n..n: F[n * stride + off + k], off >= p. */
static void sh_expand(int p, int stride, int off, const double *A, double *Fr, double *Fi) {
    for (int n = 0; n <= p; n++) {
        double *fr = Fr + n * stride + off;
        double *fi = Fi + n * stride + off;
        fr[0] = A[SH_IRE(n, 0)];
        fi[0] = 0.0;
        for (int m = 1; m <= n; m++) {
            double re = A[SH_IRE(n, m)], im = A[SH_IIM(n, m)];
            double sg = (m & 1) ? -1.0 : 1.0;
            fr[m] = re;
            fi[m] = im;
            fr[-m] = sg * re;
            fi[-m] = -sg * im;
        }
    }
}

static void sh_s2m(int p, double x, double y, double z, double q, double *M) {
    double R[SH_NS];
    sh_solid(p, 0, x, y, z, R);
    for (int n = 0; n <= p; n++) {
        double s = (n & 1) ? -q : q;
        M[SH_IRE(n, 0)] += s * R[SH_IRE(n, 0)];
        for (int m = 1; m <= n; m++) {
            M[SH_IRE(n, m)] += s * R[SH_IRE(n, m)];
            M[SH_IIM(n, m)] -= s * R[SH_IIM(n, m)];
        }
    }
}

/* Dipole: S . grad of the charge S2M, with grad R_n^m written in R_{n-1}^{m-1}, R_{n-1}^m, R_{n-1}^{m+1}. */
static void sh_s2m_dipole(int p, double x, double y, double z, const double *S, double *M) {
    double R[SH_NS];
    const double hx = 0.5 * S[0], hy = 0.5 * S[1], mz = S[2];
    if (p < 1) return;
    sh_solid(p - 1, 0, x, y, z, R);
    for (int n = 1; n <= p; n++) {
        const double s = (n & 1) ? -1.0 : 1.0;
        const double *A = R + (n - 1) * n; /* A[m] = Re, A[-m] = Im of R_{n-1}^m */
        for (int m = 0; m <= n; m++) {
            double re = 0.0, im = 0.0;
            if (m < n) {
                re += mz * A[m];
                if (m > 0) im += mz * A[-m];
            }
            if (m + 1 < n) { /* (hx - i hy) R^{m+1} */
                re += hx * A[m + 1] + hy * A[-m - 1];
                im += hx * A[-m - 1] - hy * A[m + 1];
            }
            if (m > 0) { /* -(hx + i hy) R^{m-1} */
                double ar = A[m - 1], ai = (m > 1) ? A[1 - m] : 0.0;
                re -= hx * ar - hy * ai;
                im -= hx * ai + hy * ar;
            } else if (n > 1) { /* R^{-1} = -conj(R^1) */
                re += hx * A[1] + hy * A[-1];
            }
            M[SH_IRE(n, m)] += s * re;
            if (m > 0) M[SH_IIM(n, m)] -= s * im;
        }
    }
}

static void sh_m2m(int p, double x, double y, double z, const double *M, double *Ms) {
    const int S = 2 * p + 1;
    double R[SH_NS];
    double Rr[(SH_PMAX + 1) * (2 * SH_PMAX + 1)], Ri[(SH_PMAX + 1) * (2 * SH_PMAX + 1)];
    double Mr[(SH_PMAX + 1) * (2 * SH_PMAX + 1)], Mi[(SH_PMAX + 1) * (2 * SH_PMAX + 1)];
    sh_solid(p, 0, x, y, z, R);
    sh_expand(p, S, p, R, Rr, Ri);
    sh_expand(p, S, p, M, Mr, Mi);
    for (int n = 0; n <= p; n++) {
        for (int m = 0; m <= n; m++) {
            double sr = 0.0, si = 0.0;
            for (int j = 0; j <= n; j++) {
                double sg = (j & 1) ? -1.0 : 1.0;
                int lo = SH_MAX(-j, m - (n - j)), hi = SH_MIN(j, m + n - j);
                const double *rr = Rr + j * S + p, *ri = Ri + j * S + p;
                const double *mr = Mr + (n - j) * S + p + m, *mi = Mi + (n - j) * S + p + m;
                double ar = 0.0, ai = 0.0;
                for (int k = lo; k <= hi; k++) {
                    /* conj(R_j^k) * M_{n-j}^{m-k} */
                    ar += rr[k] * mr[-k] + ri[k] * mi[-k];
                    ai += rr[k] * mi[-k] - ri[k] * mr[-k];
                }
                sr += sg * ar;
                si += sg * ai;
            }
            Ms[SH_IRE(n, m)] += sr;
            if (m > 0) Ms[SH_IIM(n, m)] += si;
        }
    }
}

static void sh_l2l(int p, double x, double y, double z, const double *L, double *Ls) {
    const int S = 2 * p + 1;
    double R[SH_NS];
    double Rr[(SH_PMAX + 1) * (2 * SH_PMAX + 1)], Ri[(SH_PMAX + 1) * (2 * SH_PMAX + 1)];
    double Lr[(SH_PMAX + 1) * (2 * SH_PMAX + 1)], Li[(SH_PMAX + 1) * (2 * SH_PMAX + 1)];
    sh_solid(p, 0, x, y, z, R);
    sh_expand(p, S, p, R, Rr, Ri);
    sh_expand(p, S, p, L, Lr, Li);
    for (int n = 0; n <= p; n++) {
        for (int m = 0; m <= n; m++) {
            double sr = 0.0, si = 0.0;
            for (int j = n; j <= p; j++) {
                int lo = SH_MAX(-j, m - (j - n)), hi = SH_MIN(j, m + j - n);
                const double *lr = Lr + j * S + p, *li = Li + j * S + p;
                const double *rr = Rr + (j - n) * S + p - m, *ri = Ri + (j - n) * S + p - m;
                for (int k = lo; k <= hi; k++) {
                    /* L_j^k * R_{j-n}^{k-m} */
                    sr += lr[k] * rr[k] - li[k] * ri[k];
                    si += lr[k] * ri[k] + li[k] * rr[k];
                }
            }
            Ls[SH_IRE(n, m)] += sr;
            if (m > 0) Ls[SH_IIM(n, m)] += si;
        }
    }
}

/* O(p^4) M2L. total = 0: all j, n <= p (I needed to degree 2p); total = 1: j + n <= p. */
static void sh_m2l_plain(int p, int total, double x, double y, double z, const double *M, double *L) {
    const int D = total ? p : 2 * p;
    const int SI = 2 * D + 1, SM = 2 * p + 1;
    double I[(2 * SH_PMAX + 1) * (2 * SH_PMAX + 1)];
    double Ir[(2 * SH_PMAX + 1) * (4 * SH_PMAX + 1)], Ii[(2 * SH_PMAX + 1) * (4 * SH_PMAX + 1)];
    double Mr[(SH_PMAX + 1) * (2 * SH_PMAX + 1)], Mi[(SH_PMAX + 1) * (2 * SH_PMAX + 1)];
    sh_solid(D, 1, x, y, z, I);
    sh_expand(D, SI, D, I, Ir, Ii);
    sh_expand(p, SM, p, M, Mr, Mi);
    for (int n = 0; n <= p; n++) {
        for (int m = 0; m <= n; m++) {
            double sr = 0.0, si = 0.0;
            int jmax = total ? p - n : p;
            for (int j = 0; j <= jmax; j++) {
                const double *mr = Mr + j * SM + p, *mi = Mi + j * SM + p;
                const double *ir = Ir + (j + n) * SI + D - m, *ii = Ii + (j + n) * SI + D - m;
                double ar = 0.0, ai = 0.0;
                for (int k = -j; k <= j; k++) {
                    ar += mr[k] * ir[k] - mi[k] * ii[k];
                    ai += mr[k] * ii[k] + mi[k] * ir[k];
                }
                sr += ar;
                si += ai;
            }
            double sg = ((n + m) & 1) ? -1.0 : 1.0;
            L[SH_IRE(n, m)] += sg * sr;
            if (m > 0) L[SH_IIM(n, m)] += sg * si;
        }
    }
}

/* Potential and field from a local (c = L, A = R, nn = n-1) or multipole
   (c = M, A = I, nn = n+1) expansion. isL = 1 for the local case. */
static void sh_eval(int p, int isL, const double *c, const double *A, double *F) {
    double phi = 0.0, fz = 0.0, t1 = 0.0, t2 = 0.0;
    for (int n = 0; n <= p; n++) {
        int nn = isL ? n - 1 : n + 1;
        phi += c[SH_IRE(n, 0)] * A[SH_IRE(n, 0)];
        for (int m = 1; m <= n; m++)
            phi += 2.0 * (c[SH_IRE(n, m)] * A[SH_IRE(n, m)] - c[SH_IIM(n, m)] * A[SH_IIM(n, m)]);
        if (nn < 0) continue;
        fz += c[SH_IRE(n, 0)] * A[SH_IRE(nn, 0)];
        for (int m = 1; m <= SH_MIN(n, nn); m++)
            fz += 2.0 * (c[SH_IRE(n, m)] * A[SH_IRE(nn, m)] - c[SH_IIM(n, m)] * A[SH_IIM(nn, m)]);
        /* T = sum_m c_n^m A_nn^{m-1} */
        for (int m = 1; m <= SH_MIN(n, nn + 1); m++) {
            double cr = c[SH_IRE(n, m)], ci = c[SH_IIM(n, m)];
            double ar = A[SH_IRE(nn, m - 1)], ai = (m > 1) ? A[SH_IIM(nn, m - 1)] : 0.0;
            t1 += cr * ar - ci * ai;
            t2 += cr * ai + ci * ar;
        }
        for (int a = 0; a <= SH_MIN(n, nn - 1); a++) {
            double cr = c[SH_IRE(n, a)], ci = (a > 0) ? c[SH_IIM(n, a)] : 0.0;
            double ar = A[SH_IRE(nn, a + 1)], ai = A[SH_IIM(nn, a + 1)];
            t1 -= cr * ar - ci * ai;
            t2 += cr * ai + ci * ar;
        }
    }
    F[0] += phi;
    F[1] += t1;
    F[2] -= t2;
    F[3] += isL ? -fz : fz;
}

static double sh_eval_potential(int p, const double *c, const double *A) {
    double phi = 0.0;
    for (int n = 0; n <= p; n++) {
        const double *cn = c + n * n + n, *an = A + n * n + n;
        double s = 0.0;
        for (int m = 1; m <= n; m++) s += cn[m] * an[m] - cn[-m] * an[-m];
        phi += cn[0] * an[0] + 2.0 * s;
    }
    return phi;
}

static void sh_l2p_potential(int p, double x, double y, double z, const double *L, double *F) {
    double R[SH_NS];
    sh_solid(p, 0, x, y, z, R);
    F[0] += sh_eval_potential(p, L, R);
}

static void sh_m2p_potential(int p, double x, double y, double z, const double *M, double *F) {
    double I[SH_NS];
    sh_solid(p, 1, x, y, z, I);
    F[0] += sh_eval_potential(p, M, I);
}

static void sh_l2p(int p, double x, double y, double z, const double *L, double *F) {
    double R[SH_NS];
    sh_solid(p, 0, x, y, z, R);
    sh_eval(p, 1, L, R, F);
}

static void sh_m2p(int p, double x, double y, double z, const double *M, double *F) {
    double I[(SH_PMAX + 2) * (SH_PMAX + 2)];
    sh_solid(p + 1, 1, x, y, z, I);
    sh_eval(p, 0, M, I, F);
}

/* ---- rotation-based M2L ------------------------------------------------- */
/* Dt layout: Dt[0] = 1/rho, then blocks l = 0..p row-major (2l+1)x(2l+1) at 1 + SH_ROTOFF[l],
   real orthonormal spherical harmonics, S_l(Q r) = D_l S_l(r), Q d/|d| = z. */
static inline double sh_ir_P(const double *R1, int i, int l, int a, int b, const double *Rp) {
    double ri1 = R1[(i + 1) * 3 + 2], rim1 = R1[(i + 1) * 3 + 0], ri0 = R1[(i + 1) * 3 + 1];
    int w = 2 * l - 1;
    const double *row = Rp + (a + l - 1) * w;
    if (b == -l) return ri1 * row[0] + rim1 * row[w - 1];
    if (b == l) return ri1 * row[w - 1] - rim1 * row[0];
    return ri0 * row[b + l - 1];
}

static void sh_rot_setup(int p, double x, double y, double z, double *Dt) {
    double rho = sqrt(x * x + y * y + z * z);
    double rxy = sqrt(x * x + y * y);
    double ca = 1.0, sa = 0.0;
    if (rxy >= 1e-14 * rho) { ca = x / rxy; sa = y / rxy; }
    double cb = z / rho, sb = rxy / rho;
    double Q[9] = {cb * ca, cb * sa, -sb, -sa, ca, 0.0, sb * ca, sb * sa, cb};
    static const int perm[3] = {1, 2, 0}; /* (y, z, x) */
    double R1[9];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) R1[i * 3 + j] = Q[perm[i] * 3 + perm[j]];
    Dt[0] = 1.0 / rho;
    double *D = Dt + 1;
    D[0] = 1.0;
    if (p >= 1)
        for (int i = 0; i < 9; i++) D[SH_ROTOFF[1] + i] = R1[i];
    for (int l = 2; l <= p; l++) {
        const double *Rp = D + SH_ROTOFF[l - 1];
        double *Rl = D + SH_ROTOFF[l];
        const int W = 2 * l + 1;
        const double *tu = SH_IRU + SH_IROFF[l], *tv = SH_IRV + SH_IROFF[l], *tw = SH_IRW + SH_IROFF[l];
        for (int m = -l; m <= l; m++) {
            int am = m < 0 ? -m : m;
            for (int n = -l; n <= l; n++) {
                int an = n < 0 ? -n : n;
                int t = am * (l + 1) + an;
                double u = tu[t], v = tv[t], w = tw[t], val = 0.0;
                if (u != 0.0) val += u * sh_ir_P(R1, 0, l, m, n, Rp);
                if (v != 0.0) {
                    double V;
                    if (m == 0) V = sh_ir_P(R1, 1, l, 1, n, Rp) + sh_ir_P(R1, -1, l, -1, n, Rp);
                    else if (m > 0) {
                        if (m == 1) V = sh_ir_P(R1, 1, l, 0, n, Rp) * 1.4142135623730951;
                        else V = sh_ir_P(R1, 1, l, m - 1, n, Rp) - sh_ir_P(R1, -1, l, -m + 1, n, Rp);
                    } else {
                        if (m == -1) V = sh_ir_P(R1, -1, l, 0, n, Rp) * 1.4142135623730951;
                        else V = sh_ir_P(R1, 1, l, m + 1, n, Rp) + sh_ir_P(R1, -1, l, -m - 1, n, Rp);
                    }
                    val += v * V;
                }
                if (w != 0.0) {
                    double Wv;
                    if (m > 0) Wv = sh_ir_P(R1, 1, l, m + 1, n, Rp) + sh_ir_P(R1, -1, l, -m - 1, n, Rp);
                    else Wv = sh_ir_P(R1, 1, l, m - 1, n, Rp) - sh_ir_P(R1, -1, l, -m + 1, n, Rp);
                    val += w * Wv;
                }
                Rl[(m + l) * W + (n + l)] = val;
            }
        }
    }
}

static void sh_rot_apply_blocks(int p, const double *D, const double *in, double *out, int transpose) {
    out[0] = in[0];
    for (int n = 1; n <= p; n++) {
        const int W = 2 * n + 1;
        const double *B = D + SH_ROTOFF[n];
        const double *x = in + n * n;
        double *y = out + n * n;
        if (!transpose) {
            for (int a = 0; a < W; a++) {
                const double *row = B + a * W;
                double s = 0.0;
                for (int b = 0; b < W; b++) s += row[b] * x[b];
                y[a] = s;
            }
        } else {
            for (int a = 0; a < W; a++) y[a] = 0.0;
            for (int b = 0; b < W; b++) {
                const double *row = B + b * W;
                double xb = x[b];
                for (int a = 0; a < W; a++) y[a] += row[a] * xb;
            }
        }
    }
}

static void sh_m2l_rot_apply(int p, int total, const double *Dt, const double *M, double *L) {
    const double rinv = Dt[0];
    const double *D = Dt + 1;
    double c[SH_NS], cm[SH_NS], cl[SH_NS], rp[SH_PMAX + 2];
    const int P1 = SH_PMAX + 1;
    for (int i = 0; i < (p + 1) * (p + 1); i++) c[i] = SH_SB[i] * M[i];
    sh_rot_apply_blocks(p, D, c, cm, 0);
    rp[0] = 1.0;
    cl[0] = 0.0;   /* compilers do not see that the loop below always sets it */
    for (int k = 1; k <= p + 1; k++) rp[k] = rp[k - 1] * rinv;
    for (int j = 0; j <= p; j++)
        for (int i = j * j; i < (j + 1) * (j + 1); i++) cm[i] *= rp[j + 1];
    for (int n = 0; n <= p; n++) {
        int jmax = total ? p - n : p;
        for (int m = 0; m <= n; m++) {
            double sr = 0.0, si = 0.0;
            for (int j = m; j <= jmax; j++) {
                double z = SH_ZT[(n * P1 + j) * P1 + m];
                sr += z * cm[SH_IRE(j, m)];
                if (m > 0) si += z * cm[SH_IIM(j, m)];
            }
            cl[SH_IRE(n, m)] = sr * rp[n];
            if (m > 0) cl[SH_IIM(n, m)] = si * rp[n];
        }
    }
    sh_rot_apply_blocks(p, D, cl, c, 1);
    for (int i = 0; i < (p + 1) * (p + 1); i++) L[i] += SH_SAI[i] * c[i];
}
"""


_PLANAR_CODE = r"""
/* ---- planar variants: sources, targets and centres in the z = 0 plane --------------------
   The solid harmonics with n + |m| odd vanish at z = 0, and so do the multipole and local
   coefficients built from them, so an expansion keeps only the n + |m| even entries,
   n(n+1)/2 + (n+k)/2 for the signed index k (k > 0: real part of order k, k < 0: imaginary
   part of order |k|): (p+1)(p+2)/2 of them. The z field is identically zero. */
#define SHP_I(n, k) ((n) * ((n) + 1) / 2 + ((n) + (k)) / 2)
#define SHP_RE(n, m) SHP_I(n, m)
#define SHP_IM(n, m) SHP_I(n, -(m))
/* first k >= lo with k = j (mod 2) */
#define SHP_START(lo, j) ((lo) + ((((lo) - (j)) & 1) ? 1 : 0))

static void shp_scatter(int p, const double *Ac, double *A) {
    for (int i = 0; i < (p + 1) * (p + 1); i++) A[i] = 0.0;
    for (int n = 0; n <= p; n++)
        for (int k = -n; k <= n; k += 2) A[n * n + n + k] = Ac[SHP_I(n, k)];
}

static void shp_gather_add(int p, const double *A, double *Ac) {
    for (int n = 0; n <= p; n++)
        for (int k = -n; k <= n; k += 2) Ac[SHP_I(n, k)] += A[n * n + n + k];
}

static void sh_s2m_planar(int p, double x, double y, double q, double *Mc) {
    double M[SH_NS] = {0};
    sh_s2m(p, x, y, 0.0, q, M);
    shp_gather_add(p, M, Mc);
}

static void sh_l2p_planar(int p, double x, double y, const double *Lc, double *F) {
    double R[SH_NS], L[SH_NS];
    sh_solid(p, 0, x, y, 0.0, R);
    shp_scatter(p, Lc, L);
    sh_eval(p, 1, L, R, F);
}

static void sh_m2p_planar(int p, double x, double y, const double *Mc, double *F) {
    double I[(SH_PMAX + 2) * (SH_PMAX + 2)], M[SH_NS];
    sh_solid(p + 1, 1, x, y, 0.0, I);
    shp_scatter(p, Mc, M);
    sh_eval(p, 0, M, I, F);
}

/* The O(p^4) operators: only the n + m even outputs, and the inner sum over k skips the entries that
   are zero (k = j mod 2). */
static void sh_m2m_planar(int p, double x, double y, const double *Mc, double *Msc) {
    const int S = 2 * p + 1;
    double R[SH_NS], M[SH_NS];
    double Rr[(SH_PMAX + 1) * (2 * SH_PMAX + 1)], Ri[(SH_PMAX + 1) * (2 * SH_PMAX + 1)];
    double Mr[(SH_PMAX + 1) * (2 * SH_PMAX + 1)], Mi[(SH_PMAX + 1) * (2 * SH_PMAX + 1)];
    sh_solid(p, 0, x, y, 0.0, R);
    shp_scatter(p, Mc, M);
    sh_expand(p, S, p, R, Rr, Ri);
    sh_expand(p, S, p, M, Mr, Mi);
    for (int n = 0; n <= p; n++) {
        for (int m = n & 1; m <= n; m += 2) {
            double sr = 0.0, si = 0.0;
            for (int j = 0; j <= n; j++) {
                double sg = (j & 1) ? -1.0 : 1.0;
                int lo = SH_MAX(-j, m - (n - j)), hi = SH_MIN(j, m + n - j);
                const double *rr = Rr + j * S + p, *ri = Ri + j * S + p;
                const double *mr = Mr + (n - j) * S + p + m, *mi = Mi + (n - j) * S + p + m;
                double ar = 0.0, ai = 0.0;
                for (int k = SHP_START(lo, j); k <= hi; k += 2) {
                    ar += rr[k] * mr[-k] + ri[k] * mi[-k];
                    ai += rr[k] * mi[-k] - ri[k] * mr[-k];
                }
                sr += sg * ar;
                si += sg * ai;
            }
            Msc[SHP_RE(n, m)] += sr;
            if (m > 0) Msc[SHP_IM(n, m)] += si;
        }
    }
}

static void sh_l2l_planar(int p, double x, double y, const double *Lc, double *Lsc) {
    const int S = 2 * p + 1;
    double R[SH_NS], L[SH_NS];
    double Rr[(SH_PMAX + 1) * (2 * SH_PMAX + 1)], Ri[(SH_PMAX + 1) * (2 * SH_PMAX + 1)];
    double Lr[(SH_PMAX + 1) * (2 * SH_PMAX + 1)], Li[(SH_PMAX + 1) * (2 * SH_PMAX + 1)];
    sh_solid(p, 0, x, y, 0.0, R);
    shp_scatter(p, Lc, L);
    sh_expand(p, S, p, R, Rr, Ri);
    sh_expand(p, S, p, L, Lr, Li);
    for (int n = 0; n <= p; n++) {
        for (int m = n & 1; m <= n; m += 2) {
            double sr = 0.0, si = 0.0;
            for (int j = n; j <= p; j++) {
                int lo = SH_MAX(-j, m - (j - n)), hi = SH_MIN(j, m + j - n);
                const double *lr = Lr + j * S + p, *li = Li + j * S + p;
                const double *rr = Rr + (j - n) * S + p - m, *ri = Ri + (j - n) * S + p - m;
                for (int k = SHP_START(lo, j); k <= hi; k += 2) {
                    sr += lr[k] * rr[k] - li[k] * ri[k];
                    si += lr[k] * ri[k] + li[k] * rr[k];
                }
            }
            Lsc[SHP_RE(n, m)] += sr;
            if (m > 0) Lsc[SHP_IM(n, m)] += si;
        }
    }
}

static void sh_m2l_plain_planar(int p, int total, double x, double y, const double *Mc, double *Lc) {
    const int D = total ? p : 2 * p;
    const int SI = 2 * D + 1, SM = 2 * p + 1;
    double I[(2 * SH_PMAX + 1) * (2 * SH_PMAX + 1)], M[SH_NS];
    double Ir[(2 * SH_PMAX + 1) * (4 * SH_PMAX + 1)], Ii[(2 * SH_PMAX + 1) * (4 * SH_PMAX + 1)];
    double Mr[(SH_PMAX + 1) * (2 * SH_PMAX + 1)], Mi[(SH_PMAX + 1) * (2 * SH_PMAX + 1)];
    sh_solid(D, 1, x, y, 0.0, I);
    shp_scatter(p, Mc, M);
    sh_expand(D, SI, D, I, Ir, Ii);
    sh_expand(p, SM, p, M, Mr, Mi);
    for (int n = 0; n <= p; n++) {
        for (int m = n & 1; m <= n; m += 2) {
            double sr = 0.0, si = 0.0;
            int jmax = total ? p - n : p;
            for (int j = 0; j <= jmax; j++) {
                const double *mr = Mr + j * SM + p, *mi = Mi + j * SM + p;
                const double *ir = Ir + (j + n) * SI + D - m, *ii = Ii + (j + n) * SI + D - m;
                double ar = 0.0, ai = 0.0;
                for (int k = -j; k <= j; k += 2) {
                    ar += mr[k] * ir[k] - mi[k] * ii[k];
                    ai += mr[k] * ii[k] + mi[k] * ir[k];
                }
                sr += ar;
                si += ai;
            }
            Lc[SHP_RE(n, m)] += sr;
            if (m > 0) Lc[SHP_IM(n, m)] += si;
        }
    }
}
"""

_P2P_PLANAR = """double Rinv = 1.0 / sqrt(x*x + y*y);
    double Ftmp0 = Rinv*Rinv*Rinv*S[0];
    F[0] += Rinv*S[0];
    F[1] += Ftmp0*x;
    F[2] += Ftmp0*y;"""

_P2P_BATCH_PLANAR = """void P2P_batchxy(double tx, double ty, double tz,
    const double * FMMGEN_RESTRICT sx,
    const double * FMMGEN_RESTRICT sy,
    const double * FMMGEN_RESTRICT sz,
    const double * FMMGEN_RESTRICT S,
    size_t begin, size_t end, double * FMMGEN_RESTRICT F) {
    double facc0 = 0.0, facc1 = 0.0, facc2 = 0.0;
    (void)tz; (void)sz;
#pragma omp simd reduction(+:facc0,facc1,facc2)
    for (size_t u = begin; u < end; u++) {
        double x = tx - sx[u];
        double y = ty - sy[u];
        double Rinv = 1.0 / sqrt(x*x + y*y);
        double Ftmp0 = Rinv*Rinv*Rinv*S[u];
        facc0 += Rinv*S[u];
        facc1 += Ftmp0*x;
        facc2 += Ftmp0*y;
    }
    F[0] += facc0;
    F[1] += facc1;
    F[2] += facc2;
}
"""


def _split_code():
    code = _LOOP_CODE
    i1 = code.index("/* Solid harmonics")
    i2 = code.index("/* ---- rotation-based M2L")
    i3 = code.index("static void sh_rot_apply_blocks")
    macros = code[:i1]
    body = code[i1:i2]
    rot_setup = code[i2:i3]
    rot_apply = code[i3:]
    return macros, body, rot_setup, rot_apply


# ---------------------------------------------------------------------------
# Unrolled emitters
# ---------------------------------------------------------------------------
def _emit_solid(name, p, irr):
    """Straight-line statements filling `name` (flat, degree p) with R or I."""
    ire, iim = sm.ire, sm.iim
    L = [f"double {name}[{(p + 1) ** 2}];"]
    L.append("const double r2 = x*x + y*y + z*z;")
    if irr:
        L.append("const double ri2 = 1.0/r2;")
        L.append(f"{name}[0] = sqrt(ri2);")
    else:
        L.append(f"{name}[0] = 1.0;")
    A = name
    for m in range(p + 1):
        if m > 0:
            f = f"{-(2 * m - 1):.1f}*ri2" if irr else _num(-1.0 / (2 * m))
            pre = f"{A}[{ire(m - 1, m - 1)}]"
            if m > 1:
                pim = f"{A}[{iim(m - 1, m - 1)}]"
                L.append(f"{A}[{ire(m, m)}] = {f}*(x*{pre} - y*{pim});")
                L.append(f"{A}[{iim(m, m)}] = {f}*(x*{pim} + y*{pre});")
            else:
                L.append(f"{A}[{ire(m, m)}] = {f}*(x*{pre});")
                L.append(f"{A}[{iim(m, m)}] = {f}*(y*{pre});")
        if m + 1 <= p:
            f = f"{2 * m + 1:.1f}*z*ri2" if irr else "z"
            L.append(f"{A}[{ire(m + 1, m)}] = {f}*{A}[{ire(m, m)}];")
            if m > 0:
                L.append(f"{A}[{iim(m + 1, m)}] = {f}*{A}[{iim(m, m)}];")
        for n in range(m + 2, p + 1):
            for slot in ([ire] + ([iim] if m > 0 else [])):
                a = f"{A}[{slot(n - 1, m)}]"
                b = f"{A}[{slot(n - 2, m)}]"
                if irr:
                    L.append(f"{A}[{slot(n, m)}] = ({2 * n - 1:.1f}*z*{a} - {(n - 1) ** 2 - m * m:.1f}*{b})*ri2;")
                else:
                    L.append(f"{A}[{slot(n, m)}] = ({2 * n - 1:.1f}*z*{a} - r2*{b})*{_num(1.0 / (n * n - m * m))};")
    return L


def _term_str(c, a, b, An, Bn):
    body = f"{An}[{a}]*{Bn}[{b}]"
    if c == 1.0:
        return "+", body
    if c == -1.0:
        return "-", body
    s = "+" if c > 0 else "-"
    return s, f"{_num(abs(c))}*{body}"


def _emit_terms(P, outn, An, Bn, chunk=8):
    o, c, a, b = P
    groups = {}
    for oo, cc, aa, bb in zip(o.tolist(), c.tolist(), a.tolist(), b.tolist()):
        groups.setdefault(oo, []).append((cc, aa, bb))
    L = []
    for oo in sorted(groups):
        ts = groups[oo]
        for i in range(0, len(ts), chunk):
            parts = [_term_str(cc, aa, bb, An, Bn) for cc, aa, bb in ts[i:i + chunk]]
            s = ""
            for k, (sg, body) in enumerate(parts):
                s += (("-" if sg == "-" else "") if k == 0 else f" {sg} ") + body
            L.append(f"{outn}[{oo}] += {s};")
    return L


def _emit_rot_apply(p, trunc):
    ire, iim = sm.ire, sm.iim
    N = (p + 1) ** 2
    sb, sa = sm.basis_scales(p)
    Z = sm.zshift_table(p)
    L = ["const double rinv = Dt[0];", "const double *D = Dt + 1;",
         f"double c[{N}], cm[{N}], cl[{N}], rp[{p + 2}];"]
    L.append("rp[0] = 1.0;")
    for k in range(1, p + 2):
        L.append(f"rp[{k}] = rp[{k - 1}]*rinv;")
    for i in range(N):
        L.append(f"c[{i}] = {_num(sb[i])}*M[{i}];")
    L.append("cm[0] = c[0];")
    roff = [0]
    for n in range(p + 1):
        roff.append(roff[-1] + (2 * n + 1) ** 2)
    for n in range(1, p + 1):
        W = 2 * n + 1
        for a in range(W):
            s = " + ".join(f"D[{roff[n] + a * W + b}]*c[{n * n + b}]" for b in range(W))
            L.append(f"cm[{n * n + a}] = {s};")
    for j in range(p + 1):
        for i in range(j * j, (j + 1) ** 2):
            L.append(f"cm[{i}] *= rp[{j + 1}];")
    for n in range(p + 1):
        jmax = p - n if trunc == "total" else p
        for m in range(n + 1):
            for slot in ([ire] + ([iim] if m > 0 else [])):
                s = " + ".join(f"{_num(Z[n, j, m])}*cm[{slot(j, m)}]" for j in range(m, jmax + 1)) or "0.0"
                if n > 0:
                    L.append(f"cl[{slot(n, m)}] = rp[{n}]*({s});")
                else:
                    L.append(f"cl[{slot(n, m)}] = {s};")
    L.append("c[0] = cl[0];")
    for n in range(1, p + 1):
        W = 2 * n + 1
        for a in range(W):
            s = " + ".join(f"D[{roff[n] + b * W + a}]*cl[{n * n + b}]" for b in range(W))
            L.append(f"c[{n * n + a}] = {s};")
    for i in range(N):
        L.append(f"L[{i}] += {_num(1.0 / sa[i])}*c[{i}];")
    return L


_SIG = "double x, double y, double z, double * FMMGEN_RESTRICT {a}, double * FMMGEN_RESTRICT {b}"


def _fn(name, a, b, body):
    return f"void {name}(" + _SIG.format(a=a, b=b) + ") {\n    " + "\n    ".join(body) + "\n}\n"


def _decl(name, a, b):
    return f"void {name}(" + _SIG.format(a=a, b=b) + ");"


_ARGS = {"S2M": ("S", "M"), "M2M": ("M", "Ms"), "L2L": ("L", "Ls"), "L2P": ("L", "F"),
         "M2P": ("M", "F"), "M2Lplain": ("M", "L")}


def _potential_terms(P):
    keep = P[0] == 0
    return tuple(v[keep] for v in P)


def unrolled_function_bodies(p, trunc, source_order=0, field=True, in_plane=False):
    """Return {funcname: body lines} for the unrolled variants at order p."""
    out = {}
    pick = (lambda P: P) if field else _potential_terms
    out[f"S2M_{p}"] = _emit_solid("R", p, False) + _emit_terms(
        _s2m_terms(p, source_order, in_plane), "M", "R", "S")
    out[f"M2M_{p}"] = _emit_solid("R", p, False) + _emit_terms(sm.terms_M2M(p), "Ms", "R", "M")
    out[f"L2L_{p}"] = _emit_solid("R", p, False) + _emit_terms(sm.terms_L2L(p), "Ls", "R", "L")
    D = sm.degree_I_M2L(p, trunc)
    out[f"M2Lplain_{p}"] = _emit_solid("I", D, True) + _emit_terms(sm.terms_M2L(p, trunc), "L", "I", "M")
    out[f"L2P_{p}"] = _emit_solid("R", p, False) + _emit_terms(pick(sm.terms_eval(p, "L2P")), "F", "R", "L")
    out[f"M2P_{p}"] = (_emit_solid("I", p + 1 if field else p, True)
                       + _emit_terms(pick(sm.terms_eval(p, "M2P")), "F", "I", "M"))
    return out


_P2P_BATCH = """void P2P_batch(double tx, double ty, double tz,
    const double * FMMGEN_RESTRICT sx,
    const double * FMMGEN_RESTRICT sy,
    const double * FMMGEN_RESTRICT sz,
    const double * FMMGEN_RESTRICT S,
    size_t begin, size_t end, double * FMMGEN_RESTRICT F) {
    double facc0 = 0.0, facc1 = 0.0, facc2 = 0.0, facc3 = 0.0;
#pragma omp simd reduction(+:facc0,facc1,facc2,facc3)
    for (size_t u = begin; u < end; u++) {
        double x = tx - sx[u];
        double y = ty - sy[u];
        double z = tz - sz[u];
        double Rinv = 1.0 / sqrt(x*x + y*y + z*z);
        double Ftmp0 = Rinv*Rinv*Rinv*S[u];
        facc0 += Rinv*S[u];
        facc1 += Ftmp0*x;
        facc2 += Ftmp0*y;
        facc3 += Ftmp0*z;
    }
    F[0] += facc0;
    F[1] += facc1;
    F[2] += facc2;
    F[3] += facc3;
}
"""


def _p2p_lines(source_order, field, s, in_plane=False, gradient=False):
    """(declarations, [potential, fx, fy, fz], and those of `_PAIRS` with the gradient) of one source of
    strength s(i) at displacement (x, y, z). in_plane, gradient: for charges or dipoles only."""
    if source_orders(source_order) not in ((0,), (1,)):
        return _p2p_lines_together(source_orders(source_order), field, s)
    source_order = source_orders(source_order)[0]
    lines = ["double Rinv = 1.0 / sqrt(x*x + y*y + z*z);"]
    if source_order == 0:
        out = [f"Rinv*{s(0)}"]
        if field:
            lines.append(f"double Ftmp0 = Rinv*Rinv*Rinv*{s(0)};")
            out += [f"Ftmp0*{v}" for v in "xyz"]
        if gradient:
            lines.append("double Ftmp1 = 3.0*Rinv*Rinv*Ftmp0;")
            out += [("Ftmp0 - " if a == b else "-") + f"Ftmp1*{a}*{b}" for a, b in _PAIRS]
        return lines, out
    dot = f"x*{s(0)} + y*{s(1)}" + ("" if in_plane else f" + z*{s(2)}")
    lines += ["double Ftmp0 = Rinv*Rinv*Rinv;", f"double Ftmp1 = {dot};"]
    out = ["-Ftmp0*Ftmp1"]
    if field:
        lines.append("double Ftmp2 = 3.0*Rinv*Rinv*Ftmp1;")
        out += [f"Ftmp0*({s(i)} - Ftmp2*{v})" for i, v in enumerate("xyz")]
        if in_plane:
            out[-1] = "-Ftmp0*Ftmp2*z"
    if gradient:
        lines += ["double Ftmp3 = 3.0*Rinv*Rinv*Ftmp0;", "double Ftmp4 = 5.0*Rinv*Rinv*Ftmp1;"]
        S = {v: s(i) for i, v in enumerate("xyz") if not (in_plane and v == "z")}
        for a, b in _PAIRS:
            term = f"Ftmp4*{a}*{b}" + (f" - {a}*{S[b]}" if b in S else "") + (f" - {S[a]}*{b}" if a in S else "")
            out.append(f"Ftmp3*({term}" + (" - Ftmp1)" if a == b else ")"))
    return lines, out


_PAIRS = ("xx", "xy", "xz", "yy", "yz", "zz")   # the components of the gradient of the field


def _p2p_lines_together(orders, field, s):
    """As _p2p_lines, for quadrupoles and for several orders. S_m multiplies the derivative m of 1/r."""
    lines, first = ["double Rinv = 1.0 / sqrt(x*x + y*y + z*z), Rinv2 = Rinv*Rinv, Rinv3 = Rinv*Rinv2;"], 0
    potential, along, across = [], [], {v: [] for v in "xyz"}   # the field is along*(x, y, z) + across
    if 0 in orders:
        potential.append(f"Rinv*{s(0)}")
        along.append(f"Rinv3*{s(0)}")
        first = 1
    if 1 in orders:
        p = {v: s(first + i) for i, v in enumerate("xyz")}
        lines.append(f"double pr = x*{p['x']} + y*{p['y']} + z*{p['z']};")
        potential.append("-Rinv3*pr")
        along.append("-3.0*Rinv3*Rinv2*pr")
        for v in "xyz":
            across[v].append(f"Rinv3*{p[v]}")
        first += 3
    if 2 in orders:
        xx, xy, xz, yy, yz, zz = (s(first + i) for i in range(6))
        lines += [f"double qx = 2.0*x*{xx} + y*{xy} + z*{xz}, qy = x*{xy} + 2.0*y*{yy} + z*{yz}, "
                  f"qz = x*{xz} + y*{yz} + 2.0*z*{zz};",
                  f"double qr = 0.5*(x*qx + y*qy + z*qz), qt = {xx} + {yy} + {zz};"]
        potential.append("Rinv3*(3.0*Rinv2*qr - qt)")
        along.append("3.0*Rinv3*Rinv2*(5.0*Rinv2*qr - qt)")
        for v in "xyz":
            across[v].append(f"-3.0*Rinv3*Rinv2*q{v}")
    out = [" + ".join(potential)]
    if field:
        lines.append(f"double along = {' + '.join(along)};")
        out += [" + ".join([f"along*{v}"] + across[v]) for v in "xyz"]
    return lines, out


def _p2p_batch(source_order, field, in_plane=False, gradient=False, size=None, first=0):
    """Text of P2P_batch for any source but charges with a field (_P2P_BATCH). S holds the components of a
    source together, S[3*u + i], or S[2*u + i] in the plane. size, first: those of source_order are the ones from
    `first` of `size`."""
    size = size or source_size(source_order, in_plane and "in-plane")
    lines, out = _p2p_lines(source_order, field, (lambda i: "S[u]") if size == 1 else
                            (lambda i: f"S[{size}*u + {first + i}]"), in_plane, gradient)
    acc = [f"facc{i}" for i in range(len(out))]
    head = _P2P_BATCH[:_P2P_BATCH.index("    double facc0")]
    return (head + "    double " + ", ".join(f"{a} = 0.0" for a in acc) + ";\n"
            + f"#pragma omp simd reduction(+:{','.join(acc)})\n"
            + "    for (size_t u = begin; u < end; u++) {\n"
            + "".join(f"        double {v} = t{v} - s{v}[u];\n" for v in "xyz")
            + "".join(f"        {line}\n" for line in lines)
            + "".join(f"        {a} += {e};\n" for a, e in zip(acc, out)) + "    }\n"
            + "".join(f"    F[{i}] += {a};\n" for i, a in enumerate(acc)) + "}\n")


# In-plane derivatives of a harmonic change m by one along with n, so those of an in-plane dipole have the same zeros.
_GRADIENT_CODE = """
/* Coefficients of the derivative along x (axis 0) or z (axis 2) of a local expansion of degree p, of degree
   p - 1, or a multipole expansion, of degree p + 1. */
static void sh_derivative(int p, int isL, int axis, const double *c, double *d) {
    const int P = isL ? p - 1 : p + 1;
    for (int n = 0; n <= P; n++) {
        const int from = isL ? n + 1 : n - 1;
        for (int m = 0; m <= n; m++) {
            double re = 0.0, im = 0.0;
            if (axis == 2) {
                if (m <= from) {
                    re = isL ? c[SH_IRE(from, m)] : -c[SH_IRE(from, m)];
                    if (m > 0) im = isL ? c[SH_IIM(from, m)] : -c[SH_IIM(from, m)];
                }
            } else { /* (c^(m-1) - c^(m+1)) / 2, where c^(-1) = -conj(c^1) */
                if (m > 0 && m - 1 <= from) {
                    re = 0.5 * c[SH_IRE(from, m - 1)];
                    if (m > 1) im = 0.5 * c[SH_IIM(from, m - 1)];
                } else if (m == 0 && from >= 1) {
                    re = -0.5 * c[SH_IRE(from, 1)];
                }
                if (m + 1 <= from) {
                    re -= 0.5 * c[SH_IRE(from, m + 1)];
                    if (m > 0) im -= 0.5 * c[SH_IIM(from, m + 1)];
                }
            }
            d[SH_IRE(n, m)] = re;
            if (m > 0) d[SH_IIM(n, m)] = im;
        }
    }
}

/* Potential, field and gradient of the field: the last is the field of the derivatives of the expansion, and has
   no trace. A: solid harmonics to degree p (local) or p + 2 (multipole). */
static void sh_eval_gradient(int p, int isL, const double *c, const double *A, double *F) {
    double d[(SH_PMAX + 2) * (SH_PMAX + 2)], x[4] = {0.0}, z[4] = {0.0};
    const int P = isL ? p - 1 : p + 1;
    sh_eval(p, isL, c, A, F);
    if (P < 0) return;
    sh_derivative(p, isL, 0, c, d);
    sh_eval(P, isL, d, A, x);
    sh_derivative(p, isL, 2, c, d);
    sh_eval(P, isL, d, A, z);
    F[4] += x[1];
    F[5] += x[2];
    F[6] += x[3];
    F[7] -= x[1] + z[3];
    F[8] += z[2];
    F[9] += z[3];
}

static void sh_l2p_gradient(int p, double x, double y, double z, const double *L, double *F) {
    double R[SH_NS];
    sh_solid(p, 0, x, y, z, R);
    sh_eval_gradient(p, 1, L, R, F);
}

static void sh_m2p_gradient(int p, double x, double y, double z, const double *M, double *F) {
    double I[(SH_PMAX + 3) * (SH_PMAX + 3)];
    sh_solid(p + 2, 1, x, y, z, I);
    sh_eval_gradient(p, 0, M, I, F);
}

"""

_PLANAR_GRADIENT = """
static void sh_l2p_planar_gradient(int p, double x, double y, const double *Lc, double *F) {
    double L[SH_NS];
    shp_scatter(p, Lc, L);
    sh_l2p_gradient(p, x, y, 0.0, L, F);
}

static void sh_m2p_planar_gradient(int p, double x, double y, const double *Mc, double *F) {
    double M[SH_NS];
    shp_scatter(p, Mc, M);
    sh_m2p_gradient(p, x, y, 0.0, M, F);
}

"""

_PLANAR_DIPOLE = """
static void sh_s2m_dipole_planar(int p, double x, double y, const double *S, double *Mc) {
    double M[SH_NS] = {0}, D[3] = {S[0], S[1], 0.0};
    sh_s2m_dipole(p, x, y, 0.0, D, M);
    shp_gather_add(p, M, Mc);
}
"""


def _has_p2p_lines(source_order, in_plane, gradient):
    """Whether _p2p_lines has these sources. If not, _any_p2p does."""
    return source_orders(source_order) in ((0,), (1,)) or not (in_plane or gradient)


def _any_p2p(kernel, language, source_order, field, gradient, suffixes, in_plane, prefix):
    """The functions for direct sums with any kernel. suffixes: "" for space, and "xy" for the plane."""
    import sympy as sp

    from .kernel import _ops_P2P_orders, _planar_ops
    from .printers import FunctionPrinter

    if kernel.dim != 3 or kernel.expr.has(sp.I):
        raise ValueError("near_kernel must be real and three-dimensional")
    xyz, size = list(sp.symbols("x y z")), source_size(source_order, in_plane and "in-plane")
    printer = FunctionPrinter(language=language, debug=False, minpow=64)
    out = []
    for suffix in suffixes:
        orders = _ops_P2P_orders(kernel, True, field, source_order, variables=xyz, gradient=gradient)
        if in_plane:
            orders = [in_plane_sources(ops, source_order) for ops in orders]
        if suffix:
            orders = [_planar_ops(ops, range(len(ops)), {}, xyz[2]) for ops in orders]
        ops = [sum(e, sp.Integer(0)) for e in zip(*orders)] if len(orders) > 1 else orders[0]
        out.append(printer.generate(f"{prefix}P2P{suffix}", "F", sp.Matrix(ops), [*xyz, sp.MatrixSymbol("S", size, 1)],
                                    operator="+=")[1])
        kinds = batch_kinds(source_order).values() if language != "fortran" else ()
        for kind, ops in [("", ops), *zip(kinds, orders)]:
            out.append(printer.generate_batch(f"{prefix}P2P_batch{suffix}{kind}", "F", sp.Matrix(ops), ["x", "y", "z"],
                                              size)[1])
    return out


def _s2m_terms(p, source_order, in_plane):
    """`sh_math.terms_S2M`, for sources without the numbers that have a z if they are in the plane."""
    terms = sm.terms_S2M(p, source_order)
    if not in_plane:
        return terms
    from .kernel import source_numbers

    flat = [n[2] == 0 for n in source_numbers(source_order)]
    kept = np.array(flat)[terms[3]] if len(terms[3]) else np.zeros(0, dtype=bool)
    o, c, a, b = (v[kept] for v in terms)
    return o, c, a, (np.cumsum(flat) - 1)[b] if len(b) else b


def _s2m_loops(p, source_order, in_plane, planar=False):
    """Statements of S2M_p, or S2Mxy_p with half of the entries. Quadrupoles are straight-line code, which is short."""
    out, first = [], 0
    for s in source_orders(source_order):
        at = f"S + {first}" if first else "S"
        if s == 0:
            out.append(f"sh_s2m_planar({p}, x, y, S[0], M);" if planar else f"sh_s2m({p}, x, y, z, S[0], M);")
        elif s == 1 and planar:
            out.append(f"sh_s2m_dipole_planar({p}, x, y, {at}, M);")
        elif s == 1:
            flat = f"const double D[3] = {{S[{first}], S[{first + 1}], 0.0}}; " if in_plane else ""
            out.append(f"{flat}sh_s2m_dipole({p}, x, y, z, {'D' if in_plane else at}, M);")
        else:
            from .sh_fortran import _planar_solid, _planar_terms

            o, c, a, b = _s2m_terms(p, 2, in_plane)
            if len(o):
                terms = (o, c, a, b + first)
                out += (_planar_solid("R", p, False) + _emit_terms(_planar_terms(terms, p, True, False), "M", "R", "S")
                        if planar else _emit_solid("R", p, False) + _emit_terms(terms, "M", "R", "S"))
        first += source_size(s, in_plane and "in-plane")
    return out


def generate_sh_code(order, name, unroll=False, m2l="plain", trunc="box", language="c",
                     include_dir=None, src_dir=None, pmin=1, max_unroll=DEFAULT_MAX_UNROLL, orders=None,
                     prefix="", planar=False, source_order=0, field=True, gradient=False, split=False,
                     near_kernel=None, targets=("cpu",)):
    """Write <name>.h and <name>.c (or .cpp) with the SH operators for p = pmin..order-1
    (the same convention as fmmgen.generate_code: FMMGEN_MAXORDER = order is exclusive).

    orders: an explicit list of degrees to emit instead of pmin..order-1 (they need not be contiguous;
    `order` must then exceed the largest). prefix: prepended to every function and to the header macros
    (FMMGEN_<PREFIX>MAXORDER ...), so the operators can be linked into one program with another
    backend's.

    planar: also emit S2Mxy_p, M2Mxy_p, M2Lxy_p, L2Lxy_p, L2Pxy_p, M2Pxy_p, P2Pxy and P2P_batchxy for charges
    and targets confined to the z = 0 plane (every displacement then has z = 0, and z is ignored). An expansion
    keeps only its n + |m| even entries, (p+1)(p+2)/2 of them (see `sh_math.planar_keep`), the O(p^4) operators
    do about a quarter of the work, and the z field is exactly zero. They are loops whatever `unroll` is, and
    M2Lxy_p is the plain double sum: the rotation-based M2L has no planar form, because rotating an in-plane
    displacement onto the z axis destroys the parity structure.

    planar="in-plane": the same for dipoles and quadrupoles in the plane, of which every function takes only the
    numbers without a z. With planar=True for those in any direction, or without the field, the planar operators are
    the full ones at z = 0.

    source_order: 0 for charges, 1 for dipoles, 2 for quadrupoles, or several, such as (0, 1). field: False for the
    potential only. gradient: also compute the gradient of the field. L2P and M2P are then loops whatever `unroll` is.

    near_kernel: a `Kernel` for P2P and P2P_batch, for one that is close to 1/r at the distances where a tree code uses
    expansions. The others keep 1/r.

    targets: with "vulkan", also write shaders for the GPU, up to order 16: see `fmmgen.sh_vulkan`.

    language: "c", "c++", or "fortran" for a module <name>.f90. That is always straight-line code, whatever `unroll`
    is, and only the names without an order are public.

    split: with unroll=True, write each unrolled operator to its own file, <name>_<operator>.c (or .cpp), so that
    make -j can compile them in parallel; <name>.c keeps the rest. Ignored with a warning for loop code, which is
    one small file that compiles quickly.

    Returns a report dict (paths, orders, functions, generated size)."""
    if language not in ("c", "c++", "fortran"):
        raise ValueError("language must be 'c', 'c++' or 'fortran'")
    if m2l not in ("rotation", "plain"):
        raise ValueError("m2l must be 'rotation' or 'plain'")
    if trunc not in ("box", "total"):
        raise ValueError("trunc must be 'box' or 'total'")
    if prefix and not prefix.replace("_", "a").isalnum():
        raise ValueError("prefix must be a valid C identifier fragment")
    if source_orders(source_order)[-1] > 2:
        raise ValueError("source_order must be 0 (charges), 1 (dipoles) or 2 (quadrupoles), or several of them")
    if len(source_orders(source_order)) == 1:
        source_order = source_orders(source_order)[0]
    if gradient and not field:
        raise ValueError("the gradient of the field comes with the field")
    targets = [targets] if isinstance(targets, str) else list(targets)
    if not targets or set(targets) - {"cpu", "vulkan"}:
        raise ValueError("targets must be 'cpu', 'vulkan' or both")
    if language == "fortran":
        if prefix or split or "vulkan" in targets:
            raise NotImplementedError("Fortran output of the spherical backend has no prefix, split or Vulkan shaders "
                                      "(write those with C or C++)")
        unroll = True
    in_plane = check_planar(planar) and source_order != 0
    half = planar and field and (source_order == 0 or in_plane)   # whether half of the entries are 0, and left out
    if orders is not None:
        orders = sorted(set(orders))
        if not orders or orders[0] < 1:
            raise ValueError("orders must be a non-empty list of degrees >= 1")
        pmin = orders[0]
        if order <= orders[-1]:
            raise ValueError("order must exceed the largest of orders (FMMGEN_MAXORDER is exclusive)")
    pmax = order - 1 if orders is None else orders[-1]
    if pmax < pmin:
        raise ValueError("order must exceed pmin (orders pmin..order-1 are generated)")
    if unroll and pmax > max_unroll:
        raise ValueError(
            f"unroll=True with p up to {pmax} > max_unroll={max_unroll}: straight-line code grows like p^5 "
            "(see fmmgen/sh.py); use unroll=False or raise max_unroll explicitly")
    if language == "fortran":
        from .sh_fortran import write_sh_fortran

        out_dir = src_dir or include_dir or "."
        os.makedirs(out_dir, exist_ok=True)
        orders = orders or list(range(pmin, pmax + 1))
        path, public = write_sh_fortran(name, orders, out_dir, m2l, trunc, source_order, field, gradient, planar, half,
                                        near_kernel)
        text = open(path).read()
        return {"shaders": [], "header": path, "source": path, "sources": [], "orders": orders, "unroll": True,
                "functions": public, "lines": text.count("\n"), "bytes": len(text)}
    if split and not unroll:
        logger.warning("split is ignored for the spherical backend's loop code (unroll=False)")
        split = False
    include_dir = include_dir or "."
    src_dir = src_dir or include_dir
    ext = "c" if language == "c" else "cpp"
    orders = list(range(pmin, pmax + 1)) if orders is None else orders
    pf = prefix
    total = 1 if trunc == "total" else 0
    ev = "_gradient" if gradient else "" if field else "_potential"

    macros, body, rot_setup, rot_apply = _split_code()
    cmath = ["#include <cmath>"] if (near_kernel is not None or planar) and language == "c++" else []
    src = [f'#include "{name}.h"', "#include <math.h>", *cmath, "#include <stddef.h>",
           f"#define SH_PMAX {pmax}", _tables(pmax, full=not unroll), macros]
    if not unroll or half or gradient:
        src.append(body)
    if gradient:
        src.append(_GRADIENT_CODE)
    if half:
        src.append(_PLANAR_CODE + (_PLANAR_DIPOLE if source_order else "") + (_PLANAR_GRADIENT if gradient else ""))
    src.append(rot_setup)
    if not unroll:
        src.append(rot_apply)

    sizes_list = ", ".join(str((p + 1) ** 2) for p in range(order + 1))
    m = "FMMGEN_" + (prefix.upper().rstrip("_") + "_" if prefix else "")
    hdr = ["#pragma once", "#include <stddef.h>", GCC_15 + _RESTRICT.rstrip(),
           f"#define {m}MINORDER {pmin}", f"#define {m}MAXORDER {order}",
           f"#define {m}SOURCEORDER {source_orders(source_order)[0]}",
           f"#define {m}SOURCESIZE {source_size(source_order, planar)}",
           *filter(None, [(source_degrees_macro(m, source_order, planar)
                           + batch_kinds_macro(m, prefix, source_order, planar)).rstrip()]),
           f"#define {m}OUTPUTSIZE {output_size(3, True, field, gradient)}",
           f"#define {m}SPHERICAL 1",
           f"/* (p+1)^2 reals per expansion; index by order p. {m}ROTSIZE: doubles per rotation table. */",
           f"static const size_t {m}MULTIPOLESIZE[] = {{{sizes_list}}};",
           f"static const size_t {m}LOCALSIZE[] = {{{sizes_list}}};",
           f"static const size_t {m}ROTSIZE[] = {{" + ", ".join(str(rot_size(p)) for p in range(order + 1)) + "};"]
    if planar:
        psizes = ", ".join(str(sm.planar_size(p) if half else (p + 1)**2) for p in range(order + 1))
        hdr += [f"#define {m}PLANAR 1",
                "/* planar arrays: (p+1)(p+2)/2 reals, the n + |m| even entries; index by order p. */" if half else
                "/* planar arrays: the same as the others. */",
                f"static const size_t {m}PLANAR_MULTIPOLESIZE[] = {{{psizes}}};",
                f"static const size_t {m}PLANAR_LOCALSIZE[] = {{{psizes}}};"]

    names = [("S2M", "S", "M"), ("M2M", "M", "Ms"), ("M2L", "M", "L"), ("L2L", "L", "Ls"),
             ("L2P", "L", "F"), ("M2P", "M", "F")]
    extra = [("M2Lplain", "M", "L"), ("M2Lrot", "M", "L")]
    pnames = [("S2Mxy", "S", "M"), ("M2Mxy", "M", "Ms"), ("M2Lxy", "M", "L"), ("L2Lxy", "L", "Ls"),
              ("L2Pxy", "L", "F"), ("M2Pxy", "M", "F")] if planar else []
    for p in orders:
        for nm, a, b in names + extra + pnames:
            hdr.append(_decl(f"{pf}{nm}_{p}", a, b))
        hdr.append(f"void {pf}M2Lrot_setup_{p}(double x, double y, double z, double * FMMGEN_RESTRICT Dt);")
        hdr.append(f"void {pf}M2Lrot_apply_{p}(const double * FMMGEN_RESTRICT Dt, "
                   "const double * FMMGEN_RESTRICT M, double * FMMGEN_RESTRICT L);")
    hdr.append(_decl(f"{pf}P2P", "S", "F"))
    for suffix in ["", *batch_kinds(source_order).values()]:
        hdr.append(f"void {pf}P2P_batch{suffix}(double tx, double ty, double tz, const double * FMMGEN_RESTRICT sx, "
                   "const double * FMMGEN_RESTRICT sy, const double * FMMGEN_RESTRICT sz, "
                   "const double * FMMGEN_RESTRICT S, size_t begin, size_t end, double * FMMGEN_RESTRICT F);")
    if planar:
        hdr.append(_decl(f"{pf}P2Pxy", "S", "F"))
    for suffix in ["", *batch_kinds(source_order).values()] * bool(planar):
        hdr.append(f"void {pf}P2P_batchxy{suffix}(double tx, double ty, double tz, const double * FMMGEN_RESTRICT sx, "
                   "const double * FMMGEN_RESTRICT sy, const double * FMMGEN_RESTRICT sz, "
                   "const double * FMMGEN_RESTRICT S, size_t begin, size_t end, double * FMMGEN_RESTRICT F);")
    for nm, a, b in names + extra + pnames:
        hdr.append(f"void {pf}{nm}(double x, double y, double z, double * FMMGEN_RESTRICT {a}, "
                   f"double * FMMGEN_RESTRICT {b}, int order);")

    setup_fn = ("void {P}M2Lrot_setup_{p}(double x, double y, double z, double * FMMGEN_RESTRICT Dt) "
                "{{\n    sh_rot_setup({p}, x, y, z, Dt);\n}}\n")
    apply_sig = ("void {P}M2Lrot_apply_{p}(const double * FMMGEN_RESTRICT Dt, const double * FMMGEN_RESTRICT M, "
                 "double * FMMGEN_RESTRICT L) {{\n    ")
    chunks = []  # (function name, code) of the operators that get their own file

    def add_unrolled(fname, code):
        if split:
            chunks.append((fname, code))
        else:
            src.append(code)

    for p in orders:
        if unroll:
            for fname, lines in unrolled_function_bodies(p, trunc, source_order, field, in_plane).items():
                a, b = _ARGS[fname.rsplit("_", 1)[0]]
                if gradient and b == "F":
                    continue   # loops, below
                add_unrolled(pf + fname, _fn(pf + fname, a, b, lines))
            src.append(setup_fn.format(p=p, P=pf))
            add_unrolled(f"{pf}M2Lrot_apply_{p}",
                         apply_sig.format(p=p, P=pf) + "\n    ".join(_emit_rot_apply(p, trunc)) + "\n}\n")
        else:
            src.append(_fn(f"{pf}S2M_{p}", "S", "M", _s2m_loops(p, source_order, in_plane)))
            src.append(_fn(f"{pf}M2M_{p}", "M", "Ms", [f"sh_m2m({p}, x, y, z, M, Ms);"]))
            src.append(_fn(f"{pf}L2L_{p}", "L", "Ls", [f"sh_l2l({p}, x, y, z, L, Ls);"]))
            src.append(_fn(f"{pf}L2P_{p}", "L", "F", [f"sh_l2p{ev}({p}, x, y, z, L, F);"]))
            src.append(_fn(f"{pf}M2P_{p}", "M", "F", [f"sh_m2p{ev}({p}, x, y, z, M, F);"]))
            src.append(_fn(f"{pf}M2Lplain_{p}", "M", "L", [f"sh_m2l_plain({p}, {total}, x, y, z, M, L);"]))
            src.append(setup_fn.format(p=p, P=pf))
            src.append(apply_sig.format(p=p, P=pf) + f"sh_m2l_rot_apply({p}, {total}, Dt, M, L);\n}}\n")
        if unroll and gradient:
            src.append(_fn(f"{pf}L2P_{p}", "L", "F", [f"sh_l2p{ev}({p}, x, y, z, L, F);"]))
            src.append(_fn(f"{pf}M2P_{p}", "M", "F", [f"sh_m2p{ev}({p}, x, y, z, M, F);"]))
        src.append(_fn(f"{pf}M2Lrot_{p}", "M", "L",
                       [f"double Dt[{rot_size(p)}];", f"{pf}M2Lrot_setup_{p}(x, y, z, Dt);",
                        f"{pf}M2Lrot_apply_{p}(Dt, M, L);"]))
        alias = "M2Lrot" if m2l == "rotation" else "M2Lplain"
        src.append(_fn(f"{pf}M2L_{p}", "M", "L", [f"{pf}{alias}_{p}(x, y, z, M, L);"]))
        if planar and not half:
            for nm, a, b in pnames:
                src.append(_fn(f"{pf}{nm}_{p}", a, b, ["(void)z;", f"{pf}{nm[:-2]}_{p}(x, y, 0.0, {a}, {b});"]))
        if half:
            src.append(_fn(f"{pf}S2Mxy_{p}", "S", "M", ["(void)z;", *_s2m_loops(p, source_order, in_plane, True)]))
            for nm, a, b, call in (
                                   ("M2Mxy", "M", "Ms", f"sh_m2m_planar({p}, x, y, M, Ms);"),
                                   ("M2Lxy", "M", "L", f"sh_m2l_plain_planar({p}, {total}, x, y, M, L);"),
                                   ("L2Lxy", "L", "Ls", f"sh_l2l_planar({p}, x, y, L, Ls);"),
                                   ("L2Pxy", "L", "F", f"sh_l2p_planar{ev}({p}, x, y, L, F);"),
                                   ("M2Pxy", "M", "F", f"sh_m2p_planar{ev}({p}, x, y, M, F);")):
                src.append(_fn(f"{pf}{nm}_{p}", a, b, ["(void)z;", call]))

    plain = near_kernel is None and _has_p2p_lines(source_order, in_plane, gradient)
    if plain:
        lines, out = _p2p_lines(source_order, field, lambda i: f"S[{i}]", in_plane, gradient)
        src.append(_fn(f"{pf}P2P", "S", "F", lines + [f"F[{i}] += {e};" for i, e in enumerate(out)]))
        batch = (_P2P_BATCH if source_order == 0 and field and not gradient else
                 _p2p_batch(source_order, field, in_plane, gradient))
        src.append(batch.replace("void P2P_batch(", f"void {pf}P2P_batch(", 1))
        first = 0
        for s, suffix in batch_kinds(source_order).items():   # for sources that only have the numbers of one order
            src.append(_p2p_batch(s, field, size=source_size(source_order), first=first).replace(
                "void P2P_batch(", f"void {pf}P2P_batch{suffix}(", 1))
            first += source_size(s)
    if plain and planar and source_order == 0 and field and not gradient:
        src.append(_fn(f"{pf}P2Pxy", "S", "F", ["(void)z;"] + _P2P_PLANAR.split("\n    ")))
        src.append(_P2P_BATCH_PLANAR.replace("void P2P_batchxy(", f"void {pf}P2P_batchxy(", 1))
    elif planar or not plain:
        from .kernel import power_law

        src += _any_p2p(near_kernel or power_law(1), language, source_order, field, gradient,
                        [""] * (not plain) + ["xy"] * bool(planar), in_plane, pf)
    for nm, a, b in names + extra + pnames:
        cases = "".join(f"        case {p}:\n            {pf}{nm}_{p}(x, y, z, {a}, {b});\n            break;\n"
                        for p in orders)
        src.append(f"void {pf}{nm}(double x, double y, double z, double * FMMGEN_RESTRICT {a}, "
                   f"double * FMMGEN_RESTRICT {b}, int order) {{\n    switch (order) {{\n{cases}    }}\n}}\n")

    os.makedirs(include_dir, exist_ok=True)
    os.makedirs(src_dir, exist_ok=True)
    hpath = os.path.join(include_dir, f"{name}.h")
    cpath = os.path.join(src_dir, f"{name}.{ext}")
    with open(hpath, "w") as f:
        f.write("\n".join(hdr) + "\n")
    text = "\n".join(src)
    with open(cpath, "w") as f:
        f.write(text)
    from .writer import _remove_split_files

    _remove_split_files(os.path.join(src_dir, name), ext, pf)
    sources = [cpath]
    for fname, code in chunks:
        sources.append(os.path.join(src_dir, f"{name}_{fname}.{ext}"))
        with open(sources[-1], "w") as f:
            f.write(f'#include "{name}.h"\n#include <math.h>\n\n' + code)
        text += code
    functions = [f"{pf}{nm}_{p}" for p in orders for nm in ("S2M", "M2M", "M2L", "L2L", "L2P", "M2P", "M2Lplain",
                                                              "M2Lrot", "M2Lrot_setup", "M2Lrot_apply")]
    if planar:
        functions += [f"{pf}{nm}_{p}" for p in orders for nm in ("S2Mxy", "M2Mxy", "M2Lxy", "L2Lxy", "L2Pxy", "M2Pxy")]
        functions += [f"{pf}P2Pxy", f"{pf}P2P_batchxy"]
    functions += [f"{pf}P2P_batch{v}{suffix}" for v in ["", "xy"][:1 + bool(planar)]
                  for suffix in batch_kinds(source_order).values()]
    functions += [f"{pf}{nm}" for nm in ("P2P", "P2P_batch", "S2M", "M2M", "M2L", "L2L", "L2P", "M2P", "M2Lplain",
                                         "M2Lrot")]
    if planar:
        functions += [f"{pf}{nm}xy" for nm in ("S2M", "M2M", "M2L", "L2L", "L2P", "M2P")]
    shaders = []
    if "vulkan" in targets:
        from .sh_vulkan import write_sh_vulkan

        shaders = write_sh_vulkan(name, orders, src_dir, pf, source_order, field, gradient, planar, half, near_kernel)
    return {"shaders": shaders, "header": hpath, "source": cpath, "sources": sources, "orders": orders,
            "unroll": unroll, "functions": functions, "lines": text.count("\n"), "bytes": len(text)}
