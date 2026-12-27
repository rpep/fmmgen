#include "kifmm.hpp"
#include "kifmm_tree.hpp"
#include "operators_kifmm.h"
#include "several.hpp"
#ifndef FMMGEN_VULKAN   // the Vulkan solver has its own stages, and only needs direct()
#include "fft_m2l.hpp"
#include "kifmm_operators.hpp"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace {

using kifmm::BLOCK;
using kifmm::SETS;

constexpr int NC = FMMGEN_KIFMM_COMPONENTS;
constexpr int NQ = FMMGEN_KIFMM_SOURCES * NC;        // numbers per source
constexpr int VALUES = NC * (int)kifmm::SETS;           // numbers per density, potential or component of the field
constexpr int SOURCE_ORDER = FMMGEN_KIFMM_SOURCE_ORDER;
constexpr int OUT = FMMGEN_KIFMM_OUTPUTS;            // potential, field and maybe the gradient of the field
constexpr bool WANT_GRADIENT = OUT > 4;

#ifdef FMMGEN_KIFMM_KINDS
constexpr int KINDS = FMMGEN_KIFMM_KINDS;   // several source orders
#else
constexpr int KINDS = 0;
#endif

#if FMMGEN_VECTORS > 1

static_assert(!WANT_GRADIENT, "the gradient is for one set of sources at a time");

/*! Several sets of charges or densities at the same points: the values, as real parts and then imaginary parts, of all
    sets next to each other. The sums below have the same layout. */
struct Sources { const double *x, *y, *z, *q; };

//! Rows first to last of the potential and three components of the field.
template <bool Potential, bool Field>
struct Rows { static constexpr int FIRST = Potential ? 0 : 1, COUNT = (Field ? 4 : 1) - FIRST; };

//! Add the products of n sources with the M complex coefficients of each row, if there are any rows.
template <int FIRST, int COUNT, int M>
inline void add_rows(size_t n, const double (*G)[BLOCK], const double *q, double *sum) {
  if constexpr (COUNT > 0) {
    const auto at = [G](int k, int m, int c, size_t j) { return G[((FIRST + k) * M + m) * NC + c][j]; };
    kifmm::add_products<NC, COUNT, M>(n, at, q, sum + FIRST * VALUES);
  }
}

//! As for a single set, further down.
template <bool Potential, bool Field, bool Gradient = false>
inline void evaluate(const Sources &from, size_t begin, size_t end, double x, double y, double z, double s, double *sum) {
  double G[4 * NC][BLOCK];
  for (size_t start = begin; start < end; start += BLOCK) {
    const size_t n = std::min(BLOCK, end - start);
    #pragma omp simd
    for (size_t j = 0; j < n; j++) {
      const double dx = x - from.x[start + j], dy = y - from.y[start + j], dz = z - from.z[start + j];
      const double r2 = dx*dx + dy*dy + dz*dz, apart = r2 > 0.0 ? 1.0 : 0.0;
      double g[2] = {0.0, 0.0}, f[2] = {0.0, 0.0};
      fmmgen_kifmm_kernel(std::sqrt(r2 + (1.0 - apart)), s, g, f);
      G[0][j] = apart * g[0]; G[NC][j] = dx * f[0]; G[2 * NC][j] = dy * f[0]; G[3 * NC][j] = dz * f[0];
      if (NC == 2) {
        G[1][j] = apart * g[1];
        G[NC + 1][j] = dx * f[1]; G[2 * NC + 1][j] = dy * f[1]; G[3 * NC + 1][j] = dz * f[1];
      }
    }
    add_rows<Rows<Potential, Field>::FIRST, Rows<Potential, Field>::COUNT, 1>(n, G, from.q + start * VALUES, sum);
  }
}

//! Particles, with the numbers of a source next to each other, each as in `Sources`.
struct Bodies {
  std::vector<double> x, y, z, q;
  explicit Bodies(size_t n) : x(n), y(n), z(n), q(n * NQ * SETS) {}
  //! Take the sources of body m from the layout of KIFMM::solve.
  void set(size_t m, const double *from, const double *scale) {
    for (int k = 0; k < NQ / NC; k++) for (int c = 0; c < NC; c++) for (size_t v = 0; v < SETS; v++)
      q[((m * (NQ / NC) + k) * NC + c) * SETS + v] = scale[k] * from[(k * SETS + v) * NC + c];
  }
};

//! Sources of several orders have the numbers of all of them, some of which may be 0.
template <bool Potential, bool Field, bool Gradient = false>
inline void evaluate(const Bodies &from, size_t begin, size_t end, double x, double y, double z, double s, double *sum,
                     uint32_t = 0) {
  if constexpr (NQ == NC && SOURCE_ORDER == 0) {
    evaluate<Potential, Field>(Sources{from.x.data(), from.y.data(), from.z.data(), from.q.data()}, begin, end, x, y, z, s,
                               sum);
  } else {
    double G[4 * NQ][BLOCK];
    for (size_t start = begin; start < end; start += BLOCK) {
      const size_t n = std::min(BLOCK, end - start);
      #pragma omp simd
      for (size_t j = 0; j < n; j++) {
        const double dx = x - from.x[start + j], dy = y - from.y[start + j], dz = z - from.z[start + j];
        const double r2 = dx*dx + dy*dy + dz*dz, apart = r2 > 0.0 ? 1.0 : 0.0;
        fmmgen_kifmm_coefficients(dx, dy, dz, std::sqrt(r2 + (1.0 - apart)), s, apart, apart, &G[0][j], BLOCK);
      }
      add_rows<Rows<Potential, Field>::FIRST, Rows<Potential, Field>::COUNT, NQ / NC>(n, G, &from.q[start * NQ * SETS], sum);
    }
  }
}

#else

//! Charges at points, or densities on a surface, as separate arrays. q[1] is only used if NC is 2.
struct Sources { const double *x, *y, *z, *q[2]; };

#if FMMGEN_KIFMM_OUTPUTS > 4
/*! Add the potential, the field and its gradient (xx, xy, xz, yy, yz, zz) of sources [begin, end) at (x, y, z) to
    `sum`, with the kernel s G(s r). A coincident source does not act. */
inline void evaluate_gradient(const Sources &from, size_t begin, size_t end, double x, double y, double z, double s,
                              double *sum) {
  double total[OUT * NC] = {};
  const double *const qr = from.q[0], *const qi = from.q[NC - 1];
  #pragma omp simd reduction(+:total)
  for (size_t j = begin; j < end; j++) {
    const double d[3] = {x - from.x[j], y - from.y[j], z - from.z[j]};
    const double r2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2], apart = r2 > 0.0 ? 1.0 : 0.0, r = std::sqrt(r2 + (1.0 - apart));
    double g[2] = {0.0, 0.0}, f[2] = {0.0, 0.0}, b[2] = {0.0, 0.0};
    fmmgen_kifmm_kernel(r, s, g, f);
    fmmgen_kifmm_bend(r, s, b);
    const double re = apart * qr[j], im = NC == 2 ? apart * qi[j] : 0.0, u = 1.0 / (r * r);
    for (int c = 0; c < NC; c++) {
      const double value = c ? g[0]*im + g[1]*re : g[0]*re - g[1]*im, slope = c ? f[0]*im + f[1]*re : f[0]*re - f[1]*im;
      const double bend = u * (c ? b[0]*im + b[1]*re : b[0]*re - b[1]*im);
      total[c] += value;
      total[NC + c] += d[0]*slope; total[2*NC + c] += d[1]*slope; total[3*NC + c] += d[2]*slope;
      total[4*NC + c] += slope + bend*d[0]*d[0]; total[5*NC + c] += bend*d[0]*d[1]; total[6*NC + c] += bend*d[0]*d[2];
      total[7*NC + c] += slope + bend*d[1]*d[1]; total[8*NC + c] += bend*d[1]*d[2];
      total[9*NC + c] += slope + bend*d[2]*d[2];
    }
  }
  for (int k = 0; k < OUT * NC; k++) sum[k] += total[k];
}
#endif

/*! Add the potential of sources [begin, end), and the field and its gradient if asked for, at
    (x, y, z) to `sum`, with the kernel s G(s r). A coincident source does not act. */
template <bool Potential, bool Field, bool Gradient = false>
inline void evaluate(const Sources &from, size_t begin, size_t end, double x, double y, double z, double s, double *sum) {
#if FMMGEN_KIFMM_OUTPUTS > 4
  if (Gradient) return evaluate_gradient(from, begin, end, x, y, z, s, sum);
#endif
  double pr = 0, pi = 0, xr = 0, xi = 0, yr = 0, yi = 0, zr = 0, zi = 0;
  const double *const qr = from.q[0], *const qi = from.q[NC - 1];
  #pragma omp simd reduction(+:pr, pi, xr, xi, yr, yi, zr, zi)
  for (size_t j = begin; j < end; j++) {
    const double dx = x - from.x[j], dy = y - from.y[j], dz = z - from.z[j];
    const double r2 = dx*dx + dy*dy + dz*dz, apart = r2 > 0.0 ? 1.0 : 0.0;
    double g[2] = {0.0, 0.0}, f[2] = {0.0, 0.0};
    fmmgen_kifmm_kernel(std::sqrt(r2 + (1.0 - apart)), s, g, f);
    const double a = apart * qr[j], b = NC == 2 ? apart * qi[j] : 0.0;
    if (Potential) pr += g[0]*a - g[1]*b;
    if (Potential && NC == 2) pi += g[0]*b + g[1]*a;
    if (!Field) continue;
    const double fr = f[0]*a - f[1]*b, fi = NC == 2 ? f[0]*b + f[1]*a : 0.0;
    xr += dx*fr; yr += dy*fr; zr += dz*fr;
    if (NC == 2) xi += dx*fi, yi += dy*fi, zi += dz*fi;
  }
  const double re[4] = {pr, xr, yr, zr}, im[4] = {pi, xi, yi, zi};
  for (int k = 0; k < (Field ? 4 : 1); k++) {
    sum[NC * k] += re[k];
    if (NC == 2) sum[NC * k + 1] += im[k];
  }
}

//! Particles, as one array per component.
struct Bodies {
  std::vector<double> x, y, z, q[NQ];
  explicit Bodies(size_t n) : x(n), y(n), z(n) { for (auto &v : q) v.resize(n); }
  void set(size_t m, const double *from, const double *scale) {
    for (int c = 0; c < NQ; c++) q[c][m] = scale[c / NC] * from[c];
  }
};

/*! The same for particles, which may be multipoles, instead of charges. kind: 0 if they have all of the numbers,
    or k for those that only have the numbers of the k-th source order. */
template <bool Potential, bool Field, bool Gradient = false, int Kind = 0>
inline void evaluate(const Bodies &from, size_t begin, size_t end, double x, double y, double z, double s, double *sum,
                     [[maybe_unused]] uint32_t kind = 0) {
  if constexpr (Kind < KINDS)
    if (kind != Kind) return evaluate<Potential, Field, Gradient, Kind + 1>(from, begin, end, x, y, z, s, sum, kind);
  if constexpr ((NQ == NC || Kind == 1) && SOURCE_ORDER == 0) {
    const Sources charges{from.x.data(), from.y.data(), from.z.data(), {from.q[0].data(), from.q[NC - 1].data()}};
    evaluate<Potential, Field, Gradient>(charges, begin, end, x, y, z, s, sum);
  } else {
    double total[OUT * NC] = {};
    #pragma omp simd reduction(+:total)
    for (size_t j = begin; j < end; j++) {
      const double dx = x - from.x[j], dy = y - from.y[j], dz = z - from.z[j];
      const double r2 = dx*dx + dy*dy + dz*dz, apart = r2 > 0.0 ? 1.0 : 0.0;
      double S[NQ], out[OUT * NC];
      for (int k = 0; k < NQ; k++) S[k] = apart * from.q[k][j];
#ifdef FMMGEN_KIFMM_KINDS
      fmmgen_kifmm_source_of(Kind, dx, dy, dz, std::sqrt(r2 + (1.0 - apart)), s, S, out);
#else
      fmmgen_kifmm_source(dx, dy, dz, std::sqrt(r2 + (1.0 - apart)), s, S, out);
#endif
      for (int k = Potential ? 0 : NC; k < (Gradient ? 10 : Field ? 4 : 1) * NC; k++) total[k] += out[k];
    }
    for (int k = Potential ? 0 : NC; k < (Gradient ? 10 : Field ? 4 : 1) * NC; k++) sum[k] += total[k];
  }
}

#endif

/*! Direct sum over bodies [begin, end) for a target at (x, y, z), all in units of s. The target is body `self`, or
    another point if that is NONE, on which a source exactly there does not act. kind: as for evaluate(). */
inline void direct_sum(const Bodies &from, size_t begin, size_t end, size_t self, double x, double y, double z, double s,
                       double *sum, [[maybe_unused]] uint32_t kind = 0) {
#ifdef FMMGEN_KIFMM_NEAR
  const bool separate = self == (size_t)-1;
  // The caller expects the units of the kernel s G(s r).
  double unit = s;
  for (int k = 0; k < SOURCE_ORDER; k++) unit *= s;
  double higher[NQ];   // a factor for the numbers of the orders above the first
  for (int k = 0; k < NQ; k++) higher[k] = KINDS ? std::pow(s, fmmgen_kifmm_source_orders[k] - SOURCE_ORDER) : 1.0;
#if FMMGEN_VECTORS > 1
  double G[4 * NQ][BLOCK];
  for (size_t start = begin; start < end; start += BLOCK) {
    const size_t n = std::min(BLOCK, end - start);
    #pragma omp simd
    for (size_t j = 0; j < n; j++) {
      const double dx = x - from.x[start + j], dy = y - from.y[start + j], dz = z - from.z[start + j];
      const bool skip = separate ? dx == 0.0 && dy == 0.0 && dz == 0.0 : start + j == self;
      const double factor = skip ? 0.0 : unit;
      fmmgen_kifmm_near_coefficients(s * (skip ? 1.0 : dx), s * dy, s * dz, factor, factor * s, &G[0][j], BLOCK);
    }
    if (KINDS) for (int k = 0; k < 4 * NQ; k++) for (size_t j = 0; j < n; j++) G[k][j] *= higher[k % NQ];
    add_rows<0, 4, NQ>(n, G, &from.q[start * NQ * SETS], sum);
  }
#else
  double total[OUT] = {};
  #pragma omp simd reduction(+:total)
  for (size_t j = begin; j < end; j++) {
    const double dx = x - from.x[j], dy = y - from.y[j], dz = z - from.z[j];
    const bool skip = separate ? dx == 0.0 && dy == 0.0 && dz == 0.0 : j == self;
    double S[NQ], out[OUT];
    for (int k = 0; k < NQ; k++) S[k] = higher[k] * from.q[k][j];
    fmmgen_kifmm_near(s * (skip ? 1.0 : dx), s * dy, s * dz, S, out);
    for (int k = 0; k < OUT; k++) total[k] += skip ? 0.0 : out[k];
  }
  sum[0] += unit * total[0];
  for (int k = 1; k < OUT; k++) sum[k] += unit * (k < 4 ? s : s * s) * total[k];
#endif
#else
  (void)self;
  evaluate<WANT_POTENTIAL, WANT_FIELD, WANT_GRADIENT>(from, begin, end, x, y, z, s, sum, kind);
#endif
}

//! Potential, field and its gradient at a target, times a factor each, in the layout of KIFMM::solve.
inline void store(const double *sum, double potential, double field, double gradient, double *F) {
  for (int k = 0; k < OUT; k++) for (int c = 0; c < NC; c++) for (size_t v = 0; v < SETS; v++)
    F[(k * SETS + v) * NC + c] = sum[(k * NC + c) * SETS + v] * (k == 0 ? potential : k < 4 ? field : gradient);
}

}  // namespace

void KIFMM::direct(const double *x, size_t n, const double *q, double *F, const double *y, size_t m) {
  const bool separate = y != nullptr;
  if (!y) y = x, m = n;
  Bodies all(n);
  double one[NQ / NC];
  std::fill(one, one + NQ / NC, 1.0);
  for (size_t i = 0; i < n; i++) {
    all.x[i] = x[3*i]; all.y[i] = x[3*i + 1]; all.z[i] = x[3*i + 2];
    all.set(i, q + NQ * SETS * i, one);
  }
  #pragma omp parallel for
  for (size_t i = 0; i < m; i++) {
    double sum[OUT * VALUES] = {};
    direct_sum(all, 0, n, separate ? (size_t)-1 : i, y[3*i], y[3*i + 1], y[3*i + 2], 1.0, sum);
    store(sum, 1.0, 1.0, 1.0, F + OUT * VALUES * i);
  }
}

#ifndef FMMGEN_VULKAN

using namespace kifmm;

namespace {

//! y (+)= scale A x, for a row-major A with `stride` columns.
#if FMMGEN_VECTORS > 1
template <int K>
void multiply_rows(const double *A, size_t stride, double scale, const double *x, double *y, bool add) {
  const auto at = [A, stride](int k, int, int c, size_t j) { return A[(k * stride + j) * NC + c]; };
  double sum[K * VALUES] = {};
  add_products<NC, K, 1>(stride, at, x, sum);
  for (int i = 0; i < K * VALUES; i++) y[i] = scale * sum[i] + (add ? y[i] : 0.0);
}

void multiply(const double *A, size_t rows, size_t stride, double scale, const double *x, double *y, bool add) {
  size_t i = 0;
  for (; i + 4 <= rows; i += 4) multiply_rows<4>(A + i * stride * NC, stride, scale, x, y + i * VALUES, add);
  for (; i < rows; i++) multiply_rows<1>(A + i * stride * NC, stride, scale, x, y + i * VALUES, add);
}
#else
void multiply(const double *A, size_t rows, size_t stride, double scale, const double *x, double *y, bool add) {
  for (size_t i = 0; i < rows; i++) {
    const double *a = A + i * stride * NC;
    double re = 0.0, im = 0.0;
    if (NC == 1) {
      #pragma omp simd reduction(+:re)
      for (size_t j = 0; j < stride; j++) re += a[j] * x[j];
    } else {
      #pragma omp simd reduction(+:re, im)
      for (size_t j = 0; j < stride; j++) {
        re += a[2*j] * x[2*j] - a[2*j + 1] * x[2*j + 1];
        im += a[2*j] * x[2*j + 1] + a[2*j + 1] * x[2*j];
      }
    }
    y[NC * i] = scale * re + (add ? y[NC * i] : 0.0);
    if (NC == 2) y[NC * i + 1] = scale * im + (add ? y[NC * i + 1] : 0.0);
  }
}
#endif

}  // namespace

struct KIFMM::Impl {
  Octree tree;
  Lists lists;
  bool far = false;
  std::unique_ptr<Operators<double>> op;
  std::unique_ptr<FftM2L<NC>> m2l;
  Bodies bodies;
  std::vector<std::vector<double>> surfaces[2];   // x, y, z per level, of the inner and the outer surface
  std::vector<double> up, down;             // per cell: densities, check potentials

  Impl(const double *x, size_t n, size_t ncrit, size_t order, const double *y, size_t count,
       const std::vector<size_t> &counts)
      : tree(build_octree(x, n, ncrit, y, count, counts)), bodies(n) {
    lists = build_lists(tree, 6 * ((uint32_t)order - 1) * ((uint32_t)order - 1) + 2);
    for (size_t m = 0; m < n; m++) {
      bodies.x[m] = tree.body[m][0]; bodies.y[m] = tree.body[m][1]; bodies.z[m] = tree.body[m][2];
    }
    far = !lists.families.empty() || !lists.cells.empty() || !lists.far.values.empty();
    if (!far) return;
    std::vector<double> scales{1.0};
    if (!FMMGEN_KIFMM_HOMOGENEOUS) {
      scales.clear();
      for (uint32_t l = FAR_LEVEL; l <= tree.depth(); l++) scales.push_back(std::ldexp(tree.H, -(int)l));
    }
    op.reset(new Operators<double>((uint32_t)order, scales));
    const size_t stride = op->stride;
    for (int s = 0; s < 2; s++) for (uint32_t l = 0; l <= tree.depth(); l++) {
      std::vector<double> xyz(3 * stride, 0.0);
      for (size_t k = 0; k < op->surface; k++) for (int d = 0; d < 3; d++)
        xyz[d * stride + k] = (s ? OUTER : INNER) * std::ldexp(op->points[4*k + d], -(int)l);
      surfaces[s].push_back(xyz);
    }
    up.assign(tree.cells.size() * stride * VALUES, 0.0);
    down.resize(up.size());
    if (!lists.families.empty())
      m2l.reset(new FftM2L<NC>(order, op->surface_to_lattice, tree, lists.families, std::move(op->factors),
                               FMMGEN_KIFMM_HOMOGENEOUS));
  }

  size_t set_of(uint32_t level) const { return FMMGEN_KIFMM_HOMOGENEOUS ? 0 : level - FAR_LEVEL; }
  const double *matrix(uint32_t level, uint32_t slot) const {
    return &op->matrices[set_of(level)][(size_t)slot * op->surface * op->stride * NC];
  }
  double *row(std::vector<double> &v, size_t cell) const { return &v[cell * op->stride * VALUES]; }

  //! Position of a body, or point of a surface, seen from the centre of another cell.
  double shift(uint32_t from, uint32_t to, int d) const { return tree.cells[from].centre(d) - tree.cells[to].centre(d); }

  //! Potential of the bodies of `leaf` on a surface of `cell`.
  void to_surface(uint32_t leaf, uint32_t cell, int which, double *check) const {
    const double *at = surfaces[which][tree.cells[cell].level].data();
    const double s[3] = {shift(cell, leaf, 0), shift(cell, leaf, 1), shift(cell, leaf, 2)};
    for (uint32_t i = 0; i < tree.kinds; i++) {
      const Span from = tree.part(leaf, i);
      for (size_t k = 0; k < op->surface; k++)
        evaluate<true, false>(bodies, from.begin, from.end, at[k] + s[0], at[op->stride + k] + s[1],
                              at[2 * op->stride + k] + s[2], tree.H, check + VALUES * k, tree.kind(i));
    }
  }

  //! Potential and field of densities on a surface of `cell` at the bodies of `leaf`. parts: scratch for them.
  void to_points(uint32_t cell, uint32_t leaf, int which, const double *density, std::vector<double> *parts,
                 std::vector<double> &out) const {
    const size_t n = op->surface, stride = op->stride;
    const double *at = surfaces[which][tree.cells[cell].level].data();
#if FMMGEN_VECTORS > 1
    (void)parts;
    const Sources from{at, at + stride, at + 2 * stride, density};
#else
    Sources from{at, at + stride, at + 2 * stride, {density, density}};
    if (NC == 2) for (int c = 0; c < 2; c++) {
      for (size_t k = 0; k < n; k++) parts[c][k] = density[2*k + c];
      from.q[c] = parts[c].data();
    }
#endif
    const Span to = tree.cells[leaf].targets;
    const double s[3] = {shift(leaf, cell, 0), shift(leaf, cell, 1), shift(leaf, cell, 2)};
    for (uint32_t m = to.begin; m < to.end; m++)
      evaluate<WANT_POTENTIAL, WANT_FIELD, WANT_GRADIENT>(from, 0, n, tree.target[m][0] + s[0], tree.target[m][1] + s[1], tree.target[m][2] + s[2], tree.H,
                     &out[(size_t)OUT * VALUES * (m - to.begin)]);
  }

  void upward() {
    #pragma omp parallel
    {
      std::vector<double> check(op->stride * VALUES), half(op->stride * VALUES);
      #pragma omp for schedule(dynamic, 8)
      for (size_t i = 0; i < lists.sources.size(); i++) {
        const uint32_t c = lists.sources[i], level = tree.cells[c].level;
        if (level < FAR_LEVEL) continue;
        std::fill(check.begin(), check.end(), 0.0);
        to_surface(c, c, 1, check.data());
        multiply(matrix(level, UP_FIRST), op->surface, op->stride, 1.0, check.data(), half.data(), false);
        multiply(matrix(level, UP_SECOND), op->surface, op->stride, tree.cells[c].h(), half.data(), row(up, c), false);
      }
      for (uint32_t level = tree.depth(); level-- > FAR_LEVEL;) {
        #pragma omp for schedule(dynamic, 8)
        for (uint32_t c = tree.levels[level]; c < tree.levels[level + 1]; c++) {
          const OctreeCell &cell = tree.cells[c];
          if (cell.leaf() || !cell.bodies.size()) continue;
          std::fill(row(up, c), row(up, c) + op->stride * VALUES, 0.0);
          for (uint32_t o = 0; o < 8; o++)
            if (tree.cells[cell.child + o].bodies.size())
              multiply(matrix(level, M2M + o), op->surface, op->stride, 1.0, row(up, cell.child + o), row(up, c), true);
        }
      }
    }
  }

  void downward() {
    #pragma omp parallel
    {
      #pragma omp for schedule(dynamic)
      for (size_t i = 0; i < lists.cells.size(); i++)
        for (uint32_t j = lists.local.offsets[i]; j < lists.local.offsets[i + 1]; j++)
          to_surface(lists.local.values[j], lists.cells[i], 0, row(down, lists.cells[i]));
      for (uint32_t level = FAR_LEVEL; level < tree.depth(); level++) {
        #pragma omp for schedule(dynamic, 8)
        for (uint32_t c = tree.levels[level]; c < tree.levels[level + 1]; c++) {
          const OctreeCell &cell = tree.cells[c];
          if (cell.leaf() || !cell.targets.size()) continue;
          for (uint32_t o = 0; o < 8; o++)
            if (tree.cells[cell.child + o].targets.size())
              multiply(matrix(level, L2L + o), op->surface, op->stride, 1.0, row(down, c), row(down, cell.child + o), true);
        }
      }
    }
  }

  void solve(const double *q, double *F) {
    const size_t n = tree.original.size();
    // In units of H, a source of order s has a factor H^-s: keep that of the lowest order for the results.
    double scale[NQ / NC];
    for (int k = 0; k < NQ / NC; k++) scale[k] = std::pow(tree.H, SOURCE_ORDER - fmmgen_kifmm_source_orders[k]);
    #pragma omp parallel for
    for (size_t m = 0; m < n; m++)
      bodies.set(m, q + NQ * SETS * tree.original[m], scale);
    if (far) {
      #pragma omp parallel for
      for (size_t i = 0; i < down.size(); i++) down[i] = 0.0;
      upward();
      // The matrices are for the kernel s G(s r), where s is the cell's half-width.
      if (m2l) m2l->run(up, down, op->stride * VALUES, [](uint32_t level) { return std::ldexp(1.0, (int)level); }, SETS);
      downward();
    }

    // The kernel is H G(H d), and all derivatives are with respect to d = r / H.
    const double potential = std::pow(tree.H, -1 - SOURCE_ORDER), field = potential / tree.H, gradient = field / tree.H;
    #pragma omp parallel
    {
      const size_t values = far ? op->stride * VALUES : 0;
      std::vector<double> half(values), density(values), parts[2], out;
      for (auto &v : parts) v.resize(values);
      #pragma omp for schedule(dynamic, 4)
      for (size_t i = 0; i < lists.leaves.size(); i++) {
        const uint32_t leaf = lists.leaves[i], level = tree.cells[leaf].level;
        const Span to = tree.cells[leaf].targets;
        out.assign((size_t)OUT * VALUES * to.size(), 0.0);
        for (uint32_t j = lists.near.offsets[i]; j < lists.near.offsets[i + 1]; j++) {
          const uint32_t from = lists.near.values[j];
          const double s[3] = {shift(leaf, from, 0), shift(leaf, from, 1), shift(leaf, from, 2)};
          for (uint32_t k = 0; k < tree.kinds; k++) {
            const Span span = tree.part(from, k);
            for (uint32_t m = to.begin; m < to.end; m++)
              direct_sum(bodies, span.begin, span.end, tree.separate ? (size_t)-1 : m, tree.target[m][0] + s[0],
                         tree.target[m][1] + s[1], tree.target[m][2] + s[2], tree.H,
                         &out[(size_t)OUT * VALUES * (m - to.begin)], tree.kind(k));
          }
        }
        for (uint32_t j = lists.far.offsets[i]; far && j < lists.far.offsets[i + 1]; j++)
          to_points(lists.far.values[j], leaf, 0, row(up, lists.far.values[j]), parts, out);
        if (far && level >= FAR_LEVEL) {
          multiply(matrix(level, DOWN_FIRST), op->surface, op->stride, 1.0, row(down, leaf), half.data(), false);
          multiply(matrix(level, DOWN_SECOND), op->surface, op->stride, tree.cells[leaf].h(), half.data(), density.data(),
                   false);
          to_points(leaf, leaf, 1, density.data(), parts, out);
        }
        for (uint32_t m = to.begin; m < to.end; m++)
          store(&out[(size_t)OUT * VALUES * (m - to.begin)], potential, field, gradient,
                F + (size_t)OUT * VALUES * tree.target_original[m]);
      }
    }
  }
};

KIFMM::KIFMM(const double *x, size_t n, size_t ncrit, size_t order, const double *y, size_t m,
             const std::vector<size_t> &counts)
    : impl(new Impl(x, n, ncrit, order, y, m, counts)) {}
KIFMM::~KIFMM() = default;
void KIFMM::solve(const double *q, double *F) { impl->solve(q, F); }
double KIFMM::shortest_far() const { return kifmm::shortest_far(impl->tree, impl->lists); }

#endif
