// FMM by interpolation ("black-box" FMM, Fong and Darve, J. Comput. Phys. 228, 8712, 2009), on evenly
// spaced points so that M2L is a convolution (Blanchard, Coulaud and Darve, 2015).
//
// In a cell, G(x, y) is replaced by the polynomial in x and y that matches it on a grid of p^3 points. A
// cell's sources then act as charges on its grid, and all that M2L needs is G between grids.
#include "interpolation.hpp"
#include "fft_m2l.hpp"
#include "operators_interpolation.h"

#include <array>
#include <cmath>
#include <numeric>

using namespace kifmm;

namespace {

constexpr size_t NS = FMMGEN_INTERPOLATION_SOURCES, SO = FMMGEN_INTERPOLATION_SOURCE_ORDER;
constexpr size_t OUT = FMMGEN_INTERPOLATION_OUTPUTS;     // potential, field and maybe the gradient of the field
constexpr size_t AT_TARGETS = OUT > 4 ? 3 : 2;           // derivatives of the interpolating polynomials, from the 0th
constexpr size_t DERIVATIVES = SO + 1 > AT_TARGETS ? SO + 1 : AT_TARGETS;
constexpr bool wanted(size_t k) { return k == 0 ? WANT_POTENTIAL : k < 4 ? WANT_FIELD : true; }
#ifdef FMMGEN_INTERPOLATION_KINDS
constexpr int KINDS = FMMGEN_INTERPOLATION_KINDS;   // several source orders
constexpr int kind_orders[] = FMMGEN_INTERPOLATION_KIND_ORDERS;
#else
constexpr int KINDS = 0;
constexpr int kind_orders[] = {FMMGEN_INTERPOLATION_SOURCE_ORDER};
#define fmmgen_interpolation_sources_of(kind, ...) fmmgen_interpolation_sources(__VA_ARGS__)
#define fmmgen_interpolation_potential_of_kind(kind, ...) fmmgen_interpolation_potential(__VA_ARGS__)
#endif

//! Particles, as one array per component.
struct Bodies {
  std::vector<double> x, y, z, q[NS];
  explicit Bodies(size_t n) : x(n), y(n), z(n) { for (auto &v : q) v.resize(n); }

  //! Add the potential and field of particles [begin, end) at (px, py, pz) to `sum`. With SKIP, particles
  //! exactly there do not act. kind: 0 if they have all of the numbers, or k for those of the k-th source order.
  template <bool SKIP, int KIND = 0>
  void act(size_t begin, size_t end, double px, double py, double pz, double *sum,
           [[maybe_unused]] uint32_t kind = 0) const {
    if constexpr (KIND < KINDS) if (kind != KIND) return act<SKIP, KIND + 1>(begin, end, px, py, pz, sum, kind);
    double total[OUT] = {};
    #pragma omp simd reduction(+:total)
    for (size_t j = begin; j < end; j++) {
      double S[NS], f[OUT];
      for (size_t k = 0; k < NS; k++) S[k] = q[k][j];
      const double dx = px - x[j], dy = py - y[j], dz = pz - z[j];
      fmmgen_interpolation_sources_of(KIND, dx, dy, dz, S, f);
      const bool acts = !SKIP || dx != 0.0 || dy != 0.0 || dz != 0.0;
      for (size_t k = 0; k < OUT; k++) if (wanted(k)) total[k] += acts ? f[k] : 0.0;
    }
    for (size_t k = 0; k < OUT; k++) sum[k] += total[k];
  }

  template <int KIND = 0>
  double potential(size_t begin, size_t end, double px, double py, double pz, [[maybe_unused]] uint32_t kind) const {
    if constexpr (KIND < KINDS) if (kind != KIND) return potential<KIND + 1>(begin, end, px, py, pz, kind);
    double a = 0;
    #pragma omp simd reduction(+:a)
    for (size_t j = begin; j < end; j++) {
      double S[NS];
      for (size_t k = 0; k < NS; k++) S[k] = q[k][j];
      a += fmmgen_interpolation_potential_of_kind(KIND, px - x[j], py - y[j], pz - z[j], S);
    }
    return a;
  }
};

/*! Interpolation on `p` evenly spaced points from -1 to 1. */
struct Interpolation {
  size_t p;
  std::vector<double> node, weight;

  explicit Interpolation(size_t order) : p(order), node(p), weight(p, 1.0) {
    for (size_t i = 0; i < p; i++) node[i] = 2.0 * (double)i / (double)(p - 1) - 1.0;
    for (size_t i = 0; i < p; i++) for (size_t j = 0; j < p; j++) if (i != j) weight[i] /= node[i] - node[j];
  }

  //! out[d p + i]: derivative d at t of the polynomial that is 1 at point i and 0 at the others.
  template <size_t D>
  void evaluate(double t, double *out) const {
    // Products of (t + e - node), as power series in e.
    std::array<double, D> before{}, after[33];
    after[p] = {};
    after[p][0] = 1.0;
    for (size_t i = p; i-- > 0;)
      for (size_t d = 0; d < D; d++) after[i][d] = after[i + 1][d] * (t - node[i]) + (d ? after[i + 1][d - 1] : 0.0);
    before[0] = 1.0;
    for (size_t i = 0; i < p; i++) {
      double factorial = weight[i];
      for (size_t d = 0; d < D; d++) {
        double sum = 0.0;
        for (size_t k = 0; k <= d; k++) sum += before[k] * after[i + 1][d - k];
        out[d * p + i] = factorial * sum;
        factorial *= (double)(d + 1);
      }
      for (size_t d = D; d-- > 0;) before[d] = before[d] * (t - node[i]) + (d ? before[d - 1] : 0.0);
    }
  }
};

/*! Apply a p x p matrix along each axis of a grid, given as [input][output] per axis, and add the
    result to `out`. scratch: 2 p^3 numbers. */
void apply(size_t p, const std::array<const double *, 3> &zyx, const double *in, double *scratch, double *out) {
  const size_t p2 = p * p;
  // Each step takes the slowest axis and makes it the fastest, so three restore the order.
  for (int step = 0; step < 3; step++) {
    double *to = step == 2 ? out : scratch + step * p * p2;
    if (step < 2) std::fill(to, to + p * p2, 0.0);
    for (size_t r = 0; r < p2; r++) for (size_t i = 0; i < p; i++) {
      const double value = in[i * p2 + r], *row = zyx[step] + i * p;
      double *__restrict line = to + r * p;
      #pragma omp simd
      for (size_t j = 0; j < p; j++) line[j] += value * row[j];
    }
    in = to;
  }
}

}  // namespace

void InterpolationFMM::direct(const double *x, size_t n, const double *q, double *F, const double *y, size_t m) {
  Bodies all(n);
  for (size_t i = 0; i < n; i++) {
    all.x[i] = x[3*i]; all.y[i] = x[3*i + 1]; all.z[i] = x[3*i + 2];
    for (size_t k = 0; k < NS; k++) all.q[k][i] = q[NS*i + k];
  }
  #pragma omp parallel for
  for (size_t i = 0; i < (y ? m : n); i++) {
    double sum[OUT] = {};
    if (y) {
      all.act<true>(0, n, y[3*i], y[3*i + 1], y[3*i + 2], sum);
    } else {
      all.act<false>(0, i, x[3*i], x[3*i + 1], x[3*i + 2], sum);
      all.act<false>(i + 1, n, x[3*i], x[3*i + 1], x[3*i + 2], sum);
    }
    std::copy(sum, sum + OUT, F + OUT*i);
  }
}

struct InterpolationFMM::Impl {
  Octree tree;
  Lists lists;
  bool far = false;
  size_t p, p2, p3;
  Interpolation nodes;
  Bodies bodies;                       // relative to the centres of their leaves
  std::vector<std::array<double, 3>> targets;   // likewise
  std::vector<double> to_parent[2], to_child[2];   // along one axis, for the lower and the upper child
  std::unique_ptr<FftM2L<1>> m2l;
  std::vector<double> up, down;        // per cell, at its points [z][y][x]: charges, and potentials

  Impl(const double *x, size_t n, size_t ncrit, size_t order, const double *y, size_t count,
       const std::vector<size_t> &counts)
      : tree(build_octree(x, n, ncrit, y, count, counts)), p(order), p2(p * p), p3(p2 * p), nodes(p), bodies(n) {
    lists = build_lists(tree, (uint32_t)p3);
    for (size_t m = 0; m < n; m++) {
      bodies.x[m] = tree.H * tree.body[m][0]; bodies.y[m] = tree.H * tree.body[m][1]; bodies.z[m] = tree.H * tree.body[m][2];
    }
    targets = tree.target;
    for (auto &t : targets) for (double &v : t) v *= tree.H;
    far = !lists.families.empty() || !lists.cells.empty() || !lists.far.values.empty();
    if (!far) return;
    for (int side = 0; side < 2; side++) {
      to_parent[side].resize(p2);
      to_child[side].resize(p2);
      for (size_t i = 0; i < p; i++) nodes.evaluate<1>(0.5 * nodes.node[i] + (side ? 0.5 : -0.5), &to_parent[side][i * p]);
      for (size_t i = 0; i < p2; i++) to_child[side][i] = to_parent[side][i % p * p + i / p];
    }
    up.assign(tree.cells.size() * p3, 0.0);
    down.resize(up.size());
    if (lists.families.empty()) return;

    std::vector<double> scales{1.0};
    if (!FMMGEN_INTERPOLATION_HOMOGENEOUS) {
      scales.clear();
      for (uint32_t l = FAR_LEVEL; l <= tree.depth(); l++) scales.push_back(half_width(l));
    }
    std::vector<std::vector<double>> factors(scales.size());
    for (size_t i = 0; i < scales.size(); i++)
      make_factors(p, p + 1, 2.0 / (double)(p - 1), [s = scales[i]](double dx, double dy, double dz) {
        return Complex(fmmgen_interpolation_kernel(s * dx, s * dy, s * dz));
      }, factors[i]);
    std::vector<uint32_t> points(p3);
    std::iota(points.begin(), points.end(), 0u);
    m2l.reset(new FftM2L<1>(p, points, tree, lists.families, std::move(factors), FMMGEN_INTERPOLATION_HOMOGENEOUS));
  }

  double half_width(uint32_t level) const { return std::ldexp(tree.H, -(int)level); }
  double *charges(uint32_t cell) { return &up[cell * p3]; }
  double *potentials(uint32_t cell) { return &down[cell * p3]; }

  //! The centre of one cell seen from that of another.
  double shift(uint32_t from, uint32_t to, int d) const {
    return tree.H * (tree.cells[from].centre(d) - tree.cells[to].centre(d));
  }

  //! Move the sources of a leaf to its points. l: scratch for the interpolating polynomials.
  void p2m(uint32_t leaf, double *l) {
    const Span span = tree.cells[leaf].bodies;
    const double inverse = 1.0 / half_width(tree.cells[leaf].level);
    double *M = charges(leaf);
    std::fill(M, M + p3, 0.0);
    double *axis[3] = {l, l + DERIVATIVES * p, l + 2 * DERIVATIVES * p};
    uint32_t kind = 0;
    for (uint32_t m = span.begin; m < span.end; m++) {
      while (tree.kinds > 1 && m >= tree.part(leaf, kind).end) kind++;
      nodes.evaluate<SO + 1>(inverse * bodies.x[m], axis[0]);
      nodes.evaluate<SO + 1>(inverse * bodies.y[m], axis[1]);
      nodes.evaluate<SO + 1>(inverse * bodies.z[m], axis[2]);
      for (size_t k = 0; k < NS; k++) {
        if (tree.kinds > 1 && fmmgen_interpolation_source_orders[k] != kind_orders[kind]) continue;
        // The source multiplies a derivative with respect to the target, so to minus its own position.
        const int *n = fmmgen_interpolation_derivatives[k];
        const double q = bodies.q[k][m] * std::pow(-inverse, fmmgen_interpolation_source_orders[k]);
        const double *lx = axis[0] + n[0] * p, *ly = axis[1] + n[1] * p, *lz = axis[2] + n[2] * p;
        for (size_t z = 0; z < p; z++) for (size_t y = 0; y < p; y++) {
          const double w = q * lz[z] * ly[y];
          double *__restrict line = M + (z * p + y) * p;
          #pragma omp simd
          for (size_t i = 0; i < p; i++) line[i] += w * lx[i];
        }
      }
    }
  }

  //! Interpolate the potential of a leaf at its particles, with its derivatives.
  void l2p(uint32_t leaf, double *l, double *out) {
    const Span span = tree.cells[leaf].targets;
    const double inverse = 1.0 / half_width(tree.cells[leaf].level), *L = potentials(leaf);
    double *lx = l, *ly = l + AT_TARGETS * p, *lz = l + 2 * AT_TARGETS * p;
    for (uint32_t m = span.begin; m < span.end; m++, out += OUT) {
      nodes.evaluate<AT_TARGETS>(inverse * targets[m][0], lx);
      nodes.evaluate<AT_TARGETS>(inverse * targets[m][1], ly);
      nodes.evaluate<AT_TARGETS>(inverse * targets[m][2], lz);
      if constexpr (OUT > 4) {
        interpolate_gradient(L, lx, ly, lz, inverse, out);
        continue;
      }
      double sum[4] = {};
      for (size_t z = 0; z < p; z++) {
        double value = 0.0, dx = 0.0, dy = 0.0;
        for (size_t y = 0; y < p; y++) {
          const double *line = L + (z * p + y) * p;
          double a = 0.0, b = 0.0;
          #pragma omp simd reduction(+:a, b)
          for (size_t i = 0; i < p; i++) { a += lx[i] * line[i]; if (WANT_FIELD) b += lx[p + i] * line[i]; }
          value += ly[y] * a;
          if (WANT_FIELD) dx += ly[y] * b, dy += ly[p + y] * a;
        }
        sum[0] += lz[z] * value; sum[1] += lz[z] * dx; sum[2] += lz[z] * dy; sum[3] += lz[p + z] * value;
      }
      if (WANT_POTENTIAL) out[0] += sum[0];
      for (int d = 1; WANT_FIELD && d < 4; d++) out[d] -= inverse * sum[d];
    }
  }

  //! The same with the gradient of the field.
  void interpolate_gradient(const double *L, const double *lx, const double *ly, const double *lz, double inverse,
                            double *out) const {
    double sum[10] = {};
    for (size_t z = 0; z < p; z++) {
      double t[6] = {};   // 1, x, y, xx, xy, yy derivatives
      for (size_t y = 0; y < p; y++) {
        const double *line = L + (z * p + y) * p;
        double a = 0.0, b = 0.0, c = 0.0;
        #pragma omp simd reduction(+:a, b, c)
        for (size_t i = 0; i < p; i++) { a += lx[i] * line[i]; b += lx[p + i] * line[i]; c += lx[2*p + i] * line[i]; }
        t[0] += ly[y] * a; t[1] += ly[y] * b; t[2] += ly[p + y] * a;
        t[3] += ly[y] * c; t[4] += ly[p + y] * b; t[5] += ly[2*p + y] * a;
      }
      const double v = lz[z], d = lz[p + z], dd = lz[2*p + z];
      sum[0] += v * t[0]; sum[1] += v * t[1]; sum[2] += v * t[2]; sum[3] += d * t[0];
      sum[4] += v * t[3]; sum[5] += v * t[4]; sum[6] += d * t[1]; sum[7] += v * t[5]; sum[8] += d * t[2]; sum[9] += dd * t[0];
    }
    out[0] += sum[0];
    for (int k = 1; k < 10; k++) out[k] -= (k < 4 ? inverse : inverse * inverse) * sum[k];
  }

  //! Potential of the sources of `leaf` at the points of `cell`.
  void p2l(uint32_t leaf, uint32_t cell) {
    const double h = half_width(tree.cells[cell].level);
    const double s[3] = {shift(cell, leaf, 0), shift(cell, leaf, 1), shift(cell, leaf, 2)};
    double *L = potentials(cell);
    for (uint32_t i = 0; i < tree.kinds; i++) {
      const Span from = tree.part(leaf, i);
      for (size_t k = 0; k < p3; k++)
        L[k] += bodies.potential(from.begin, from.end, h * nodes.node[k % p] + s[0], h * nodes.node[k / p % p] + s[1],
                                 h * nodes.node[k / p2] + s[2], tree.kind(i));
    }
  }

  //! Potential and field of the charges at the points of `cell` at one particle, relative to its centre.
  void m2p(uint32_t cell, double x, double y, double z, double *out) {
    const double h = half_width(tree.cells[cell].level), *M = charges(cell);
    double total[OUT] = {};
    for (size_t k = 0; k < p2; k++) {
      const double dy = y - h * nodes.node[k % p], dz = z - h * nodes.node[k / p];
      #pragma omp simd reduction(+:total)
      for (size_t i = 0; i < p; i++) {
        double f[OUT];
        fmmgen_interpolation_charge(x - h * nodes.node[i], dy, dz, &M[k * p + i], f);
        for (size_t j = 0; j < OUT; j++) if (wanted(j)) total[j] += f[j];
      }
    }
    for (size_t j = 0; j < OUT; j++) out[j] += total[j];
  }

  std::array<const double *, 3> axes(const std::vector<double> *matrix, uint32_t octant) const {
    return {matrix[octant >> 2].data(), matrix[(octant >> 1) & 1].data(), matrix[octant & 1].data()};
  }

  void upward() {
    #pragma omp parallel
    {
      std::vector<double> l(3 * DERIVATIVES * p), scratch(2 * p3);
      #pragma omp for schedule(dynamic, 8)
      for (size_t i = 0; i < lists.sources.size(); i++)
        if (tree.cells[lists.sources[i]].level >= FAR_LEVEL) p2m(lists.sources[i], l.data());
      for (uint32_t level = tree.depth(); level-- > FAR_LEVEL;) {
        #pragma omp for schedule(dynamic, 8)
        for (uint32_t c = tree.levels[level]; c < tree.levels[level + 1]; c++) {
          const OctreeCell &cell = tree.cells[c];
          if (cell.leaf() || !cell.bodies.size()) continue;
          std::fill(charges(c), charges(c) + p3, 0.0);
          for (uint32_t o = 0; o < 8; o++)
            if (tree.cells[cell.child + o].bodies.size())
              apply(p, axes(to_parent, o), charges(cell.child + o), scratch.data(), charges(c));
        }
      }
    }
  }

  void downward() {
    #pragma omp parallel
    {
      std::vector<double> scratch(2 * p3);
      #pragma omp for schedule(dynamic)
      for (size_t i = 0; i < lists.cells.size(); i++)
        for (uint32_t j = lists.local.offsets[i]; j < lists.local.offsets[i + 1]; j++)
          p2l(lists.local.values[j], lists.cells[i]);
      for (uint32_t level = FAR_LEVEL; level < tree.depth(); level++) {
        #pragma omp for schedule(dynamic, 8)
        for (uint32_t c = tree.levels[level]; c < tree.levels[level + 1]; c++) {
          const OctreeCell &cell = tree.cells[c];
          if (cell.leaf() || !cell.targets.size()) continue;
          for (uint32_t o = 0; o < 8; o++)
            if (tree.cells[cell.child + o].targets.size())
              apply(p, axes(to_child, o), potentials(c), scratch.data(), potentials(cell.child + o));
        }
      }
    }
  }

  void solve(const double *q, double *F) {
    const size_t n = tree.original.size();
    #pragma omp parallel for
    for (size_t m = 0; m < n; m++)
      for (size_t k = 0; k < NS; k++) bodies.q[k][m] = q[NS * (size_t)tree.original[m] + k];
    if (far) {
      #pragma omp parallel for
      for (size_t i = 0; i < down.size(); i++) down[i] = 0.0;
      upward();
      if (m2l) m2l->run(up, down, p3, [&](uint32_t level) {
        return FMMGEN_INTERPOLATION_HOMOGENEOUS ? std::pow(half_width(level), FMMGEN_INTERPOLATION_DEGREE) : 1.0;
      });
      downward();
    }
    #pragma omp parallel
    {
      std::vector<double> l(3 * AT_TARGETS * p), out;
      #pragma omp for schedule(dynamic, 4)
      for (size_t i = 0; i < lists.leaves.size(); i++) {
        const uint32_t leaf = lists.leaves[i];
        const Span to = tree.cells[leaf].targets;
        out.assign(OUT * to.size(), 0.0);
        for (uint32_t j = lists.near.offsets[i]; j < lists.near.offsets[i + 1]; j++) {
          const uint32_t from = lists.near.values[j];
          const Span span = tree.cells[from].bodies;
          const double s[3] = {shift(leaf, from, 0), shift(leaf, from, 1), shift(leaf, from, 2)};
          for (uint32_t m = to.begin; m < to.end; m++) {
            const double x = targets[m][0] + s[0], y = targets[m][1] + s[1], z = targets[m][2] + s[2];
            double *sum = &out[OUT * (m - to.begin)];
            if (tree.separate) {
              for (uint32_t k = 0; k < tree.kinds; k++) {
                const Span part = tree.part(from, k);
                bodies.act<true>(part.begin, part.end, x, y, z, sum, tree.kind(k));
              }
            } else if (from == leaf) {   // all but itself
              bodies.act<false>(span.begin, m, x, y, z, sum);
              bodies.act<false>(m + 1, span.end, x, y, z, sum);
            } else {
              bodies.act<false>(span.begin, span.end, x, y, z, sum);
            }
          }
        }
        for (uint32_t j = lists.far.offsets[i]; far && j < lists.far.offsets[i + 1]; j++) {
          const uint32_t from = lists.far.values[j];
          const double s[3] = {shift(leaf, from, 0), shift(leaf, from, 1), shift(leaf, from, 2)};
          for (uint32_t m = to.begin; m < to.end; m++)
            m2p(from, targets[m][0] + s[0], targets[m][1] + s[1], targets[m][2] + s[2], &out[OUT * (m - to.begin)]);
        }
        if (far && tree.cells[leaf].level >= FAR_LEVEL) l2p(leaf, l.data(), out.data());
        for (uint32_t m = to.begin; m < to.end; m++)
          std::copy_n(&out[OUT * (m - to.begin)], OUT, F + OUT * (size_t)tree.target_original[m]);
      }
    }
  }
};

InterpolationFMM::InterpolationFMM(const double *x, size_t n, size_t ncrit, size_t order, const double *y, size_t m,
                                   const std::vector<size_t> &counts)
    : impl(new Impl(x, n, ncrit, order, y, m, counts)) {}
InterpolationFMM::~InterpolationFMM() = default;
void InterpolationFMM::solve(const double *q, double *F) { impl->solve(q, F); }
double InterpolationFMM::shortest_far() const { return kifmm::shortest_far(impl->tree, impl->lists); }
