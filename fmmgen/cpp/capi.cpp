// C interface to the tree code, for fmmgen.runtime (which loads it with ctypes).
//
// One library is built per kernel, order and set of options. The operator
// variant is a global in the tree code, so calls into one library must not
// overlap; fmmgen.runtime holds a lock.
#include "guarded.hpp"
#include "lattice.hpp"
#include "calculate.hpp"
#include "tree.hpp"
#include "variant.hpp"
#include "operators.h"
#ifdef FMMGEN_VULKAN
#include "vulkan/vulkan_fmm.hpp"
#endif

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <stdexcept>
#include <vector>

namespace {

// The operators for a tree in the plane: those of a two-dimensional kernel are made for it.
#if defined FMMGEN_DIM && FMMGEN_DIM == 2
constexpr FMMVariantKind kFlat = FMMVariantKind::Full;
#else
constexpr FMMVariantKind kFlat = FMMVariantKind::Planar;
#endif

struct Solver {
  virtual ~Solver() {}
  virtual void solve(const double *sources, double *out, int method) = 0;
  virtual double shortest_far() const = 0;
  virtual bool move(const double *x, const double *y) = 0;
  virtual void rebuild() = 0;
};

template <int D>
struct TreeSolver : Solver {
  std::vector<double> positions, targets, sources;   // the tree keeps pointers into the first and last
  FMMVariantKind kind;
  std::function<Tree<D>()> build;
  bool accurate;
  Tree<D> tree;
#ifdef FMMGEN_VULKAN
  std::unique_ptr<VulkanFMM<D>> gpu;
#endif

  TreeSolver(const double *x, size_t n, size_t ncrit, size_t order, double theta, FMMVariantKind k, int use_gpu,
             const double *y, size_t m, const std::vector<size_t> &counts, bool fitted)
      : positions(x, x + D * n), targets(y, y + D * m), sources(FMMGEN_SOURCESIZE * n, 0.0), kind(k) {
    fmm_select(kind);
    build = [=] {
      return build_tree<D>(positions.data(), sources.data(), n, ncrit, order, theta, m ? targets.data() : nullptr, m,
                           counts, fitted, !use_gpu);
    };
    accurate = use_gpu == 2;
    tree = build();
#ifdef FMMGEN_VULKAN
    if (use_gpu) gpu.reset(new VulkanFMM<D>(tree, use_gpu == 2));
#else
    if (use_gpu) throw std::runtime_error("built without Vulkan");
#endif
  }

  bool move(const double *x, const double *y) override {
    std::copy(x, x + positions.size(), positions.begin());
    std::copy(y, y + targets.size(), targets.begin());
    if (!tree.move(targets.data(), 1.05)) return false;
#ifdef FMMGEN_VULKAN
    if (gpu) return gpu->move(1.05);
#endif
    return true;
  }

  void rebuild() override {
    fmm_select(kind);
#ifdef FMMGEN_VULKAN
    const auto before = std::move(gpu);   // until there is another one, to keep the device
#endif
    tree = build();
#ifdef FMMGEN_VULKAN
    if (before) gpu.reset(new VulkanFMM<D>(tree, accurate));
#endif
  }

  void solve(const double *s, double *out, int method) override {
    fmm_select(kind);
    std::copy(s, s + sources.size(), sources.begin());
    if (method == 2) return tree.compute_field_exact(out);
    if (method == 1) return tree.compute_field_bh(out);
#ifdef FMMGEN_VULKAN
    if (gpu) return gpu->compute_field_fmm(out);
#endif
    tree.compute_field_fmm(out);
  }

  double shortest_far() const override {
    double shortest = INFINITY;
    Array<Interaction> far, near;
    std::vector<size_t> far_group, near_group;
    if (tree.M2L_group.empty()) find_interactions<D>(tree.cells, tree.theta, far, far_group, near, near_group);
    for (const Interaction &i : tree.M2L_group.empty() ? far : tree.M2L_list) {
      const Cell<D> &a = tree.cells[i.target], &b = tree.cells[i.source];
      double r2 = 0.0;
      for (int d = 0; d < D; d++) r2 += (a.centre[d] - b.centre[d]) * (a.centre[d] - b.centre[d]);
      shortest = std::min(shortest, std::sqrt(r2) - a.rmax - b.rmax);
    }
    return shortest;
  }
};

}  // namespace

extern "C" {

// targets: m positions at which to evaluate; with m = 0, the particles' own.
// counts: how many sources there are of each order, one after another, if they do not have the numbers of all `kinds`
// orders; with kinds = 0 they do.
// fitted: whether cells fit the particles in them, instead of an octree.
// gpu: 0 none, 1 Vulkan, 2 Vulkan with the accurate P2P.
int fmmgen_create(void **handle, int dim, const double *x, size_t n, size_t ncrit, size_t order, double theta,
                  int compressed, int gpu, const double *targets, size_t m, const size_t *counts, size_t kinds,
                  int fitted, char *error, size_t length) {
  return guarded(error, length, [&] {
    const std::vector<size_t> each(counts, counts + kinds);
    if (dim == 2)
      *handle = static_cast<Solver *>(new TreeSolver<2>(x, n, ncrit, order, theta, kFlat, gpu, targets, m, each,
                                                         fitted != 0));
    else
      *handle = static_cast<Solver *>(new TreeSolver<3>(
          x, n, ncrit, order, theta, compressed ? FMMVariantKind::Compressed : FMMVariantKind::Full, gpu, targets, m,
          each, fitted != 0));
  });
}

// New positions for the same particles, and targets if it was made with some. kept: whether the cells can stay. If not
// call fmmgen_rebuild before anything else.
int fmmgen_move(void *handle, const double *x, const double *targets, int *kept, char *error, size_t length) {
  return guarded(error, length, [&] { *kept = static_cast<Solver *>(handle)->move(x, targets); });
}

int fmmgen_rebuild(void *handle, char *error, size_t length) {
  return guarded(error, length, [&] { static_cast<Solver *>(handle)->rebuild(); });
}

// method: 0 FMM, 1 Barnes-Hut, 2 direct summation.
int fmmgen_solve(void *handle, const double *sources, double *out, int method, char *error, size_t length) {
  return guarded(error, length, [&] { static_cast<Solver *>(handle)->solve(sources, out, method); });
}

//! No particles closer than this act on each other through expansions, except with Barnes-Hut.
double fmmgen_shortest_far(void *handle) { return static_cast<Solver *>(handle)->shortest_far(); }

void fmmgen_destroy(void *handle) { delete static_cast<Solver *>(handle); }

}  // extern "C"
