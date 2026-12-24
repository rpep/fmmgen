// C interface to the tree code, for fmmgen.runtime (which loads it with ctypes).
//
// One library is built per kernel, order and set of options. The operator
// variant is a global in the tree code, so calls into one library must not
// overlap; fmmgen.runtime holds a lock.
#include "guarded.hpp"
#include "lattice.hpp"
#include "tree.hpp"
#include "variant.hpp"
#include "operators.h"
#ifdef FMMGEN_VULKAN
#include "vulkan/vulkan_fmm.hpp"
#endif

#include <memory>
#include <stdexcept>
#include <vector>

namespace {

struct Solver {
  virtual ~Solver() {}
  virtual void solve(const double *sources, double *out, int method) = 0;
};

template <int D>
struct TreeSolver : Solver {
  std::vector<double> positions, targets, sources;   // the tree keeps pointers into the first and last
  FMMVariantKind kind;
  Tree<D> tree;
#ifdef FMMGEN_VULKAN
  std::unique_ptr<VulkanFMM<D>> gpu;
#endif

  TreeSolver(const double *x, size_t n, size_t ncrit, size_t order, double theta, FMMVariantKind k, int use_gpu,
             const double *y, size_t m)
      : positions(x, x + D * n), targets(y, y + D * m), sources(FMMGEN_SOURCESIZE * n, 0.0), kind(k) {
    fmm_select(kind);
    tree = build_tree<D>(positions.data(), sources.data(), n, ncrit, order, theta, m ? targets.data() : nullptr, m);
#ifdef FMMGEN_VULKAN
    if (use_gpu) gpu.reset(new VulkanFMM<D>(tree, use_gpu == 2));
#else
    if (use_gpu) throw std::runtime_error("built without Vulkan");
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
};

}  // namespace

extern "C" {

// targets: m positions at which to evaluate; with m = 0, the particles' own.
// gpu: 0 none, 1 Vulkan, 2 Vulkan with the accurate P2P.
int fmmgen_create(void **handle, int dim, const double *x, size_t n, size_t ncrit, size_t order, double theta,
                  int compressed, int gpu, const double *targets, size_t m, char *error, size_t length) {
  return guarded(error, length, [&] {
    if (dim == 2)
      *handle = static_cast<Solver *>(new TreeSolver<2>(x, n, ncrit, order, theta, FMMVariantKind::Planar, gpu,
                                                         targets, m));
    else
      *handle = static_cast<Solver *>(new TreeSolver<3>(
          x, n, ncrit, order, theta, compressed ? FMMVariantKind::Compressed : FMMVariantKind::Full, gpu, targets, m));
  });
}

// method: 0 FMM, 1 Barnes-Hut, 2 direct summation.
int fmmgen_solve(void *handle, const double *sources, double *out, int method, char *error, size_t length) {
  return guarded(error, length, [&] { static_cast<Solver *>(handle)->solve(sources, out, method); });
}

void fmmgen_destroy(void *handle) { delete static_cast<Solver *>(handle); }

}  // extern "C"
