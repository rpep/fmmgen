// C interface to the solvers of examples/kifmm: the functions of capi.cpp, for the same caller.
#include "guarded.hpp"
#include "lattice.hpp"
#if defined FMMGEN_INTERPOLATION
#include "kifmm/interpolation.hpp"
#if defined FMMGEN_VULKAN
#include "kifmm/vulkan_interpolation.hpp"
typedef VulkanInterpolationFMM FMM;
#else
typedef InterpolationFMM FMM;
#endif
typedef InterpolationFMM Exact;
#elif defined FMMGEN_VULKAN
#include "kifmm/kifmm.hpp"
#include "kifmm/vulkan_kifmm.hpp"
typedef VulkanKIFMM FMM;
typedef KIFMM Exact;
#else
#include "kifmm/kifmm.hpp"
typedef KIFMM FMM;
typedef KIFMM Exact;
#endif

#include <stdexcept>
#include <vector>

namespace {

struct Solver {
  std::vector<double> x, y;
  FMM fmm;
  Solver(const double *positions, size_t n, size_t ncrit, size_t order, const double *targets, size_t m,
         [[maybe_unused]] bool accurate, const std::vector<size_t> &counts)
      : x(positions, positions + 3 * n), y(targets, targets + 3 * m),
#if defined FMMGEN_VULKAN
        fmm(positions, n, ncrit, order, m ? targets : nullptr, m, accurate, counts) {}
#else
        fmm(positions, n, ncrit, order, m ? targets : nullptr, m, counts) {}
#endif
};

}  // namespace

extern "C" {

int fmmgen_create(void **handle, int, const double *x, size_t n, size_t ncrit, size_t order, double, int, int gpu,
                  const double *targets, size_t m, const size_t *counts, size_t kinds, int, char *error,
                  size_t length) {
  return guarded(error, length, [&] {
    *handle = new Solver(x, n, ncrit, order, targets, m, gpu == 2, std::vector<size_t>(counts, counts + kinds));
  });
}

int fmmgen_solve(void *handle, const double *sources, double *out, int method, char *error, size_t length) {
  return guarded(error, length, [&] {
    Solver *s = static_cast<Solver *>(handle);
    if (method == 1) throw std::runtime_error("this backend has no Barnes-Hut method");
    if (method == 2) Exact::direct(s->x.data(), s->x.size() / 3, sources, out, s->y.empty() ? nullptr : s->y.data(), s->y.size() / 3);
    else s->fmm.solve(sources, out);
  });
}

//! No particles closer than this act on each other through expansions.
double fmmgen_shortest_far(void *handle) { return static_cast<Solver *>(handle)->fmm.shortest_far(); }

void fmmgen_destroy(void *handle) { delete static_cast<Solver *>(handle); }

}  // extern "C"
