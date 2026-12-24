// C interface to the solvers of examples/kifmm: the functions of capi.cpp, for the same caller.
#include "guarded.hpp"
#if defined FMMGEN_INTERPOLATION
#include "kifmm/interpolation.hpp"
typedef InterpolationFMM FMM;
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
  std::vector<double> x;
  FMM fmm;
  Solver(const double *positions, size_t n, size_t ncrit, size_t order)
      : x(positions, positions + 3 * n), fmm(positions, n, ncrit, order) {}
};

}  // namespace

extern "C" {

int fmmgen_create(void **handle, int, const double *x, size_t n, size_t ncrit, size_t order, double, int, int,
                  char *error, size_t length) {
  return guarded(error, length, [&] { *handle = new Solver(x, n, ncrit, order); });
}

int fmmgen_solve(void *handle, const double *sources, double *out, int method, char *error, size_t length) {
  return guarded(error, length, [&] {
    Solver *s = static_cast<Solver *>(handle);
    if (method == 1) throw std::runtime_error("this backend has no Barnes-Hut method");
    if (method == 2) Exact::direct(s->x.data(), s->x.size() / 3, sources, out);
    else s->fmm.solve(sources, out);
  });
}

void fmmgen_destroy(void *handle) { delete static_cast<Solver *>(handle); }

}  // extern "C"
