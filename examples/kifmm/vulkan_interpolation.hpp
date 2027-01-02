#pragma once
#include <cstddef>
#include <memory>
#include <vector>

/*! \brief FMM by interpolation of the kernel (see interpolation.hpp), with every stage of a solve on a GPU.

    fmmgen/interpolation.py generates the shaders, for any real kernel made of functions that GLSL has. The
    constructor records the work of a solve. The GPU works in single precision. */
class VulkanInterpolationFMM {
public:
  //! As for InterpolationFMM, with its counts. accurate: direct sums with positions as pairs of floats.
  VulkanInterpolationFMM(const double *x, size_t n, size_t ncrit, size_t order, const double *y = nullptr, size_t m = 0,
                         bool accurate = false, const std::vector<size_t> &counts = {});
  ~VulkanInterpolationFMM();
  VulkanInterpolationFMM(const VulkanInterpolationFMM &) = delete;
  VulkanInterpolationFMM &operator=(const VulkanInterpolationFMM &) = delete;

  void solve(const double *q, double *F);

  //! No particles closer than this act on each other through expansions.
  double shortest_far() const;

private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};
