#pragma once
#include <cstddef>
#include <memory>

/*! \brief FMM by interpolation of the kernel (see interpolation.hpp), with every stage of a solve on a GPU.

    fmmgen/interpolation.py generates the shaders, for any real kernel made of functions that GLSL has. The
    constructor records the work of a solve. The GPU works in single precision. */
class VulkanInterpolationFMM {
public:
  //! As for InterpolationFMM.
  VulkanInterpolationFMM(const double *x, size_t n, size_t ncrit, size_t order, const double *y = nullptr, size_t m = 0);
  ~VulkanInterpolationFMM();
  VulkanInterpolationFMM(const VulkanInterpolationFMM &) = delete;
  VulkanInterpolationFMM &operator=(const VulkanInterpolationFMM &) = delete;

  void solve(const double *q, double *F);

private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};
