#pragma once
#include <cstddef>
#include <memory>

/*! \brief FMM by interpolation of the kernel on the CPU, in double precision.

    For any kernel that is smooth away from r = 0 and does not oscillate within a
    cell. The constructor builds the tree and everything that depends on the
    kernel; solve can then be called many times. */
class InterpolationFMM {
public:
  //! x: three coordinates per particle; ncrit: most particles in a leaf; order: grid points along a cell's edge, 2 or more.
  InterpolationFMM(const double *x, size_t n, size_t ncrit, size_t order);
  ~InterpolationFMM();
  InterpolationFMM(const InterpolationFMM &) = delete;
  InterpolationFMM &operator=(const InterpolationFMM &) = delete;

  //! q: FMMGEN_INTERPOLATION_SOURCES numbers per particle; F: potential, then the three components of the field.
  void solve(const double *q, double *F);

  //! The exact sum, for comparison.
  static void direct(const double *x, size_t n, const double *q, double *F);

private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};
