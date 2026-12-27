#pragma once
#include <cstddef>
#include <memory>
#include <vector>

/*! \brief FMM by interpolation of the kernel on the CPU, in double precision.

    For any kernel that is smooth away from r = 0 and does not oscillate within a
    cell. The constructor builds the tree and everything that depends on the
    kernel; solve can then be called many times. */
class InterpolationFMM {
public:
  //! x: three coordinates per particle; ncrit: most particles in a leaf; order: grid points along a cell's edge, 2 or more.
  //! y: m points at which to evaluate, instead of at the particles.
  //! counts: how many particles there are of each source order, one after another, if each has only the numbers of one.
  InterpolationFMM(const double *x, size_t n, size_t ncrit, size_t order, const double *y = nullptr, size_t m = 0,
                   const std::vector<size_t> &counts = {});
  ~InterpolationFMM();
  InterpolationFMM(const InterpolationFMM &) = delete;
  InterpolationFMM &operator=(const InterpolationFMM &) = delete;

  //! q: FMMGEN_INTERPOLATION_SOURCES numbers per particle; F: potential, then the three components of the field.
  void solve(const double *q, double *F);

  //! No particles closer than this act on each other through expansions.
  double shortest_far() const;

  //! The exact sum, for comparison.
  static void direct(const double *x, size_t n, const double *q, double *F, const double *y = nullptr, size_t m = 0);

private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};
