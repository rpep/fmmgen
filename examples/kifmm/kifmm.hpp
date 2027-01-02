#pragma once
#include <cstddef>
#include <memory>
#include <vector>

/*! \brief Kernel-independent FMM for charges or multipoles on the CPU, in double precision.

    The same method as VulkanKIFMM, on the same tree. The constructor builds the
    tree and the translation matrices; solve can then be called many times. */
class KIFMM {
public:
  //! x: three coordinates per particle; ncrit: most particles in a leaf; order: 2 or more.
  //! y: m points at which to evaluate, instead of at the particles.
  //! counts: how many particles there are of each source order, one after another, if each has only the numbers of one.
  KIFMM(const double *x, size_t n, size_t ncrit, size_t order, const double *y = nullptr, size_t m = 0,
        const std::vector<size_t> &counts = {});
  ~KIFMM();
  KIFMM(const KIFMM &) = delete;
  KIFMM &operator=(const KIFMM &) = delete;

  //! q: FMMGEN_KIFMM_SOURCES values per particle, one for charges, three for dipoles, four for both; F: potential, then the
  //! three components of the field. With a complex kernel every
  //! number, in q as well as F, is a pair: real part, imaginary part.
  void solve(const double *q, double *F);

  //! No particles closer than this act on each other through expansions.
  double shortest_far() const;

  //! The exact sum, for comparison.
  static void direct(const double *x, size_t n, const double *q, double *F, const double *y = nullptr, size_t m = 0);

private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};
