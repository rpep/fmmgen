#pragma once
#include <cstddef>
#include <memory>

/*! \brief Kernel-independent FMM for charges or multipoles on the CPU, in double precision.

    The same method as VulkanKIFMM, on the same tree. The constructor builds the
    tree and the translation matrices; solve can then be called many times. */
class KIFMM {
public:
  //! x: three coordinates per particle; ncrit: most particles in a leaf; order: 2 or more.
  KIFMM(const double *x, size_t n, size_t ncrit, size_t order);
  ~KIFMM();
  KIFMM(const KIFMM &) = delete;
  KIFMM &operator=(const KIFMM &) = delete;

  //! q: FMMGEN_KIFMM_SOURCES values per particle, one for charges, three for dipoles; F: potential, then the
  //! three components of the field. With a complex kernel every
  //! number, in q as well as F, is a pair: real part, imaginary part.
  void solve(const double *q, double *F);

  //! The exact sum, for comparison.
  static void direct(const double *x, size_t n, const double *q, double *F);

private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};
