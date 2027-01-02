#pragma once
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

/*! \brief Kernel-independent FMM for charges or multipoles, with every stage of a solve on a GPU.

    Cells are represented by densities on a surface around them instead of by
    the coefficients of an expansion, so all it needs of a kernel are its values.
    fmmgen/kifmm.py generates those, as shaders and as C, in operators_kifmm.h.

    The constructor builds the tree, computes the translation matrices in double
    precision and records the work of a solve. The GPU works in single precision. */
class VulkanKIFMM {
public:
  //! x: three coordinates per particle; ncrit: most particles in a leaf, or 0 for the fastest; order: 2 or more.
  //! y: m points at which to evaluate, instead of at the particles. accurate: direct sums with positions as pairs
  //! of floats.
  //! counts: how many particles there are of each source order, one after another, if each has only the numbers of one.
  VulkanKIFMM(const double *x, size_t n, size_t ncrit, size_t order, const double *y = nullptr, size_t m = 0,
              bool accurate = false, const std::vector<size_t> &counts = {});
  ~VulkanKIFMM();
  VulkanKIFMM(const VulkanKIFMM &) = delete;
  VulkanKIFMM &operator=(const VulkanKIFMM &) = delete;

  //! q: FMMGEN_KIFMM_SOURCES values per particle, one for charges, three for dipoles, four for both; F: potential, then the
  //! three components of the field. With a complex kernel every
  //! number, in q as well as F, is a pair: real part, imaginary part.
  void solve(const double *q, double *F);

  //! No particles closer than this act on each other through expansions.
  double shortest_far() const;
  std::string device_name() const;

private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};
