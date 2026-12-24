#pragma once
// The translation matrices and M2L spectra of the kernel-independent solvers.
#include <cstddef>
#include <cstdint>
#include <vector>

#include "fft_factors.hpp"

namespace kifmm {

// Half-widths of the two surfaces that represent a cell, relative to its own.
constexpr double INNER = 1.05, OUTER = 2.95;

//! Slots in Operators::matrices. A check potential becomes a density by First, then Second.
enum Matrix : uint32_t { UP_FIRST, UP_SECOND, DOWN_FIRST, DOWN_SECOND, M2M, L2L = M2M + 8, MATRICES = L2L + 8 };

/*! \brief Everything for order p, computed in double precision, for use in precision Real.

    There is one set of matrices per length scale s: they are for cells of
    half-width one, and the kernel s G(s r). A homogeneous kernel needs a single
    set for all levels, and any other one set per level. */
template <typename Real>
struct Operators {
  uint32_t order, surface, stride;      // points along an edge, on the surface, and rounded up to 4
  uint32_t components, modes;           // numbers per value, and frequencies kept along x
  std::vector<Real> points;             // x, y, z, 0 on the surface of a unit cube
  std::vector<int32_t> lattice_to_surface;   // -1 inside
  std::vector<uint32_t> surface_to_lattice;
  std::vector<Real> twiddles;
  std::vector<std::vector<Real>> matrices;   // per set: [Matrix][row][column]
  std::vector<std::vector<Real>> factors;    // per set: [frequency][parent][product]

  Operators(uint32_t p, const std::vector<double> &scales);
  uint32_t frequencies() const { return 4 * order * order * modes; }
};

}  // namespace kifmm
