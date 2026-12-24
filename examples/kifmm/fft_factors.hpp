#pragma once
// The spectra that M2L by FFT multiplies with, computed from the kernel alone.
#include <algorithm>
#include <complex>
#include <cstddef>
#include <cstdlib>
#include <vector>

namespace kifmm {

typedef std::complex<double> Complex;

//! M2L factors per frequency: 27 neighbouring parents times 27 products.
constexpr size_t FACTORS = 27 * 27;

//! std::complex's operator* checks for NaN, which would dominate the transforms.
inline Complex multiply(const Complex &a, const Complex &b) {
  return {a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()};
}

inline std::vector<Complex> roots_of_unity(size_t n) {
  std::vector<Complex> w(n);
  for (size_t k = 0; k < n; k++) w[k] = std::polar(1.0, -2.0 * 3.14159265358979323846 * (double)k / (double)n);
  return w;
}

//! DFT along one axis of an n^3 grid. n <= 20, so there is nothing to gain from an FFT.
inline void transform(std::vector<Complex> &grid, const std::vector<Complex> &w, size_t step) {
  const size_t n = w.size();
  std::vector<Complex> line(n);
  for (size_t start = 0; start < grid.size(); start++) {
    if ((start / step) % n) continue;
    for (size_t k = 0; k < n; k++) {
      Complex sum = 0.0;
      for (size_t j = 0; j < n; j++) sum += multiply(grid[start + j * step], w[(j * k) % n]);
      line[k] = sum;
    }
    for (size_t k = 0; k < n; k++) grid[start + k * step] = line[k];
  }
}

constexpr int REACH = 3, WIDTH = 2 * REACH + 1, OFFSETS = WIDTH * WIDTH * WIDTH;

/*! The factors of the 27-product scheme (see the product shader) for one
    frequency, from its kernel values at child offsets [-3, 3]^3. Along an axis,
    factor f is the value at offset AT[f], minus the one at 0 if f > 0. */
template <typename Real>
void combine(const Complex *values, Real *out) {
  constexpr int AT[3] = {1, 2, 0}, STRIDE[3] = {1, WIDTH, WIDTH * WIDTH};
  for (int i = 0; i < (int)FACTORS; i++) {
    const int product = i % 27, parent = i / 27;
    const int f[3] = {product % 3, (product / 3) % 3, product / 9}, at[3] = {parent % 3, (parent / 3) % 3, parent / 9};
    Complex sum = 0.0;
    for (int corner = 0; corner < 8; corner++) {
      int index = 0;
      double sign = 1.0;
      for (int d = 0; d < 3; d++) {
        const bool minus = (corner >> d) & 1;
        if (minus) sign = f[d] ? -sign : 0.0;
        index += STRIDE[d] * (2 * at[d] + (minus ? 1 : AT[f[d]]));
      }
      sum += sign * values[index];
    }
    out[2*i] = (Real)sum.real();
    out[2*i + 1] = (Real)sum.imag();
  }
}

/*! The factors for a lattice of p^3 points per cell, `spacing` apart, where cells have half-width one.
    kernel(x, y, z) is the complex value for target minus source. Touching cells count as zero. Only
    the first `modes` of the 2p frequencies along x are kept: p + 1 are enough if the kernel is real. */
template <typename Real, typename Kernel>
void make_factors(size_t p, size_t modes, double spacing, const Kernel &kernel, std::vector<Real> &out) {
  const size_t n = 2 * p, nf = n * n * modes;
  const std::vector<Complex> w = roots_of_unity(n);
  std::vector<double> lag(n);   // in the wrap-around order of a circular convolution
  for (size_t i = 0; i < n; i++) lag[i] = spacing * ((double)i - (i < p ? 0.0 : (double)n));
  std::vector<Complex> spectra(nf * OFFSETS);
  #pragma omp parallel for schedule(dynamic)
  for (int o = 0; o < OFFSETS; o++) {
    const int cell[3] = {o % WIDTH - REACH, (o / WIDTH) % WIDTH - REACH, o / (WIDTH * WIDTH) - REACH};
    if (std::max({std::abs(cell[0]), std::abs(cell[1]), std::abs(cell[2])}) <= 1) continue;
    std::vector<Complex> grid(n * n * n);
    for (size_t k = 0; k < n; k++) for (size_t j = 0; j < n; j++) for (size_t i = 0; i < n; i++)
      if (i != p && j != p && k != p)   // no two points are that far apart, and it might be where the kernel is singular
        grid[(k * n + j) * n + i] = kernel(lag[i] - 2.0 * cell[0], lag[j] - 2.0 * cell[1], lag[k] - 2.0 * cell[2]);
    for (size_t step : {(size_t)1, n, n * n}) transform(grid, w, step);
    for (size_t kx = 0; kx < modes; kx++)
      for (size_t i = 0; i < n * n; i++)   // i = ky + n kz
        spectra[(kx * n * n + i) * OFFSETS + o] = grid[i * n + kx] / (double)grid.size();
  }
  out.resize(nf * 2 * FACTORS);
  #pragma omp parallel for
  for (size_t k = 0; k < nf; k++) combine(&spectra[k * OFFSETS], &out[k * 2 * FACTORS]);
}

}  // namespace kifmm
