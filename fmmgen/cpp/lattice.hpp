// Between particles and the grids of fmmgen/periodic.py, which stand in for distant copies of them.
#pragma once
#include <algorithm>
#include <cstddef>
#include <vector>
#include <omp.h>

namespace lattice {

//! The p^3 points of a grid in a box: along each axis at centre + half * node.
struct Grid {
  size_t p;
  const double *node, *weight;   // weight: 1 / product of the distances to the other nodes
  const double *centre, *half;

  //! out[d p + i]: derivative d < D along `axis`, at x, of the polynomial that is 1 at point i and 0 at the others.
  //! scratch: (p + 1) D numbers.
  void evaluate(int axis, double x, size_t D, double *scratch, double *out) const {
    const double t = (x - centre[axis]) / half[axis];
    // Products of (t + e - node), as power series in e, over the points after i and then those before it.
    double *after = scratch, before[16] = {1.0};
    std::fill(after + p * D, after + (p + 1) * D, 0.0);
    after[p * D] = 1.0;
    for (size_t i = p; i-- > 0;)
      for (size_t d = 0; d < D; d++)
        after[i * D + d] = after[(i + 1) * D + d] * (t - node[i]) + (d ? after[(i + 1) * D + d - 1] : 0.0);
    for (size_t i = 0; i < p; i++) {
      double factor = weight[i];
      for (size_t d = 0; d < D; d++) {
        double sum = 0.0;
        for (size_t k = 0; k <= d; k++) sum += before[k] * after[(i + 1) * D + d - k];
        out[d * p + i] = factor * sum;
        factor *= (double)(d + 1) / half[axis];
      }
      for (size_t d = D; d-- > 0;) before[d] = before[d] * (t - node[i]) + (d ? before[d - 1] : 0.0);
    }
  }
};

/*! Add n sources at x to the C grids at `grid`, each [x][y][z]. A source has K strengths of C numbers, and the
    k-th of them multiplies minus the derivative of order powers[3k..] with respect to the source. */
inline void gather(const Grid &g, const double *x, size_t n, const double *s, size_t K, const int *powers, size_t C,
                   double *grid) {
  const size_t p = g.p, p3 = p * p * p;
  size_t D = 1;
  for (size_t k = 0; k < 3 * K; k++) D = std::max(D, (size_t)powers[k] + 1);
  #pragma omp parallel
  {
    std::vector<double> mine(C * p3, 0.0), l(3 * D * p), scratch((p + 1) * D);
    #pragma omp for schedule(static)
    for (size_t i = 0; i < n; i++) {
      for (int d = 0; d < 3; d++) g.evaluate(d, x[3 * i + d], D, scratch.data(), &l[d * D * p]);
      for (size_t k = 0; k < K; k++) {
        const int *a = powers + 3 * k;
        const double *lx = &l[a[0] * p], *ly = &l[(D + a[1]) * p], *lz = &l[(2 * D + a[2]) * p];
        const double sign = (a[0] + a[1] + a[2]) % 2 ? -1.0 : 1.0;
        for (size_t c = 0; c < C; c++) {
          const double q = sign * s[(i * K + k) * C + c];
          double *out = &mine[c * p3];
          for (size_t u = 0; u < p; u++) for (size_t v = 0; v < p; v++, out += p) {
            const double w = q * lx[u] * ly[v];
            #pragma omp simd
            for (size_t j = 0; j < p; j++) out[j] += w * lz[j];
          }
        }
      }
    }
    #pragma omp critical
    for (size_t j = 0; j < C * p3; j++) grid[j] += mine[j];
  }
}

/*! Add the potential of C grids, minus its gradient, and the gradient of that, at n targets y to out:
    [target][column][C]. The columns are the potential (1), the field (3) and its gradient (6: xx, xy, xz, yy, yz, zz),
    or some of these in this order, going by how many there are. */
inline void spread(const Grid &g, const double *y, size_t n, const double *grid, size_t C, size_t columns, double *out) {
  const size_t p = g.p, p3 = p * p * p;
  const bool second = columns >= 6;
  const size_t D = second ? 3 : 2, rest = columns - (second ? 6 : 0);
  size_t wanted[10], count = 0;
  if (rest % 3) wanted[count++] = 0;
  for (size_t k = 1; k < 4 && rest >= 3; k++) wanted[count++] = k;
  for (size_t k = 4; k < 10 && second; k++) wanted[count++] = k;
  #pragma omp parallel
  {
    std::vector<double> l(3 * D * p), scratch(D * (p + 1));
    #pragma omp for schedule(static)
    for (size_t i = 0; i < n; i++) {
      for (int d = 0; d < 3; d++) g.evaluate(d, y[3 * i + d], D, scratch.data(), &l[d * D * p]);
      const double *lx = &l[0], *ly = &l[D * p], *lz = &l[2 * D * p];
      for (size_t c = 0; c < C; c++) {
        const double *line = grid + c * p3;
        double sum[10] = {};
        for (size_t u = 0; u < p; u++) {
          double value = 0.0, dy = 0.0, dz = 0.0, dyy = 0.0, dyz = 0.0, dzz = 0.0;
          for (size_t v = 0; v < p; v++, line += p) {
            double a = 0.0, b = 0.0;
            #pragma omp simd reduction(+:a, b)
            for (size_t j = 0; j < p; j++) { a += lz[j] * line[j]; b += lz[p + j] * line[j]; }
            value += ly[v] * a; dy += ly[p + v] * a; dz += ly[v] * b;
            if (!second) continue;
            double e = 0.0;
            #pragma omp simd reduction(+:e)
            for (size_t j = 0; j < p; j++) e += lz[2 * p + j] * line[j];
            dyy += ly[2 * p + v] * a; dyz += ly[p + v] * b; dzz += ly[v] * e;
          }
          sum[0] += lx[u] * value; sum[1] -= lx[p + u] * value; sum[2] -= lx[u] * dy; sum[3] -= lx[u] * dz;
          if (!second) continue;
          sum[4] -= lx[2 * p + u] * value; sum[5] -= lx[p + u] * dy; sum[6] -= lx[p + u] * dz;
          sum[7] -= lx[u] * dyy; sum[8] -= lx[u] * dyz; sum[9] -= lx[u] * dzz;
        }
        for (size_t k = 0; k < count; k++) out[(i * columns + k) * C + c] += sum[wanted[k]];
      }
    }
  }
}

}  // namespace lattice

extern "C" {

void fmmgen_gather(size_t p, const double *node, const double *weight, const double *centre, const double *half,
                   const double *x, size_t n, const double *s, size_t K, const int *powers, size_t C, double *grid) {
  lattice::gather({p, node, weight, centre, half}, x, n, s, K, powers, C, grid);
}

void fmmgen_spread(size_t p, const double *node, const double *weight, const double *centre, const double *half,
                   const double *y, size_t n, const double *grid, size_t C, size_t columns, double *out) {
  lattice::spread({p, node, weight, centre, half}, y, n, grid, C, columns, out);
}

}  // extern "C"
