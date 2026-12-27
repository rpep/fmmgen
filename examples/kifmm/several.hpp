#pragma once
// Sums for several sets of sources at the same points at once.
//
// The numbers of the sets lie next to each other, so that they fill SIMD registers whatever the number of points.
#include <cstddef>
#include <cstring>

// Sets of sources that a solver does at once: a power of two. The generated header sets it, if it is more than one.
#ifndef FMMGEN_VECTORS
#define FMMGEN_VECTORS 1
#endif

namespace kifmm {

constexpr size_t SETS = FMMGEN_VECTORS;
constexpr size_t BLOCK = 64;   // pairs whose coefficients are computed before they are used

#if FMMGEN_VECTORS > 1
// As long as registers are, since a compiler may handle longer ones badly: the generated header picks FMMGEN_LANES.
constexpr size_t SET_LANES = FMMGEN_LANES;
// How many of them may hold sums: about half of what there are.
#ifndef FMMGEN_SUMS
#if defined __AVX__ && !defined __AVX512F__
#define FMMGEN_SUMS 8
#else
#define FMMGEN_SUMS 16
#endif
#endif
constexpr size_t REGISTERS = FMMGEN_SUMS;
typedef double SetLanes __attribute__((vector_size(SET_LANES * sizeof(double))));

/*! Add sum_jm G_km[j] q_jm to out_k, for K rows, M numbers per source, and n sources. NC: 1 if all of these are real, 2 if
    they are complex, with the real and the imaginary parts apart. G(k, m, c, j) is a coefficient, and the layouts are
    q[((j M + m) NC + c) SETS + set] and out[(k NC + c) SETS + set]. */
template <int NC, int K, int M, typename Coefficient>
inline void add_products(size_t n, const Coefficient &G, const double *q, double *out) {
  // Registers of sets to do together, which saves loading the coefficients, and sums that are kept apart, as each addition
  // has to wait for the one before it. Together they are as many sums as fit in registers.
  constexpr size_t FIT = REGISTERS / (K * NC), WIDE = SETS >= 2 * SET_LANES && FIT >= 2 ? 2 : 1;
  constexpr size_t APART = FIT >= 4 * WIDE ? 4 : FIT >= 2 * WIDE ? 2 : 1;
  for (size_t b = 0; b < SETS; b += WIDE * SET_LANES) {
    SetLanes sum[APART][K][NC][WIDE] = {};
    const auto add = [&](size_t j, size_t u) __attribute__((always_inline)) {
      #pragma GCC unroll 8
      for (int m = 0; m < M; m++) {
        SetLanes v[NC][WIDE];
        std::memcpy(&v[0], &q[(j * M + m) * NC * SETS + b], sizeof v[0]);
        if constexpr (NC == 2) std::memcpy(&v[1], &q[((j * M + m) * NC + 1) * SETS + b], sizeof v[1]);
        #pragma GCC unroll 4
        for (int k = 0; k < K; k++) {
          const double re = G(k, m, 0, j);
          #pragma GCC unroll 2
          for (size_t w = 0; w < WIDE; w++) sum[u][k][0][w] += re * v[0][w];
          if constexpr (NC == 2) {
            const double im = G(k, m, 1, j);
            #pragma GCC unroll 2
            for (size_t w = 0; w < WIDE; w++) {
              sum[u][k][0][w] -= im * v[1][w];
              sum[u][k][1][w] += re * v[1][w];
              sum[u][k][1][w] += im * v[0][w];
            }
          }
        }
      }
    };
    size_t j = 0;
    for (; j + APART <= n; j += APART)
      #pragma GCC unroll 4
      for (size_t u = 0; u < APART; u++) add(j + u, u);
    for (; j < n; j++) add(j, 0);
    for (int k = 0; k < K; k++) for (int c = 0; c < NC; c++) for (size_t w = 0; w < WIDE; w++) {
      SetLanes total = sum[0][k][c][w];
      for (size_t u = 1; u < APART; u++) total += sum[u][k][c][w];
      double *to = &out[(k * NC + c) * SETS + b + w * SET_LANES];
      for (size_t i = 0; i < SET_LANES; i++) to[i] += total[i];
    }
  }
}
#endif

}  // namespace kifmm
