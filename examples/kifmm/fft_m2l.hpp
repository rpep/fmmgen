#pragma once
// M2L by FFT on the CPU, for any method that represents cells by values on a lattice.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "fft_factors.hpp"
#include "kifmm_tree.hpp"

namespace kifmm {

constexpr uint32_t FAR_LEVEL = 2;            // cells of coarser levels all touch, so they need no expansion
constexpr size_t SPECTRUM_BYTES = 1u << 28;  // M2L runs in batches whose spectra fit in this

// M2L handles this many frequencies at a time, with vector types so that it does not depend on
// what a compiler manages to vectorise. Where registers are shorter each takes several.
#ifdef __AVX512F__
constexpr size_t LANES = 8;
#else
constexpr size_t LANES = 4;
#endif
typedef double Lanes __attribute__((vector_size(LANES * sizeof(double))));

//! std::vector does not align enough for Lanes before C++17's aligned new, which this gets by its element type.
struct Pair { Lanes re, im; };

//! Split complex numbers.
struct Plane { double *re, *im; };

//! to[0..n) += w from[0..n), with a complex w.
inline void add_multiple(size_t n, double wr, double wi, const double *__restrict ar, const double *__restrict ai,
                         double *__restrict r, double *__restrict i) {
  #pragma omp simd
  for (size_t k = 0; k < n; k++) {
    r[k] += wr * ar[k] - wi * ai[k];
    i[k] += wr * ai[k] + wi * ar[k];
  }
}

/*! Transforms between points on a lattice and its spectrum. With
    n = 2p, the lattice fills an eighth of the grid, and p is small, so dense
    transforms that skip the zeros beat a general FFT, and work for every order.
    Spectra are ordered [kx][kz][ky]. */
template <int NC>
struct Transform {
  size_t p, n, modes;
  const std::vector<uint32_t> &lattice;   // x + p (y + p z) of each point
  std::vector<double> wr, wi;             // exp(-2 pi i j k / n) at [j n + k]
  std::vector<double> a, b;               // scratch: real parts, then imaginary parts

  Transform(size_t order, const std::vector<uint32_t> &points)
      : p(order), n(2 * p), modes(NC == 2 ? n : p + 1), lattice(points), wr(n * n), wi(n * n),
        a(2 * std::max(p * p * p, modes * p * n)), b(2 * modes * p * p) {
    const std::vector<Complex> w = roots_of_unity(n);
    for (size_t j = 0; j < n; j++) for (size_t k = 0; k < n; k++) {
      wr[j * n + k] = w[j * k % n].real();
      wi[j * n + k] = w[j * k % n].imag();
    }
  }

  static Plane halves(std::vector<double> &v) { return {v.data(), v.data() + v.size() / 2}; }

  //! step: from each number of `density` to the next.
  void forward(const double *density, size_t step, Plane out) {
    const Plane grid = halves(a), mid = halves(b);
    std::fill(a.begin(), a.end(), 0.0);
    std::fill(b.begin(), b.end(), 0.0);
    for (size_t k = 0; k < lattice.size(); k++) {   // [x][z][y]
      const size_t at = (lattice[k] % p) * p * p + lattice[k] / p;
      grid.re[at] = density[NC * k * step];
      if (NC == 2) grid.im[at] = density[(NC * k + 1) * step];
    }
    for (size_t kx = 0; kx < modes; kx++)
      for (size_t x = 0; x < p; x++)
        add_multiple(p * p, wr[kx * n + x], wi[kx * n + x], grid.re + x * p * p, grid.im + x * p * p,
                     mid.re + kx * p * p, mid.im + kx * p * p);
    std::fill(a.begin(), a.end(), 0.0);
    std::fill(out.re, out.re + modes * n * n, 0.0);
    std::fill(out.im, out.im + modes * n * n, 0.0);
    for (size_t kx = 0; kx < modes; kx++)
      for (size_t z = 0; z < p; z++) {
        const size_t row = (kx * p + z) * n;
        for (size_t y = 0; y < p; y++) {
          const size_t at = (kx * p + z) * p + y;
          add_multiple(n, mid.re[at], mid.im[at], &wr[y * n], &wi[y * n], grid.re + row, grid.im + row);
        }
        for (size_t kz = 0; kz < n; kz++)
          add_multiple(n, wr[z * n + kz], wi[z * n + kz], grid.re + row, grid.im + row,
                       out.re + (kx * n + kz) * n, out.im + (kx * n + kz) * n);
      }
  }

  //! The inverse, up to the factor in make_factors, added to `check` times scale.
  void inverse(const Plane in, double scale, double *check, size_t step) {
    const Plane grid = halves(a), mid = halves(b);
    std::fill(a.begin(), a.end(), 0.0);
    std::fill(b.begin(), b.end(), 0.0);
    for (size_t kx = 0; kx < modes; kx++)
      for (size_t z = 0; z < p; z++) {
        const size_t row = (kx * p + z) * n, to = (kx * p + z) * p;
        for (size_t kz = 0; kz < n; kz++)
          add_multiple(n, wr[z * n + kz], -wi[z * n + kz], in.re + (kx * n + kz) * n, in.im + (kx * n + kz) * n,
                       grid.re + row, grid.im + row);
        // Conjugated twice, as the twiddles are used as the vector here.
        for (size_t ky = 0; ky < n; ky++)
          add_multiple(p, grid.re[row + ky], -grid.im[row + ky], &wr[ky * n], &wi[ky * n], mid.re + to, mid.im + to);
      }
    std::fill(a.begin(), a.end(), 0.0);
    for (size_t kx = 0; kx < modes; kx++) {
      // For real numbers, the modes in between stand for themselves and their conjugates.
      const double weight = NC == 2 || kx == 0 || kx == p ? 1.0 : 2.0;
      for (size_t x = 0; x < p; x++)
        add_multiple(p * p, weight * wr[kx * n + x], weight * wi[kx * n + x], mid.re + kx * p * p,
                     mid.im + kx * p * p, grid.re + x * p * p, grid.im + x * p * p);
    }
    for (size_t k = 0; k < lattice.size(); k++) {
      const size_t at = (lattice[k] % p) * p * p + lattice[k] / p;
      check[NC * k * step] += scale * grid.re[at];
      if (NC == 2) check[(NC * k + 1) * step] -= scale * grid.im[at];
    }
  }
};

inline void accumulate(Pair &sum, const Pair &a, const Pair &b) {
  sum.re += a.re * b.re - a.im * b.im;
  sum.im += a.re * b.im + a.im * b.re;
}

//! The 27 combinations of eight siblings: along each axis, their sum, the second and the first.
inline void combine(const Pair *in, Pair *out) {
  Pair xs[12], ys[18];
  for (int i = 0; i < 4; i++) {
    xs[3*i] = {in[2*i].re + in[2*i + 1].re, in[2*i].im + in[2*i + 1].im};
    xs[3*i + 1] = in[2*i + 1];
    xs[3*i + 2] = in[2*i];
  }
  for (int z = 0; z < 2; z++) for (int i = 0; i < 3; i++) {
    const Pair &a = xs[6*z + i], &b = xs[6*z + 3 + i];
    ys[9*z + i] = {a.re + b.re, a.im + b.im};
    ys[9*z + 3 + i] = b;
    ys[9*z + 6 + i] = a;
  }
  for (int i = 0; i < 9; i++) {
    out[i] = {ys[i].re + ys[9 + i].re, ys[i].im + ys[9 + i].im};
    out[9 + i] = ys[9 + i];
    out[18 + i] = ys[i];
  }
}

//! The other way: the first of two siblings gets products 0 and 1 along an axis, the second 0 and 2.
inline void separate(const Pair *in, Pair *out) {
  Pair xs[18], ys[12];
  for (int i = 0; i < 9; i++) for (int s = 0; s < 2; s++)
    xs[2*i + s] = {in[3*i].re + in[3*i + 1 + s].re, in[3*i].im + in[3*i + 1 + s].im};
  for (int z = 0; z < 3; z++) for (int s = 0; s < 2; s++) for (int x = 0; x < 2; x++) {
    const Pair &a = xs[6*z + x], &b = xs[6*z + 2 + 2*s + x];
    ys[4*z + 2*s + x] = {a.re + b.re, a.im + b.im};
  }
  for (int s = 0; s < 2; s++) for (int i = 0; i < 4; i++)
    out[4*s + i] = {ys[i].re + ys[4 + 4*s + i].re, ys[i].im + ys[4 + 4*s + i].im};
}

/*! M2L for all families of a tree. NC: numbers per value, 1 if the kernel is real and 2 if complex. */
template <int NC>
class FftM2L {
public:
  /*! `points`: position x + p (y + p z) on the lattice of each value of a cell.
      `sets`: factors, for all levels or, unless one_set, for each level from FAR_LEVEL. */
  FftM2L(size_t p, std::vector<uint32_t> points, const Octree &t, const std::vector<Family> &f,
         std::vector<std::vector<double>> sets, bool one)
      : order(p), frequencies(4 * p * p * (NC == 2 ? 2 * p : p + 1)), lattice(std::move(points)), tree(t), families(f),
        one_set(one) {
    for (auto &set : sets) {
      std::vector<Pair> grouped(groups() * FACTORS, Pair{});
      for (size_t k = 0; k < frequencies; k++) for (size_t i = 0; i < FACTORS; i++) {
        grouped[k / LANES * FACTORS + i].re[k % LANES] = set[2 * (k * FACTORS + i)];
        grouped[k / LANES * FACTORS + i].im[k % LANES] = set[2 * (k * FACTORS + i) + 1];
      }
      factors.push_back(std::move(grouped));
      set = {};
    }
    plan = plan_m2l(tree, families, std::max<size_t>(27, SPECTRUM_BYTES / (groups() * 8 * sizeof(Pair))), !one_set);
    source_spectra.resize(plan.max_sources * groups() * 8);
    target_spectra.resize(plan.max_targets * groups() * 8);
  }

  /*! Add to `down`, given `up`: both have `stride` numbers per cell. scale(level): what the kernel
      is on that level, relative to the one in the factors. sets: how many independent sets of numbers there are,
      with those of the sets next to each other. `stride` is for all of them. */
  template <typename Scale>
  void run(const std::vector<double> &up, std::vector<double> &down, size_t stride, const Scale &scale, size_t sets = 1) {
    const size_t nf = frequencies;
    #pragma omp parallel
    {
      Transform<NC> transform(order, lattice);
      std::vector<double> spectrum(2 * groups() * LANES, 0.0);
      const Plane s{spectrum.data(), spectrum.data() + groups() * LANES};
      std::vector<Pair> combined(27 * plan.max_sources);
      for (const Batch &b : plan.batches) for (size_t set = 0; set < sets; set++) {
        #pragma omp for schedule(dynamic)
        for (uint32_t f = 0; f < b.sources; f++) {
          const uint32_t child = tree.cells[plan.parents[b.source + f]].child;
          for (uint32_t o = 0; o < 8; o++) {
            const bool empty = !tree.cells[child + o].bodies.size();
            if (!empty) transform.forward(&up[(child + o) * stride + set], sets, s);
            for (size_t k = 0; k < nf; k++) {
              Pair &to = source_spectra[(k / LANES * b.sources + f) * 8 + o];
              to.re[k % LANES] = empty ? 0.0 : s.re[k];
              to.im[k % LANES] = empty ? 0.0 : s.im[k];
            }
          }
        }
        #pragma omp for schedule(dynamic)
        for (size_t g = 0; g < groups(); g++) product(b, g, combined);
        #pragma omp for schedule(dynamic)
        for (uint32_t t = 0; t < b.targets; t++) {
          const OctreeCell &parent = tree.cells[families[b.target + t].parent];
          for (uint32_t o = 0; o < 8; o++) {
            if (!tree.cells[parent.child + o].targets.size()) continue;
            for (size_t k = 0; k < nf; k++) {
              const Pair &from = target_spectra[(k / LANES * b.targets + t) * 8 + o];
              s.re[k] = from.re[k % LANES];
              s.im[k] = from.im[k % LANES];
            }
            transform.inverse(s, scale(parent.level + 1), &down[(parent.child + o) * stride + set], sets);
          }
        }
      }
    }
  }

private:
  size_t order, frequencies;
  std::vector<uint32_t> lattice;
  const Octree &tree;
  const std::vector<Family> &families;
  bool one_set;
  std::vector<std::vector<Pair>> factors;   // per set: [group of LANES frequencies][parent][product]
  M2LPlan plan;
  std::vector<Pair> source_spectra, target_spectra;   // [group][family][child]

  size_t groups() const { return (frequencies + LANES - 1) / LANES; }

  //! One group of frequencies of a batch: every target family from its neighbours.
  void product(const Batch &b, size_t group, std::vector<Pair> &combined) {
    const Pair *source = &source_spectra[group * b.sources * 8];
    for (size_t f = 0; f < b.sources; f++) combine(source + 8 * f, &combined[27 * f]);
    const Pair *table = &factors[one_set ? 0 : b.level - FAR_LEVEL][group * FACTORS];
    for (size_t t = 0; t < b.targets; t++) {
      const uint32_t *neighbour = &plan.neighbours[27 * (b.target + t)];
      const Pair *from[27], *with[27];
      size_t count = 0;
      for (size_t d = 0; d < 27; d++) if (neighbour[d] != NONE) {
        from[count] = &combined[27 * (size_t)neighbour[d]];
        with[count++] = table + 27 * d;
      }
      Pair sums[27];
      for (size_t i = 0; i < 27; i += 3) {
        Pair a{}, m{}, z{};
        for (size_t d = 0; d < count; d++) {
          accumulate(a, with[d][i], from[d][i]);
          accumulate(m, with[d][i + 1], from[d][i + 1]);
          accumulate(z, with[d][i + 2], from[d][i + 2]);
        }
        sums[i] = a; sums[i + 1] = m; sums[i + 2] = z;
      }
      separate(sums, &target_spectra[(group * b.targets + t) * 8]);
    }
  }
};

}  // namespace kifmm
