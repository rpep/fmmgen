#include "kifmm_operators.hpp"
#include "operators_kifmm.h"

#include <Eigen/SVD>

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <type_traits>

namespace kifmm {
namespace {

typedef std::conditional<FMMGEN_KIFMM_COMPONENTS == 2, Complex, double>::type Scalar;
typedef Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> Dense;
typedef Eigen::Matrix3Xd Points;

// Smaller singular values would only amplify the rounding of the precision the matrices are applied in.
template <typename Real>
constexpr double CUTOFF = 4.0 * std::numeric_limits<Real>::epsilon();

// A kernel that decays by more than exp(-30) over a cell's half-width leaves nothing for its far field.
constexpr double MAX_DECAY = 30.0;

template <typename T>
T kernel(double r, double s) {
  double value[2] = {0.0, 0.0}, slope[2];
  fmmgen_kifmm_kernel(r, s, value, slope);
  if constexpr (std::is_same<T, Complex>::value) return Complex(value[0], value[1]);
  else return value[0];
}

Dense interactions(double s, const Points &targets, const Points &sources) {
  Dense K(targets.cols(), sources.cols());
  for (Eigen::Index j = 0; j < sources.cols(); j++)
    for (Eigen::Index i = 0; i < targets.cols(); i++)
      K(i, j) = kernel<Scalar>((targets.col(i) - sources.col(j)).norm(), s);
  return K;
}

#if EIGEN_MAJOR_VERSION >= 5
typedef Eigen::BDCSVD<Dense, Eigen::ComputeFullU | Eigen::ComputeFullV> SVD;
SVD decompose(const Dense &K) { return SVD(K); }
#else
typedef Eigen::BDCSVD<Dense> SVD;
SVD decompose(const Dense &K) { return SVD(K, Eigen::ComputeFullU | Eigen::ComputeFullV); }
#endif

template <typename Real>
void store(const Operators<Real> &op, std::vector<Real> &out, uint32_t slot, const Dense &A) {
  const size_t c = op.components, row = op.stride * c;
  Real *to = out.data() + slot * op.surface * row;
  for (Eigen::Index i = 0; i < A.rows(); i++)
    for (Eigen::Index j = 0; j < A.cols(); j++) {
      to[i * row + j * c] = (Real)std::real(A(i, j));
      if (c == 2) to[i * row + j * c + 1] = (Real)std::imag(A(i, j));
    }
}

template <typename Real>
void make_matrices(const Operators<Real> &op, double s, std::vector<Real> &out) {
  Points unit(3, op.surface);
  for (uint32_t k = 0; k < op.surface; k++) {
    const uint32_t i = op.surface_to_lattice[k], p = op.order;
    unit.col(k) = Eigen::Vector3d(i % p, (i / p) % p, i / (p * p)) * (2.0 / (p - 1)) - Eigen::Vector3d::Ones();
  }
  const Points outer = OUTER * unit, inner = INNER * unit;

  // K = U S V^H. The two surfaces swap roles in the downward problem, so its matrix is the transpose,
  // conj(V) S U^T, and one decomposition serves both. The pseudo-inverse is stored as two factors:
  // multiplied out, it is too ill-conditioned to survive rounding.
  const SVD svd = decompose(interactions(s, outer, inner));
  Eigen::VectorXd inverse = svd.singularValues();
  const double smallest = CUTOFF<Real> * inverse.maxCoeff();
  for (Eigen::Index i = 0; i < inverse.size(); i++) inverse(i) = inverse(i) > smallest ? 1.0 / inverse(i) : 0.0;
  const auto S = inverse.cast<Scalar>().asDiagonal();
  const Dense up_first = svd.matrixU().adjoint(), up_second = svd.matrixV() * S;
  const Dense down_first = svd.matrixV().transpose(), down_second = svd.matrixU().conjugate() * S;
  store(op, out, UP_FIRST, up_first);
  store(op, out, UP_SECOND, up_second);
  store(op, out, DOWN_FIRST, down_first);
  store(op, out, DOWN_SECOND, down_second);
  for (uint32_t octant = 0; octant < 8; octant++) {
    const Eigen::Vector3d centre(octant & 1 ? 0.5 : -0.5, octant & 2 ? 0.5 : -0.5, octant & 4 ? 0.5 : -0.5);
    const Dense K = interactions(s, outer, (0.5 * inner).colwise() + centre);
    store(op, out, M2M + octant, up_second * (up_first * K));
    store(op, out, L2L + octant, (K.transpose() * down_second) * down_first);
  }
}

}  // namespace

template <typename Real>
Operators<Real>::Operators(uint32_t p, const std::vector<double> &scales)
    : order(p), surface(6 * (p - 1) * (p - 1) + 2), stride((surface + 3) & ~3u), components(FMMGEN_KIFMM_COMPONENTS),
      modes(FMMGEN_KIFMM_COMPONENTS == 2 ? 2 * p : p + 1), lattice_to_surface(p * p * p, -1) {
  for (uint32_t i = 0; i < p * p * p; i++) {
    const uint32_t at[3] = {i % p, (i / p) % p, i / (p * p)};
    if (std::none_of(at, at + 3, [&](uint32_t a) { return a == 0 || a == p - 1; })) continue;
    lattice_to_surface[i] = (int32_t)surface_to_lattice.size();
    surface_to_lattice.push_back(i);
    for (uint32_t a : at) points.push_back((Real)(2.0 * a / (p - 1) - 1.0));
    points.push_back(0);
  }
  for (const Complex &w : roots_of_unity(2 * p)) {
    twiddles.push_back((Real)w.real());
    twiddles.push_back((Real)w.imag());
  }
  matrices.assign(scales.size(), std::vector<Real>((size_t)MATRICES * surface * stride * components, 0));
  factors.assign(scales.size(), std::vector<Real>((size_t)frequencies() * 2 * FACTORS, 0));
  const auto vanishes = [&](size_t i) { return FMMGEN_KIFMM_DECAY * scales[i] > MAX_DECAY; };
  #pragma omp parallel for schedule(dynamic)
  for (size_t i = 0; i < scales.size(); i++) if (!vanishes(i)) make_matrices(*this, scales[i], matrices[i]);
  for (size_t i = 0; i < scales.size(); i++) if (!vanishes(i))
    make_factors(p, modes, 2.0 * INNER / (p - 1), [s = scales[i]](double x, double y, double z) {
      return kernel<Complex>(std::hypot(x, y, z), s);
    }, factors[i]);
}

#ifdef FMMGEN_VULKAN
template struct Operators<float>;
#else
template struct Operators<double>;
#endif

}  // namespace kifmm
