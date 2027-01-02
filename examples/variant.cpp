#include "variant.hpp"
#include "operators.h"
#include "utils.hpp"
#include <stdexcept>

// Of these many sets of sources at once, side by side in every array.
#ifndef FMMGEN_VECTORS
#define FMMGEN_VECTORS 1
#endif

// Set by operators that are not Taylor expansions, which have tables of their sizes.
#if defined FMMGEN_SPHERICAL || defined FMMGEN_OWN_SIZES
static size_t full_msize(size_t order) { return FMMGEN_VECTORS * FMMGEN_MULTIPOLESIZE[order]; }
static size_t full_lsize(size_t order) { return FMMGEN_VECTORS * FMMGEN_LOCALSIZE[order]; }
#elif defined FMMGEN_DIM && FMMGEN_DIM == 2
static size_t full_msize(size_t order) {
  return FMMGEN_VECTORS * (order + 1) * (order + 2) / 2 - FMMGEN_SOURCESIZE * FMMGEN_SOURCEORDER / 2;
}
static size_t full_lsize(size_t order) {
  return FMMGEN_VECTORS * (order - FMMGEN_SOURCEORDER + 1) * (order - FMMGEN_SOURCEORDER + 2) / 2;
}
#else
static size_t full_msize(size_t order) { return FMMGEN_VECTORS * Msize(order, FMMGEN_SOURCEORDER); }
static size_t full_lsize(size_t order) { return FMMGEN_VECTORS * Lsize(order, FMMGEN_SOURCEORDER); }
#endif

#if defined FMMGEN_DIM && FMMGEN_DIM == 2
// The operators of a two-dimensional kernel have no z argument.
template <void (*F)(double, double, double *, double *, int)>
static void flat(double x, double y, double, double *a, double *b, int order) { F(x, y, a, b, order); }

static const FMMVariant kFull = {
    flat<S2M>, flat<M2M>, flat<M2L>, flat<L2L>, flat<L2P>, flat<M2P>, full_msize, full_lsize, "two-dimensional",
};
#else
static const FMMVariant kFull = {
    S2M, M2M, M2L, L2L, L2P, M2P, full_msize, full_lsize, "uncompressed",
};
#endif

#ifdef FMMGEN_COMPRESSED
// The generated tables, rather than a local (order+1)*(order+1): the header is
// the single source of truth for sizes the caller cannot otherwise derive.
static size_t comp_msize(size_t order) { return FMMGEN_VECTORS * FMMGEN_MULTIPOLESIZE[order]; }
static size_t comp_lsize(size_t order) { return FMMGEN_VECTORS * FMMGEN_LOCALSIZE[order]; }

static const FMMVariant kCompressed = {
    S2Mc, M2Mc, M2Lc, L2Lc, L2Pc, M2Pc, comp_msize, comp_lsize, "harmonic-compressed",
};
#endif

#ifdef FMMGEN_PLANAR
static size_t planar_msize(size_t order) { return FMMGEN_VECTORS * FMMGEN_PLANAR_MULTIPOLESIZE[order]; }
static size_t planar_lsize(size_t order) { return FMMGEN_VECTORS * FMMGEN_PLANAR_LOCALSIZE[order]; }

static const FMMVariant kPlanar = {
    S2Mxy, M2Mxy, M2Lxy, L2Lxy, L2Pxy, M2Pxy, planar_msize, planar_lsize, "planar",
};
#endif

const FMMVariant *fmm = &kFull;

bool fmm_have_compressed() {
#ifdef FMMGEN_COMPRESSED
  return true;
#else
  return false;
#endif
}

bool fmm_have_planar() {
#ifdef FMMGEN_PLANAR
  return true;
#else
  return false;
#endif
}

void fmm_select(FMMVariantKind kind) {
  switch (kind) {
    case FMMVariantKind::Full:
      fmm = &kFull;
      return;
    case FMMVariantKind::Compressed:
#ifdef FMMGEN_COMPRESSED
      fmm = &kCompressed;
      return;
#else
      throw std::runtime_error(
          "compressed operators were not generated: set compress=True in "
          "examples/example.py and regenerate");
#endif
    case FMMVariantKind::Planar:
#ifdef FMMGEN_PLANAR
      fmm = &kPlanar;
      return;
#else
      throw std::runtime_error(
          "planar operators were not generated: set planar=True in "
          "examples/example.py and regenerate");
#endif
  }
}
