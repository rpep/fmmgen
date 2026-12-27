#pragma once
// Octree and interaction lists for the kernel-independent solvers.
//
// The dual-tree traversal of tree.hpp pairs cells at arbitrary offsets. M2L by
// FFT needs the few offsets a regular octree has, so this solver builds its own:
// same-level M2L between children of neighbouring parents (V list), and U, W and
// X lists where the depth of the tree changes.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <utility>
#include <vector>

// What the solvers compute at the targets. The other elements of the results are 0.
#ifndef FMMGEN_POTENTIAL
#define FMMGEN_POTENTIAL 1
#endif
#ifndef FMMGEN_FIELD
#define FMMGEN_FIELD 1
#endif
constexpr bool WANT_POTENTIAL = FMMGEN_POTENTIAL, WANT_FIELD = FMMGEN_FIELD;

namespace kifmm {

constexpr uint32_t NONE = 0xffffffffu;
constexpr uint32_t MAX_LEVEL = 18;   // deepest level whose cells single precision still resolves

struct Span {
  uint32_t begin = 0, end = 0;
  uint32_t size() const { return end - begin; }
};

struct OctreeCell {
  std::array<uint32_t, 3> ijk{};   // position on the grid of its level
  uint32_t level = 0, parent = NONE;
  uint32_t child = NONE;           // first of eight consecutive children
  Span bodies;                     // sources
  Span targets;                    // the same as `bodies`, unless the tree has targets of its own

  bool leaf() const { return child == NONE; }
  double h() const { return std::ldexp(1.0, -(int)level); }
  //! In units of the root's half-width, from its centre: exact in single precision.
  double centre(int d) const { return (2.0 * ijk[d] + 1.0) * h() - 1.0; }
};

//! Cells are ordered by level, and siblings are consecutive.
struct Octree {
  double H = 1.0;                        // half-width of the root cell
  std::vector<OctreeCell> cells;
  std::vector<uint32_t> levels;          // first cell of each level, then the number of cells
  std::vector<uint32_t> original;        // index of each sorted body in the input
  std::vector<std::array<double, 3>> body;   // offset from its leaf's centre, in units of H
  bool separate = false;                 // are the targets other points than the bodies?
  std::vector<uint32_t> target_original;
  std::vector<std::array<double, 3>> target;

  /*! Bodies of several kinds, such as charges and dipoles, come one kind after another in each leaf. */
  uint32_t kinds = 1;
  std::vector<uint32_t> ends;            // where each kind ends in each cell, if there are several
  Span part(uint32_t cell, uint32_t kind) const {
    if (kinds == 1) return cells[cell].bodies;
    const uint32_t *end = &ends[(size_t)cell * kinds];
    return {kind ? end[kind - 1] : cells[cell].bodies.begin, end[kind]};
  }
  //! For the solvers, which count the kinds from 1: 0 is for bodies that have the numbers of all kinds.
  uint32_t kind(uint32_t k) const { return kinds == 1 ? 0 : k + 1; }

  uint32_t depth() const { return (uint32_t)levels.size() - 2; }
};

/*! Split cells that hold more than ncrit of the n bodies at x (three coordinates each) and the m targets
    at y. Without y, the bodies are the targets. counts: how many bodies there are of each kind, in the order of x, if
    they are not all alike. */
Octree build_octree(const double *x, size_t n, size_t ncrit, const double *y = nullptr, size_t m = 0,
                    const std::vector<size_t> &counts = {});

//! Row i holds values[offsets[i]] up to values[offsets[i + 1]].
template <typename T>
struct Rows {
  std::vector<uint32_t> offsets{0};
  std::vector<T> values;
  void end_row() { offsets.push_back((uint32_t)values.size()); }
  uint32_t size() const { return (uint32_t)offsets.size() - 1; }
};

//! Eight sibling targets, and the parents around theirs whose children act on them (or NONE).
struct Family {
  uint32_t parent;
  std::array<uint32_t, 27> neighbour;
};

struct Lists {
  std::vector<uint32_t> sources;  // leaves with bodies
  std::vector<uint32_t> leaves;   // leaves with targets, in the order of those
  Rows<uint32_t> near;            // per leaf: leaves for P2P (U list)
  Rows<uint32_t> far;             // per leaf: cells for M2P (W list)
  std::vector<uint32_t> cells;    // cells with a row in `local`
  Rows<uint32_t> local;           // leaves for P2L (X list)
  std::vector<Family> families;   // M2L (V list)
};

//! Up to `direct` bodies are summed directly rather than through an expansion of that many numbers.
Lists build_lists(const Octree &tree, uint32_t direct);

/*! The octree for which a solve is fastest, with its lists, among those that hold at most `most` in a leaf, or
    fewer. The trees that `cost` sees have cells but no bodies yet. */
std::pair<Octree, Lists> cheapest_octree(const double *x, size_t n, size_t most, uint32_t direct,
                                         const std::function<double(const Octree &, const Lists &)> &cost,
                                         const double *y = nullptr, size_t m = 0,
                                         const std::vector<size_t> &counts = {});

/*! No particles closer than this act on each other through expansions, in the units of H. Infinite if none do.
    Cells that do not touch have at least the width of the smaller one between them. */
double shortest_far(const Octree &tree, const Lists &lists);

//! M2L of the families [target, target + targets), whose neighbours are `sources` families.
struct Batch { uint32_t source = 0, sources = 0, target = 0, targets = 0, level = 0; };

//! M2L goes through spectra, which are too large to keep for the whole tree at once.
struct M2LPlan {
  std::vector<Batch> batches;
  std::vector<uint32_t> parents;      // the source families of each batch in turn
  std::vector<uint32_t> neighbours;   // 27 per target family: position among its batch's sources, or NONE
  size_t max_sources = 0, max_targets = 0;
};

/*! Batches of at most `most` source and target families, at least 27. Families are
    in Morton order on each level, so consecutive ones share most of their neighbours. */
M2LPlan plan_m2l(const Octree &tree, const std::vector<Family> &families, size_t most, bool one_level_each);

}  // namespace kifmm
