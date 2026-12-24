#include "kifmm_tree.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace kifmm {
namespace {

struct Keyed { uint64_t key; uint32_t index; };

//! Two zero bits between each of the low 21 bits.
uint64_t spread_bits(uint64_t v) {
  v = (v | (v << 32)) & 0x1f00000000ffffULL;
  v = (v | (v << 16)) & 0x1f0000ff0000ffULL;
  v = (v | (v << 8)) & 0x100f00f00f00f00fULL;
  v = (v | (v << 4)) & 0x10c30c30c30c30c3ULL;
  v = (v | (v << 2)) & 0x1249249249249249ULL;
  return v;
}

void radix_sort(std::vector<Keyed> &items) {
  constexpr uint32_t BITS = 11, MASK = (1u << BITS) - 1;
  std::vector<Keyed> sorted(items.size());
  for (uint32_t shift = 0; shift < 3 * MAX_LEVEL; shift += BITS) {
    std::vector<size_t> offset(MASK + 2, 0);
    for (const Keyed &k : items) offset[((k.key >> shift) & MASK) + 1]++;
    for (size_t i = 1; i < offset.size(); i++) offset[i] += offset[i - 1];
    for (const Keyed &k : items) sorted[offset[(k.key >> shift) & MASK]++] = k;
    items.swap(sorted);
  }
}

typedef std::array<uint32_t, 27> Neighbours;
constexpr uint32_t SELF = 13;

//! Do the closed boxes touch or overlap?
bool adjacent(const OctreeCell &a, const OctreeCell &b) {
  const uint32_t level = std::max(a.level, b.level);
  for (int d = 0; d < 3; d++) {
    const uint32_t la = a.ijk[d] << (level - a.level), lb = b.ijk[d] << (level - b.level);
    if (la > lb + (1u << (level - b.level)) || lb > la + (1u << (level - a.level))) return false;
  }
  return true;
}

//! For each cell and each of the 27 positions around it: the cell there, or the coarser leaf that covers it.
std::vector<Neighbours> find_neighbours(const Octree &tree) {
  std::vector<Neighbours> around(tree.cells.size());
  around[0].fill(NONE);
  around[0][SELF] = 0;
  for (size_t i = 1; i < tree.cells.size(); i++) {
    const OctreeCell &cell = tree.cells[i];
    for (uint32_t n = 0; n < 27; n++) {
      const uint32_t step[3] = {n % 3, (n / 3) % 3, n / 9};
      uint32_t slot = 0, octant = 0, stride = 1;
      for (int d = 0; d < 3; d++) {
        // In units of a child, from the start of the parent's neighbourhood.
        const uint32_t position = (cell.ijk[d] & 1) + step[d] + 1;
        slot += stride * (position / 2);
        octant |= (position & 1) << d;
        stride *= 3;
      }
      const uint32_t cover = around[cell.parent][slot];
      around[i][n] = cover != NONE && !tree.cells[cover].leaf() ? tree.cells[cover].child + octant : cover;
    }
  }
  return around;
}

//! A coarse leaf can cover several positions: list each cell once.
std::vector<uint32_t> distinct(Neighbours cells) {
  std::sort(cells.begin(), cells.end());
  std::vector<uint32_t> out(cells.begin(), std::unique(cells.begin(), cells.end()));
  if (out.back() == NONE) out.pop_back();
  return out;
}

struct ListBuilder {
  const Octree &tree;
  const uint32_t direct;
  std::vector<Neighbours> around;
  Lists lists;

  ListBuilder(const Octree &t, uint32_t most) : tree(t), direct(most), around(find_neighbours(t)) {}

  bool small(const OctreeCell &cell) const { return cell.bodies.size() <= direct; }

  //! Leaves that touch the parent but not the cell itself.
  void coarse(uint32_t c, std::vector<uint32_t> &out) const {
    const OctreeCell &cell = tree.cells[c];
    if (cell.parent == NONE) return;
    for (uint32_t b : distinct(around[cell.parent])) {
      const OctreeCell &other = tree.cells[b];
      if (other.leaf() && other.bodies.size() && !adjacent(other, cell)) out.push_back(b);
    }
  }

  //! Whatever touches a leaf, refined until it is a leaf too or is separated from it.
  void fine(uint32_t c) {
    const OctreeCell &cell = tree.cells[c];
    std::vector<uint32_t> stack = distinct(around[c]);
    while (!stack.empty()) {
      const uint32_t b = stack.back();
      stack.pop_back();
      const OctreeCell &other = tree.cells[b];
      if (!other.bodies.size()) continue;
      if (!adjacent(other, cell) && !small(other)) lists.far.values.push_back(b);
      else if (other.leaf()) lists.near.values.push_back(b);
      else for (uint32_t o = 0; o < 8; o++) stack.push_back(other.child + o);
    }
  }

  void family(uint32_t c) {
    Family f{c, around[c]};
    bool any = false;
    for (uint32_t n = 0; n < 27; n++) {
      uint32_t &b = f.neighbour[n];
      // Siblings all touch, so a family does not act on itself.
      if (n == SELF || b == NONE || tree.cells[b].leaf() || !tree.cells[b].bodies.size()) b = NONE;
      any = any || b != NONE;
    }
    if (any) lists.families.push_back(f);
  }

  void build() {
    for (uint32_t c = 0; c < tree.cells.size(); c++) {
      const OctreeCell &cell = tree.cells[c];
      if (!cell.bodies.size()) continue;
      if (cell.leaf()) lists.leaves.push_back(c);
      else family(c);
      if (!(cell.leaf() && small(cell))) coarse(c, lists.local.values);
      if (lists.local.values.size() > lists.local.offsets.back()) {
        lists.cells.push_back(c);
        lists.local.end_row();
      }
    }
    // Consecutive leaves must hold consecutive bodies, for work to be cut into ranges of bodies.
    std::sort(lists.leaves.begin(), lists.leaves.end(), [&](uint32_t a, uint32_t b) {
      return tree.cells[a].bodies.begin < tree.cells[b].bodies.begin;
    });
    for (uint32_t c : lists.leaves) {
      if (small(tree.cells[c])) coarse(c, lists.near.values);
      fine(c);
      lists.near.end_row();
      lists.far.end_row();
    }
  }
};

}  // namespace

Octree build_octree(const double *x, size_t n, size_t ncrit) {
  if (n == 0 || n >= NONE) throw std::runtime_error("unsupported number of particles");
  Octree tree;
  double low[3], high[3], centre[3], extent = 0.0;
  for (int d = 0; d < 3; d++) {
    low[d] = std::numeric_limits<double>::infinity();
    high[d] = -low[d];
    for (size_t i = 0; i < n; i++) {
      low[d] = std::min(low[d], x[3*i + d]);
      high[d] = std::max(high[d], x[3*i + d]);
    }
    centre[d] = 0.5 * low[d] + 0.5 * high[d];
    extent = std::max(extent, high[d] - low[d]);
  }
  if (extent > 0.0) tree.H = 0.5 * extent * (1.0 + 1e-6);   // keeps every body strictly inside

  std::vector<Keyed> keyed(n);
  #pragma omp parallel for
  for (size_t i = 0; i < n; i++) {
    uint64_t key = 0;
    for (int d = 0; d < 3; d++) {
      const double at = 0.5 * ((x[3*i + d] - centre[d]) / tree.H + 1.0) * (1 << MAX_LEVEL);
      key |= spread_bits((uint64_t)std::min(std::max(at, 0.0), (1 << MAX_LEVEL) - 1.0)) << d;
    }
    keyed[i] = {key, (uint32_t)i};
  }
  radix_sort(keyed);

  OctreeCell root;
  root.bodies.end = (uint32_t)n;
  tree.cells.push_back(root);
  tree.levels = {0, 1};
  for (uint32_t level = 0; level < MAX_LEVEL; level++) {
    const uint32_t shift = 3 * (MAX_LEVEL - level - 1);
    for (uint32_t c = tree.levels[level]; c < tree.levels[level + 1]; c++) {
      const OctreeCell cell = tree.cells[c];
      if (cell.bodies.size() <= ncrit) continue;
      tree.cells[c].child = (uint32_t)tree.cells.size();
      uint32_t begin = cell.bodies.begin;
      for (uint32_t octant = 0; octant < 8; octant++) {
        OctreeCell child;
        child.level = level + 1;
        child.parent = c;
        for (int d = 0; d < 3; d++) child.ijk[d] = 2 * cell.ijk[d] + ((octant >> d) & 1);
        const auto end = std::partition_point(
            keyed.begin() + begin, keyed.begin() + cell.bodies.end,
            [&](const Keyed &k) { return ((k.key >> shift) & 7) <= octant; });
        child.bodies = {begin, (uint32_t)(end - keyed.begin())};
        begin = child.bodies.end;
        tree.cells.push_back(child);
      }
    }
    if (tree.cells.size() == tree.levels.back()) break;
    tree.levels.push_back((uint32_t)tree.cells.size());
  }

  tree.original.resize(n);
  tree.body.resize(n);
  #pragma omp parallel for schedule(dynamic, 64)
  for (size_t c = 0; c < tree.cells.size(); c++) {
    const OctreeCell &cell = tree.cells[c];
    if (!cell.leaf()) continue;
    for (uint32_t m = cell.bodies.begin; m < cell.bodies.end; m++) {
      const uint32_t i = tree.original[m] = keyed[m].index;
      for (int d = 0; d < 3; d++)
        tree.body[m][d] = (x[3*(size_t)i + d] - centre[d]) / tree.H - cell.centre(d);
    }
  }
  return tree;
}

Lists build_lists(const Octree &tree, uint32_t direct) {
  ListBuilder b(tree, direct);
  b.build();
  return std::move(b.lists);
}

M2LPlan plan_m2l(const Octree &tree, const std::vector<Family> &families, size_t most, bool one_level_each) {
  M2LPlan plan;
  std::vector<uint32_t> slot(tree.cells.size(), NONE);
  size_t forget = 0;   // parents before this one belong to earlier batches
  for (uint32_t t = 0; t < families.size(); t++) {
    const Family &f = families[t];
    const uint32_t level = tree.cells[f.parent].level + 1;
    const size_t extra = std::count_if(f.neighbour.begin(), f.neighbour.end(),
                                       [&](uint32_t b) { return b != NONE && slot[b] == NONE; });
    if (plan.batches.empty() || plan.batches.back().targets >= most || plan.batches.back().sources + extra > most ||
        (one_level_each && plan.batches.back().level != level)) {
      for (; forget < plan.parents.size(); forget++) slot[plan.parents[forget]] = NONE;
      plan.batches.push_back({(uint32_t)plan.parents.size(), 0, t, 0, level});
    }
    Batch &batch = plan.batches.back();
    for (uint32_t b : f.neighbour) {
      if (b != NONE && slot[b] == NONE) {
        slot[b] = batch.sources++;
        plan.parents.push_back(b);
      }
      plan.neighbours.push_back(b == NONE ? NONE : slot[b]);
    }
    batch.targets++;
    plan.max_sources = std::max<size_t>(plan.max_sources, batch.sources);
    plan.max_targets = std::max<size_t>(plan.max_targets, batch.targets);
  }
  return plan;
}

}  // namespace kifmm
