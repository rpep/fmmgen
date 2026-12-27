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

  bool few(const Span &span) const { return span.size() <= direct; }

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
      if (!adjacent(other, cell) && !few(other.bodies)) lists.far.values.push_back(b);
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
      if (cell.leaf() && cell.bodies.size()) lists.sources.push_back(c);
      if (!cell.targets.size()) continue;
      if (cell.leaf()) lists.leaves.push_back(c);
      else family(c);
      if (!(cell.leaf() && few(cell.targets))) coarse(c, lists.local.values);
      if (lists.local.values.size() > lists.local.offsets.back()) {
        lists.cells.push_back(c);
        lists.local.end_row();
      }
    }
    // Consecutive leaves must hold consecutive targets, for work to be cut into ranges of targets.
    std::sort(lists.leaves.begin(), lists.leaves.end(), [&](uint32_t a, uint32_t b) {
      return tree.cells[a].targets.begin < tree.cells[b].targets.begin;
    });
    for (uint32_t c : lists.leaves) {
      if (few(tree.cells[c].targets)) coarse(c, lists.near.values);
      fine(c);
      lists.near.end_row();
      lists.far.end_row();
    }
  }
};

}  // namespace

namespace {

//! Which cell of the deepest level each of n points is in, in order.
std::vector<Keyed> sorted_keys(const double *x, size_t n, const double *centre, double H) {
  std::vector<Keyed> keyed(n);
  #pragma omp parallel for
  for (size_t i = 0; i < n; i++) {
    uint64_t key = 0;
    for (int d = 0; d < 3; d++) {
      const double at = 0.5 * ((x[3*i + d] - centre[d]) / H + 1.0) * (1 << MAX_LEVEL);
      key |= spread_bits((uint64_t)std::min(std::max(at, 0.0), (1 << MAX_LEVEL) - 1.0)) << d;
    }
    keyed[i] = {key, (uint32_t)i};
  }
  radix_sort(keyed);
  return keyed;
}

//! The particles in the order of the tree, which is the same however far it is split.
struct Bodies {
  const double *x, *y;
  double H = 1.0, centre[3];
  std::vector<Keyed> keys, target_keys;
  const std::vector<size_t> &counts;

  Bodies(const double *bodies, size_t n, const double *targets, size_t m, const std::vector<size_t> &of_each_kind)
      : x(bodies), y(targets), counts(of_each_kind) {
    if (n == 0 || n >= NONE || (y && (m == 0 || m >= NONE))) throw std::runtime_error("unsupported number of particles");
    double extent = 0.0;
    for (int d = 0; d < 3; d++) {
      double low = std::numeric_limits<double>::infinity(), high = -low;
      const auto cover = [&](double v) {
        low = std::min(low, v);
        high = std::max(high, v);
      };
      for (size_t i = 0; i < n; i++) cover(x[3*i + d]);
      for (size_t i = 0; y && i < m; i++) cover(y[3*i + d]);
      centre[d] = 0.5 * low + 0.5 * high;
      extent = std::max(extent, high - low);
    }
    if (extent > 0.0) H = 0.5 * extent * (1.0 + 1e-6);   // keeps every body strictly inside
    keys = sorted_keys(x, n, centre, H);
    if (y) target_keys = sorted_keys(y, m, centre, H);
  }

  //! The cells of a tree with at most ncrit in a leaf.
  Octree split(size_t ncrit) const {
    Octree tree;
    tree.H = H;
    tree.separate = y != nullptr;
    OctreeCell root;
    root.bodies.end = (uint32_t)keys.size();
    root.targets.end = (uint32_t)(y ? target_keys : keys).size();
    tree.cells.push_back(root);
    tree.levels = {0, 1};
    for (uint32_t level = 0; level < MAX_LEVEL; level++) {
      const uint32_t shift = 3 * (MAX_LEVEL - level - 1);
      for (uint32_t c = tree.levels[level]; c < tree.levels[level + 1]; c++) {
        const OctreeCell cell = tree.cells[c];
        if ((size_t)cell.bodies.size() + (y ? cell.targets.size() : 0) <= ncrit) continue;
        tree.cells[c].child = (uint32_t)tree.cells.size();
        uint32_t begin = cell.bodies.begin, first = cell.targets.begin;
        for (uint32_t octant = 0; octant < 8; octant++) {
          OctreeCell child;
          child.level = level + 1;
          child.parent = c;
          for (int d = 0; d < 3; d++) child.ijk[d] = 2 * cell.ijk[d] + ((octant >> d) & 1);
          const auto part = [&](const std::vector<Keyed> &sorted, uint32_t from, uint32_t to) {
            const auto end = std::partition_point(sorted.begin() + from, sorted.begin() + to,
                                                  [&](const Keyed &k) { return ((k.key >> shift) & 7) <= octant; });
            return Span{from, (uint32_t)(end - sorted.begin())};
          };
          child.bodies = part(keys, begin, cell.bodies.end);
          begin = child.bodies.end;
          child.targets = y ? part(target_keys, first, cell.targets.end) : child.bodies;
          first = child.targets.end;
          tree.cells.push_back(child);
        }
      }
      if (tree.cells.size() == tree.levels.back()) break;
      tree.levels.push_back((uint32_t)tree.cells.size());
    }
    return tree;
  }

  //! Fill the leaves.
  void place(Octree &tree) const {
    tree.original.resize(keys.size());
    tree.body.resize(keys.size());
    tree.target_original.resize(target_keys.size());
    tree.target.resize(target_keys.size());
    std::vector<Keyed> by_kind;
    if (counts.size() > 1) {
      tree.kinds = (uint32_t)counts.size();
      tree.ends.assign(tree.cells.size() * tree.kinds, 0);
      by_kind.resize(keys.size());
    }
    #pragma omp parallel for schedule(dynamic, 64)
    for (size_t c = 0; c < tree.cells.size(); c++) {
      const OctreeCell &cell = tree.cells[c];
      if (!cell.leaf()) continue;
      uint32_t end = cell.bodies.begin;
      size_t first = 0;
      for (uint32_t kind = 0; tree.kinds > 1 && kind < tree.kinds; first += counts[kind++]) {
        for (uint32_t k = cell.bodies.begin; k < cell.bodies.end; k++)
          if (keys[k].index >= first && keys[k].index < first + counts[kind]) by_kind[end++] = keys[k];
        tree.ends[c * tree.kinds + kind] = end;
      }
      const auto fill = [&](const double *at, const std::vector<Keyed> &sorted, Span span,
                            std::vector<uint32_t> &original, std::vector<std::array<double, 3>> &offset) {
        for (uint32_t k = span.begin; k < span.end; k++) {
          const uint32_t i = original[k] = sorted[k].index;
          for (int d = 0; d < 3; d++) offset[k][d] = (at[3*(size_t)i + d] - centre[d]) / H - cell.centre(d);
        }
      };
      fill(x, tree.kinds > 1 ? by_kind : keys, cell.bodies, tree.original, tree.body);
      if (y) fill(y, target_keys, cell.targets, tree.target_original, tree.target);
    }
    if (!y) {
      tree.target_original = tree.original;
      tree.target = tree.body;
    }
  }
};

}  // namespace

Octree build_octree(const double *x, size_t n, size_t ncrit, const double *y, size_t m,
                    const std::vector<size_t> &counts) {
  const Bodies bodies(x, n, y, m, counts);
  Octree tree = bodies.split(ncrit);
  bodies.place(tree);
  return tree;
}

Lists build_lists(const Octree &tree, uint32_t direct) {
  ListBuilder b(tree, direct);
  b.build();
  return std::move(b.lists);
}

std::pair<Octree, Lists> cheapest_octree(const double *x, size_t n, size_t most, uint32_t direct,
                                         const std::function<double(const Octree &, const Lists &)> &cost,
                                         const double *y, size_t m, const std::vector<size_t> &counts) {
  const Bodies bodies(x, n, y, m, counts);
  std::pair<Octree, Lists> best;
  double least = std::numeric_limits<double>::infinity();
  size_t cells = 0;
  // In steps of about sqrt(2): 512, 384, 256, 192, ...
  for (size_t ncrit = most; ncrit >= 32; ncrit = ncrit % 3 ? ncrit / 4 * 3 : ncrit / 3 * 2) {
    Octree tree = bodies.split(ncrit);
    if (tree.cells.size() == cells) continue;
    cells = tree.cells.size();
    Lists lists = build_lists(tree, direct);
    const double c = cost(tree, lists);
    if (c > 1.1 * least) break;   // smaller leaves only get slower from here, and take longest to try
    if (c < 0.95 * least) {   // they also take longer to set up
      least = c;
      best = {std::move(tree), std::move(lists)};
    }
  }
  bodies.place(best.first);
  return best;
}

double shortest_far(const Octree &tree, const Lists &lists) {
  double h = INFINITY;
  for (const Family &f : lists.families) h = std::min(h, 0.5 * tree.cells[f.parent].h());
  for (uint32_t c : lists.far.values) h = std::min(h, tree.cells[c].h());
  for (uint32_t c : lists.cells) h = std::min(h, tree.cells[c].h());
  return 2.0 * h * tree.H;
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
