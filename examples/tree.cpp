#include <memory>
#include "tree.hpp"
#include "variant.hpp"
#include <stdexcept>
#include <string>
#include<cmath>
#include<vector>
#include<array>
#include<algorithm>
#include "utils.hpp"
#include "calculate.hpp"
#include "operators.h"

template <int D>
Cell<D>::Cell(std::array<double, D> centre, double r, size_t parent, size_t level, size_t ncrit) {
    this->centre = centre;
    this->r = r;
    this->rmax = sqrt(D * r * r);
    this->parent = parent;
    this->level = level;
    this->child.fill(0);
    this->leaf.resize(ncrit, 0);
    this->nleaf = 0;
    this->nchild = 0;
}

template <int D>
Cell<D>::~Cell() {
  #ifdef FMMLIBDEBUG
    std::cout << "Destructor of Cell called" << std::endl;
  #endif
}

template <int D>
Cell<D>::Cell(const Cell& other) {
    this->centre = other.centre;
    this->r = other.r;
    this->rmax = other.rmax;
    this->parent = other.parent;
    this->level = other.level;
    this->child = other.child;
    std::copy(other.leaf.begin(), other.leaf.end(), std::back_inserter(this->leaf));
    this->nleaf = other.nleaf;
    this->nchild = other.nchild;
}

template <int D>
Cell<D>::Cell(Cell&& other) {
  this->centre = other.centre;
  this->r = other.r;
  this->rmax = other.rmax;
  this->parent = other.parent;
  this->level = other.level;
  this->child = other.child;
  this->M = other.M;
  this->L = other.L;
  this->leaf = other.leaf;
  this->nleaf = other.nleaf;
  this->nchild = other.nchild;
  other.leaf.clear();
}

template <int D>
void printTreeParticles(std::vector<Cell<D>> &cells, size_t cell, size_t depth) {
  for(size_t i = 0; i < depth; i++) {
    std::cout << "         ";
  }
  std::cout << cell << " (";
  for (int d = 0; d < D; d++) {
    std::cout << cells[cell].centre[d];
    if (d + 1 < D) std::cout << ",";
  }
  std::cout << ") : (";
  size_t nchild = 0;
  for(size_t octant = 0; octant < Cell<D>::NCHILD; octant++) {
    if (cells[cell].nchild & (1 << octant)) {
      nchild += 1;
    }
  }

  if (nchild == 0) {
    for(size_t i = 0; i < cells[cell].nleaf; i++) {
      std::cout << cells[cell].leaf[i];
      if (i != (cells[cell].nleaf - 1)) {
        std::cout << ",";
      }
    }
  }
  std::cout << ")" << std::endl;
  for(size_t octant = 0; octant < Cell<D>::NCHILD; octant++) {
    if (cells[cell].nchild & (1 << octant)) {
      printTreeParticles(cells, cells[cell].child[octant], depth + 1);
    }
  }
}

// Which of the 2^D children a point falls into, relative to a cell centre:
// bit d is set if the point's coordinate d is greater than the cell centre's.
template <int D>
static inline size_t octant_of(const double *r, const std::array<double, D> &centre) {
  size_t octant = 0;
  for (int d = 0; d < D; d++) {
    octant |= (size_t)(r[d] > centre[d]) << d;
  }
  return octant;
}

template <int D>
void add_child(std::vector<Cell<D>> &cells, size_t octant, size_t p, size_t ncrit) {
    size_t c = cells.size();
    double r = cells[p].r / 2.0;
    std::array<double, D> centre;
    for (int d = 0; d < D; d++) {
      // The bit extract must be forced to signed arithmetic: octant is
      // unsigned, and "0 * 2 - 1" computed in an unsigned type underflows to
      // a huge positive value instead of -1. See split_cell's comment on the
      // same trap in the original (per-axis) formula this generalises.
      int bit = (int)((octant >> d) & 1);
      centre[d] = cells[p].centre[d] + r * (bit * 2 - 1);
    }
    size_t parent = p;
    size_t level = cells[p].level + 1;
    cells.push_back(Cell<D>(centre, r, parent, level, ncrit));
    cells[p].child[octant] = c;
    cells[c].nleaf = 0;
    cells[p].nchild = (cells[p].nchild | (1 << octant));
}

template <int D>
void split_cell(std::vector<Cell<D>> &cells, std::vector<Particle<D>> &particles, size_t p, size_t ncrit) {
  size_t l, c;
  size_t octant;
  for(size_t i = 0; i < cells[p].leaf.size(); i++) {
    l = cells[p].leaf[i];
    octant = octant_of<D>(particles[l].r, cells[p].centre);

    if (!((cells[p].nchild) & (1 << octant))) {
      add_child<D>(cells, octant, p, ncrit);
    }
    c = cells[p].child[octant];
    cells[c].leaf[cells[c].nleaf] = l;
    cells[c].nleaf += 1;
    if (cells[c].nleaf >= ncrit) {
      split_cell<D>(cells, particles, c, ncrit);
  }
  }
}

/*! A tree whose cells fit the particles in them, for thin or uneven systems. A cell is cut across the middle of its
    longest side, and the parts again, up to D times for up to 2^D children, so cells stay close to cubes, and there
    are as many ways to split as the particles there have dimensions. */
template <int D>
class Bisection {
  struct Point {
    std::array<double, D> r;
    uint32_t index;
  };
  struct Box {
    std::array<double, D> low, high;
    int longest() const {
      int d = 0;
      for (int e = 1; e < D; e++) if (high[e] - low[e] > high[d] - low[d]) d = e;
      return d;
    }
  };
  struct Node {
    std::array<double, D> centre;
    double r = 0.0, rmax = 0.0;
    size_t begin, end, size = 1;         // size: how many cells there are from here down
    std::vector<std::unique_ptr<Node>> children;
  };
  static constexpr size_t TASK = 2000;   // points that are worth a task

  std::vector<Point> points;             // those of each cell next to each other
  const size_t ncrit;
  std::array<double, D> origin{};
  double H = 0.0;

  Box bounds(size_t begin, size_t end) const {
    Box b;
    b.low = b.high = points[begin].r;
    for (size_t i = begin + 1; i < end; i++)
      for (int d = 0; d < D; d++) {
        b.low[d] = std::min(b.low[d], points[i].r[d]);
        b.high[d] = std::max(b.high[d], points[i].r[d]);
      }
    return b;
  }

  size_t halve(size_t begin, size_t end, const Box &b) {
    const int d = b.longest();
    const double middle = 0.5 * (b.low[d] + b.high[d]);
    Point *const p = points.data();
    const size_t cut = std::partition(p + begin, p + end, [&](const Point &i) { return i.r[d] <= middle; }) - p;
    return cut < end ? cut : begin + (end - begin) / 2;   // all of them are at one point
  }

  // The parts of [begin, end) after up to `rounds` cuts, each a child of `node`.
  void split(Node &node, size_t begin, size_t end, const Box &box, int rounds) {
    if (rounds == 0 || end - begin < ncrit) {
      node.children.emplace_back(new Node);
      node.children.back()->begin = begin;
      node.children.back()->end = end;
      return;
    }
    const size_t cut = halve(begin, end, box);
    split(node, begin, cut, rounds > 1 ? bounds(begin, cut) : box, rounds - 1);
    split(node, cut, end, rounds > 1 ? bounds(cut, end) : box, rounds - 1);
  }

  void grow(Node &node, bool root) {
    const Box b = bounds(node.begin, node.end);
    for (int d = 0; d < D; d++) {
      node.centre[d] = 0.5 * (b.low[d] + b.high[d]);
      // Where it is exact in single precision, in units of the root.
      if (!root && H > 0) node.centre[d] = origin[d] + H * (double)(float)((node.centre[d] - origin[d]) / H);
    }
    double far = 0.0;
    for (size_t i = node.begin; i < node.end; i++) {
      double s = 0.0;
      for (int d = 0; d < D; d++) {
        const double x = std::abs(points[i].r[d] - node.centre[d]);
        node.r = std::max(node.r, x);
        s += x * x;
      }
      far = std::max(far, s);
    }
    node.rmax = std::sqrt(far);
    if (root) origin = node.centre, H = node.r;
    if (node.end - node.begin < ncrit) {
      std::sort(points.begin() + node.begin, points.begin() + node.end,
                [](const Point &a, const Point &b) { return a.index < b.index; });
      return;
    }
    split(node, node.begin, node.end, b, D);
    for (auto &child : node.children) {
      Node *const c = child.get();
      #pragma omp task firstprivate(c) if (c->end - c->begin > TASK)
      grow(*c, false);
    }
    #pragma omp taskwait
    for (const auto &child : node.children) node.size += child->size;
  }

  void number(const Node &node, size_t parent, size_t level, std::vector<Cell<D>> &cells) const {
    const size_t c = cells.size();
    cells.push_back(Cell<D>(node.centre, node.r, parent, level, 0));
    cells[c].rmax = node.rmax;
    cells[c].nleaf = node.end - node.begin;
    cells[c].body_offset = node.begin;
    for (size_t k = 0; k < node.children.size(); k++) {
      cells[c].child[k] = cells.size();
      cells[c].nchild |= (size_t)1 << k;
      number(*node.children[k], c, level + 1, cells);
    }
  }

public:
  Bisection(const std::vector<Particle<D>> &particles, size_t ncrit) : points(particles.size()), ncrit(ncrit) {
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < points.size(); i++) {
      for (int d = 0; d < D; d++) points[i].r[d] = particles[i].r[d];
      points[i].index = (uint32_t)i;
    }
  }

  //! The cells, whose particles are [body_offset, body_offset + nleaf) of `index`.
  std::vector<Cell<D>> cells(Array<uint32_t> &index) {
    Node root;
    root.begin = 0;
    root.end = points.size();
    #pragma omp parallel
    #pragma omp single
    grow(root, true);
    std::vector<Cell<D>> out;
    out.reserve(root.size);
    number(root, 0, 0, out);
    index.resize(points.size());
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < points.size(); i++) index[i] = points[i].index;
    return out;
  }
};

template <int D>
Tree<D> build_tree(double *pos, double *S, size_t nparticles, size_t ncrit, size_t order, double theta,
                   double *targets, size_t ntargets, const std::vector<size_t> &counts, bool fitted, bool search) {
  // Create particles list for convenience. Targets of their own come after the sources, without strengths.

  std::vector<Particle<D>> particles(nparticles + (targets ? ntargets : 0));
  #pragma omp parallel for schedule(static)
  for(size_t i = 0; i < nparticles; i++) {
    particles[i].r = &pos[D*i];
    particles[i].S = &S[FMMGEN_SOURCESIZE*i];
  }
  for(size_t i = nparticles; i < particles.size(); i++) {
    particles[i].r = &targets[D*(i - nparticles)];
    particles[i].S = nullptr;
  }

  // Now create cells list, and the particles in the order of the leaves that they are in.
  Array<uint32_t> index;
  std::vector<Cell<D>> cells;
  size_t curr, octant;

  if (fitted) {
    if (ncrit < 2) throw std::runtime_error("ncrit must be at least 2");
    cells = Bisection<D>(particles, ncrit).cells(index);
  } else {
  // Compute average position
  std::array<double, D> avg{};
  for(size_t i = 0; i < particles.size(); i++) {
    for (int d = 0; d < D; d++) avg[d] += particles[i].r[d];
  }
  for (int d = 0; d < D; d++) avg[d] /= particles.size();
  #ifdef FMMLIBDEBUG
  std::cout << "Building Tree: Avg pos = (";
  for (int d = 0; d < D; d++) std::cout << avg[d] << (d+1<D ? ", " : "");
  std::cout << ")" << std::endl;
  #endif

  std::array<double, D> maxext{};
  for(size_t i = 0; i < particles.size(); i++) {
    for (int d = 0; d < D; d++) {
      double v = std::abs(particles[i].r[d] - avg[d]);
      if (v > maxext[d]) maxext[d] = v;
    }
  }

  // * 1.001 so that cell slightly bigger than furthest away particle.
  double r = 0.0;
  for (int d = 0; d < D; d++) r = std::max(r, maxext[d]);
  r *= 1.001;
  auto root = Cell<D>(avg, r, 0, 0, ncrit);

  // Reserve capacity to avoid reallocations during tree construction
  // Estimate: ~(2^D) cells per ncrit particles
  cells.reserve(particles.size() / ncrit * Cell<D>::NCHILD);
  cells.push_back(root);
  for(size_t i = 0; i < particles.size(); i++) {
    curr = 0;
    while (cells[curr].nleaf >= ncrit) {
      cells[curr].nleaf += 1;
      octant = octant_of<D>(particles[i].r, cells[curr].centre);
      if (!(cells[curr].nchild & (1 << octant))) {
        add_child<D>(cells, octant, curr, ncrit);
      }
      curr = cells[curr].child[octant];
    }
    cells[curr].leaf[cells[curr].nleaf] = i;
    cells[curr].nleaf += 1;
    if (cells[curr].nleaf >= ncrit) {
      split_cell<D>(cells, particles, curr, ncrit);
    }
  }
    index.resize(particles.size());
    size_t at = 0;
    for (Cell<D> &c : cells) {
      c.body_offset = at;
      if (c.nleaf < ncrit) at = std::copy_n(c.leaf.begin(), c.nleaf, index.begin() + at) - index.begin();
      std::vector<size_t>().swap(c.leaf);
    }
  }


  // Now create tree object, and set properties.
  Tree<D> tree;
  tree.theta = theta;
  tree.ncrit = ncrit;
  tree.order = order;
  tree.cells = std::move(cells);
  tree.particles.assign(particles.begin(), particles.begin() + nparticles);
  tree.separate = targets != nullptr;

  // Count the sources and the targets in every cell. Sources come first in a leaf, as its particles are still in the
  // order in which they were given, and children come after their parents.
  #pragma omp parallel for schedule(static)
  for (size_t c = 0; c < tree.cells.size(); c++) {
    Cell<D> &cell = tree.cells[c];
    if (cell.nleaf >= ncrit) continue;
    const auto first = index.begin() + cell.body_offset, last = first + cell.nleaf;
    cell.nsource = std::lower_bound(first, last, (uint32_t)nparticles) - first;
    cell.ntarget = targets ? cell.nleaf - cell.nsource : cell.nsource;
  }
  for (size_t c = tree.cells.size(); c-- > 1;) {
    tree.cells[tree.cells[c].parent].nsource += tree.cells[c].nsource;
    tree.cells[tree.cells[c].parent].ntarget += tree.cells[c].ntarget;
  }

  if (search) find_interactions<D>(tree.cells, theta, tree.M2L_list, tree.M2L_group, tree.P2P_list, tree.P2P_group);

  // Permute particles into tree order and copy them into flat, by-value
  // arrays. See Tree::body for why this matters to the P2P kernel.
  {
    const size_t np = nparticles, nt = targets ? ntargets : nparticles;
    for (int d = 0; d < D; d++) tree.body[d].resize(np);
    if (targets) for (int d = 0; d < D; d++) tree.target_body[d].resize(nt);
    if (targets) tree.target_body_perm.resize(nt);
    if constexpr (D == 2) tree.body_z_zero.assign(std::max(np, nt), 0.0);
    tree.body_S.resize(FMMGEN_SOURCESIZE * np);
    tree.body_perm.resize(np);
    tree.Fm.resize(FMMGEN_OUTPUTSIZE * nt);   // persistent; re-zeroed per solve

    if (counts.size() > 1) {
      if (!targets) throw std::runtime_error("sources of several kinds need targets");
      tree.kinds.count = counts.size();
      tree.kinds.start.assign(tree.cells.size() * (counts.size() + 1), 0);
    }
    std::vector<size_t> begin(tree.cells.size());   // in index
    size_t off = 0, target_off = 0;
    for (size_t c = 0; c < tree.cells.size(); c++) {
      Cell<D> &cell = tree.cells[c];
      if (cell.nleaf >= ncrit) continue;   // internal cell
      begin[c] = cell.body_offset;
      cell.body_offset = off;
      cell.target_offset = targets ? target_off : off;
      off += cell.nsource;
      target_off += cell.ntarget;
    }
    if (off != np || (targets && target_off != nt)) {
      throw std::runtime_error("particle permutation did not cover every particle");
    }
    #pragma omp parallel for schedule(static)
    for (size_t c = 0; c < tree.cells.size(); c++) {
      const Cell<D> &cell = tree.cells[c];
      if (cell.nleaf >= ncrit) continue;
      const uint32_t *from = index.data() + begin[c];
      for (size_t i = cell.body_offset; i < cell.body_offset + cell.nsource; i++, from++) {
        tree.body_perm[i] = *from;
        for (int d = 0; d < D; d++) tree.body[d][i] = particles[*from].r[d];
      }
      for (size_t i = cell.target_offset; targets && i < cell.target_offset + cell.ntarget; i++, from++) {
        tree.target_body_perm[i] = *from - np;
        for (int d = 0; d < D; d++) tree.target_body[d][i] = particles[*from].r[d];
      }
      const size_t end = cell.body_offset + cell.nsource;
      size_t first = 0, kind = 0;
      for (size_t k = cell.body_offset; tree.kinds.count && kind <= tree.kinds.count;) {
        while (k < end && tree.body_perm[k] < first) k++;
        tree.kinds.start[c * (tree.kinds.count + 1) + kind] = k;
        if (kind < tree.kinds.count) first += counts[kind];
        kind++;
      }
    }
    tree.refresh_sources();
  }

  // Create memory into which each cell can point for the multipole arrays.
  // Strides come from the selected variant: the compressed operators use
  // (order+1)^2 coefficients, not Nterms(order). Baked into the cell pointers
  // here, so nothing downstream needs to know which variant is running.
  const size_t ms = fmm->msize(order), ls = fmm->lsize(order);
  tree.M.resize(tree.cells.size() * ms);   // cleared by every solve
  tree.L.resize(tree.cells.size() * ls);
  for(size_t i = 0; i < tree.cells.size(); i++) {
    tree.cells[i].M = &tree.M[i*ms];
    tree.cells[i].L = &tree.L[i*ls];
  }

  // Precompute tree levels for efficient parallel M2M and L2L
  size_t max_level = 0;
  for(size_t c = 0; c < tree.cells.size(); c++) {
    if (tree.cells[c].level > max_level) {
      max_level = tree.cells[c].level;
    }
  }
  tree.levels.resize(max_level + 1);
  for(size_t c = 0; c < tree.cells.size(); c++) {
    tree.levels[tree.cells[c].level].push_back(c);
  }

  return tree;
}

// M and L are each ncells * Msize(order) doubles -- 16.8 MB apiece at N=1M,
// p=5 -- and were filled by one thread while every other thread waited.
// schedule(static) so each thread re-touches the same pages on every solve.
template <int D>
void Tree<D>::clear_M() {
  const size_t n = M.size();
  double *const m = M.data();
  #pragma omp parallel for schedule(static)
  for (size_t i = 0; i < n; i++) m[i] = 0.0;
}

template <int D>
void Tree<D>::clear_L() {
  const size_t n = L.size();
  double *const l = L.data();
  #pragma omp parallel for schedule(static)
  for (size_t i = 0; i < n; i++) l[i] = 0.0;
}

//! Zero the persistent Morton-ordered accumulator. See Tree::Fm.
template <int D>
void Tree<D>::clear_Fm() {
  const size_t n = Fm.size();
  double *const f = Fm.data();
  #pragma omp parallel for schedule(static)
  for (size_t i = 0; i < n; i++) f[i] = 0.0;
}

//! See the declaration in tree.hpp for why this runs every solve rather
//! than only once in build_tree.
template <int D>
void Tree<D>::refresh_sources() {
  const size_t n = body_perm.size();
  #pragma omp parallel for schedule(static)
  for (size_t off = 0; off < n; off++) {
    const double *const S = particles[body_perm[off]].S;
    for (int d = 0; d < FMMGEN_SOURCESIZE; d++)
      body_S[FMMGEN_SOURCESIZE*off + d] = S[d];
  }
}

// The generated P2P kernel always takes 3 source-coordinate arrays: bz is
// body[2].data() for a real 3D tree, or the persistent zero array for a
// planar (D=2) one. See Tree::body_z_zero.
template <int D>
static inline const double* bz_ptr(const std::array<Array<double>, D> &body,
                                    const std::vector<double> &zero) {
  if constexpr (D == 3) return body[2].data();
  else return zero.data();
}

template <int D>
void Tree<D>::compute_field_fmm(double *F) {
  // Computed in Morton order, then scattered once into the caller's ordering.
  // Keeping the whole solve in Morton order means every stage writes
  // contiguously; the only permuted access in the entire method is the single
  // pass at the end.
  refresh_sources();
  clear_Fm();
  clear_M();
  clear_L();
  const double *bx = body[0].data(), *by = body[1].data(), *bz = bz_ptr<D>(body, body_z_zero);
  const double *tx = target()[0].data(), *ty = target()[1].data(), *tz = bz_ptr<D>(target(), body_z_zero);
  #pragma omp parallel
  {
    evaluate_P2M<D>(cells, bx, by, bz, body_S.data(), ncrit, order);
  }
  #pragma omp parallel
  {
    evaluate_M2M<D>(cells, levels, order);
  }
  #ifdef FMMLIBDEBUG
  M_sanity_check<D>(cells);
  #endif
  #pragma omp parallel
  {
    evaluate_M2L_lazy<D>(cells, M2L_list, M2L_group, order);
    evaluate_P2P_lazy<D>(cells, tx, ty, tz, separate, bx, by, bz, body_S.data(), kinds, P2P_list, P2P_group, Fm.data());
  }
  #pragma omp parallel
  {
    evaluate_L2L<D>(cells, levels, order);
  }
  #pragma omp parallel
  {
    evaluate_L2P<D>(cells, tx, ty, tz, Fm.data(), ncrit, order);
  }
  scatter_output(Fm.data(), F);
}

template <int D>
void Tree<D>::compute_field_bh(double *F) {
  refresh_sources();
  clear_Fm();
  clear_M();
  const double *bx = body[0].data(), *by = body[1].data(), *bz = bz_ptr<D>(body, body_z_zero);
  const double *tx = target()[0].data(), *ty = target()[1].data(), *tz = bz_ptr<D>(target(), body_z_zero);
  #pragma omp parallel
  {
    evaluate_P2M<D>(cells, bx, by, bz, body_S.data(), ncrit, order);
  }
  #pragma omp parallel
  {
    evaluate_M2M<D>(cells, levels, order);
  }
  #ifdef FMMLIBDEBUG
  M_sanity_check<D>(cells);
  #endif
  #pragma omp parallel for schedule(runtime)
  for (size_t m = 0; m < ntargets(); m++) {
    evaluate_M2P_and_P2P<D>(tx, ty, tz, separate, bx, by, bz, body_S.data(), kinds, 0, m, cells, Fm.data(), ncrit, theta, order);
  }
  scatter_output(Fm.data(), F);
}

template <int D>
void Tree<D>::compute_field_exact(double *F) {
  // Keeps its own scratch buffer rather than reusing the persistent Tree::Fm:
  // this is the reference solution the approximate methods are measured
  // against, so it must not share state with them.
  refresh_sources();
  const double *bx = body[0].data(), *by = body[1].data(), *bz = bz_ptr<D>(body, body_z_zero);
  const double *tx = target()[0].data(), *ty = target()[1].data(), *tz = bz_ptr<D>(target(), body_z_zero);
  std::vector<double> Fdirect(FMMGEN_OUTPUTSIZE * ntargets(), 0.0);
  evaluate_direct<D>(tx, ty, tz, ntargets(), separate, bx, by, bz, body_S.data(), Fdirect.data(), particles.size());
  scatter_output(Fdirect.data(), F);
}

template <int D>
bool Tree<D>::move(const double *new_targets, double slack) {
  if (built_rmax.empty()) for (const Cell<D> &c : cells) built_rmax.push_back(c.rmax);
  const size_t np = particles.size(), nt = separate ? target_body_perm.size() : 0;
  std::array<double, D> shift{};
  for (int d = 0; d < D; d++) {
    double sum = 0.0;
    double *const b = body[d].data();
    #pragma omp parallel for schedule(static) reduction(+:sum)
    for (size_t i = 0; i < np; i++) {
      const double x = particles[body_perm[i]].r[d];
      sum += x - b[i];
      b[i] = x;
    }
    for (size_t i = 0; i < nt; i++) {
      const double x = new_targets[D * target_body_perm[i] + d];
      sum += x - target_body[d][i];
      target_body[d][i] = x;
    }
    shift[d] = sum / (np + nt);
  }

  // Each leaf measures how far its particles are from the centres of all cells above it.
  std::vector<uint32_t> leaves;
  for (size_t c = 0; c < cells.size(); c++) {
    for (int d = 0; d < D; d++) cells[c].centre[d] += shift[d];
    cells[c].rmax = built_rmax[c];
    if (!cells[c].nchild) leaves.push_back((uint32_t)c);
  }
  std::vector<std::vector<double>> far(leaves.size());
  #pragma omp parallel for schedule(static)
  for (size_t l = 0; l < leaves.size(); l++) {
    const Cell<D> &leaf = cells[leaves[l]];
    for (size_t c = leaves[l];; c = cells[c].parent) {
      double most = 0.0;
      const auto measure = [&](const std::array<Array<double>, D> &x, size_t begin, size_t end) {
        for (size_t i = begin; i < end; i++) {
          double s = 0.0;
          for (int d = 0; d < D; d++) s += (x[d][i] - cells[c].centre[d]) * (x[d][i] - cells[c].centre[d]);
          most = std::max(most, s);
        }
      };
      measure(body, leaf.body_offset, leaf.body_offset + leaf.nsource);
      if (separate) measure(target_body, leaf.target_offset, leaf.target_offset + leaf.ntarget);
      far[l].push_back(std::sqrt(most));
      if (c == 0) break;
    }
  }
  for (size_t l = 0; l < leaves.size(); l++)
    for (size_t c = leaves[l], k = 0; k < far[l].size(); c = cells[c].parent, k++)
      cells[c].rmax = std::max(cells[c].rmax, far[l][k]);

  size_t close = 0;
  const double angle = theta * slack;
  #pragma omp parallel for schedule(static) reduction(+:close)
  for (size_t i = 0; i < M2L_list.size(); i++) {
    const Cell<D> &a = cells[M2L_list[i].target], &b = cells[M2L_list[i].source];
    double R2 = 0.0;
    for (int d = 0; d < D; d++) R2 += (a.centre[d] - b.centre[d]) * (a.centre[d] - b.centre[d]);
    close += R2 * angle * angle < (a.rmax + b.rmax) * (a.rmax + b.rmax);
  }
  return close == 0;
}

template <int D>
void Tree<D>::scatter_output(const double *Fm, double *F) {
  // body_perm is a permutation, so every destination index is distinct: this is
  // a pure copy with no accumulation, hence race-free in parallel and unable to
  // change a single digit of the result however it is scheduled.
  //
  // It was the largest serial stage left in the solve: 21.5 ms of 160 ms at
  // N=1M on 96 cores, 13% of the method, and flat in thread count.
  const size_t np = ntargets();
  const size_t *const perm = target_perm().data();
  #pragma omp parallel for schedule(static)
  for (size_t m = 0; m < np; m++) {
    const size_t o = perm[m];
    for (int k = 0; k < FMMGEN_OUTPUTSIZE; k++) {
      F[FMMGEN_OUTPUTSIZE*o + k] = Fm[FMMGEN_OUTPUTSIZE*m + k];
    }
  }
}

// D = 2 (quadtree, planar) and D = 3 (octree) are the only supported
// instantiations -- see the static_assert in Particle<D>.
template class Cell<2>;
template class Cell<3>;
template class Tree<2>;
template class Tree<3>;
template void printTreeParticles<2>(std::vector<Cell<2>> &, size_t, size_t);
template void printTreeParticles<3>(std::vector<Cell<3>> &, size_t, size_t);
template void add_child<2>(std::vector<Cell<2>> &, size_t, size_t, size_t);
template void add_child<3>(std::vector<Cell<3>> &, size_t, size_t, size_t);
template void split_cell<2>(std::vector<Cell<2>> &, std::vector<Particle<2>> &, size_t, size_t);
template void split_cell<3>(std::vector<Cell<3>> &, std::vector<Particle<3>> &, size_t, size_t);
template Tree<2> build_tree<2>(double *, double *, size_t, size_t, size_t, double, double *, size_t, const std::vector<size_t> &, bool, bool);
template Tree<3> build_tree<3>(double *, double *, size_t, size_t, size_t, double, double *, size_t, const std::vector<size_t> &, bool, bool);
