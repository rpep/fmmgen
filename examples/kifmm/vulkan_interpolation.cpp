// Shaders and units: fmmgen/interpolation.py. Lengths are in units of the root's half-width H.
#include "vulkan_interpolation.hpp"
#include "operators_interpolation.h"
#include "vulkan_solver.hpp"

#include <numeric>

using namespace kifmm;

namespace {

constexpr Shape SHAPE{1, FMMGEN_INTERPOLATION_SOURCES, fmmgen_interpolation_source_orders,
                      FMMGEN_INTERPOLATION_HOMOGENEOUS, FMMGEN_INTERPOLATION_OUTPUTS};

// As the shaders declare them.
struct Leaf { uint32_t cell, begin, end; float inverse; };   // inverse: of the half-width
struct Term { uint32_t target, source, octant; };            // octant: + 8 from parent to child

Shader code(const FmmgenInterpolationShader &s) { return {s.spirv, s.bytes}; }

}  // namespace

struct VulkanInterpolationFMM::Impl : VulkanSolver {
  uint32_t p, points;                 // per edge, and per cell
  double factor = 1.0;                // that brings the kernel into the range of single precision
  const FmmgenInterpolationOrder *shaders = nullptr;

  Impl(const double *x, size_t n, size_t ncrit, size_t order, const double *y, size_t m, bool accurate,
       const std::vector<size_t> &counts)
      : VulkanSolver(SHAPE, accurate), p((uint32_t)order), points(p * p * p) {
    for (const FmmgenInterpolationOrder &o : fmmgen_interpolation_orders) if (o.order == (int)order) shaders = &o;
    if (!shaders) throw std::runtime_error("no interpolation shaders were generated for this order");
    begin(x, n, ncrit, y, m, p, points, 1.4 * points, counts);
    factor = kernel_factor(tree.H, fmmgen_interpolation_size);
    std::vector<double> values(FMMGEN_INTERPOLATION_CONSTANTS + 1);
    fmmgen_interpolation_constants(tree.H, factor, values.data());
    for (size_t i = 0; i < FMMGEN_INTERPOLATION_CONSTANTS; i++) {
      const float v = (float)values[i];
      uint32_t bits;
      std::memcpy(&bits, &v, 4);
      constants.push_back(bits);
    }
    if (far()) {
      record_far();
    } else {
      record("clear", [&](VkCommandBuffer c) { clear(c, results); });
    }
    record_p2p(code(fmmgen_interpolation_p2p));
    end();
  }

  double node(uint32_t i) const { return 2.0 * i / (p - 1) - 1.0; }

  M2LTables tables() const {
    M2LTables t{p, points, p + 1, std::vector<int32_t>(points), std::vector<uint32_t>(points), {}, {}};
    std::iota(t.lattice_to_point.begin(), t.lattice_to_point.end(), 0);
    std::iota(t.point_to_lattice.begin(), t.point_to_lattice.end(), 0u);
    for (const Complex &w : roots_of_unity(2 * p)) t.twiddles.push_back((float)w.real()), t.twiddles.push_back((float)w.imag());
    const uint32_t sets = shape.one_set ? 1 : tree.depth() - FAR_LEVEL + 1;
    t.factors.resize(sets);
    for (uint32_t i = 0; i < sets; i++) {
      // One set is for cells of half-width one: scale() has the rest.
      const double s = shape.one_set ? 1.0 : std::ldexp(tree.H, -(int)(i + FAR_LEVEL));
      const double f = shape.one_set ? 1.0 : factor * tree.H;
      make_factors(p, p + 1, 2.0 / (p - 1), [=](double x, double y, double z) {
        return Complex(f * fmmgen_interpolation_kernel(s * x, s * y, s * z));
      }, t.factors[i]);
    }
    return t;
  }

  //! What the kernel is between cells of a level, relative to the one in the tables.
  double scale(uint32_t level) const {
    if (!shape.one_set) return 1.0;
    return factor * tree.H * std::pow(std::ldexp(tree.H, -(int)level), FMMGEN_INTERPOLATION_DEGREE);
  }

  //! Along an axis, for the lower and the upper child: from its points to its parent's, then the other way.
  std::vector<float> matrices() const {
    std::vector<float> out(4 * p * p);
    for (uint32_t side = 0; side < 2; side++) for (uint32_t i = 0; i < p; i++) for (uint32_t j = 0; j < p; j++) {
      const double t = 0.5 * node(i) + (side ? 0.5 : -0.5);
      double v = 1.0;
      for (uint32_t k = 0; k < p; k++) if (k != j) v *= (t - node(k)) / (node(j) - node(k));
      out[(side * p + i) * p + j] = out[((2 + side) * p + j) * p + i] = (float)v;
    }
    return out;
  }

  void record_far() {
    const size_t bytes = tree.cells.size() * points * 4;
    Buffer up = buffer(bytes, Memory::Device), down = buffer(bytes, Memory::Device);
    std::vector<float> nodes;
    for (uint32_t k = 0; k < points; k++)
      for (double v : {node(k % p), node(k / p % p), node(k / p / p), 0.0}) nodes.push_back((float)v);
    Buffer grid = table(nodes);

    std::vector<Leaf> from, to;
    for (uint32_t i : lists.sources) if (tree.cells[i].level >= FAR_LEVEL)
      from.push_back({i, tree.cells[i].bodies.begin, tree.cells[i].bodies.end, (float)(1.0 / tree.cells[i].h())});
    for (uint32_t i : lists.leaves)
      to.push_back({tree.cells[i].level >= FAR_LEVEL ? i : NONE, 0, 0, (float)(1.0 / tree.cells[i].h())});

    // Per level: a parent from its eight children, and each child from its parent.
    struct Level { size_t first, last; };
    std::vector<Term> terms;
    std::vector<Level> ups, downs;
    for (uint32_t level = FAR_LEVEL; level < tree.depth(); level++) {
      const size_t first = terms.size() / 8;
      for (uint32_t i = tree.levels[level]; i < tree.levels[level + 1]; i++) {
        const OctreeCell &cell = tree.cells[i];
        if (!cell.leaf() && cell.bodies.size()) for (uint32_t o = 0; o < 8; o++)
          terms.push_back({i, tree.cells[cell.child + o].bodies.size() ? cell.child + o : NONE, o});
      }
      ups.push_back({first, terms.size() / 8});
    }
    for (uint32_t level = FAR_LEVEL; level < tree.depth(); level++) {
      const size_t first = terms.size();
      for (uint32_t i = tree.levels[level]; i < tree.levels[level + 1]; i++) {
        const OctreeCell &cell = tree.cells[i];
        if (!cell.leaf()) for (uint32_t o = 0; o < 8; o++)
          if (tree.cells[cell.child + o].targets.size()) terms.push_back({cell.child + o, i, 8 + o});
      }
      downs.push_back({first, terms.size()});
    }
    Buffer term_table = table(terms), matrix_table = table(matrices());

    const Pipeline &p2m = compile(code(shaders->particles_to_grid), 3), &move = compile(code(shaders->translate), 4);
    const VkDescriptorSet p2m_set = bind(p2m, {table(from), sources, up});
    const VkDescriptorSet m2m = bind(move, {term_table, matrix_table, up, up});
    record("P2M, M2M", [&](VkCommandBuffer c) {
      clear(c, results);
      clear(c, up);
      clear(c, down);
      barrier(c);
      use(c, p2m, p2m_set);
      dispatch(c, p2m, Push{}, 0, from.size(), 1);
      use(c, move, m2m);
      Push push{};
      push.offset = 8;
      for (size_t i = ups.size(); i-- > 0;) {
        barrier(c);
        dispatch(c, move, push, ups[i].first, ups[i].last, 1);
      }
    });

    record_m2l(code(shaders->forward), code(shaders->product), code(shaders->inverse), tables(), up, down,
               [&](uint32_t level) { return scale(level); });

    if (!lists.cells.empty()) {
      std::vector<Patch> patches;
      for (uint32_t row = 0; row < lists.cells.size(); row++)
        patches.push_back({lists.cells[row], lists.local.offsets[row], lists.local.offsets[row + 1],
                           (float)tree.cells[lists.cells[row]].h()});
      Buffer patch_table = table(patches);
      Passes p2l;
      for (uint32_t k = 0; k < tree.kinds; k++) {
        const Pipeline &one = compile(code(shaders->to_points), 5, tree.kind(k) << 2);
        p2l.push_back({&one, bind(one, {patch_table, table(blocks(lists.local, lists.cells, k)), sources, grid, down})});
      }
      record("P2L", [&](VkCommandBuffer c) {
        Push push{};
        push.alpha = 1.0f;
        run_passes(c, p2l, push, 0, patches.size() * points);
      });
    }

    const VkDescriptorSet l2l = bind(move, {term_table, matrix_table, down, down});
    const Pipeline &l2p = compile(code(shaders->grid_to_particles), 4);
    const VkDescriptorSet l2p_set = bind(l2p, {targets, table(to), down, results});
    record("L2L, L2P", [&](VkCommandBuffer c) {
      use(c, move, l2l);
      Push push{};
      push.offset = 1;
      for (const Level &l : downs) {
        dispatch(c, move, push, l.first, l.last, 1);
        barrier(c);
      }
      use(c, l2p, l2p_set);
      dispatch(c, l2p, Push{}, 0, tree.target.size());
    });
    if (!lists.far.values.empty())
      record_m2p(compile(code(shaders->from_points), 6), grid, points, up, 1.0);
  }

  void solve(const double *q, double *F) { run(q, F, factor); }
};

VulkanInterpolationFMM::VulkanInterpolationFMM(const double *x, size_t n, size_t ncrit, size_t order, const double *y,
                                               size_t m, bool accurate, const std::vector<size_t> &counts)
    : impl(new Impl(x, n, ncrit, order, y, m, accurate, counts)) {}
VulkanInterpolationFMM::~VulkanInterpolationFMM() = default;
void VulkanInterpolationFMM::solve(const double *q, double *F) { impl->solve(q, F); }
double VulkanInterpolationFMM::shortest_far() const { return impl->shortest; }
