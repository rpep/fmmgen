#include "vulkan_kifmm.hpp"
#include "kifmm_operators.hpp"
#include "operators_kifmm.h"
#include "vulkan_solver.hpp"

using namespace kifmm;

namespace {

constexpr Shape SHAPE{FMMGEN_KIFMM_COMPONENTS, FMMGEN_KIFMM_SOURCES, fmmgen_kifmm_source_orders,
                      FMMGEN_KIFMM_HOMOGENEOUS, FMMGEN_KIFMM_OUTPUTS};

struct Term { uint32_t target, source, matrix; float scale; };   // as the shader declares it

//! Items of the table of terms that can run at the same time.
struct TermRange { uint32_t offset, items, terms, set; };

Shader code(const FmmgenKifmmShader &s) { return {s.spirv, s.bytes}; }

}  // namespace

struct VulkanKIFMM::Impl : VulkanSolver {
  const FmmgenKifmmOrder *shaders = nullptr;
  std::unique_ptr<Operators<float>> op;
  size_t row_bytes = 0;                      // surface values of one cell
  const Pipeline *translate = nullptr;
  Buffer term_table;
  std::vector<Buffer> matrices;              // one per set of operators, as a device may not bind them all as one
  std::vector<Term> terms;

  Impl(const double *x, size_t n, size_t ncrit, size_t order, const double *y, size_t m, bool accurate,
       const std::vector<size_t> &counts)
      : VulkanSolver(SHAPE, accurate) {
    for (const FmmgenKifmmOrder &o : fmmgen_kifmm_orders) if (o.order == (int)order) shaders = &o;
    if (!shaders) throw std::runtime_error("no kernel-independent shaders were generated for this order");
    const uint32_t points = 6 * ((uint32_t)order - 1) * ((uint32_t)order - 1) + 2;
    begin(x, n, ncrit, y, m, (uint32_t)order, points, 0.055 * points * points, counts);
    unit = (float)tree.H;
#ifdef FMMGEN_KIFMM_NEAR
    std::vector<double> values(FMMGEN_KIFMM_NEAR_CONSTANTS + 1);
    fmmgen_kifmm_near_constants(tree.H, 1.0, values.data());
    for (size_t i = 0; i < FMMGEN_KIFMM_NEAR_CONSTANTS; i++) {
      const float v = (float)values[i];
      uint32_t bits;
      std::memcpy(&bits, &v, 4);
      constants.push_back(bits);
    }
#endif
    if (far()) {
      std::vector<double> scales{1.0};
      if (!shape.one_set) {
        scales.clear();
        for (uint32_t l = FAR_LEVEL; l <= tree.depth(); l++) scales.push_back(std::ldexp(tree.H, -(int)l));
      }
      op.reset(new Operators<float>((uint32_t)order, scales));
      record_far();
    } else {
      record("clear", [&](VkCommandBuffer c) { clear(c, results); });
    }
    record_p2p(code(fmmgen_kifmm_p2p));
    end();
    op.reset();
    terms = {};
  }

  //! What the matrices are applied to, one descriptor set per set of operators, and the values between sets of sources.
  struct Operands { std::vector<VkDescriptorSet> bound; uint32_t from, to; };

  Operands bind_translate(Buffer in, Buffer out, uint32_t from, uint32_t to) {
    Operands o{{}, from * shape.components / 4, to};
    for (const Buffer &m : matrices) o.bound.push_back(bind(*translate, {term_table, m, in, out}));
    return o;
  }

  TermRange add_terms(const std::vector<Term> &list, uint32_t per_item, uint32_t set) {
    const TermRange r{count32(terms.size()), count32(list.size() / per_item), per_item, set};
    terms.insert(terms.end(), list.begin(), list.end());
    return r;
  }

  //! Terms with one source each, as one range per set of operators.
  std::vector<TermRange> add_sorted(const std::vector<std::vector<Term>> &by_set) {
    std::vector<TermRange> out;
    for (uint32_t s = 0; s < by_set.size(); s++) if (!by_set[s].empty()) out.push_back(add_terms(by_set[s], 1, s));
    return out;
  }

  void run_terms(VkCommandBuffer c, const Operands &o, const TermRange &r, bool add) const {
    use(c, *translate, o.bound[r.set]);
    Push push{};
    push.offset = r.offset;
    push.terms = r.terms;
    push.add = add;
    push.from = o.from;
    push.to = o.to;
    dispatch(c, *translate, push, 0, (size_t)r.items * op->surface);
  }

  void record_far() {
    row_bytes = 4 * op->stride * shape.components;
    const uint32_t cells = count32(tree.cells.size());   // each set of sources has as many rows as there are cells
    const size_t bytes = SETS * cells * row_bytes;
    Buffer up = buffer(bytes, Memory::Device), down = buffer(bytes, Memory::Device);   // densities, check potentials
    Buffer points = table(op->points);
    for (const auto &m : op->matrices) matrices.push_back(table(m));
    const Pipeline &to_points = compile(code(shaders->to_points), 6);
    translate = &compile(code(shaders->translate), 4);

    std::vector<uint32_t> far_leaves, target_leaves;
    for (uint32_t c : lists.sources) if (tree.cells[c].level >= FAR_LEVEL) far_leaves.push_back(c);
    for (uint32_t c : lists.leaves) if (tree.cells[c].level >= FAR_LEVEL) target_leaves.push_back(c);
    const size_t rows = std::max(far_leaves.size(), target_leaves.size());
    // Between densities and check potentials.
    Buffer scratch_a = buffer(SETS * rows * row_bytes, Memory::Device);
    Buffer scratch_b = buffer(SETS * rows * row_bytes, Memory::Device);
    const uint32_t between_rows = count32(rows * op->stride), between_cells = count32((size_t)cells * op->stride);

    // Particles to surfaces: S2M for each leaf, then P2L for the cells with an X list.
    std::vector<Patch> patches;
    for (uint32_t row = 0; row < far_leaves.size(); row++)
      patches.push_back({row, row, row + 1, (float)tree.cells[far_leaves[row]].h()});
    const uint32_t base = (uint32_t)far_leaves.size();
    for (uint32_t row = 0; row < lists.cells.size(); row++)
      patches.push_back({lists.cells[row], base + lists.local.offsets[row], base + lists.local.offsets[row + 1],
                         (float)tree.cells[lists.cells[row]].h()});
    Buffer patch_table = table(patches);
    Passes s2m, p2l;
    for (uint32_t k = 0; k < tree.kinds; k++) {
      std::vector<Block> patch_blocks;
      for (uint32_t c : far_leaves) patch_blocks.push_back(block(c, c, k));
      const std::vector<Block> local = blocks(lists.local, lists.cells, k);
      patch_blocks.insert(patch_blocks.end(), local.begin(), local.end());
      Buffer block_table = table(patch_blocks);
      const Pipeline &p = compile(code(shaders->to_surface), 5, tree.kind(k) << 2);
      s2m.push_back({&p, bind(p, {patch_table, block_table, sources, points, scratch_a})});
      if (!lists.cells.empty()) p2l.push_back({&p, bind(p, {patch_table, block_table, sources, points, down})});
    }

    // Matrix-vector products. An item is one target and `terms` sources.
    const size_t ns = op->matrices.size();
    std::vector<std::vector<Term>> up1(ns), up2(ns), down1(ns), down2(ns);
    for (uint32_t row = 0; row < far_leaves.size(); row++) {
      const uint32_t c = far_leaves[row], s = set_of(tree.cells[c].level);
      const float h = (float)tree.cells[c].h();
      up1[s].push_back({row, row, UP_FIRST, 1.0f});
      up2[s].push_back({c, row, UP_SECOND, h});
    }
    for (uint32_t row = 0; row < target_leaves.size(); row++) {
      const uint32_t c = target_leaves[row], s = set_of(tree.cells[c].level);
      const float h = (float)tree.cells[c].h();
      down1[s].push_back({row, c, DOWN_FIRST, 1.0f});
      down2[s].push_back({row, row, DOWN_SECOND, h});
    }
    const std::vector<TermRange> s2m1 = add_sorted(up1), s2m2 = add_sorted(up2);
    const std::vector<TermRange> l2p1 = add_sorted(down1), l2p2 = add_sorted(down2);
    std::vector<TermRange> m2m, l2l;
    for (uint32_t level = FAR_LEVEL; level < tree.depth(); level++) {
      std::vector<Term> ups, downs;
      for (uint32_t c = tree.levels[level]; c < tree.levels[level + 1]; c++) {
        const OctreeCell &cell = tree.cells[c];
        if (cell.leaf()) continue;
        for (uint32_t o = 0; o < 8; o++) {
          const uint32_t child = cell.child + o;
          if (cell.bodies.size()) ups.push_back({c, tree.cells[child].bodies.size() ? child : NONE, M2M + o, 1.0f});
          if (tree.cells[child].targets.size()) downs.push_back({child, c, L2L + o, 1.0f});
        }
      }
      m2m.push_back(add_terms(ups, 8, set_of(level)));
      l2l.push_back(add_terms(downs, 1, set_of(level)));
    }
    term_table = table(terms);

    const Operands s2m1_sets = bind_translate(scratch_a, scratch_b, between_rows, between_rows);
    const Operands s2m2_sets = bind_translate(scratch_b, up, between_rows, between_cells);
    const Operands m2m_sets = bind_translate(up, up, between_cells, between_cells);
    record("P2M, M2M", [&](VkCommandBuffer c) {
      clear(c, results);
      clear(c, up);
      clear(c, down);
      clear(c, scratch_a);
      barrier(c);
      Push push{};
      push.alpha = (float)OUTER;
      push.terms = between_rows;
      run_passes(c, s2m, push, 0, far_leaves.size() * op->surface);
      barrier(c);
      for (const TermRange &r : s2m1) run_terms(c, s2m1_sets, r, false);
      barrier(c);
      for (const TermRange &r : s2m2) run_terms(c, s2m2_sets, r, false);
      barrier(c);
      for (size_t i = m2m.size(); i-- > 0;) {
        run_terms(c, m2m_sets, m2m[i], false);
        barrier(c);
      }
    });

    M2LTables m2l{op->order, op->surface, op->modes, op->lattice_to_surface, op->surface_to_lattice, op->twiddles,
                  std::move(op->factors)};
    // The kernel has units of one over a length.
    record_m2l(code(shaders->forward), code(shaders->product), code(shaders->inverse), m2l, up, down,
               [](uint32_t level) { return std::ldexp(1.0, (int)level); }, cells);

    if (!lists.cells.empty()) {
      record("P2L", [&](VkCommandBuffer c) {
        Push push{};
        push.alpha = (float)INNER;
        push.terms = between_cells;
        run_passes(c, p2l, push, far_leaves.size() * op->surface, patches.size() * op->surface);
      });
    }

    Rows<Entry> own;
    uint32_t far_row = 0;
    for (uint32_t c : lists.leaves) {
      if (tree.cells[c].level >= FAR_LEVEL) own.values.push_back(entry(far_row++, c, c));
      own.end_row();
    }
    Buffer own_offsets = table(own.offsets), own_entries = table(own.values);
    const Operands l2l_sets = bind_translate(down, down, between_cells, between_cells);
    const Operands l2p1_sets = bind_translate(down, scratch_a, between_cells, between_rows);
    const Operands l2p2_sets = bind_translate(scratch_a, scratch_b, between_rows, between_rows);
    const VkDescriptorSet l2p = bind(to_points, {targets, own_offsets, own_entries, points, scratch_b, results});
    record("L2L, L2P", [&](VkCommandBuffer c) {
      for (const TermRange &r : l2l) {
        run_terms(c, l2l_sets, r, true);
        barrier(c);
      }
      for (const TermRange &r : l2p1) run_terms(c, l2p1_sets, r, false);
      barrier(c);
      for (const TermRange &r : l2p2) run_terms(c, l2p2_sets, r, false);
      barrier(c);
      use(c, to_points, l2p);
      Push push{};
      push.alpha = (float)OUTER;
      push.terms = between_rows;
      dispatch(c, to_points, push, 0, tree.target.size());
    });

    record_m2p(to_points, points, op->surface, up, INNER, between_cells);
  }

  void solve(const double *q, double *F) { run(q, F); }
};

VulkanKIFMM::VulkanKIFMM(const double *x, size_t n, size_t ncrit, size_t order, const double *y, size_t m,
                         bool accurate, const std::vector<size_t> &counts)
    : impl(new Impl(x, n, ncrit, order, y, m, accurate, counts)) {}
VulkanKIFMM::~VulkanKIFMM() = default;
void VulkanKIFMM::solve(const double *q, double *F) { impl->solve(q, F); }
double VulkanKIFMM::shortest_far() const { return impl->shortest; }
std::string VulkanKIFMM::device_name() const { return impl->vk->properties.deviceName; }
