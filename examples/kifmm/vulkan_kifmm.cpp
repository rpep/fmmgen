#include "vulkan_kifmm.hpp"
#include "kifmm_operators.hpp"
#include "kifmm_tree.hpp"
#include "operators_kifmm.h"
#include "vulkan/vulkan_context.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <vector>

using namespace vulkan;
using namespace kifmm;

namespace {

constexpr uint32_t NC = FMMGEN_KIFMM_COMPONENTS;
constexpr uint32_t NQ = FMMGEN_KIFMM_SOURCES * NC;   // numbers per source
constexpr uint32_t FAR_LEVEL = 2;            // cells of coarser levels all touch, so they need no expansion
constexpr double PER_SUBMIT = 4e9 / (1 + FMMGEN_KIFMM_SOURCE_ORDER);   // interactions: see P2P_PER_SUBMIT in vulkan_fmm.cpp
constexpr size_t SPECTRUM_BYTES = 1u << 28;  // M2L runs in batches whose spectra fit in this

// As the shaders declare them.
struct Block { float shift[3]; uint32_t begin, end; };                   // bodies of a leaf, seen from another cell
struct Patch { uint32_t row, begin, end; float h; };                     // a surface, and its range of blocks
struct Entry { float shift[3]; float h; uint32_t row; };                 // densities of a cell, seen from a leaf
struct Term { uint32_t target, source, matrix; float scale; };
struct FamilyOut { uint32_t child; float scale; };
struct Push { uint32_t first, last; union { float alpha; uint32_t offset; }; uint32_t terms, add; };

//! Items of the table of terms that can run at the same time.
struct TermRange { uint32_t offset, items, terms, set; };

uint32_t count32(size_t n) {
  if (n >= NONE) throw std::runtime_error("problem too large for the Vulkan solver");
  return (uint32_t)n;
}

}  // namespace

struct VulkanKIFMM::Impl {
  std::shared_ptr<Context> vk = shared_context();
  Timers timers{*vk};
  const FmmgenKifmmOrder *shaders = nullptr;
  Octree tree;
  Lists lists;
  std::unique_ptr<Operators<float>> op;
  size_t row_bytes = 0;                      // surface values of one cell

  std::vector<Buffer> owned;
  std::vector<Pipeline *> pipelines;
  Pipeline p2p, to_surface, to_points, translate, forward, product, inverse;
  VkDescriptorPool pool = VK_NULL_HANDLE;
  VkFence fence = VK_NULL_HANDLE;
  std::vector<VkCommandBuffer> commands;

  Buffer targets, sources, results, points;
  Buffer up, down, scratch_a, scratch_b;     // densities, check potentials and what goes between them
  Buffer term_table;
  std::vector<Buffer> matrices;              // one per set of operators, as a device may not bind them all as one
  std::vector<Term> terms;

  Impl(const double *x, size_t n, size_t ncrit, size_t order, const double *y, size_t m) {
    try { create(x, n, ncrit, order, y, m); } catch (...) { release(); throw; }
  }
  ~Impl() { release(); }

  void release() {
    vkDeviceWaitIdle(vk->device);
    if (!commands.empty())
      vkFreeCommandBuffers(vk->device, vk->commands, (uint32_t)commands.size(), commands.data());
    if (fence) vkDestroyFence(vk->device, fence, nullptr);
    if (pool) vkDestroyDescriptorPool(vk->device, pool, nullptr);
    for (Pipeline *p : pipelines) vk->free_pipeline(*p);
    for (Buffer &b : owned) vk->free_buffer(b);
  }

  // -- resources --------------------------------------------------------------

  Buffer buffer(size_t bytes, Memory use) {
    owned.push_back(vk->make_buffer(bytes, use));
    return owned.back();
  }

  template <typename T>
  Buffer table(const std::vector<T> &items) {
    Buffer b = buffer(items.size() * sizeof(T), Memory::Upload);
    if (!items.empty()) std::memcpy(b.data, items.data(), items.size() * sizeof(T));
    return b;
  }

  void compile(Pipeline &p, const FmmgenKifmmShader &s, uint32_t buffers, uint32_t planes = 1) {
    pipelines.push_back(&p);
    uint32_t scale;
    const float H = (float)tree.H;
    std::memcpy(&scale, &H, 4);
    vk->compile(p, s.spirv, s.bytes, buffers, sizeof(Push), {scale, planes});
  }

  VkDescriptorSet bind(const Pipeline &p, const std::vector<Buffer> &b) { return vk->make_set(pool, p, b); }

  std::vector<VkDescriptorSet> bind_translate(Buffer in, Buffer out) {
    std::vector<VkDescriptorSet> sets;
    for (const Buffer &m : matrices) sets.push_back(bind(translate, {term_table, m, in, out}));
    return sets;
  }

  // -- recording ----------------------------------------------------------------

  template <typename Body>
  void record(const char *stage, Body body) {
    VkCommandBufferAllocateInfo info{VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO};
    info.commandPool = vk->commands;
    info.level = VK_COMMAND_BUFFER_LEVEL_PRIMARY;
    info.commandBufferCount = 1;
    VkCommandBuffer c;
    check(vkAllocateCommandBuffers(vk->device, &info, &c), "vkAllocateCommandBuffers");
    commands.push_back(c);
    VkCommandBufferBeginInfo begin{VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO};
    check(vkBeginCommandBuffer(c, &begin), "vkBeginCommandBuffer");
    const uint32_t timer = timers.begin(c, stage);
    body(c);
    barrier(c);
    timers.end(c, timer);
    check(vkEndCommandBuffer(c), "vkEndCommandBuffer");
  }

  static void barrier(VkCommandBuffer c) {
    const VkPipelineStageFlags stages = VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT | VK_PIPELINE_STAGE_TRANSFER_BIT;
    VkMemoryBarrier b{VK_STRUCTURE_TYPE_MEMORY_BARRIER, nullptr,
                      VK_ACCESS_SHADER_WRITE_BIT | VK_ACCESS_TRANSFER_WRITE_BIT,
                      VK_ACCESS_SHADER_READ_BIT | VK_ACCESS_SHADER_WRITE_BIT | VK_ACCESS_TRANSFER_WRITE_BIT |
                          VK_ACCESS_HOST_READ_BIT};
    vkCmdPipelineBarrier(c, stages, stages | VK_PIPELINE_STAGE_HOST_BIT, 0, 1, &b, 0, nullptr, 0, nullptr);
  }

  static void clear(VkCommandBuffer c, const Buffer &b) { vkCmdFillBuffer(c, b.buffer, 0, VK_WHOLE_SIZE, 0); }

  static void use(VkCommandBuffer c, const Pipeline &p, VkDescriptorSet set) {
    vkCmdBindPipeline(c, VK_PIPELINE_BIND_POINT_COMPUTE, p.pipeline);
    vkCmdBindDescriptorSets(c, VK_PIPELINE_BIND_POINT_COMPUTE, p.layout, 0, 1, &set, 0, nullptr);
  }

  static void groups(VkCommandBuffer c, const Pipeline &p, const Push &push, uint32_t x, uint32_t y = 1) {
    vkCmdPushConstants(c, p.layout, VK_SHADER_STAGE_COMPUTE_BIT, 0, sizeof(Push), &push);
    vkCmdDispatch(c, x, y, 1);
  }

  //! One invocation for each of [first, last).
  void dispatch(VkCommandBuffer c, const Pipeline &p, Push push, size_t first, size_t last) const {
    count32(last);
    const size_t most = (size_t)vk->properties.limits.maxComputeWorkGroupCount[0] * LOCAL_SIZE;
    for (; first < last; first = push.last) {
      push.first = (uint32_t)first;
      push.last = (uint32_t)std::min(last, first + most);
      groups(c, p, push, (push.last - push.first + LOCAL_SIZE - 1) / LOCAL_SIZE);
    }
  }

  //! One command buffer per range of targets with about PER_SUBMIT interactions, given those of a target of each leaf.
  template <typename Body>
  void record_bodies(const char *stage, const std::vector<double> &cost, Body body) {
    size_t first = 0, last = 0;
    double work = 0.0;
    for (size_t row = 0; row < lists.leaves.size(); row++) {
      const Span leaf = tree.cells[lists.leaves[row]].targets;
      for (last = leaf.begin; last < leaf.end;) {
        const double room = std::max(1.0, (PER_SUBMIT - work) / std::max(cost[row], 1.0));
        const size_t take = (size_t)std::min(room, (double)(leaf.end - last));
        last += take;
        work += (double)take * cost[row];
        if (work + cost[row] <= PER_SUBMIT) continue;
        record(stage, [&](VkCommandBuffer c) { body(c, first, last); });
        first = last;
        work = 0.0;
      }
    }
    if (first < last) record(stage, [&](VkCommandBuffer c) { body(c, first, last); });
  }

  // -- descriptions of the work ---------------------------------------------------

  uint32_t set_of(uint32_t level) const { return FMMGEN_KIFMM_HOMOGENEOUS ? 0 : level - FAR_LEVEL; }

  // Shifts between centres are computed here: exact in single precision, where a shader compiler that
  // reorders x + (a - b) would lose the accuracy of close pairs.
  void shift(uint32_t cell, uint32_t receiver, float *out) const {
    for (int d = 0; d < 3; d++) out[d] = (float)(tree.cells[receiver].centre(d) - tree.cells[cell].centre(d));
  }
  Block block(uint32_t cell, uint32_t receiver) const {
    Block b{{}, tree.cells[cell].bodies.begin, tree.cells[cell].bodies.end};
    shift(cell, receiver, b.shift);
    return b;
  }
  Entry entry(uint32_t row, uint32_t cell, uint32_t receiver) const {
    Entry e{{}, (float)tree.cells[cell].h(), row};
    shift(cell, receiver, e.shift);
    return e;
  }

  std::vector<Block> blocks(const Rows<uint32_t> &rows, const std::vector<uint32_t> &receivers) const {
    std::vector<Block> out;
    out.reserve(rows.values.size());
    for (uint32_t row = 0; row < rows.size(); row++)
      for (uint32_t i = rows.offsets[row]; i < rows.offsets[row + 1]; i++)
        out.push_back(block(rows.values[i], receivers[row]));
    return out;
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

  void run_terms(VkCommandBuffer c, const std::vector<VkDescriptorSet> &sets, const TermRange &r, bool add) const {
    use(c, translate, sets[r.set]);
    Push push{};
    push.offset = r.offset;
    push.terms = r.terms;
    push.add = add;
    dispatch(c, translate, push, 0, (size_t)r.items * op->surface);
  }

  // -- the stages, in order ---------------------------------------------------------

  void create(const double *x, size_t n, size_t ncrit, size_t order, const double *y, size_t count) {
    for (const FmmgenKifmmOrder &o : fmmgen_kifmm_orders) if (o.order == (int)order) shaders = &o;
    if (!shaders) throw std::runtime_error("no kernel-independent shaders were generated for this order");
    tree = build_octree(x, n, ncrit, y, count);
    const uint32_t surface = 6 * ((uint32_t)order - 1) * ((uint32_t)order - 1) + 2;
    lists = build_lists(tree, surface);
    const bool far = !lists.families.empty() || !lists.cells.empty() || !lists.far.values.empty();
    std::vector<double> scales;
    if (far) {
      if (FMMGEN_KIFMM_HOMOGENEOUS) scales = {1.0};
      else for (uint32_t l = FAR_LEVEL; l <= tree.depth(); l++) scales.push_back(std::ldexp(tree.H, -(int)l));
      op.reset(new Operators<float>((uint32_t)order, scales));
    }
    const uint32_t sets = 16 + 8 * (uint32_t)scales.size();
    pool = vk->make_pool(sets, 6 * sets);
    fence = vk->make_fence();

    const size_t nt = tree.target.size();
    targets = buffer(16 * nt, Memory::Upload);
    for (uint32_t row = 0; row < lists.leaves.size(); row++) {
      const Span span = tree.cells[lists.leaves[row]].targets;
      for (uint32_t m = span.begin; m < span.end; m++) {
        for (int d = 0; d < 3; d++) targets.as<float>()[4 * (size_t)m + d] = (float)tree.target[m][d];
        targets.as<uint32_t>()[4 * (size_t)m + 3] = row;
      }
    }
    sources = buffer(4 * n * (3 + NQ), Memory::Upload);
    results = buffer(16 * nt * NC, Memory::ReadBack);
    if (far) {
      row_bytes = 4 * op->stride * NC;
      up = buffer(tree.cells.size() * row_bytes, Memory::Device);
      down = buffer(tree.cells.size() * row_bytes, Memory::Device);
    }
    record("clear", [&](VkCommandBuffer c) {
      clear(c, results);
      if (far) clear(c, up), clear(c, down);
    });
    if (far) record_far();
    record_p2p();

    tree.cells = {};   // only needed to record
    lists = {};
    op.reset();
    terms = {};
  }

  void record_p2p() {
    Buffer offsets = table(lists.near.offsets), near = table(blocks(lists.near, lists.leaves));
    compile(p2p, fmmgen_kifmm_p2p, 5);
    const VkDescriptorSet set = bind(p2p, {targets, sources, offsets, near, results});
    std::vector<double> cost(lists.leaves.size(), 0.0);
    for (uint32_t row = 0; row < cost.size(); row++)
      for (uint32_t i = lists.near.offsets[row]; i < lists.near.offsets[row + 1]; i++)
        cost[row] += tree.cells[lists.near.values[i]].bodies.size();
    record_bodies("P2P", cost, [&](VkCommandBuffer c, size_t first, size_t last) {
      use(c, p2p, set);
      dispatch(c, p2p, Push{}, first, last);
    });
  }

  void record_far() {
    points = table(op->points);
    for (const auto &m : op->matrices) matrices.push_back(table(m));
    compile(to_surface, shaders->to_surface, 5);
    compile(to_points, shaders->to_points, 6);
    compile(translate, shaders->translate, 4);

    std::vector<uint32_t> far_leaves, target_leaves;
    for (uint32_t c : lists.sources) if (tree.cells[c].level >= FAR_LEVEL) far_leaves.push_back(c);
    for (uint32_t c : lists.leaves) if (tree.cells[c].level >= FAR_LEVEL) target_leaves.push_back(c);
    const size_t rows = std::max(far_leaves.size(), target_leaves.size());
    scratch_a = buffer(rows * row_bytes, Memory::Device);
    scratch_b = buffer(rows * row_bytes, Memory::Device);

    // Particles to surfaces: S2M for each leaf, then P2L for the cells with an X list.
    std::vector<Patch> patches;
    std::vector<Block> patch_blocks;
    for (uint32_t row = 0; row < far_leaves.size(); row++) {
      patches.push_back({row, row, row + 1, (float)tree.cells[far_leaves[row]].h()});
      patch_blocks.push_back(block(far_leaves[row], far_leaves[row]));
    }
    const uint32_t base = (uint32_t)patch_blocks.size();
    for (uint32_t row = 0; row < lists.cells.size(); row++)
      patches.push_back({lists.cells[row], base + lists.local.offsets[row], base + lists.local.offsets[row + 1],
                         (float)tree.cells[lists.cells[row]].h()});
    const std::vector<Block> local = blocks(lists.local, lists.cells);
    patch_blocks.insert(patch_blocks.end(), local.begin(), local.end());
    Buffer patch_table = table(patches), patch_block_table = table(patch_blocks);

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

    const VkDescriptorSet s2m = bind(to_surface, {patch_table, patch_block_table, sources, points, scratch_a});
    const auto s2m1_sets = bind_translate(scratch_a, scratch_b), s2m2_sets = bind_translate(scratch_b, up);
    const auto m2m_sets = bind_translate(up, up);
    record("P2M, M2M", [&](VkCommandBuffer c) {
      clear(c, scratch_a);
      barrier(c);
      use(c, to_surface, s2m);
      Push push{};
      push.alpha = (float)OUTER;
      dispatch(c, to_surface, push, 0, far_leaves.size() * op->surface);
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

    if (!lists.families.empty()) record_m2l();

    if (!lists.cells.empty()) {
      const VkDescriptorSet p2l = bind(to_surface, {patch_table, patch_block_table, sources, points, down});
      record("P2L", [&](VkCommandBuffer c) {
        use(c, to_surface, p2l);
        Push push{};
        push.alpha = (float)INNER;
        dispatch(c, to_surface, push, far_leaves.size() * op->surface, patches.size() * op->surface);
      });
    }

    Rows<Entry> own;
    uint32_t far_row = 0;
    for (uint32_t c : lists.leaves) {
      if (tree.cells[c].level >= FAR_LEVEL) own.values.push_back(entry(far_row++, c, c));
      own.end_row();
    }
    Buffer own_offsets = table(own.offsets), own_entries = table(own.values);
    const auto l2l_sets = bind_translate(down, down);
    const auto l2p1_sets = bind_translate(down, scratch_a), l2p2_sets = bind_translate(scratch_a, scratch_b);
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
      dispatch(c, to_points, push, 0, tree.target.size());
    });

    if (!lists.far.values.empty()) {
      std::vector<Entry> entries;
      std::vector<double> cost;
      for (uint32_t row = 0; row < lists.far.size(); row++) {
        for (uint32_t i = lists.far.offsets[row]; i < lists.far.offsets[row + 1]; i++)
          entries.push_back(entry(lists.far.values[i], lists.far.values[i], lists.leaves[row]));
        cost.push_back((double)(lists.far.offsets[row + 1] - lists.far.offsets[row]) * op->surface);
      }
      Buffer offsets = table(lists.far.offsets), entry_table = table(entries);
      const VkDescriptorSet m2p = bind(to_points, {targets, offsets, entry_table, points, up, results});
      record_bodies("M2P", cost, [&](VkCommandBuffer c, size_t first, size_t last) {
        use(c, to_points, m2p);
        Push push{};
        push.alpha = (float)INNER;
        dispatch(c, to_points, push, first, last);
      });
    }
  }

  /*! M2L acts on families of eight siblings. Each batch transforms the densities
      of its source families, multiplies them, and transforms back to the check
      potentials of its targets. */
  void record_m2l() {
    const size_t family_bytes = (size_t)op->frequencies() * 8 * 2 * 4;
    const VkPhysicalDeviceLimits &limit = vk->properties.limits;
    const size_t fit = std::min<size_t>(SPECTRUM_BYTES, limit.maxStorageBufferRange) / family_bytes;
    const size_t most = std::max<size_t>(27, std::min<size_t>(fit, limit.maxComputeWorkGroupCount[0] / 8));

    const M2LPlan plan = plan_m2l(tree, lists.families, most, !FMMGEN_KIFMM_HOMOGENEOUS);
    std::vector<uint32_t> source_families;
    std::vector<FamilyOut> target_families;
    for (uint32_t b : plan.parents) source_families.push_back(tree.cells[b].child);
    for (const Family &f : lists.families)
      target_families.push_back({tree.cells[f.parent].child, std::ldexp(1.0f, (int)tree.cells[f.parent].level + 1)});
    Buffer source_spectra = buffer(plan.max_sources * family_bytes, Memory::Device);
    Buffer target_spectra = buffer(plan.max_targets * family_bytes, Memory::Device);
    Buffer twiddles = table(op->twiddles), neighbour_table = table(plan.neighbours);

    // As many planes at a time as fit in shared memory; one always fits in the 16 KiB that Vulkan guarantees.
    const uint32_t plane_bytes = 24 * op->order * op->order, fixed_bytes = 4 * op->surface * NC;
    const uint32_t planes = std::min((limit.maxComputeSharedMemorySize - fixed_bytes) / plane_bytes, op->modes);
    compile(forward, shaders->forward, 5);
    compile(product, shaders->product, 4);
    compile(inverse, shaders->inverse, 5, std::max(planes, 1u));
    const VkDescriptorSet forward_set = bind(
        forward, {table(source_families), table(op->lattice_to_surface), twiddles, up, source_spectra});
    const VkDescriptorSet inverse_set = bind(
        inverse, {table(target_families), table(op->surface_to_lattice), twiddles, target_spectra, down});
    std::vector<VkDescriptorSet> product_sets;
    for (const auto &f : op->factors)
      product_sets.push_back(bind(product, {neighbour_table, table(f), source_spectra, target_spectra}));

    for (const Batch &b : plan.batches) record("M2L", [&](VkCommandBuffer c) {
      use(c, forward, forward_set);
      groups(c, forward, Push{b.source, b.sources, {}, 0, 0}, 8 * b.sources, op->modes);
      barrier(c);
      use(c, product, product_sets[set_of(b.level)]);
      Push push{b.target, b.targets, {}, 0, 0};
      push.offset = b.sources;
      groups(c, product, push, (b.targets + LOCAL_SIZE - 1) / LOCAL_SIZE, op->frequencies());
      barrier(c);
      use(c, inverse, inverse_set);
      groups(c, inverse, Push{b.target, b.targets, {}, 0, 0}, 8 * b.targets);
    });
  }

  void solve(const double *q, double *F) {
    timers.start();
    const size_t n = tree.original.size();
    double most = 0.0;
    #pragma omp parallel for reduction(max:most)
    for (size_t i = 0; i < n * NQ; i++) most = std::max(most, std::abs(q[i]));
    if (most == 0.0) most = 1.0;
    float *const s = sources.as<float>();
    #pragma omp parallel for
    for (size_t m = 0; m < n; m++) {
      float *to = s + m * (3 + NQ);
      for (int d = 0; d < 3; d++) to[d] = (float)tree.body[m][d];
      for (uint32_t k = 0; k < NQ; k++) to[3 + k] = (float)(q[NQ * (size_t)tree.original[m] + k] / most);
    }

    // One submission per command buffer: the driver's time limit applies to each.
    timers.cpu("upload sources");
    std::vector<VkSubmitInfo> infos(commands.size(), VkSubmitInfo{VK_STRUCTURE_TYPE_SUBMIT_INFO});
    for (size_t i = 0; i < infos.size(); i++) {
      infos[i].commandBufferCount = 1;
      infos[i].pCommandBuffers = &commands[i];
    }
    check(vkQueueSubmit(vk->queue, (uint32_t)infos.size(), infos.data(), fence), "vkQueueSubmit");
    check(vkWaitForFences(vk->device, 1, &fence, VK_TRUE, UINT64_MAX), "vkWaitForFences");
    check(vkResetFences(vk->device, 1, &fence), "vkResetFences");
    timers.cpu("wait for the GPU");

    // The shaders sum H G(H d), and all derivatives are with respect to d = r / H.
    const double potential = most * std::pow(tree.H, -1 - FMMGEN_KIFMM_SOURCE_ORDER), field = potential / tree.H;
    const float *const r = results.as<float>();
    #pragma omp parallel for
    for (size_t m = 0; m < tree.target.size(); m++)
      for (uint32_t k = 0; k < 4; k++)
        for (uint32_t c = 0; c < NC; c++)
          F[(4 * (size_t)tree.target_original[m] + k) * NC + c] = r[(m * NC + c) * 4 + k] * (k ? field : potential);
    timers.cpu("download");
    timers.report();
  }
};

VulkanKIFMM::VulkanKIFMM(const double *x, size_t n, size_t ncrit, size_t order, const double *y, size_t m)
    : impl(new Impl(x, n, ncrit, order, y, m)) {}
VulkanKIFMM::~VulkanKIFMM() = default;
void VulkanKIFMM::solve(const double *q, double *F) { impl->solve(q, F); }
std::string VulkanKIFMM::device_name() const { return impl->vk->properties.deviceName; }
