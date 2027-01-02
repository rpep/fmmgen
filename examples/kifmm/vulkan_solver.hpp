#pragma once
// What the GPU solvers on the octree of kifmm_tree.hpp share: buffers, the recording of work, P2P, and M2L by FFT.
#include "fft_factors.hpp"
#include "kifmm_tree.hpp"
#include "several.hpp"
#include "vulkan/vulkan_context.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace kifmm {

using namespace vulkan;

constexpr uint32_t FAR_LEVEL = 2;            // cells of coarser levels all touch, so they need no expansion
constexpr size_t SPECTRUM_BYTES = 1u << 28;  // M2L runs in batches whose spectra fit in this

// As the shaders declare them.
struct Block { float shift[3]; uint32_t begin, end; };                   // bodies of a leaf, seen from another cell
struct Patch { uint32_t row, begin, end; float h; };                     // points of a cell, and their range of blocks
struct Entry { float shift[3]; float h; uint32_t row; };                 // points of a cell, seen from a leaf
struct FamilyOut { uint32_t child; float scale; };
struct Push { uint32_t first, last; union { float alpha; uint32_t offset; }; uint32_t terms, add, from, to; };

// Time for one more set of sources, relative to that of the first: of direct sums, and of matrix products.
constexpr double MORE_PAIRS = 0.5, MORE_PRODUCTS = 0.25;

struct Shader { const uint32_t *spirv; size_t bytes; };

inline uint32_t count32(size_t n) {
  if (n >= NONE) throw std::runtime_error("problem too large for the Vulkan solver");
  return (uint32_t)n;
}

/*! Numbers per value (1 or 2) and per source; the order of the derivative that each number of a source
    multiplies, from the lowest to the highest; whether one set of operators serves all levels; and values
    per target. */
struct Shape { uint32_t components, source_size; const int *source_orders; bool one_set; uint32_t outputs; };

//! What M2L depends on, besides the tree.
struct M2LTables {
  uint32_t order, points, modes;             // per edge, per cell, and frequencies kept along x
  std::vector<int32_t> lattice_to_point;     // -1 if there is none
  std::vector<uint32_t> point_to_lattice;
  std::vector<float> twiddles;
  std::vector<std::vector<float>> factors;   // for all levels, or for each from FAR_LEVEL
  uint32_t frequencies() const { return 4 * order * order * modes; }
};

class VulkanSolver {
public:
  const Shape shape;
  const uint32_t NQ;                         // numbers per source
  std::shared_ptr<Context> vk = shared_context();
  Timers timers{*vk};
  Octree tree;
  Lists lists;
  double shortest = INFINITY;                // shortest_far() of the tree

  VulkanSolver(const Shape &s, bool pairs)
      : shape(s), NQ(s.source_size * s.components), accurate(pairs) {}
  ~VulkanSolver() { release(); }
  VulkanSolver(const VulkanSolver &) = delete;
  VulkanSolver &operator=(const VulkanSolver &) = delete;

protected:
  std::vector<uint32_t> constants;           // specialization constants 2, 3, ... of every shader
  float unit = 1.0f;                         // and 0; 1 is for M2L and P2P
  const bool accurate;                       // P2P with positions as pairs of floats
  VkDescriptorPool pool = VK_NULL_HANDLE;
  Buffer targets, sources, results;
  double numbers = shape.source_size;        // that a source has on average, of those that are not always 0

  void release() {
    vkDeviceWaitIdle(vk->device);
    if (!commands.empty())
      vkFreeCommandBuffers(vk->device, vk->commands, (uint32_t)commands.size(), commands.data());
    if (fence) vkDestroyFence(vk->device, fence, nullptr);
    if (pool) vkDestroyDescriptorPool(vk->device, pool, nullptr);
    for (auto &p : pipelines) vk->free_pipeline(*p);
    for (Buffer &b : owned) vk->free_buffer(b);
  }

  //! Floats per source. For several sets, a vec4 for the position and an array of vec2, vec4 or mat2x4.
  size_t source_floats() const { return SETS == 1 ? 3 + NQ : 4 + (NQ * SETS + 3) / 4 * 4; }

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

  const Pipeline &compile(const Shader &s, uint32_t buffers, uint32_t second = 1) {
    pipelines.emplace_back(new Pipeline);
    std::vector<uint32_t> all{0, second};
    std::memcpy(&all[0], &unit, 4);
    all.insert(all.end(), constants.begin(), constants.end());
    vk->compile(*pipelines.back(), s.spirv, s.bytes, buffers, sizeof(Push), all);
    return *pipelines.back();
  }

  VkDescriptorSet bind(const Pipeline &p, const std::vector<Buffer> &b) { return vk->make_set(pool, p, b); }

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

  //! One invocation, or one workgroup, for each of [first, last).
  void dispatch(VkCommandBuffer c, const Pipeline &p, Push push, size_t first, size_t last,
                uint32_t per_group = LOCAL_SIZE) const {
    count32(last);
    const size_t most = (size_t)vk->properties.limits.maxComputeWorkGroupCount[0] * per_group;
    for (; first < last; first = push.last) {
      push.first = (uint32_t)first;
      push.last = (uint32_t)std::min(last, first + most);
      groups(c, p, push, (push.last - push.first + per_group - 1) / per_group);
    }
  }

  //! One command buffer per range of targets with about as many interactions as one submission may have, given
  //! those of a target of each leaf.
  template <typename Body>
  void record_bodies(const char *stage, const std::vector<double> &cost, Body body) {
    // See P2P_PER_SUBMIT in vulkan_fmm.cpp. More sets take less than that many times longer.
    const double most = 4e9 / (1 + shape.source_orders[shape.source_size - 1]) / (1.0 + (double)(SETS - 1) / 8);
    size_t first = 0, last = 0;
    double work = 0.0;
    for (size_t row = 0; row < lists.leaves.size(); row++) {
      const Span leaf = tree.cells[lists.leaves[row]].targets;
      for (last = leaf.begin; last < leaf.end;) {
        const double room = std::max(1.0, (most - work) / std::max(cost[row], 1.0));
        const size_t take = (size_t)std::min(room, (double)(leaf.end - last));
        last += take;
        work += (double)take * cost[row];
        if (work + cost[row] <= most) continue;
        record(stage, [&](VkCommandBuffer c) { body(c, first, last); });
        first = last;
        work = 0.0;
      }
    }
    if (first < last) record(stage, [&](VkCommandBuffer c) { body(c, first, last); });
  }

  // -- descriptions of the work ---------------------------------------------------

  uint32_t set_of(uint32_t level) const { return shape.one_set ? 0 : level - FAR_LEVEL; }

  // Shifts between centres are computed here: exact in single precision, where a shader compiler that
  // reorders x + (a - b) would lose the accuracy of close pairs.
  void shift(uint32_t cell, uint32_t receiver, float *out) const {
    for (int d = 0; d < 3; d++) out[d] = (float)(tree.cells[receiver].centre(d) - tree.cells[cell].centre(d));
  }
  //! kind: see Octree::part.
  Block block(uint32_t cell, uint32_t receiver, uint32_t kind) const {
    const Span part = tree.part(cell, kind);
    Block b{{}, part.begin, part.end};
    shift(cell, receiver, b.shift);
    return b;
  }
  Entry entry(uint32_t row, uint32_t cell, uint32_t receiver) const {
    Entry e{{}, (float)tree.cells[cell].h(), row};
    shift(cell, receiver, e.shift);
    return e;
  }

  std::vector<Block> blocks(const Rows<uint32_t> &rows, const std::vector<uint32_t> &receivers, uint32_t kind) const {
    std::vector<Block> out;
    out.reserve(rows.values.size());
    for (uint32_t row = 0; row < rows.size(); row++)
      for (uint32_t i = rows.offsets[row]; i < rows.offsets[row + 1]; i++)
        out.push_back(block(rows.values[i], receivers[row], kind));
    return out;
  }

  //! Pipelines that run in turn on the same range, one for each kind of source, and add to the same results.
  typedef std::vector<std::pair<const Pipeline *, VkDescriptorSet>> Passes;

  void run_passes(VkCommandBuffer c, const Passes &passes, const Push &push, size_t first, size_t last) const {
    for (size_t k = 0; k < passes.size(); k++) {
      if (k) barrier(c);
      use(c, *passes[k].first, passes[k].second);
      dispatch(c, *passes[k].first, push, first, last);
    }
  }

  // -- the stages ---------------------------------------------------------------------

  //! Is there anything beyond the reach of P2P?
  bool far() const { return !lists.families.empty() || !lists.cells.empty() || !lists.far.values.empty(); }

  /*! About how long a solve takes, in ns on an M2 Pro. Only the ratios matter, and not much: if one is wrong by
      a factor of 2, as it may be on another GPU, the solve is some 10% slower. leaf: conversion between the
      particles and the points of a leaf. */
  double cost(const Octree &t, const Lists &l, uint32_t order, uint32_t points, double leaf) const {
    double pairs = 0.0, through = 0.0;   // through: from particles to points, or back
    for (uint32_t row = 0; row < l.leaves.size(); row++) {
      double bodies = 0.0;
      for (uint32_t i = l.near.offsets[row]; i < l.near.offsets[row + 1]; i++)
        bodies += t.cells[l.near.values[i]].bodies.size();
      pairs += bodies * t.cells[l.leaves[row]].targets.size();
      through += (double)(l.far.offsets[row + 1] - l.far.offsets[row]) * t.cells[l.leaves[row]].targets.size();
    }
    for (uint32_t c : l.local.values) through += t.cells[c].bodies.size();
    const bool complex = shape.components == 2;
    const double pair = 0.0083 * (0.55 + 0.45 * numbers) * (complex ? 3.5 : 1.0) * (accurate ? 1.35 : 1.0);
    const double more = (double)(SETS - 1);
    const double far = (3.6 * std::pow(order, 4) * l.families.size() * (double)SETS
                        + leaf * l.leaves.size() * (1.0 + MORE_PRODUCTS * more)) * shape.components;
    return pair * (1.0 + MORE_PAIRS * more) * (pairs + 1.7 * points * through) + far;
  }

  /*! The tree and its lists, and buffers for what goes in and out. ncrit: 0 picks the fastest. points: per cell;
      leaf: see cost(). */
  void begin(const double *x, size_t n, size_t ncrit, const double *y, size_t m, uint32_t order, uint32_t points,
             double leaf, const std::vector<size_t> &counts) {
    if (counts.size() > 1) {
      numbers = 0.0;
      size_t kind = 0;
      for (uint32_t k = 0; k < shape.source_size; k++) {
        if (k && shape.source_orders[k] != shape.source_orders[k - 1]) kind++;
        numbers += (double)counts[kind] / (double)n;
      }
    }
    // Rounded positions cost the field in large leaves more accuracy than it gains by summing more directly.
    const size_t most = accurate || !WANT_FIELD ? 1024 : 512;
    if (ncrit) {
      tree = build_octree(x, n, ncrit, y, m, counts);
      lists = build_lists(tree, points);
    } else {
      std::tie(tree, lists) = cheapest_octree(x, n, most, points, [&](const Octree &t, const Lists &l) {
        return cost(t, l, order, points, leaf);
      }, y, m, counts);
    }
    const uint32_t sets = 32 + 8 * tree.depth() + 4 * tree.kinds;
    pool = vk->make_pool(sets, 6 * sets + 1);
    fence = vk->make_fence();
    const size_t nt = tree.target.size();
    targets = buffer(16 * nt, Memory::Upload);
    for (uint32_t row = 0; row < lists.leaves.size(); row++) {
      const Span span = tree.cells[lists.leaves[row]].targets;
      for (uint32_t t = span.begin; t < span.end; t++) {
        for (int d = 0; d < 3; d++) targets.as<float>()[4 * (size_t)t + d] = (float)tree.target[t][d];
        targets.as<uint32_t>()[4 * (size_t)t + 3] = row;
      }
    }
    sources = buffer(4 * n * source_floats(), Memory::Upload);
    results = buffer(4 * row() * nt * shape.components * SETS, Memory::ReadBack);
  }

  //! Forget what was only needed to record.
  void end() {
    shortest = kifmm::shortest_far(tree, lists);
    tree.cells = {};
    lists = {};
  }

  //! What single precision rounds off each position.
  Buffer low(const std::vector<std::array<double, 3>> &positions) {
    std::vector<std::array<float, 4>> out(positions.size());
    for (size_t i = 0; i < out.size(); i++)
      for (int d = 0; d < 3; d++) out[i][d] = (float)(positions[i][d] - (double)(float)positions[i][d]);
    return table(out);
  }

  void record_p2p(const Shader &shader) {
    Buffer offsets = table(lists.near.offsets);
    const Buffer source_low = accurate ? low(tree.body) : targets;   // unused, but something must be bound
    const Buffer target_low = accurate && tree.separate ? low(tree.target) : source_low;
    Passes passes;
    for (uint32_t k = 0; k < tree.kinds; k++) {
      const Pipeline &p = compile(shader, 7, (accurate ? 1u : 0u) | (tree.separate ? 2u : 0u) | tree.kind(k) << 2);
      Buffer near = table(blocks(lists.near, lists.leaves, k));
      passes.push_back({&p, bind(p, {targets, sources, offsets, near, results, source_low, target_low})});
    }
    std::vector<double> cost(lists.leaves.size(), 0.0);
    for (uint32_t row = 0; row < cost.size(); row++)
      for (uint32_t i = lists.near.offsets[row]; i < lists.near.offsets[row + 1]; i++)
        cost[row] += tree.cells[lists.near.values[i]].bodies.size();
    record_bodies("P2P", cost, [&](VkCommandBuffer c, size_t first, size_t last) {
      run_passes(c, passes, Push{}, first, last);
    });
  }

  //! From cells to the targets of the leaves that have them in their W list. alpha: where their points are.
  void record_m2p(const Pipeline &p, const Buffer &points, uint32_t per_cell, const Buffer &up, double alpha,
                  uint32_t between_sets = 0) {
    if (lists.far.values.empty()) return;
    std::vector<Entry> entries;
    std::vector<double> cost;
    for (uint32_t row = 0; row < lists.far.size(); row++) {
      for (uint32_t i = lists.far.offsets[row]; i < lists.far.offsets[row + 1]; i++)
        entries.push_back(entry(lists.far.values[i], lists.far.values[i], lists.leaves[row]));
      cost.push_back((double)(lists.far.offsets[row + 1] - lists.far.offsets[row]) * per_cell);
    }
    const VkDescriptorSet m2p = bind(p, {targets, table(lists.far.offsets), table(entries), points, up, results});
    record_bodies("M2P", cost, [&](VkCommandBuffer c, size_t first, size_t last) {
      use(c, p, m2p);
      Push push{};
      push.alpha = (float)alpha;
      push.terms = between_sets;
      dispatch(c, p, push, first, last);
    });
  }

  /*! M2L acts on families of eight siblings. Each batch transforms what is in `up` for its source
      families, multiplies it, and transforms it back to `down` for its targets, times scale(level).
      Several sets of sources are as many more cells: `cells` for each. */
  template <typename Scale>
  void record_m2l(const Shader &forward_code, const Shader &product_code, const Shader &inverse_code,
                  const M2LTables &m, const Buffer &up, const Buffer &down, const Scale &scale, uint32_t cells = 0) {
    if (lists.families.empty()) return;
    const size_t family_bytes = (size_t)m.frequencies() * 8 * 2 * 4;
    const VkPhysicalDeviceLimits &limit = vk->properties.limits;
    const size_t fit = std::min<size_t>(SPECTRUM_BYTES, limit.maxStorageBufferRange) / family_bytes;
    const size_t most = std::max<size_t>(27, std::min<size_t>(fit, limit.maxComputeWorkGroupCount[0] / 8));

    const M2LPlan plan = plan_m2l(tree, lists.families, most, !shape.one_set);
    std::vector<uint32_t> source_families;
    std::vector<FamilyOut> target_families;
    for (uint32_t set = 0; set < SETS; set++) {
      for (uint32_t b : plan.parents) source_families.push_back(set * cells + tree.cells[b].child);
      for (const Family &f : lists.families)
        target_families.push_back({set * cells + tree.cells[f.parent].child, (float)scale(tree.cells[f.parent].level + 1)});
    }
    const uint32_t all_sources = count32(plan.parents.size()), all_targets = count32(lists.families.size());
    Buffer source_spectra = buffer(plan.max_sources * family_bytes, Memory::Device);
    Buffer target_spectra = buffer(plan.max_targets * family_bytes, Memory::Device);
    Buffer twiddles = table(m.twiddles), neighbour_table = table(plan.neighbours);

    // As many planes at a time as fit in shared memory; one always fits in the 16 KiB that Vulkan guarantees.
    const uint32_t plane_bytes = 24 * m.order * m.order, fixed_bytes = 4 * m.points * shape.components;
    const uint32_t planes = std::min((limit.maxComputeSharedMemorySize - fixed_bytes) / plane_bytes, m.modes);
    const Pipeline &forward = compile(forward_code, 5), &product = compile(product_code, 4);
    const Pipeline &inverse = compile(inverse_code, 5, std::max(planes, 1u));
    const VkDescriptorSet forward_set = bind(
        forward, {table(source_families), table(m.lattice_to_point), twiddles, up, source_spectra});
    const VkDescriptorSet inverse_set = bind(
        inverse, {table(target_families), table(m.point_to_lattice), twiddles, target_spectra, down});
    std::vector<VkDescriptorSet> product_sets;
    for (const auto &f : m.factors)
      product_sets.push_back(bind(product, {neighbour_table, table(f), source_spectra, target_spectra}));

    for (const Batch &b : plan.batches) for (uint32_t set = 0; set < SETS; set++) record("M2L", [&](VkCommandBuffer c) {
      use(c, forward, forward_set);
      groups(c, forward, Push{set * all_sources + b.source, b.sources, {}, 0, 0, 0, 0}, 8 * b.sources, m.modes);
      barrier(c);
      use(c, product, product_sets[set_of(b.level)]);
      Push push{b.target, b.targets, {}, 0, 0, 0, 0};
      push.offset = b.sources;
      groups(c, product, push, (b.targets + LOCAL_SIZE - 1) / LOCAL_SIZE, m.frequencies());
      barrier(c);
      use(c, inverse, inverse_set);
      groups(c, inverse, Push{set * all_targets + b.target, b.targets, {}, 0, 0, 0, 0}, 8 * b.targets);
    });
  }

  /*! Run everything that was recorded. factor: what the shaders' kernel is times too large, where theirs is
      in units of H: H G(H r), with derivatives with respect to r. */
  void run(const double *q, double *F, double factor = 1.0) {
    timers.start();
    const size_t n = tree.original.size();
    const uint32_t NC = shape.components;
    // In units of H, a source of order s has a factor H^-s: keep that of the lowest order for the results.
    std::vector<double> unit_of(NQ);
    for (uint32_t k = 0; k < NQ; k++)
      unit_of[k] = std::pow(tree.H, shape.source_orders[0] - shape.source_orders[k / NC]);
    double most[SETS] = {};   // of each set, as one may be much larger than another
    #pragma omp parallel for reduction(max:most)
    for (size_t m = 0; m < n; m++)
      for (size_t i = 0; i < NQ * SETS; i++) {   // numbers, then sets, then real and imaginary parts
        const double value = std::abs(q[m * NQ * SETS + i]) * unit_of[i / (NC * SETS) * NC];
        most[i / NC % SETS] = std::max(most[i / NC % SETS], value);
      }
    for (double &v : most) if (v == 0.0) v = 1.0;
    float *const s = sources.as<float>();
    #pragma omp parallel for
    for (size_t m = 0; m < n; m++) {
      float *to = s + m * source_floats();
      const double *from = q + (size_t)NQ * SETS * tree.original[m];
      for (int d = 0; d < 3; d++) to[d] = (float)tree.body[m][d];
      if (SETS == 1) {
        for (uint32_t k = 0; k < NQ; k++) to[3 + k] = (float)(from[k] * unit_of[k] / most[0]);
      } else {
        for (uint32_t k = 0; k < NQ; k++) for (size_t v = 0; v < SETS; v++)
          to[4 + k * SETS + v] = (float)(from[(k / NC * SETS + v) * NC + k % NC] * unit_of[k] / most[v]);
      }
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

    const double potential = 1.0 / factor * std::pow(tree.H, -1 - shape.source_orders[0]), field = potential / tree.H;
    const double scale[3] = {potential, field, field / tree.H};
    const uint32_t OUT = shape.outputs;
    const float *const r = results.as<float>();
    #pragma omp parallel for
    for (size_t m = 0; m < tree.target.size(); m++)
      for (uint32_t k = 0; k < OUT; k++)
        for (uint32_t c = 0; c < NC; c++) for (size_t v = 0; v < SETS; v++)
          F[((OUT * (size_t)tree.target_original[m] + k) * SETS + v) * NC + c] = most[v] * scale[(k > 0) + (k > 3)] *
              (SETS == 1 ? r[(m * NC + c) * row() + k] : r[((4 * m + k) * NC + c) * SETS + v]);
    timers.cpu("download");
    timers.report();
  }

private:
  size_t row() const { return (shape.outputs + 3) / 4 * 4; }   // the shaders have rows of vec4

  std::vector<Buffer> owned;
  std::vector<std::unique_ptr<Pipeline>> pipelines;
  VkFence fence = VK_NULL_HANDLE;
  std::vector<VkCommandBuffer> commands;
};

}  // namespace kifmm
