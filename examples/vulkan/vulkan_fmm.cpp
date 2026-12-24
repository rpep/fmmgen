#include "vulkan_fmm.hpp"
#include "calculate.hpp"
#include "variant.hpp"
#include "operators.h"
#include "operators_vulkan.h"
#include "vulkan_context.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace vulkan;

namespace {

// Work per submission: source-target pairs for P2P, coefficient products for
// M2L. A desktop GPU driver kills a submission that runs for too long, so a
// large problem has to be cut up. Not too finely, though: a submission lasts at
// least as long as its slowest invocation, with the GPU mostly idle at the end.
// These take some tens of milliseconds on an M2 Pro.
constexpr double P2P_PER_SUBMIT = 4e9;
constexpr double M2L_PER_SUBMIT = 2e10;

//! Cut [0, n) into ranges of roughly `budget`, given the work of each item.
template <typename Work>
std::vector<Range> split(size_t n, double budget, uint32_t max_groups, Work work, bool separate = false) {
  std::vector<Range> out;
  const size_t most = (size_t)max_groups * LOCAL_SIZE;
  size_t first = 0;
  double sum = 0;
  for (size_t i = 0; i < n; i++) {
    sum += work(i);
    if (sum >= budget || i + 1 - first == most || i + 1 == n) {
      if (sum > 0) out.push_back({(uint32_t)first, (uint32_t)(i + 1), 0, separate});
      first = i + 1;
      sum = 0;
    }
  }
  return out;
}

uint32_t narrow(size_t v) {
  if (v > std::numeric_limits<uint32_t>::max()) throw std::runtime_error("problem too large for the Vulkan solver");
  return (uint32_t)v;
}

}  // namespace

template <int D>
struct VulkanFMM<D>::Impl {
  Tree<D> &tree;
  std::shared_ptr<Context> vk = shared_context();
  Timers timers{*vk};
  const FmmgenVulkanM2L *op = nullptr;
  double H;                      // half-width of the root cell
  std::vector<double> h;         // of each cell, relative to H
  std::vector<double> H_pow;     // H^k
  double factor = 1.0;           // the shaders compute this times the kernel
  std::vector<Buffer> owned;
  Buffer M, L, S, F;
  Pipeline m2l, p2p;

  Impl(Tree<D> &t, bool accurate) : tree(t) {
    try { create(accurate); } catch (...) { release(); throw; }
  }
  ~Impl() { release(); }

  void release() {
    vkDeviceWaitIdle(vk->device);
    vk->free_pipeline(m2l);
    vk->free_pipeline(p2p);
    for (Buffer &b : owned) vk->free_buffer(b);
    owned.clear();
  }

  Buffer buffer(size_t bytes, Memory use = Memory::Upload) {
    owned.push_back(vk->make_buffer(bytes, use));
    return owned.back();
  }

  void create(bool accurate) {
    const size_t nc = tree.cells.size(), np = tree.particles.size(), nt = tree.ntargets();
    narrow(std::max(np * FMMGEN_SOURCESIZE, nt * FMMGEN_OUTPUTSIZE));
    const int variant = D == 2 ? FMMGEN_VK_PLANAR
                        : std::strcmp(fmm->name, "harmonic-compressed") == 0 ? FMMGEN_VK_COMPRESSED : FMMGEN_VK_FULL;
    for (const auto &e : fmmgen_vulkan_m2l) if (e.variant == variant && e.order == (int)tree.order) op = &e;
    const FmmgenVulkanP2P *near = nullptr;
    for (const auto &e : fmmgen_vulkan_p2p)
      if (e.variant == (D == 2 ? FMMGEN_VK_PLANAR : FMMGEN_VK_FULL) && (e.accurate != 0) == accurate) near = &e;
    if (!op || !near) throw std::runtime_error("no Vulkan shaders were generated for this order and variant");
    narrow(nc * std::max(op->msize, op->lsize));
    if (op->msize != fmm->msize(tree.order))
      throw std::runtime_error("operators_vulkan.h does not match operators.h: regenerate both");

    H = tree.cells[0].r;
    if (!(H > 0)) H = 1.0;
    for (size_t k = 0; k <= tree.order + FMMGEN_SOURCEORDER + 2; k++) H_pow.push_back(std::pow(H, (double)k));
    h.resize(nc);
    if (near->size) factor = kernel_factor(near->size);

    Buffer cell = buffer(16 * nc), body = buffer(16 * np), range = buffer(8 * nc), leaf = buffer(4 * nt);
    Buffer low = accurate ? buffer(16 * np) : Buffer();
    Buffer target = tree.separate ? buffer(16 * nt) : body;
    Buffer target_low = tree.separate && accurate ? buffer(16 * nt) : low;
    M = buffer(4 * nc * op->msize);
    L = buffer(4 * nc * op->lsize, Memory::ReadBack);
    S = buffer(4 * np * FMMGEN_SOURCESIZE);
    F = buffer(4 * nt * FMMGEN_OUTPUTSIZE, Memory::ReadBack);
    std::vector<double> targets(nc, 0.0);   // P2P sources seen by each particle of a leaf
    for (size_t c = 0; c < nc; c++) {
      const Cell<D> &k = tree.cells[c];
      h[c] = std::ldexp(1.0, -(int)k.level);
      float *q = cell.as<float>() + 4 * c;
      q[2] = 0.0f;
      // Centres are dyadic fractions of H, so rounding here only removes the error of the subtraction.
      for (int d = 0; d < D; d++) q[d] = (float)((k.centre[d] - tree.cells[0].centre[d]) / H);
      q[3] = (float)h[c];
      const bool is_leaf = k.nchild == 0;
      range.as<uint32_t>()[2*c] = is_leaf ? narrow(k.body_offset) : 0;
      range.as<uint32_t>()[2*c + 1] = is_leaf ? narrow(k.nsource) : 0;
      if (!is_leaf) continue;
      const auto place = [&](const std::array<std::vector<double>, D> &from, size_t m, Buffer &high, Buffer &rest) {
        float *b = high.template as<float>() + 4 * m;
        b[2] = b[3] = 0.0f;
        for (int d = 0; d < D; d++) {
          const double offset = (from[d][m] - tree.cells[0].centre[d]) / H - (double)q[d];
          b[d] = (float)offset;
          if (accurate) rest.template as<float>()[4*m + d] = (float)(offset - (double)b[d]);
        }
        if (accurate) for (int d = D; d < 4; d++) rest.template as<float>()[4*m + d] = 0.0f;
      };
      for (size_t m = k.body_offset; m < k.body_offset + k.nsource; m++) place(tree.body, m, body, low);
      for (size_t m = k.target_offset; m < k.target_offset + k.ntarget; m++) {
        if (tree.separate) place(tree.target(), m, target, target_low);
        leaf.as<uint32_t>()[m] = (uint32_t)c;
      }
    }
    for (const Interaction &i : tree.P2P_list) targets[i.target] += (double)tree.cells[i.source].nsource;

    auto groups = [&](const std::vector<size_t> &offsets) {
      Buffer b = buffer(4 * offsets.size());
      for (size_t i = 0; i < offsets.size(); i++) b.template as<uint32_t>()[i] = narrow(offsets[i]);
      return b;
    };
    auto sources = [&](const std::vector<Interaction> &list) {
      Buffer b = buffer(4 * list.size());
      for (size_t i = 0; i < list.size(); i++) b.template as<uint32_t>()[i] = list[i].source;
      return b;
    };
    Buffer m2l_group = groups(tree.M2L_group), m2l_source = sources(tree.M2L_list);
    Buffer p2p_group = groups(tree.P2P_group), p2p_source = sources(tree.P2P_list);

    // The numbers in the kernel that depend on the unit of length, for units of H / 2^level.
    auto constants = [&](const FmmgenVulkanConstants &k, size_t levels, std::vector<Buffer> &bound) {
      if (!k.count) return;
      Buffer b = buffer(4 * k.count * levels);
      std::vector<double> value(k.count);
      const double most = std::numeric_limits<float>::max();
      for (size_t l = 0; l < levels; l++) {
        k.evaluate(std::ldexp(H, -(int)l), factor, value.data());
        for (size_t i = 0; i < k.count; i++)
          b.template as<float>()[l * k.count + i] = (float)std::max(-most, std::min(most, value[i]));
      }
      bound.push_back(b);
    };

    // M2L runs over the cells with the most sources first, so that neighbouring
    // invocations, and submissions, are made up of cells with similar costs.
    auto count = [&](uint32_t c) { return tree.M2L_group[c + 1] - tree.M2L_group[c]; };
    std::vector<uint32_t> order;
    for (size_t c = 0; c < nc; c++) if (count((uint32_t)c)) order.push_back((uint32_t)c);
    std::stable_sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return count(a) > count(b); });
    Buffer m2l_target = buffer(4 * order.size());
    std::copy(order.begin(), order.end(), m2l_target.as<uint32_t>());

    std::vector<Buffer> m2l_buffers{cell, M, L, m2l_group, m2l_source, m2l_target};
    constants(op->constants, tree.levels.size(), m2l_buffers);
    vk->make_pipeline(m2l, op->spirv, op->spirv_bytes, m2l_buffers);
    std::vector<Buffer> p2p_buffers{cell, body, S, F, p2p_group, p2p_source, range, leaf, target};
    if (accurate) p2p_buffers.insert(p2p_buffers.end(), {low, target_low});
    constants(near->constants, 1, p2p_buffers);
    vk->make_pipeline(p2p, near->spirv, near->spirv_bytes, p2p_buffers);

    // Cells and particles without any work are never dispatched, so their output must start out as zero.
    std::memset(L.data, 0, 4 * nc * op->lsize);
    std::memset(F.data, 0, 4 * nt * FMMGEN_OUTPUTSIZE);
    const uint32_t most = vk->properties.limits.maxComputeWorkGroupCount[0];
    const double product = (double)(op->msize * op->lsize);
    vk->record(m2l, split(order.size(), M2L_PER_SUBMIT, most, [&](size_t i) { return product * (double)count(order[i]); }),
               timers, "M2L");
    const uint32_t *leaf_of = leaf.as<uint32_t>();
    vk->record(p2p, split(nt, P2P_PER_SUBMIT, most, [&](size_t m) { return targets[leaf_of[m]]; }, tree.separate),
               timers, "P2P");
  }

  //! What brings a kernel with extreme values, such as one in SI units, within the range of a float.
  double kernel_factor(double (*size)(double)) const {
    // At a typical distance between neighbours, at a short one, and at one where any decay is over.
    const double typical = H * size(std::ldexp(H, -5)), close = H * size(std::ldexp(H, -10));
    for (double v : {typical, H * size(std::ldexp(H, -20))}) if (v > 1e-12 && v < 1e12) return 1.0;
    const double v = typical > 1e-36 * close ? typical : close;   // a kernel that decays quickly has only close pairs
    return v > 0.0 && std::isfinite(v) && std::isfinite(1.0 / v) ? 1.0 / v : 1.0;
  }

  void solve(double *out) {
    Tree<D> &t = tree;
    const size_t nc = t.cells.size(), np = t.particles.size();
    const size_t ms = op->msize, ls = op->lsize;
    const int s = FMMGEN_SOURCEORDER;
    timers.start();
    t.refresh_sources();

    double Smax = 0.0;
    const double *src = t.body_S.data();
    #pragma omp parallel for reduction(max:Smax)
    for (size_t i = 0; i < np * FMMGEN_SOURCESIZE; i++) Smax = std::max(Smax, std::abs(src[i]));
    if (Smax == 0.0) Smax = 1.0;
    float *const gpu_S = S.as<float>();
    #pragma omp parallel for
    for (size_t i = 0; i < np * FMMGEN_SOURCESIZE; i++) gpu_S[i] = (float)(src[i] / Smax);
    vk->submit(p2p);
    timers.cpu("upload sources");

    const double *bx = t.body[0].data(), *by = t.body[1].data();
    const double *bz = coordinate_z(t, t.body);
    const double *tx = t.target()[0].data(), *ty = t.target()[1].data(), *tz = coordinate_z(t, t.target());
    #pragma omp parallel
    {
      #pragma omp for
      for (size_t i = 0; i < t.M.size(); i++) t.M[i] = 0.0;
      evaluate_P2M<D>(t.cells, bx, by, bz, src, t.ncrit, t.order);
      evaluate_M2M<D>(t.cells, t.levels, t.order);
      #pragma omp for
      for (size_t c = 0; c < nc; c++) {
        double scale[64];   // by degree
        scale[0] = H_pow[s] / Smax;
        for (int k = 1; k <= (int)t.order; k++) scale[k] = scale[k - 1] / (H * h[c]);
        for (size_t k = 0; k < ms; k++) M.as<float>()[c*ms + k] = (float)(t.cells[c].M[k] * scale[op->mdegree[k]]);
      }
    }
    timers.cpu("P2M, M2M, upload M");
    vk->submit(m2l);
    vk->wait(p2p);
    vk->wait(m2l);
    timers.cpu("wait for the GPU");

    // Without a field the output is the potential alone, and without a potential it is the field alone.
    const double unscaled = Smax / factor, potential = unscaled / H_pow[s + 1], field = unscaled / H_pow[s + 2];
    #pragma omp parallel
    {
      #pragma omp for
      for (size_t c = 0; c < nc; c++) {
        double scale[64];
        scale[0] = unscaled / (H_pow[s + 1] * h[c]);
        for (int k = 1; k <= (int)t.order; k++) scale[k] = scale[k - 1] / (H * h[c]);
        for (size_t k = 0; k < ls; k++) t.cells[c].L[k] = L.as<float>()[c*ls + k] * scale[op->ldegree[k]];
      }
      evaluate_L2L<D>(t.cells, t.levels, t.order);
      #pragma omp for
      for (size_t m = 0; m < t.ntargets(); m++)
        for (int k = 0; k < FMMGEN_OUTPUTSIZE; k++)
          t.Fm[FMMGEN_OUTPUTSIZE*m + k] = F.as<float>()[FMMGEN_OUTPUTSIZE*m + k]
                                          * (FMMGEN_OUTPUTSIZE != 3 && k == 0 ? potential : field);
      evaluate_L2P<D>(t.cells, tx, ty, tz, t.Fm.data(), t.ncrit, t.order);
    }
    t.scatter_output(t.Fm.data(), out);
    timers.cpu("download, L2L, L2P");
    timers.report();
  }

  static const double *coordinate_z(const Tree<3> &, const std::array<std::vector<double>, 3> &x) { return x[2].data(); }
  static const double *coordinate_z(const Tree<2> &t, const std::array<std::vector<double>, 2> &) { return t.body_z_zero.data(); }
};

template <int D> VulkanFMM<D>::VulkanFMM(Tree<D> &tree, bool accurate) : impl(new Impl(tree, accurate)) {}
template <int D> VulkanFMM<D>::~VulkanFMM() = default;
template <int D> void VulkanFMM<D>::compute_field_fmm(double *F) { impl->solve(F); }
template <int D> std::string VulkanFMM<D>::device_name() const { return impl->vk->properties.deviceName; }

template class VulkanFMM<2>;
template class VulkanFMM<3>;
