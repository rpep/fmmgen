#include "vulkan_fmm.hpp"
#include "calculate.hpp"
#include "variant.hpp"
#include "operators.h"
#include "operators_vulkan.h"

#include <vulkan/vulkan.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void check(VkResult r, const char *what) {
  if (r != VK_SUCCESS)
    throw std::runtime_error(std::string("Vulkan: ") + what + " failed (VkResult " + std::to_string(r) + ")");
}

constexpr uint32_t LOCAL_SIZE = 64;   // local_size_x of the generated shaders

// Work per submission: source-target pairs for P2P, coefficient products for
// M2L. A desktop GPU driver kills a submission that runs for too long, so a
// large problem has to be cut up. Not too finely, though: a submission lasts at
// least as long as its slowest invocation, with the GPU mostly idle at the end.
// These take some tens of milliseconds on an M2 Pro.
constexpr double P2P_PER_SUBMIT = 4e9;
constexpr double M2L_PER_SUBMIT = 2e10;

// Push constants. zero is there for the P2P shaders: see `opaque` in them.
struct Range { uint32_t first, last, zero; };

struct Buffer {
  VkBuffer buffer = VK_NULL_HANDLE;
  VkDeviceMemory memory = VK_NULL_HANDLE;
  void *data = nullptr;
  template <typename T> T *as() { return static_cast<T *>(data); }
};

struct Pipeline {
  VkDescriptorSetLayout set_layout = VK_NULL_HANDLE;
  VkPipelineLayout layout = VK_NULL_HANDLE;
  VkPipeline pipeline = VK_NULL_HANDLE;
  VkDescriptorPool pool = VK_NULL_HANDLE;
  VkDescriptorSet set = VK_NULL_HANDLE;
  VkFence fence = VK_NULL_HANDLE;
  std::vector<VkCommandBuffer> commands;
};

bool has_extension(const std::vector<VkExtensionProperties> &list, const char *name) {
  for (const auto &e : list) if (std::strcmp(e.extensionName, name) == 0) return true;
  return false;
}

//! Instance, device and queue. Everything a VulkanFMM allocates comes from here.
class Context {
public:
  VkInstance instance = VK_NULL_HANDLE;
  VkPhysicalDevice physical = VK_NULL_HANDLE;
  VkPhysicalDeviceProperties properties{};
  VkDevice device = VK_NULL_HANDLE;
  VkQueue queue = VK_NULL_HANDLE;
  VkCommandPool commands = VK_NULL_HANDLE;

  Context() {
    try { create(); } catch (...) { destroy(); throw; }
  }
  ~Context() { destroy(); }
  Context(const Context &) = delete;
  Context &operator=(const Context &) = delete;

  Buffer make_buffer(size_t bytes, bool read_back) {
    bytes = std::max<size_t>(bytes, 16);   // zero-sized buffers are invalid
    if (bytes > properties.limits.maxStorageBufferRange)
      throw std::runtime_error("Vulkan: a " + std::to_string(bytes) + " byte buffer exceeds this device's limit");
    Buffer b;
    try {
      VkBufferCreateInfo info{VK_STRUCTURE_TYPE_BUFFER_CREATE_INFO};
      info.size = bytes;
      info.usage = VK_BUFFER_USAGE_STORAGE_BUFFER_BIT;
      check(vkCreateBuffer(device, &info, nullptr, &b.buffer), "vkCreateBuffer");
      VkMemoryRequirements need;
      vkGetBufferMemoryRequirements(device, b.buffer, &need);
      VkMemoryAllocateInfo alloc{VK_STRUCTURE_TYPE_MEMORY_ALLOCATE_INFO};
      alloc.allocationSize = need.size;
      alloc.memoryTypeIndex = memory_type(need.memoryTypeBits, read_back);
      check(vkAllocateMemory(device, &alloc, nullptr, &b.memory), "vkAllocateMemory");
      check(vkBindBufferMemory(device, b.buffer, b.memory, 0), "vkBindBufferMemory");
      check(vkMapMemory(device, b.memory, 0, VK_WHOLE_SIZE, 0, &b.data), "vkMapMemory");
    } catch (...) { free_buffer(b); throw; }
    return b;
  }

  void free_buffer(Buffer &b) {
    if (b.buffer) vkDestroyBuffer(device, b.buffer, nullptr);
    if (b.memory) vkFreeMemory(device, b.memory, nullptr);   // also unmaps
    b = Buffer();
  }

  //! Fill `p` as it goes, so that a failure half way leaves something free_pipeline can release.
  void make_pipeline(Pipeline &p, const uint32_t *spirv, size_t bytes, const std::vector<Buffer> &buffers) {
    const uint32_t n = (uint32_t)buffers.size();
    if (n > properties.limits.maxPerStageDescriptorStorageBuffers)
      throw std::runtime_error("Vulkan: this device allows too few storage buffers per shader");
    std::vector<VkDescriptorSetLayoutBinding> bindings(n);
    for (uint32_t i = 0; i < n; i++)
      bindings[i] = {i, VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, 1, VK_SHADER_STAGE_COMPUTE_BIT, nullptr};
    VkDescriptorSetLayoutCreateInfo sl{VK_STRUCTURE_TYPE_DESCRIPTOR_SET_LAYOUT_CREATE_INFO};
    sl.bindingCount = n;
    sl.pBindings = bindings.data();
    check(vkCreateDescriptorSetLayout(device, &sl, nullptr, &p.set_layout), "vkCreateDescriptorSetLayout");

    VkPushConstantRange push{VK_SHADER_STAGE_COMPUTE_BIT, 0, sizeof(Range)};
    VkPipelineLayoutCreateInfo pl{VK_STRUCTURE_TYPE_PIPELINE_LAYOUT_CREATE_INFO};
    pl.setLayoutCount = 1;
    pl.pSetLayouts = &p.set_layout;
    pl.pushConstantRangeCount = 1;
    pl.pPushConstantRanges = &push;
    check(vkCreatePipelineLayout(device, &pl, nullptr, &p.layout), "vkCreatePipelineLayout");

    VkShaderModuleCreateInfo sm{VK_STRUCTURE_TYPE_SHADER_MODULE_CREATE_INFO};
    sm.codeSize = bytes;
    sm.pCode = spirv;
    VkShaderModule module;
    check(vkCreateShaderModule(device, &sm, nullptr, &module), "vkCreateShaderModule");
    VkComputePipelineCreateInfo cp{VK_STRUCTURE_TYPE_COMPUTE_PIPELINE_CREATE_INFO};
    cp.stage = {VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO, nullptr, 0, VK_SHADER_STAGE_COMPUTE_BIT,
                module, "main", nullptr};
    cp.layout = p.layout;
    const VkResult made = vkCreateComputePipelines(device, VK_NULL_HANDLE, 1, &cp, nullptr, &p.pipeline);
    vkDestroyShaderModule(device, module, nullptr);
    check(made, "vkCreateComputePipelines");

    VkDescriptorPoolSize size{VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, n};
    VkDescriptorPoolCreateInfo dp{VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO};
    dp.maxSets = 1;
    dp.poolSizeCount = 1;
    dp.pPoolSizes = &size;
    check(vkCreateDescriptorPool(device, &dp, nullptr, &p.pool), "vkCreateDescriptorPool");
    VkDescriptorSetAllocateInfo da{VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO};
    da.descriptorPool = p.pool;
    da.descriptorSetCount = 1;
    da.pSetLayouts = &p.set_layout;
    check(vkAllocateDescriptorSets(device, &da, &p.set), "vkAllocateDescriptorSets");
    std::vector<VkDescriptorBufferInfo> infos(n);
    std::vector<VkWriteDescriptorSet> writes(n);
    for (uint32_t i = 0; i < n; i++) {
      infos[i] = {buffers[i].buffer, 0, VK_WHOLE_SIZE};
      writes[i] = {VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET, nullptr, p.set, i, 0, 1,
                   VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, nullptr, &infos[i], nullptr};
    }
    vkUpdateDescriptorSets(device, n, writes.data(), 0, nullptr);

    VkFenceCreateInfo fi{VK_STRUCTURE_TYPE_FENCE_CREATE_INFO};
    check(vkCreateFence(device, &fi, nullptr, &p.fence), "vkCreateFence");
  }

  //! Record one command buffer per range. They are resubmitted on every solve.
  void record(Pipeline &p, const std::vector<Range> &ranges) {
    if (ranges.empty()) return;
    std::vector<VkCommandBuffer> made(ranges.size());
    VkCommandBufferAllocateInfo info{VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO};
    info.commandPool = commands;
    info.level = VK_COMMAND_BUFFER_LEVEL_PRIMARY;
    info.commandBufferCount = (uint32_t)made.size();
    check(vkAllocateCommandBuffers(device, &info, made.data()), "vkAllocateCommandBuffers");
    p.commands = made;
    for (size_t i = 0; i < ranges.size(); i++) {
      VkCommandBuffer c = made[i];
      VkCommandBufferBeginInfo begin{VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO};
      check(vkBeginCommandBuffer(c, &begin), "vkBeginCommandBuffer");
      vkCmdBindPipeline(c, VK_PIPELINE_BIND_POINT_COMPUTE, p.pipeline);
      vkCmdBindDescriptorSets(c, VK_PIPELINE_BIND_POINT_COMPUTE, p.layout, 0, 1, &p.set, 0, nullptr);
      vkCmdPushConstants(c, p.layout, VK_SHADER_STAGE_COMPUTE_BIT, 0, sizeof(Range), &ranges[i]);
      vkCmdDispatch(c, (ranges[i].last - ranges[i].first + LOCAL_SIZE - 1) / LOCAL_SIZE, 1, 1);
      // Make the results visible to the CPU once the fence signals.
      VkMemoryBarrier barrier{VK_STRUCTURE_TYPE_MEMORY_BARRIER, nullptr, VK_ACCESS_SHADER_WRITE_BIT,
                              VK_ACCESS_HOST_READ_BIT};
      vkCmdPipelineBarrier(c, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_HOST_BIT, 0, 1, &barrier,
                           0, nullptr, 0, nullptr);
      check(vkEndCommandBuffer(c), "vkEndCommandBuffer");
    }
  }

  void submit(Pipeline &p) {
    if (p.commands.empty()) return;
    // One submission per command buffer: the driver's time limit applies to each.
    for (size_t i = 0; i < p.commands.size(); i++) {
      VkSubmitInfo info{VK_STRUCTURE_TYPE_SUBMIT_INFO};
      info.commandBufferCount = 1;
      info.pCommandBuffers = &p.commands[i];
      check(vkQueueSubmit(queue, 1, &info, i + 1 == p.commands.size() ? p.fence : VK_NULL_HANDLE), "vkQueueSubmit");
    }
  }

  void wait(Pipeline &p) {
    if (p.commands.empty()) return;
    check(vkWaitForFences(device, 1, &p.fence, VK_TRUE, UINT64_MAX), "vkWaitForFences");
    check(vkResetFences(device, 1, &p.fence), "vkResetFences");
  }

  void free_pipeline(Pipeline &p) {
    if (!p.commands.empty()) vkFreeCommandBuffers(device, commands, (uint32_t)p.commands.size(), p.commands.data());
    if (p.fence) vkDestroyFence(device, p.fence, nullptr);
    if (p.pool) vkDestroyDescriptorPool(device, p.pool, nullptr);
    if (p.pipeline) vkDestroyPipeline(device, p.pipeline, nullptr);
    if (p.layout) vkDestroyPipelineLayout(device, p.layout, nullptr);
    if (p.set_layout) vkDestroyDescriptorSetLayout(device, p.set_layout, nullptr);
    p = Pipeline();
  }

private:
  void create() {
    uint32_t n = 0;
    check(vkEnumerateInstanceExtensionProperties(nullptr, &n, nullptr), "listing instance extensions");
    std::vector<VkExtensionProperties> available(n);
    check(vkEnumerateInstanceExtensionProperties(nullptr, &n, available.data()), "listing instance extensions");

    VkApplicationInfo app{VK_STRUCTURE_TYPE_APPLICATION_INFO};
    app.pApplicationName = "fmmgen example";
    app.apiVersion = VK_API_VERSION_1_1;
    VkInstanceCreateInfo info{VK_STRUCTURE_TYPE_INSTANCE_CREATE_INFO};
    info.pApplicationInfo = &app;
    std::vector<const char *> enabled;
    // MoltenVK (macOS) is a "portability" driver, which the loader hides unless asked for.
    if (has_extension(available, "VK_KHR_portability_enumeration")) {
      enabled.push_back("VK_KHR_portability_enumeration");
      info.flags |= VK_INSTANCE_CREATE_ENUMERATE_PORTABILITY_BIT_KHR;
    }
    info.enabledExtensionCount = (uint32_t)enabled.size();
    info.ppEnabledExtensionNames = enabled.data();
    check(vkCreateInstance(&info, nullptr, &instance), "vkCreateInstance (is a Vulkan driver installed?)");

    check(vkEnumeratePhysicalDevices(instance, &n, nullptr), "vkEnumeratePhysicalDevices");
    std::vector<VkPhysicalDevice> devices(n);
    check(vkEnumeratePhysicalDevices(instance, &n, devices.data()), "vkEnumeratePhysicalDevices");
    // FMMGEN_VK_DEVICE picks a device by index; otherwise the first of the best type.
    const char *wanted = std::getenv("FMMGEN_VK_DEVICE");
    uint32_t family = 0;
    int best = -1;
    for (uint32_t i = 0; i < n; i++) {
      if (wanted && (uint32_t)std::atoi(wanted) != i) continue;
      uint32_t nf = 0;
      vkGetPhysicalDeviceQueueFamilyProperties(devices[i], &nf, nullptr);
      std::vector<VkQueueFamilyProperties> families(nf);
      vkGetPhysicalDeviceQueueFamilyProperties(devices[i], &nf, families.data());
      VkPhysicalDeviceProperties props;
      vkGetPhysicalDeviceProperties(devices[i], &props);
      const int score = props.deviceType == VK_PHYSICAL_DEVICE_TYPE_DISCRETE_GPU     ? 3
                        : props.deviceType == VK_PHYSICAL_DEVICE_TYPE_INTEGRATED_GPU ? 2
                                                                                     : 1;
      for (uint32_t f = 0; f < nf; f++) {
        if ((families[f].queueFlags & VK_QUEUE_COMPUTE_BIT) && score > best) {
          best = score;
          physical = devices[i];
          properties = props;
          family = f;
        }
      }
    }
    if (best < 0) throw std::runtime_error("Vulkan: no device with a compute queue was found");

    check(vkEnumerateDeviceExtensionProperties(physical, nullptr, &n, nullptr), "listing device extensions");
    std::vector<VkExtensionProperties> device_ext(n);
    check(vkEnumerateDeviceExtensionProperties(physical, nullptr, &n, device_ext.data()), "listing device extensions");
    enabled.clear();
    if (has_extension(device_ext, "VK_KHR_portability_subset")) enabled.push_back("VK_KHR_portability_subset");
    const float priority = 1.0f;
    VkDeviceQueueCreateInfo qi{VK_STRUCTURE_TYPE_DEVICE_QUEUE_CREATE_INFO};
    qi.queueFamilyIndex = family;
    qi.queueCount = 1;
    qi.pQueuePriorities = &priority;
    VkDeviceCreateInfo di{VK_STRUCTURE_TYPE_DEVICE_CREATE_INFO};
    di.queueCreateInfoCount = 1;
    di.pQueueCreateInfos = &qi;
    di.enabledExtensionCount = (uint32_t)enabled.size();
    di.ppEnabledExtensionNames = enabled.data();
    check(vkCreateDevice(physical, &di, nullptr, &device), "vkCreateDevice");
    vkGetDeviceQueue(device, family, 0, &queue);
    VkCommandPoolCreateInfo ci{VK_STRUCTURE_TYPE_COMMAND_POOL_CREATE_INFO};
    ci.queueFamilyIndex = family;
    check(vkCreateCommandPool(device, &ci, nullptr, &commands), "vkCreateCommandPool");
  }

  void destroy() {
    if (device) {
      vkDeviceWaitIdle(device);
      if (commands) vkDestroyCommandPool(device, commands, nullptr);
      vkDestroyDevice(device, nullptr);
    }
    if (instance) vkDestroyInstance(instance, nullptr);
  }

  // Everything is mapped, so there are no staging copies. That is ideal where
  // the CPU and GPU share memory, as on a Mac. On a discrete GPU it relies on
  // device-local memory being mappable, and is slow over PCIe if it is not.
  uint32_t memory_type(uint32_t allowed, bool read_back) const {
    VkPhysicalDeviceMemoryProperties mem;
    vkGetPhysicalDeviceMemoryProperties(physical, &mem);
    const VkMemoryPropertyFlags need = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT;
    const VkMemoryPropertyFlags like = read_back ? VK_MEMORY_PROPERTY_HOST_CACHED_BIT
                                                 : VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT;
    for (VkMemoryPropertyFlags want : {need | like, need})
      for (uint32_t i = 0; i < mem.memoryTypeCount; i++)
        if ((allowed & (1u << i)) && (mem.memoryTypes[i].propertyFlags & want) == want) return i;
    throw std::runtime_error("Vulkan: no host-visible memory");
  }
};

//! Shared by every solver: creating a device costs far more than a solve.
std::shared_ptr<Context> shared_context() {
  static std::weak_ptr<Context> cached;
  std::shared_ptr<Context> c = cached.lock();
  if (!c) cached = c = std::make_shared<Context>();
  return c;
}

//! Cut [0, n) into ranges of roughly `budget`, given the work of each item.
template <typename Work>
std::vector<Range> split(size_t n, double budget, uint32_t max_groups, Work work) {
  std::vector<Range> out;
  const size_t most = (size_t)max_groups * LOCAL_SIZE;
  size_t first = 0;
  double sum = 0;
  for (size_t i = 0; i < n; i++) {
    sum += work(i);
    if (sum >= budget || i + 1 - first == most || i + 1 == n) {
      if (sum > 0) out.push_back({(uint32_t)first, (uint32_t)(i + 1), 0});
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
  const FmmgenVulkanM2L *op = nullptr;
  double H;                      // half-width of the root cell
  std::vector<double> h;         // of each cell, relative to H
  std::vector<double> H_pow;     // H^k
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

  Buffer buffer(size_t bytes, bool read_back = false) {
    owned.push_back(vk->make_buffer(bytes, read_back));
    return owned.back();
  }

  void create(bool accurate) {
    const size_t nc = tree.cells.size(), np = tree.particles.size();
    narrow(np * FMMGEN_OUTPUTSIZE);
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

    Buffer cell = buffer(16 * nc), body = buffer(16 * np), range = buffer(8 * nc), leaf = buffer(4 * np);
    Buffer low = accurate ? buffer(16 * np) : Buffer();
    M = buffer(4 * nc * op->msize);
    L = buffer(4 * nc * op->lsize, true);
    S = buffer(4 * np * FMMGEN_SOURCESIZE);
    F = buffer(4 * np * FMMGEN_OUTPUTSIZE, true);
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
      range.as<uint32_t>()[2*c + 1] = is_leaf ? narrow(k.nleaf) : 0;
      if (!is_leaf) continue;
      for (size_t m = k.body_offset; m < k.body_offset + k.nleaf; m++) {
        float *b = body.as<float>() + 4 * m;
        b[2] = b[3] = 0.0f;
        for (int d = 0; d < D; d++) {
          const double offset = (tree.body[d][m] - tree.cells[0].centre[d]) / H - (double)q[d];
          b[d] = (float)offset;
          if (accurate) low.as<float>()[4*m + d] = (float)(offset - (double)b[d]);
        }
        if (accurate) for (int d = D; d < 4; d++) low.as<float>()[4*m + d] = 0.0f;
        leaf.as<uint32_t>()[m] = (uint32_t)c;
      }
    }
    for (const Interaction &i : tree.P2P_list) targets[i.target] += (double)tree.cells[i.source].nleaf;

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

    // M2L runs over the cells with the most sources first, so that neighbouring
    // invocations, and submissions, are made up of cells with similar costs.
    auto count = [&](uint32_t c) { return tree.M2L_group[c + 1] - tree.M2L_group[c]; };
    std::vector<uint32_t> order;
    for (size_t c = 0; c < nc; c++) if (count((uint32_t)c)) order.push_back((uint32_t)c);
    std::stable_sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return count(a) > count(b); });
    Buffer m2l_target = buffer(4 * order.size());
    std::copy(order.begin(), order.end(), m2l_target.as<uint32_t>());

    vk->make_pipeline(m2l, op->spirv, op->spirv_bytes, {cell, M, L, m2l_group, m2l_source, m2l_target});
    std::vector<Buffer> p2p_buffers{cell, body, S, F, p2p_group, p2p_source, range, leaf};
    if (accurate) p2p_buffers.push_back(low);
    vk->make_pipeline(p2p, near->spirv, near->spirv_bytes, p2p_buffers);

    // Cells and particles without any work are never dispatched, so their output must start out as zero.
    std::memset(L.data, 0, 4 * nc * op->lsize);
    std::memset(F.data, 0, 4 * np * FMMGEN_OUTPUTSIZE);
    const uint32_t most = vk->properties.limits.maxComputeWorkGroupCount[0];
    const double product = (double)(op->msize * op->lsize);
    vk->record(m2l, split(order.size(), M2L_PER_SUBMIT, most, [&](size_t i) { return product * (double)count(order[i]); }));
    const uint32_t *leaf_of = leaf.as<uint32_t>();
    vk->record(p2p, split(np, P2P_PER_SUBMIT, most, [&](size_t m) { return targets[leaf_of[m]]; }));
  }

  void solve(double *out) {
    Tree<D> &t = tree;
    const size_t nc = t.cells.size(), np = t.particles.size();
    const size_t ms = op->msize, ls = op->lsize;
    const int s = FMMGEN_SOURCEORDER;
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

    const double *bx = t.body[0].data(), *by = t.body[1].data();
    const double *bz = coordinate_z(t);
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
    vk->submit(m2l);
    vk->wait(p2p);
    vk->wait(m2l);

    // Without a field the output is the potential alone, and without a potential it is the field alone.
    const double potential = Smax / H_pow[s + 1], field = Smax / H_pow[s + 2];
    #pragma omp parallel
    {
      #pragma omp for
      for (size_t c = 0; c < nc; c++) {
        double scale[64];
        scale[0] = Smax / (H_pow[s + 1] * h[c]);
        for (int k = 1; k <= (int)t.order; k++) scale[k] = scale[k - 1] / (H * h[c]);
        for (size_t k = 0; k < ls; k++) t.cells[c].L[k] = L.as<float>()[c*ls + k] * scale[op->ldegree[k]];
      }
      evaluate_L2L<D>(t.cells, t.levels, t.order);
      #pragma omp for
      for (size_t m = 0; m < np; m++)
        for (int k = 0; k < FMMGEN_OUTPUTSIZE; k++)
          t.Fm[FMMGEN_OUTPUTSIZE*m + k] = F.as<float>()[FMMGEN_OUTPUTSIZE*m + k]
                                          * (FMMGEN_OUTPUTSIZE != 3 && k == 0 ? potential : field);
      evaluate_L2P<D>(t.cells, bx, by, bz, t.Fm.data(), t.ncrit, t.order);
    }
    t.scatter_output(t.Fm.data(), out);
  }

  static const double *coordinate_z(const Tree<3> &t) { return t.body[2].data(); }
  static const double *coordinate_z(const Tree<2> &t) { return t.body_z_zero.data(); }
};

template <int D> VulkanFMM<D>::VulkanFMM(Tree<D> &tree, bool accurate) : impl(new Impl(tree, accurate)) {}
template <int D> VulkanFMM<D>::~VulkanFMM() = default;
template <int D> void VulkanFMM<D>::compute_field_fmm(double *F) { impl->solve(F); }
template <int D> std::string VulkanFMM<D>::device_name() const { return impl->vk->properties.deviceName; }

template class VulkanFMM<2>;
template class VulkanFMM<3>;
