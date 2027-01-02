#pragma once
// What the Vulkan solvers share: a device, buffers, pipelines and submission.
#include <map>
#include <vulkan/vulkan.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace vulkan {

inline void check(VkResult r, const char *what) {
  if (r != VK_SUCCESS)
    throw std::runtime_error(std::string("Vulkan: ") + what + " failed (VkResult " + std::to_string(r) + ")");
}

constexpr uint32_t LOCAL_SIZE = 64;   // local_size_x of the generated shaders

// Push constants. zero is there for the P2P shaders: see `opaque` in them.
struct Range { uint32_t first, last, zero; };

enum class Memory {
  Upload,    // written by the CPU, read by the GPU
  ReadBack,  // the other way round
  Device     // only for the GPU: not mapped
};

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

inline bool has_extension(const std::vector<VkExtensionProperties> &list, const char *name) {
  for (const auto &e : list) if (std::strcmp(e.extensionName, name) == 0) return true;
  return false;
}

//! What brings a kernel with extreme values, such as one in SI units, within the range of a float. H: of the
//! tree's root; size: of the kernel at a distance.
inline double kernel_factor(double H, double (*size)(double)) {
  // At a typical distance between neighbours, at a short one, and at one where any decay is over.
  const double typical = H * size(std::ldexp(H, -5)), close = H * size(std::ldexp(H, -10));
  for (double v : {typical, H * size(std::ldexp(H, -20))}) if (v > 1e-12 && v < 1e12) return 1.0;
  const double v = typical > 1e-36 * close ? typical : close;   // a kernel that decays quickly has only close pairs
  return v > 0.0 && std::isfinite(v) && std::isfinite(1.0 / v) ? 1.0 / v : 1.0;
}

//! Instance, device and queue. Everything a solver allocates comes from here.
class Context {
public:
  VkInstance instance = VK_NULL_HANDLE;
  VkPhysicalDevice physical = VK_NULL_HANDLE;
  VkPhysicalDeviceProperties properties{};
  VkDevice device = VK_NULL_HANDLE;
  VkQueue queue = VK_NULL_HANDLE;
  VkCommandPool commands = VK_NULL_HANDLE;
  uint32_t timestamp_bits = 0;   // of the queue; 0 if it has no timestamps
  bool doubles = false;          // whether shaders can use them
  double list_length[3] = {200.0, 64.0, 200.0};   // room per cell for the lists of search.comp, from the last tree

  Context() {
    try { create(); } catch (...) { destroy(); throw; }
  }
  ~Context() { destroy(); }
  Context(const Context &) = delete;
  Context &operator=(const Context &) = delete;

  Buffer make_buffer(size_t bytes, Memory use) {
    bytes = std::max<size_t>(bytes, 16);   // zero-sized buffers are invalid
    if (bytes > properties.limits.maxStorageBufferRange)
      throw std::runtime_error("Vulkan: a " + std::to_string(bytes) + " byte buffer exceeds this device's limit");
    Buffer b;
    try {
      VkBufferCreateInfo info{VK_STRUCTURE_TYPE_BUFFER_CREATE_INFO};
      info.size = bytes;
      info.usage = VK_BUFFER_USAGE_STORAGE_BUFFER_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT;
      check(vkCreateBuffer(device, &info, nullptr, &b.buffer), "vkCreateBuffer");
      VkMemoryRequirements need;
      vkGetBufferMemoryRequirements(device, b.buffer, &need);
      VkMemoryAllocateInfo alloc{VK_STRUCTURE_TYPE_MEMORY_ALLOCATE_INFO};
      alloc.allocationSize = need.size;
      alloc.memoryTypeIndex = memory_type(need.memoryTypeBits, use);
      check(vkAllocateMemory(device, &alloc, nullptr, &b.memory), "vkAllocateMemory");
      check(vkBindBufferMemory(device, b.buffer, b.memory, 0), "vkBindBufferMemory");
      if (use != Memory::Device) check(vkMapMemory(device, b.memory, 0, VK_WHOLE_SIZE, 0, &b.data), "vkMapMemory");
    } catch (...) { free_buffer(b); throw; }
    return b;
  }

  void free_buffer(Buffer &b) {
    if (b.buffer) vkDestroyBuffer(device, b.buffer, nullptr);
    if (b.memory) vkFreeMemory(device, b.memory, nullptr);   // also unmaps
    b = Buffer();
  }

  //! A pipeline over n storage buffers, with 32-bit specialization constants 0, 1, ...
  //! Fill `p` as it goes, so that a failure half way leaves something free_pipeline can release.
  void compile(Pipeline &p, const uint32_t *spirv, size_t bytes, uint32_t n, uint32_t push_bytes,
               const std::vector<uint32_t> &constants = {}) {
    const std::vector<uint64_t> key = [&] {
      std::vector<uint64_t> k{(uint64_t)(uintptr_t)spirv, n, push_bytes};
      k.insert(k.end(), constants.begin(), constants.end());
      return k;
    }();
    Pipeline &shared = compiled[key];
    if (!shared.pipeline) compile_new(shared, spirv, bytes, n, push_bytes, constants);
    p.set_layout = shared.set_layout;
    p.layout = shared.layout;
    p.pipeline = shared.pipeline;
  }

private:
  std::map<std::vector<uint64_t>, Pipeline> compiled;   // what trees have in common, for as long as there is one

  void compile_new(Pipeline &p, const uint32_t *spirv, size_t bytes, uint32_t n, uint32_t push_bytes,
               const std::vector<uint32_t> &constants) {
    if (n > properties.limits.maxPerStageDescriptorStorageBuffers)
      throw std::runtime_error("Vulkan: this device allows too few storage buffers per shader");
    std::vector<VkDescriptorSetLayoutBinding> bindings(n);
    for (uint32_t i = 0; i < n; i++)
      bindings[i] = {i, VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, 1, VK_SHADER_STAGE_COMPUTE_BIT, nullptr};
    VkDescriptorSetLayoutCreateInfo sl{VK_STRUCTURE_TYPE_DESCRIPTOR_SET_LAYOUT_CREATE_INFO};
    sl.bindingCount = n;
    sl.pBindings = bindings.data();
    check(vkCreateDescriptorSetLayout(device, &sl, nullptr, &p.set_layout), "vkCreateDescriptorSetLayout");

    VkPushConstantRange push{VK_SHADER_STAGE_COMPUTE_BIT, 0, push_bytes};
    VkPipelineLayoutCreateInfo pl{VK_STRUCTURE_TYPE_PIPELINE_LAYOUT_CREATE_INFO};
    pl.setLayoutCount = 1;
    pl.pSetLayouts = &p.set_layout;
    pl.pushConstantRangeCount = 1;
    pl.pPushConstantRanges = &push;
    check(vkCreatePipelineLayout(device, &pl, nullptr, &p.layout), "vkCreatePipelineLayout");

    std::vector<VkSpecializationMapEntry> entries;
    for (uint32_t i = 0; i < constants.size(); i++) entries.push_back({i, 4 * i, 4});
    const VkSpecializationInfo special{(uint32_t)entries.size(), entries.data(), 4 * constants.size(),
                                       constants.data()};
    VkShaderModuleCreateInfo sm{VK_STRUCTURE_TYPE_SHADER_MODULE_CREATE_INFO};
    sm.codeSize = bytes;
    sm.pCode = spirv;
    VkShaderModule module;
    check(vkCreateShaderModule(device, &sm, nullptr, &module), "vkCreateShaderModule");
    VkComputePipelineCreateInfo cp{VK_STRUCTURE_TYPE_COMPUTE_PIPELINE_CREATE_INFO};
    cp.stage = {VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO, nullptr, 0, VK_SHADER_STAGE_COMPUTE_BIT,
                module, "main", &special};
    cp.layout = p.layout;
    const VkResult made = vkCreateComputePipelines(device, VK_NULL_HANDLE, 1, &cp, nullptr, &p.pipeline);
    vkDestroyShaderModule(device, module, nullptr);
    check(made, "vkCreateComputePipelines");
  }

public:
  VkDescriptorPool make_pool(uint32_t sets, uint32_t buffers) {
    VkDescriptorPoolSize size{VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, buffers};
    VkDescriptorPoolCreateInfo dp{VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO};
    dp.maxSets = sets;
    dp.poolSizeCount = 1;
    dp.pPoolSizes = &size;
    VkDescriptorPool pool;
    check(vkCreateDescriptorPool(device, &dp, nullptr, &pool), "vkCreateDescriptorPool");
    return pool;
  }

  VkDescriptorSet make_set(VkDescriptorPool pool, const Pipeline &p, const std::vector<Buffer> &buffers) {
    VkDescriptorSetAllocateInfo da{VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO};
    da.descriptorPool = pool;
    da.descriptorSetCount = 1;
    da.pSetLayouts = &p.set_layout;
    VkDescriptorSet set;
    check(vkAllocateDescriptorSets(device, &da, &set), "vkAllocateDescriptorSets");
    const uint32_t n = (uint32_t)buffers.size();
    std::vector<VkDescriptorBufferInfo> infos(n);
    std::vector<VkWriteDescriptorSet> writes(n);
    for (uint32_t i = 0; i < n; i++) {
      infos[i] = {buffers[i].buffer, 0, VK_WHOLE_SIZE};
      writes[i] = {VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET, nullptr, set, i, 0, 1,
                   VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, nullptr, &infos[i], nullptr};
    }
    vkUpdateDescriptorSets(device, n, writes.data(), 0, nullptr);
    return set;
  }

  VkFence make_fence() {
    VkFenceCreateInfo fi{VK_STRUCTURE_TYPE_FENCE_CREATE_INFO};
    VkFence fence;
    check(vkCreateFence(device, &fi, nullptr, &fence), "vkCreateFence");
    return fence;
  }

  //! A pipeline that only ever runs on these buffers, ready for record() and submit().
  void make_pipeline(Pipeline &p, const uint32_t *spirv, size_t bytes, const std::vector<Buffer> &buffers,
                     const std::vector<uint32_t> &constants = {}) {
    const uint32_t n = (uint32_t)buffers.size();
    compile(p, spirv, bytes, n, sizeof(Range), constants);
    p.pool = make_pool(1, n);
    p.set = make_set(p.pool, p, buffers);
    p.fence = make_fence();
  }

  //! Record one command buffer per range. They are resubmitted on every solve. With `chained`, each waits for the last.
  //! per_group: how much of a range one workgroup does.
  template <typename Timers>
  void record(Pipeline &p, const std::vector<Range> &ranges, Timers &timers, const char *stage,
              bool chained = false, uint32_t per_group = LOCAL_SIZE) {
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
      const uint32_t timer = timers.begin(c, stage);
      vkCmdBindPipeline(c, VK_PIPELINE_BIND_POINT_COMPUTE, p.pipeline);
      vkCmdBindDescriptorSets(c, VK_PIPELINE_BIND_POINT_COMPUTE, p.layout, 0, 1, &p.set, 0, nullptr);
      vkCmdPushConstants(c, p.layout, VK_SHADER_STAGE_COMPUTE_BIT, 0, sizeof(Range), &ranges[i]);
      vkCmdDispatch(c, (ranges[i].last - ranges[i].first + per_group - 1) / per_group, 1, 1);
      // Make the results visible to the CPU once the fence signals.
      VkMemoryBarrier barrier{VK_STRUCTURE_TYPE_MEMORY_BARRIER, nullptr, VK_ACCESS_SHADER_WRITE_BIT,
                              VK_ACCESS_HOST_READ_BIT};
      VkPipelineStageFlags then = VK_PIPELINE_STAGE_HOST_BIT;
      if (chained) {
        barrier.dstAccessMask |= VK_ACCESS_SHADER_READ_BIT | VK_ACCESS_SHADER_WRITE_BIT;
        then |= VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT;
      }
      vkCmdPipelineBarrier(c, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, then, 0, 1, &barrier,
                           0, nullptr, 0, nullptr);
      timers.end(c, timer);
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
          timestamp_bits = families[f].timestampValidBits;
        }
      }
    }
    if (best < 0) throw std::runtime_error("Vulkan: no device with a compute queue was found");

    check(vkEnumerateDeviceExtensionProperties(physical, nullptr, &n, nullptr), "listing device extensions");
    std::vector<VkExtensionProperties> device_ext(n);
    check(vkEnumerateDeviceExtensionProperties(physical, nullptr, &n, device_ext.data()), "listing device extensions");
    enabled.clear();
    if (has_extension(device_ext, "VK_KHR_portability_subset")) enabled.push_back("VK_KHR_portability_subset");
    // Lets a shader ask for exact arithmetic with floats, as emulating doubles needs.
    if (has_extension(device_ext, "VK_KHR_shader_float_controls")) enabled.push_back("VK_KHR_shader_float_controls");
    VkPhysicalDeviceFeatures supported{}, features{};
    vkGetPhysicalDeviceFeatures(physical, &supported);
    features.shaderFloat64 = supported.shaderFloat64;
    doubles = supported.shaderFloat64;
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
    di.pEnabledFeatures = &features;
    check(vkCreateDevice(physical, &di, nullptr, &device), "vkCreateDevice");
    vkGetDeviceQueue(device, family, 0, &queue);
    VkCommandPoolCreateInfo ci{VK_STRUCTURE_TYPE_COMMAND_POOL_CREATE_INFO};
    ci.queueFamilyIndex = family;
    check(vkCreateCommandPool(device, &ci, nullptr, &commands), "vkCreateCommandPool");
  }

  void destroy() {
    if (device) {
      vkDeviceWaitIdle(device);
      for (auto &c : compiled) {
        const Pipeline &p = c.second;
        if (p.pipeline) vkDestroyPipeline(device, p.pipeline, nullptr);
        if (p.layout) vkDestroyPipelineLayout(device, p.layout, nullptr);
        if (p.set_layout) vkDestroyDescriptorSetLayout(device, p.set_layout, nullptr);
      }
      if (commands) vkDestroyCommandPool(device, commands, nullptr);
      vkDestroyDevice(device, nullptr);
    }
    if (instance) vkDestroyInstance(instance, nullptr);
  }

  // What the CPU touches is mapped, so there are no staging copies. That is
  // ideal where the CPU and GPU share memory, as on a Mac. On a discrete GPU it
  // relies on device-local memory being mappable, and is slow over PCIe if it is not.
  uint32_t memory_type(uint32_t allowed, Memory use) const {
    VkPhysicalDeviceMemoryProperties mem;
    vkGetPhysicalDeviceMemoryProperties(physical, &mem);
    const VkMemoryPropertyFlags need = use == Memory::Device ? 0 : VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT |
                                                                       VK_MEMORY_PROPERTY_HOST_COHERENT_BIT;
    const VkMemoryPropertyFlags like = use == Memory::ReadBack ? VK_MEMORY_PROPERTY_HOST_CACHED_BIT
                                                               : VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT;
    for (VkMemoryPropertyFlags want : {need | like, need})
      for (uint32_t i = 0; i < mem.memoryTypeCount; i++)
        if ((allowed & (1u << i)) && (mem.memoryTypes[i].propertyFlags & want) == want) return i;
    throw std::runtime_error("Vulkan: no suitable memory");
  }
};

/*! Time spent in each stage of a solve, printed to stderr if FMMGEN_VK_PROFILE is set; otherwise this does nothing.

    There is one timer per command buffer. The GPU may overlap those that do not wait for each other, so
    the stages can add up to more than the whole. */
class Timers {
public:
  explicit Timers(Context &context) : vk(context), on(std::getenv("FMMGEN_VK_PROFILE") != nullptr) {
    if (!on || !vk.timestamp_bits) return;
    VkQueryPoolCreateInfo info{VK_STRUCTURE_TYPE_QUERY_POOL_CREATE_INFO};
    info.queryType = VK_QUERY_TYPE_TIMESTAMP;
    info.queryCount = 2 * MOST;
    check(vkCreateQueryPool(vk.device, &info, nullptr, &pool), "vkCreateQueryPool");
  }
  ~Timers() { if (pool) vkDestroyQueryPool(vk.device, pool, nullptr); }
  Timers(const Timers &) = delete;
  Timers &operator=(const Timers &) = delete;

  uint32_t begin(VkCommandBuffer c, const char *stage) {
    if (!pool) return MOST;
    if (stages.size() == MOST) { untimed++; return MOST; }
    const uint32_t i = (uint32_t)stages.size();
    stages.push_back(stage);
    vkCmdResetQueryPool(c, pool, 2 * i, 2);
    vkCmdWriteTimestamp(c, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, pool, 2 * i);
    return i;
  }
  void end(VkCommandBuffer c, uint32_t i) {
    if (i < MOST) vkCmdWriteTimestamp(c, VK_PIPELINE_STAGE_BOTTOM_OF_PIPE_BIT, pool, 2 * i + 1);
  }

  //! A stage on the CPU, which lasted since the last call of start() or cpu().
  void start() { if (on) last = Clock::now(); }
  void cpu(const char *stage) {
    if (!on) return;
    const Clock::time_point now = Clock::now();
    print(stage, "CPU", std::chrono::duration<double, std::milli>(now - last).count(), 1);
    last = now;
  }

  //! Once everything that was recorded has finished.
  void report() {
    if (!on) return;
    if (!pool) std::fprintf(stderr, "fmmgen: this GPU queue has no timestamps\n");
    if (stages.empty()) return;
    std::vector<uint64_t> t(2 * stages.size());
    check(vkGetQueryPoolResults(vk.device, pool, 0, (uint32_t)t.size(), 8 * t.size(), t.data(), 8,
                                VK_QUERY_RESULT_64_BIT | VK_QUERY_RESULT_WAIT_BIT), "vkGetQueryPoolResults");
    const uint64_t mask = vk.timestamp_bits < 64 ? (uint64_t(1) << vk.timestamp_bits) - 1 : ~uint64_t(0);
    std::vector<const char *> seen;
    for (const char *stage : stages) {
      if (std::find(seen.begin(), seen.end(), stage) != seen.end()) continue;
      seen.push_back(stage);
      double ticks = 0.0;
      size_t parts = 0;
      for (size_t i = 0; i < stages.size(); i++) if (stages[i] == stage) {
        ticks += (double)((t[2 * i + 1] - t[2 * i]) & mask);   // the counter may wrap around
        parts++;
      }
      print(stage, "GPU", 1e-6 * ticks * vk.properties.limits.timestampPeriod, parts);
    }
    if (untimed) std::fprintf(stderr, "fmmgen: %zu command buffers were not timed\n", untimed);
  }

private:
  typedef std::chrono::steady_clock Clock;
  static constexpr uint32_t MOST = 1024;
  Context &vk;
  bool on;
  VkQueryPool pool = VK_NULL_HANDLE;
  std::vector<const char *> stages;
  size_t untimed = 0;
  Clock::time_point last;

  static void print(const char *stage, const char *where, double ms, size_t parts) {
    std::fprintf(stderr, "fmmgen: %-24s %s %9.3f ms  (%zu)\n", stage, where, ms, parts);
  }
};

//! Shared by every solver: creating a device costs far more than a solve.
inline std::shared_ptr<Context> shared_context() {
  static std::weak_ptr<Context> cached;
  std::shared_ptr<Context> c = cached.lock();
  if (!c) cached = c = std::make_shared<Context>();
  return c;
}

}  // namespace vulkan
