// Time direct sums on a GPU with the shaders made from direct_sums.comp, and measure their errors.
//
//     direct_sums <particles> <seconds for each> <name>:<precision>:<file.spv> ...
//
// Writes one line of JSON about the GPU, and one for each shader. See run.py.
#include "vulkan/vulkan_context.hpp"

#include <fstream>
#include <iterator>
#include <random>

namespace {

typedef std::chrono::steady_clock Clock;

//! The numbers in the units of a shader. `rest`: what the first float leaves of a double, for pairs of floats.
vulkan::Buffer upload(vulkan::Context &vk, const std::vector<double> &v, int precision, bool rest) {
  const size_t n = v.size();
  vulkan::Buffer b = vk.make_buffer(n * (precision == 64 ? 8 : 4), vulkan::Memory::Upload);
  for (size_t i = 0; i < n; i++) {
    if (precision == 64) { b.as<double>()[i] = v[i]; continue; }
    double first = (double)(float)v[i];
    if (precision == 6432 && i % 4 != 3) first = std::round(v[i] * 4194304.0) / 4194304.0;   // positions
    b.as<float>()[i] = (float)(rest ? v[i] - first : first);
  }
  return b;
}

double difference(const std::vector<double> &a, const std::vector<long double> &b, int from, int to) {
  long double error = 0, size = 0;
  for (size_t i = 0; i < b.size(); i += 4)
    for (int k = from; k < to; k++) {
      error += (a[i + k] - b[i + k]) * (a[i + k] - b[i + k]);
      size += b[i + k] * b[i + k];
    }
  return (double)std::sqrt(error / size);
}

void describe(vulkan::Context &vk) {
  VkPhysicalDeviceMemoryProperties memory;
  vkGetPhysicalDeviceMemoryProperties(vk.physical, &memory);
  // What the CPU writes should be in the GPU's own memory. On a separate GPU that needs a resizable BAR.
  VkDeviceSize shared = 0, own = 0;
  for (uint32_t i = 0; i < memory.memoryTypeCount; i++) {
    const VkMemoryPropertyFlags f = memory.memoryTypes[i].propertyFlags;
    const VkDeviceSize size = memory.memoryHeaps[memory.memoryTypes[i].heapIndex].size;
    if (f & VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT) {
      own = std::max(own, size);
      if (f & VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT) shared = std::max(shared, size);
    }
  }
  const uint32_t d = vk.properties.driverVersion, v = vk.properties.apiVersion;
  std::printf("{\"gpu\": \"%s\", \"driver\": \"%u.%u.%u\", \"vulkan\": \"%u.%u.%u\", \"doubles\": %s, "
              "\"memory_gb\": %.1f, \"memory_the_cpu_can_write_gb\": %.1f}\n",
              vk.properties.deviceName,
              vk.properties.vendorID == 0x10de ? d >> 22 : VK_VERSION_MAJOR(d),
              vk.properties.vendorID == 0x10de ? (d >> 14) & 0xff : VK_VERSION_MINOR(d),
              vk.properties.vendorID == 0x10de ? (d >> 6) & 0xff : VK_VERSION_PATCH(d),
              VK_VERSION_MAJOR(v), VK_VERSION_MINOR(v), VK_VERSION_PATCH(v), vk.doubles ? "true" : "false",
              own / 1073741824.0, shared / 1073741824.0);
  std::fflush(stdout);
}

void run(vulkan::Context &vk, const std::string &name, int precision, const std::string &file,
         const std::vector<double> &x, const std::vector<long double> &exact, double seconds) {
  std::ifstream in(file, std::ios::binary);
  const std::vector<char> bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  std::vector<uint32_t> spirv(bytes.size() / 4);
  if (spirv.empty()) throw std::runtime_error("cannot read " + file);
  std::memcpy(spirv.data(), bytes.data(), bytes.size());

  const uint32_t n = (uint32_t)(x.size() / 4);
  const size_t row = precision == 32 ? 16 : 32;
  const bool pairs = precision == 6432;
  std::vector<vulkan::Buffer> buffers{upload(vk, x, precision, false), upload(vk, x, precision, pairs),
                                      upload(vk, x, precision, false), upload(vk, x, precision, pairs),
                                      vk.make_buffer(row * n, vulkan::Memory::ReadBack)};
  vulkan::Timers timers(vk);
  // Drivers stop a submission that takes too long, and a small one first shows how long that is.
  double limit = 0;
  const auto time = [&](uint32_t targets, uint32_t at_once) {
    vulkan::Pipeline p;
    vk.make_pipeline(p, spirv.data(), 4 * spirv.size(), buffers);
    std::vector<vulkan::Range> ranges;
    for (uint32_t first = 0; first < targets; first += at_once) ranges.push_back({first, std::min(first + at_once, targets), 0});
    vk.record(p, ranges, timers, "direct sums");
    double best = INFINITY, total = 0;
    int runs = 0;
    while (runs < 2 || (total < limit && runs < 1000)) {
      const Clock::time_point start = Clock::now();
      vk.submit(p);
      vk.wait(p);
      const double t = std::chrono::duration<double>(Clock::now() - start).count();
      if (runs++) best = std::min(best, t);   // the first is a warm-up
      total += t;
    }
    vk.free_pipeline(p);
    return best;
  };
  uint32_t targets = 256;
  double t = time(targets, targets);
  while (targets < n && t < 0.02) t = time(targets = std::min(n, 8 * targets), targets);
  // Not all targets, if that takes long; never fewer than those whose errors are measured.
  const double each = t / targets;
  const auto within = [&](double most) { return (uint32_t)std::min<double>(n, std::max(256.0, std::floor(most / each / 64) * 64)); };
  targets = within(0.5);
  limit = seconds;
  const double best = time(targets, within(0.1));

  std::vector<double> got(exact.size());
  for (size_t i = 0; i < got.size(); i++) {
    const size_t t = i / 4, k = i % 4;
    if (precision == 64) got[i] = buffers[4].as<double>()[4 * t + k];
    else if (pairs) got[i] = (double)buffers[4].as<float>()[8 * t + k] + buffers[4].as<float>()[8 * t + 4 + k];
    else got[i] = buffers[4].as<float>()[4 * t + k];
  }
  std::printf("{\"name\": \"%s\", \"gigapairs_per_second\": %.4g, \"ms\": %.4g, \"potential_error\": %.3g, \"field_error\": %.3g}\n",
              name.c_str(), 1e-9 * targets * n / best, 1e3 * best, difference(got, exact, 0, 1), difference(got, exact, 1, 4));
  std::fflush(stdout);
  for (auto &b : buffers) vk.free_buffer(b);
}

}  // namespace

int main(int argc, char **argv) try {
  const size_t n = std::strtoul(argv[1], nullptr, 10), sampled = std::min<size_t>(n, 256);
  const double seconds = std::atof(argv[2]);
  vulkan::Context vk;
  describe(vk);

  // The same numbers everywhere: the distributions of the standard library differ from one to another.
  std::mt19937_64 random(1);
  std::vector<double> x(4 * n);   // positions and charges
  for (double &v : x) v = std::ldexp((double)(random() >> 11), -52) - 1.0;
  std::vector<long double> exact(4 * sampled, 0.0L);
  for (size_t t = 0; t < sampled; t++)
    for (size_t s = 0; s < n; s++) {
      if (s == t) continue;
      const long double a = (long double)x[4*t] - x[4*s], b = (long double)x[4*t + 1] - x[4*s + 1];
      const long double c = (long double)x[4*t + 2] - x[4*s + 2], r2 = a*a + b*b + c*c, p = x[4*s + 3] / std::sqrt(r2), g = p / r2;
      exact[4*t] += p; exact[4*t + 1] += g*a; exact[4*t + 2] += g*b; exact[4*t + 3] += g*c;
    }

  for (int i = 3; i < argc; i++) {
    const std::string spec = argv[i];
    const size_t a = spec.find(':'), b = spec.find(':', a + 1);
    const int precision = std::stoi(spec.substr(a + 1, b - a - 1));
    if (precision == 64 && !vk.doubles) {
      std::printf("{\"name\": \"%s\", \"problem\": \"this GPU has no doubles\"}\n", spec.substr(0, a).c_str());
      continue;
    }
    try {
      run(vk, spec.substr(0, a), precision, spec.substr(b + 1), x, exact, seconds);
    } catch (const std::exception &e) {
      std::printf("{\"name\": \"%s\", \"problem\": \"%s\"}\n", spec.substr(0, a).c_str(), e.what());
    }
  }
  return 0;
} catch (const std::exception &e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
