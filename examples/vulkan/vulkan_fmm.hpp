#pragma once
#include "tree.hpp"
#include <memory>
#include <string>

/*! \brief FMM solver that runs M2L and P2P on a GPU through Vulkan.

    It also finds the interactions there, so the tree can be built without them.
    The remaining stages stay on the CPU, in double precision, and P2P runs on
    the GPU while the CPU builds the multipoles. The GPU stages are single
    precision; see fmmgen/vulkan.py for the scaled units they work in.

    Build once per tree and call compute_field_fmm many times: the constructor
    compiles the shaders and uploads the geometry, a solve only moves source
    strengths, expansions and results. The tree must outlive the solver, and
    fmm_select must not be called in between. */
template <int D>
class VulkanFMM {
public:
  //! accurate: use the P2P shader that carries positions as pairs of floats.
  explicit VulkanFMM(Tree<D> &tree, bool accurate = false);
  ~VulkanFMM();
  VulkanFMM(const VulkanFMM &) = delete;
  VulkanFMM &operator=(const VulkanFMM &) = delete;

  //! Same result as Tree::compute_field_fmm, to single precision.
  void compute_field_fmm(double *F);
  //! After Tree::move. Returns whether the cells can stay, which is as for that.
  bool move(double slack);
  std::string device_name() const;

private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};
