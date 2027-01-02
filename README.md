# fmmgen
![Python version](https://img.shields.io/badge/Python-%3E%3D%203.12-brightgreen.svg)
![C++14 version](https://img.shields.io/badge/c%2B%2B-14-brightgreen)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3842591.svg)](https://doi.org/10.5281/zenodo.3842591)
[![Arxiv Paper](https://img.shields.io/badge/arxiv-2005.12351-B31B1B)](https://arxiv.org/abs/2005.12351)
[![Documentation](https://github.com/rpep/fmmgen/actions/workflows/docs.yml/badge.svg?branch=master)](https://rpep.dev/fmmgen/)
[![.github/workflows/actions.yml](https://github.com/rpep/fmmgen/actions/workflows/actions.yml/badge.svg)](https://github.com/rpep/fmmgen/actions/workflows/actions.yml)

<p align="center">
  <img src="https://raw.githubusercontent.com/rpep/fmmgen/master/assets/quadtree_2d.png" width="60%" alt="Adaptive quadtree over a clustered 2D particle distribution">
</p>
<p align="center"><sub>An adaptive quadtree built from a clustered particle distribution, the kind fmmgen's
generated operators and example tree code operate on.</sub></p>

fmmgen adds up the potential and field of many particles quickly, with fast multipole (FMM) and Barnes-Hut methods. It is:

- **A solver for Python.** `fmmgen.FMM` runs on NumPy arrays, on the CPU or, through Vulkan, a GPU.
- **A code generator.** It derives the operators of an FMM symbolically with SymPy, for the kernel, expansion order and source
  order (charges, dipoles, quadrupoles, ...) that you ask for, and writes optimised C, C++, Fortran 90, Vulkan shaders or CUDA.
- **A place to try methods.** Cartesian, spherical, kernel-independent and interpolation FMMs solve the same problem through
  the same interface, with direct sums to check them against.

**[Read the documentation](https://rpep.dev/fmmgen/)**

## Installation

```bash
pip install --pre fmmgen
```

It needs Python 3.12 or later. To run it from Python, rather than only generate code, you also need a C++17 compiler, on
Linux or macOS. fmmgen finds one by itself, trying the newest `g++-N` first, then `g++`, `clang++` and `c++`. Set `CXX` to
choose one yourself. On a Mac with Apple's compiler, `brew install libomp` lets it use more than one thread.

## Example

```python
import numpy as np
import fmmgen

x = np.random.uniform(-1, 1, (100_000, 3))
q = np.random.uniform(-1, 1, 100_000)

fmm = fmmgen.FMM(order=6)     # generates and compiles on first use, then cached
phi, field = fmm(x, q)        # potential, and field = -grad(potential)

tree = fmm.build(x)           # for many sources at fixed positions
phi, field = tree(q)
exact, _ = tree(q, method="direct")
```

Or write the operators to files, to use in a program of your own:

```python
fmmgen.generate_code(6, "operators", language="c++")      # operators.h and operators.cpp
```

`examples` has complete FMM and Barnes-Hut codes built on them, in C++ and in Fortran 90.

## Where to look next

- [Getting started](https://rpep.dev/fmmgen/getting-started.html)
- [Choosing a backend](https://rpep.dev/fmmgen/guides/backends.html), with times and errors of each
- [Accuracy and speed](https://rpep.dev/fmmgen/guides/accuracy.html): how to choose the settings, and measure errors
- [Running on a GPU](https://rpep.dev/fmmgen/guides/gpu.html)
- [Kernels](https://rpep.dev/fmmgen/guides/kernels.html): Yukawa, Helmholtz, Lennard-Jones and others are built in, or write your own.
  Particles that are far apart can use a simpler one
- [Generating code](https://rpep.dev/fmmgen/guides/generating-code.html)
- [Options](https://rpep.dev/fmmgen/options.html): all of them
- [How it works](https://rpep.dev/fmmgen/how-it-works.html), a map of the project
- [Methods](https://rpep.dev/fmmgen/methods/): the maths of each, and the papers it comes from
- [Adding a method](https://rpep.dev/fmmgen/adding-a-method.html) of your own, and running it from `fmmgen.FMM`
- [Development](https://rpep.dev/fmmgen/development.html)

## About

fmmgen was originally written as part of the PhD research of Ryan Alexander Pepper at the University of Southampton, and is
described in [this paper](https://arxiv.org/abs/2005.12351). The papers and software that its methods come from are in
[REFERENCES.md](https://github.com/rpep/fmmgen/blob/master/REFERENCES.md). I would like to thank J. P. Coles for useful discussions regarding the method and implementation.

fmmgen is licensed under the MIT License; packages of it also contain the headers of Eigen, under the MPL 2.0 and compatible
licences.

## Citations

The following papers have cited or used Fmmgen:

[1] [Efficient Open-Source Implementations of Linear-Scaling Polarizable Embedding: Use Octrees to Save the Trees](https://doi.org/10.1021/acs.jctc.1c00225) M. Scheurer, P. Reinholdt, J. M. H. Olsen, A. Dreuw, J Kongsted, J. Chem. Theory Comput. 17, 6, 3445-3454 (2021)
