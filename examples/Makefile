
# Intel
# CXX=icpc
# CXXFLAGS=-O3 -std=c++14 -fopenmp -march=native
# Dangerous optimisations follow - here be dragons!
# CXXFLAGS=${CXXFLAGS}

# GCC from Homebrew
CXX=g++-15
CXXFLAGS=-O3 -std=c++14 -fopenmp -march=native
# Flags for debugging with GCC
# CXXFLAGS=-fsanitize=address -fno-omit-frame-pointer -g


# The generated operators are long straight-line scalar code. Measured here, -O1 compiles
# them in about 2/3 of the -O3 time and runs the same (M2L is scalar FMA throughput either
# way), so they get their own, cheaper flags. Set OPFLAGS=${CXXFLAGS} to compile them like
# everything else.
OPFLAGS=-O1 -std=c++14 -fopenmp -march=native

PYTHON?=python
SRC=$(wildcard *.cpp)

# `make VULKAN=1` adds `./main --gpu`, which runs M2L and P2P on the GPU (see README.md). Needs
# glslc, the Vulkan headers and loader, and shaders from FMMGEN_VULKAN=1 (`make generate VULKAN=1`).
# VULKAN_PREFIX is where they are installed, if not on the default search path.
ifdef VULKAN
VULKAN_PREFIX?=$(shell brew --prefix 2>/dev/null)
GLSLC?=glslc
SRC+=vulkan/vulkan_fmm.cpp
SPIRV=$(addsuffix .inc,$(wildcard operators_*.comp) vulkan/search.comp)
CXXFLAGS+=-DFMMGEN_VULKAN -I. $(if $(VULKAN_PREFIX),-isystem $(VULKAN_PREFIX)/include)
LDLIBS+=$(if $(VULKAN_PREFIX),-L$(VULKAN_PREFIX)/lib -Wl$(comma)-rpath$(comma)$(VULKAN_PREFIX)/lib) -lvulkan
endif
comma:=,

OBJ=$(SRC:.cpp=.o)

# `make -j` compiles the translation units (and every operators_<operator>.cpp) in parallel.
all: main

main: $(OBJ)
	rm -rf *.txt
	${CXX} -fopenmp $(OBJ) $(LDLIBS) -o main

# main.o depends on VULKAN, so rebuild it when that changes.
main.o: .vulkan-$(if $(VULKAN),on,off)
.vulkan-on .vulkan-off:
	rm -f .vulkan-on .vulkan-off
	touch $@

vulkan/vulkan_fmm.o: vulkan/vulkan_fmm.hpp operators.h operators_vulkan.h $(SPIRV)

operators_vulkan.h:
	@echo "operators_vulkan.h is missing: generate it with 'make generate VULKAN=1'"; false

%.comp.inc: %.comp
	$(GLSLC) -O -mfmt=c $< -o $@

operators.h:
	@echo "operators.h is missing: generate the operators first with 'make generate' (or python example.py)"; false

OPOBJ=$(filter operators%.o,$(OBJ))
$(OPOBJ): %.o: %.cpp operators.h
	${CXX} ${OPFLAGS} -c $< -o $@

%.o: %.cpp
	${CXX} ${CXXFLAGS} -c $< -o $@

# Regenerate the operators using every CPU for SymPy and write each operator to its own file so that
# `make -j` can compile them in parallel. FMMGEN_CACHE reuses already-generated orders.
generate:
	FMMGEN_VULKAN=$(if $(VULKAN),1,0) FMMGEN_JOBS=0 FMMGEN_SPLIT=1 FMMGEN_CACHE=.fmmgen_cache ${PYTHON} example.py

clean:
	rm -f *.o vulkan/*.o *.comp.inc vulkan/*.comp.inc .vulkan-on .vulkan-off main


