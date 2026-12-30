CXX ?= g++
NVCC ?= /usr/local/cuda/bin/nvcc
CUDA_ARCH ?= sm_89
CPP := $(abspath ../..)
CXXFLAGS ?= -O3 -g -std=c++17 -ffp-contract=off -Wall -Wextra -pthread
CPPFLAGS := -I$(CPP)/include -DSTELAR_SOURCE_ROOT='"$(abspath $(CPP)/..)"'
CORE := $(CPP)/build/core.o $(CPP)/build/indexed.o $(CPP)/build/s6.o build/s4_bridge.o
.PHONY: all cpu gpu test
all: gpu
build bin:
	mkdir -p $@
build/%.o: $(CPP)/src/%.cpp $(CPP)/include/stelar/core.hpp | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@
build/s6.o: $(CPP)/include/stelar/sparse_placement.hpp $(CPP)/include/stelar/dense_placement.hpp
build/cuda_stub.o: $(CPP)/include/stelar/dense_placement.hpp
build/s4_bridge.o: s4_bridge.cpp scopes.hpp $(CPP)/src/s4.cpp $(CPP)/include/stelar/core.hpp $(CPP)/include/stelar/compact.hpp | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@
build/scopes.o: scopes.cpp scopes.hpp $(CPP)/include/stelar/core.hpp $(CPP)/include/stelar/compact.hpp | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@
build/main-guide.o: main.cpp scopes.hpp $(CPP)/src/main.cpp $(CPP)/include/stelar/core.hpp $(CPP)/include/stelar/preprocessing.hpp | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DSTELAR_EXPERIMENT_GUIDE=1 -c $< -o $@
build/main-topdown.o: main.cpp scopes.hpp $(CPP)/src/main.cpp $(CPP)/include/stelar/core.hpp $(CPP)/include/stelar/preprocessing.hpp | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DSTELAR_EXPERIMENT_GUIDE=0 -c $< -o $@
build/cuda.o: $(CPP)/cuda/backend.cu $(CPP)/cuda/placement.cuh $(CPP)/cuda/dense_placement.cuh $(CPP)/cuda/glibc_math_compat.hpp $(CPP)/include/stelar/core.hpp $(CPP)/include/stelar/sparse_placement.hpp $(CPP)/include/stelar/dense_placement.hpp | build
	$(NVCC) -std=c++17 -O3 -lineinfo -arch=$(CUDA_ARCH) -Xcompiler=-include,$(CPP)/cuda/glibc_math_compat.hpp $(CPPFLAGS) -c $< -o $@
bin/stelar-pro-cpp-s2-guide-bounded-cpu: build/main-guide.o build/scopes.o $(CORE) $(CPP)/build/cuda_stub.o | bin
	$(CXX) $(CXXFLAGS) $^ -o $@
bin/stelar-pro-cpp-s2-top-down-cpu: build/main-topdown.o build/scopes.o $(CORE) $(CPP)/build/cuda_stub.o | bin
	$(CXX) $(CXXFLAGS) $^ -o $@
bin/stelar-pro-cpp-s2-guide-bounded: build/main-guide.o build/scopes.o $(CORE) $(CPP)/build/cuda.o | bin
	$(NVCC) -std=c++17 -O3 -arch=$(CUDA_ARCH) -Xcompiler=-pthread $^ -o $@
bin/stelar-pro-cpp-s2-top-down: build/main-topdown.o build/scopes.o $(CORE) $(CPP)/build/cuda.o | bin
	$(NVCC) -std=c++17 -O3 -arch=$(CUDA_ARCH) -Xcompiler=-pthread $^ -o $@
cpu: bin/stelar-pro-cpp-s2-guide-bounded-cpu bin/stelar-pro-cpp-s2-top-down-cpu
gpu: bin/stelar-pro-cpp-s2-guide-bounded bin/stelar-pro-cpp-s2-top-down
build/test_scopes: test_scopes.cpp build/scopes.o $(CORE) $(CPP)/build/cuda_stub.o | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $^ -o $@
test: build/test_scopes
	build/test_scopes

include ../shared-objects.mk
