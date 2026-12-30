CXX ?= g++
NVCC ?= /usr/local/cuda/bin/nvcc
CUDA_ARCH ?= sm_89
CPP := $(abspath ../..)
CXXFLAGS ?= -O3 -g -std=c++17 -ffp-contract=off -Wall -Wextra -pthread
CPPFLAGS := -I$(CPP)/include -DSTELAR_SOURCE_ROOT='"$(abspath $(CPP)/..)"'
CORE := $(CPP)/build/core.o $(CPP)/build/indexed.o $(CPP)/build/s4.o

.PHONY: all cpu gpu test test-gpu
all: gpu
build bin:
	mkdir -p $@
build/s6.cpp: generate_overlay.py partition_dp.inc partition_groups.inc $(CPP)/src/s6.cpp | build
	python3 generate_overlay.py $@
build/s6.o: build/s6.cpp $(CPP)/include/stelar/core.hpp $(CPP)/include/stelar/compact.hpp $(CPP)/include/stelar/sparse_placement.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@
bin/stelar-pro-cpp-s3-partition-dp-cpu: $(CPP)/build/main.o $(CORE) build/s6.o $(CPP)/build/cuda_stub.o | bin
	$(CXX) $(CXXFLAGS) $^ -o $@
bin/stelar-pro-cpp-s3-partition-dp: $(CPP)/build/main.o $(CORE) build/s6.o $(CPP)/build/cuda.o | bin
	$(NVCC) -std=c++17 -O3 -arch=$(CUDA_ARCH) -Xcompiler=-pthread $^ -o $@
cpu: bin/stelar-pro-cpp-s3-partition-dp-cpu
gpu: bin/stelar-pro-cpp-s3-partition-dp
build/test.o: test.cpp probe.hpp build/s6.cpp $(CPP)/include/stelar/core.hpp $(CPP)/include/stelar/compact.hpp $(CPP)/include/stelar/sparse_placement.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -UNDEBUG -c $< -o $@
build/baseline_probe.o: baseline_probe.cpp probe.hpp $(CPP)/src/s6.cpp $(CPP)/include/stelar/core.hpp $(CPP)/include/stelar/sparse_placement.hpp | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -UNDEBUG -c $< -o $@
build/test: build/test.o build/baseline_probe.o $(CORE) $(CPP)/build/cuda_stub.o
	$(CXX) $(CXXFLAGS) $^ -o $@
build/test-gpu: build/test.o build/baseline_probe.o $(CORE) $(CPP)/build/cuda.o
	$(NVCC) -std=c++17 -O3 -arch=$(CUDA_ARCH) -Xcompiler=-pthread $^ -o $@
test: build/test
	build/test
test-gpu: build/test-gpu
	build/test-gpu --gpu

include ../shared-objects.mk
