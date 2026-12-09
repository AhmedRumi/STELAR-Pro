CXX ?= g++
NVCC ?= /usr/local/cuda/bin/nvcc
CUDA_ARCH ?= sm_89
CPP := $(abspath ../..)
CXXFLAGS ?= -O3 -g -std=c++17 -ffp-contract=off -Wall -Wextra -pthread
CPPFLAGS := -I$(CPP)/include -DSTELAR_SOURCE_ROOT='"$(abspath $(CPP)/..)"'
CORE := $(CPP)/build/core.o $(CPP)/build/indexed.o $(CPP)/build/s4.o $(CPP)/build/s6.o

.PHONY: all cpu gpu
all: gpu
build bin:
	mkdir -p $@
build/main.o: main.cpp $(CPP)/src/main.cpp $(CPP)/include/stelar/core.hpp $(CPP)/include/stelar/preprocessing.hpp | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@
bin/stelar-pro-cpp-s2-duplication-cpu: build/main.o $(CORE) $(CPP)/build/cuda_stub.o | bin
	$(CXX) $(CXXFLAGS) $^ -o $@
bin/stelar-pro-cpp-s2-duplication: build/main.o $(CORE) $(CPP)/build/cuda.o | bin
	$(NVCC) -std=c++17 -O3 -arch=$(CUDA_ARCH) -Xcompiler=-pthread $^ -o $@
cpu: bin/stelar-pro-cpp-s2-duplication-cpu
gpu: bin/stelar-pro-cpp-s2-duplication

include ../shared-objects.mk
