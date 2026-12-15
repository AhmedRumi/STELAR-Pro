# The overlays use the production core/backend implementation. Declare their
# actual source dependencies so a standalone temporary build cannot silently
# link stale pre-I2 objects. Including this file does not invoke recursive make.
$(CPP)/build:
	mkdir -p $@
$(CPP)/build/%.o: $(CPP)/src/%.cpp $(CPP)/include/stelar/core.hpp | $(CPP)/build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@
$(CPP)/build/s6.o: $(CPP)/include/stelar/sparse_placement.hpp $(CPP)/include/stelar/dense_placement.hpp $(CPP)/include/stelar/compact.hpp
$(CPP)/build/main.o: $(CPP)/include/stelar/preprocessing.hpp $(CPP)/include/stelar/compact.hpp
$(CPP)/build/s4.o: $(CPP)/include/stelar/compact.hpp
$(CPP)/build/cuda_stub.o: $(CPP)/include/stelar/dense_placement.hpp
$(CPP)/build/cuda.o: $(CPP)/cuda/backend.cu $(CPP)/cuda/placement.cuh $(CPP)/cuda/dense_placement.cuh $(CPP)/cuda/glibc_math_compat.hpp $(CPP)/include/stelar/core.hpp $(CPP)/include/stelar/sparse_placement.hpp $(CPP)/include/stelar/dense_placement.hpp | $(CPP)/build
	$(NVCC) -std=c++17 -O3 -lineinfo -arch=$(CUDA_ARCH) -Xcompiler=-include,$(CPP)/cuda/glibc_math_compat.hpp $(CPPFLAGS) -c $< -o $@
