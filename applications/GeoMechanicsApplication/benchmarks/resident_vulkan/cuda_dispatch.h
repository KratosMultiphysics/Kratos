// Kept independent of the model parser so each precision can compile separately.
#pragma once
#include "device.h"
#include <cuda_runtime.h>

namespace Resident
{
struct CudaKernel {
    void* function;
    dim3  threads;
};

namespace Cuda32 {
CudaKernel find(const std::string& name);
}
namespace Cuda64 {
CudaKernel find(const std::string& name);
}

void* condition_kernel();
} // namespace Resident
