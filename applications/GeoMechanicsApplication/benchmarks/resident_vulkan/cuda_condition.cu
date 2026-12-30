#include "cuda_dispatch.h"

namespace Resident
{
// -1 tests the termination flag. The other conditions are FEM phase codes.
__global__ void choose_path(const int* graph, cudaGraphConditionalHandle handle, int phase)
{
    const int* ids = graph + sizeof(Layout) / sizeof(int);
    cudaGraphSetConditional(handle, phase < 0 ? ids[STATUS] == 0 : ids[PHASE] == phase);
}

void* condition_kernel() { return reinterpret_cast<void*>(choose_path); }
} // namespace Resident
