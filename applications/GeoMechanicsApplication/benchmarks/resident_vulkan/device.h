// Shared device ABI and allocation limits for the resident FEM executables.
#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace Resident
{
#include "layout.inc"
constexpr uint64_t budget  = 24000000000ULL;
constexpr uint64_t reserve = 512000000ULL;

inline void require(bool value, const std::string& message)
{
    if (!value) throw std::runtime_error(message);
}

struct Push {
    int first = 0, count = 0, panel = 0, mode = 0;
};

struct Download {
    size_t buffer, offset;
    void*  destination;
    size_t bytes;
};

// A recorded batch on Metal and Vulkan uses the uniform phase guards inside
// the kernels. CUDA can additionally suppress entire subgraphs on the device.
struct BatchedDispatch {
    void BeginSolve() const {}
    void EndSolve() const {}
    void BeginKrylov() const {}
    void EndKrylov() const {}
};

} // namespace Resident
