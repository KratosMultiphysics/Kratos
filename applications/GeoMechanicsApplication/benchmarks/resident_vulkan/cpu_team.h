// Synchronisation for loops that take only a few microseconds. An OpenMP
// barrier can cost more than such a loop, so threads that already belong to
// one parallel region meet here instead. Arrivals combine in a tree, which
// limits cache-line traffic on processors with many cores.
#pragma once
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <memory>
#include <omp.h>
#include <thread>
#ifdef __APPLE__
#include <sys/sysctl.h>
#endif

namespace Resident::Cpu
{
// Tightly coupled threads should not wait for efficiency cores.
inline int fast_threads()
{
    // The runtime may start fewer threads than its maximum.
    static const int available = [] {
        int count = 1;
#pragma omp parallel
#pragma omp single
        count = omp_get_num_threads();
        return count;
    }();
    int count = available;
#ifdef __APPLE__
    int    fast = 0;
    size_t size = sizeof(fast);
    if (sysctlbyname("hw.perflevel0.physicalcpu", &fast, &size, nullptr, 0) == 0 && fast > 0)
        count = std::min(count, fast);
#endif
    return count;
}

// Threads that take part in one parallel region. A smaller team only idles
// the other threads. Changing the size of the region itself is expensive,
// because GCC's runtime then ends and restarts threads.
class Team
{
    static constexpr int FAN = 4;

    // Two 64-byte lines cover Apple cores and adjacent-line prefetching.
    struct alignas(128) Slot {
        std::atomic<unsigned> arrived{0};
        unsigned              round = 0;
        // Round number in the upper half, chunks already taken in the lower.
        alignas(128) std::atomic<uint64_t> taken{0};
    };

    std::unique_ptr<Slot[]>            mSlots;
    alignas(128) std::atomic<unsigned> mReleased{0};

    static void Await(const std::atomic<unsigned>& value, unsigned round)
    {
        for (int spins = 0; value.load(std::memory_order_acquire) != round; ++spins) {
#if defined(__aarch64__)
            __asm__ __volatile__("isb");
#elif defined(__x86_64__)
            __builtin_ia32_pause();
#endif
            // Give way when there are more threads than free cores.
            if (spins > 4000) std::this_thread::yield();
        }
    }

public:
    const int size;

    explicit Team(int threads) : mSlots(new Slot[threads]), size(threads) {}

    template <class F>
    void Run(F func)
    {
#pragma omp parallel
        if (omp_get_thread_num() < size) func(omp_get_thread_num());
    }

    // Every thread calls this. The first one runs func after all have arrived
    // and before any of them continues.
    template <class F>
    void Meet(int id, F func)
    {
        const unsigned round = ++mSlots[id].round;
        for (int child = FAN * id + 1; child <= FAN * id + FAN && child < size; ++child)
            Await(mSlots[child].arrived, round);
        if (id == 0) {
            func();
            mReleased.store(round, std::memory_order_release);
        } else {
            mSlots[id].arrived.store(round, std::memory_order_release);
            Await(mReleased, round);
        }
    }

    void Meet(int id)
    {
        Meet(id, [] {});
    }

    // Each thread starts on its own contiguous part, which keeps memory local,
    // then helps the others. A slow or interrupted core delays the team by one
    // chunk at most. Use once between two meetings.
    template <class F>
    void Share(int id, int count, int chunk, F func)
    {
        const uint64_t round  = mSlots[id].round;
        const int      chunks = (count + chunk - 1) / chunk;
        const auto     begin  = [=, this](int t) { return int(int64_t(chunks) * t / size); };
        for (int offset = 0; offset < size; ++offset) {
            const int owner = (id + offset) % size, first = begin(owner), own = begin(owner + 1) - first;
            auto&     taken = mSlots[owner].taken;
            uint64_t  value = taken.load(std::memory_order_relaxed);
            for (;;) {
                // A value from an earlier round means that nothing is taken yet.
                const uint32_t position = value >> 32 == round + 1 ? uint32_t(value) : 0;
                if (int(position) >= own) break;
                if (!taken.compare_exchange_weak(value, (round + 1) << 32 | (position + 1),
                                                 std::memory_order_relaxed))
                    continue;
                const int start = (first + int(position)) * chunk;
                for (int i = start; i < std::min(count, start + chunk); ++i)
                    func(i);
                value = taken.load(std::memory_order_relaxed);
            }
        }
    }
};
} // namespace Resident::Cpu
