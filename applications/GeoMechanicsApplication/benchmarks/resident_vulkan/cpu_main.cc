// Independent CPU executable for FP32 and FP64 comparisons.
#include "cpu_direct.h"
#include "cpu_krylov.h"
#include <optional>
#include "results.h"
#include <iomanip>

namespace Resident::Cpu
{
using Clock = std::chrono::steady_clock;

double seconds(Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

template <void (*Kernel)()>
void launch(int count, int cutoff = 4096)
{
    if (count < cutoff) {
        for (int i = 0; i < count; ++i) {
            invocation = i;
            Kernel();
        }
    } else {
        // Yielding points can take many more local substeps than elastic points.
// Monotonic scheduling avoids an assertion failure in LLVM's work stealing.
#pragma omp parallel for schedule(monotonic : dynamic, 32)
        for (int i = 0; i < count; ++i) {
            invocation = i;
            Kernel();
        }
    }
}

void decide_step()
{
    using namespace decide;
    // Preserve the 256 partial sums and reduction order used on Vulkan.
#pragma omp parallel for schedule(static) if (m.n >= 8192)
    for (int t = 0; t < 256; ++t)
        partial_sum(t);
    for (int step = 128; step > 0; step /= 2)
        for (int t = 0; t < step; ++t)
            combine(t, step);
    decide::decide(partial[0], diagnostics[0], faults[0]);
}

int run(const std::filesystem::path& folder, const std::string& model, const std::string& out, int refinements)
{
    const auto start = Clock::now();
    Model      problem(read_json(model), read_json(folder / "geometry.json"));
    auto&      system = problem.system;
    const auto ordering = Clock::now();
    std::optional<Dissection> plan;
    if (system.m.krylov) system.data[KRYLOV_TOL] = sizeof(R) == 4 ? 5.e-4 : 1.e-7;
    else plan.emplace(system);
    const auto bytes = (system.size + system.factors) * sizeof(R) + system.ids.size() * sizeof(int);
    require(bytes + reserve <= budget, "CPU workspace exceeds allocation cap");
    const double ordering_s = seconds(ordering);
    m                       = system.m;
    ids                     = system.ids.data();
    std::vector<Coordinate>{}.swap(system.location);
    // The first write places a page near the writing core on servers with
    // several memory domains, so all threads take part.
    const std::unique_ptr<R[]> workspace(new R[system.size]);
    v                    = workspace.get();
    const int64_t inputs = system.data.size(), entries = system.size;
#pragma omp parallel for schedule(static)
    for (int64_t i = 0; i < entries; ++i)
        v[i] = i < inputs ? R(system.data[i]) : R(0);
    std::vector<double>{}.swap(system.data);
    require(std::all_of(v, v + inputs, [](R x) { return finite_number(x); }), "Input overflow");
    std::optional<Direct> solver;
    if (plan) solver.emplace(*plan, system.factors);
    launch<quadrature::run>(m.points);
    launch<average::run>(m.cells);
    require(!ids[STATUS], "Invalid geometry or initial state");
    int threads = 1;
#pragma omp parallel
    {
#pragma omp single
        threads = omp_get_num_threads();
    }
    std::cout << std::setprecision(10) << "CPU bits=" << sizeof(R) * 8 << " threads=" << threads
              << " equations=" << m.n << " elements=" << m.cells << " bytes=" << bytes
              << " setup=" << seconds(start) << std::endl;

    const auto begin     = Clock::now();
    double     materials = 0, assembly = 0, linear = 0;
    while (!ids[STATUS]) {
        launch<prediction::run>(m.n);
        launch<storage::run>(m.cells);
        if (ids[PHASE] != BEGIN_STAGE) {
            const auto mat = Clock::now();
            if (problem.has_hardening) launch<hardening::run>(m.points, 32);
            if (problem.has_cam) launch<cam::run>(m.points, 32);
            if (problem.has_soft) launch<soft::run>(m.points, 32);
            launch<elastic::run>(m.points);
            materials += seconds(mat);
        }
        const auto assembled = Clock::now();
        launch<coupled::run>(m.n, 128);
        assembly += seconds(assembled);
        decide_step();
        if (ids[PHASE] == SOLVE) {
            const auto solve = Clock::now();
            if (solver) solver->Solve(refinements);
            else solve_krylov();
            linear += seconds(solve);
        }
        if (ids[PHASE] == COMMIT) {
            launch<commit_step::run>(m.n);
            launch<capture::run>(std::max(m.cells, m.ncapture));
        }
        invocation = 0;
        advance::run();
        if (ids[VISITS] % 1000 == 0)
            std::cout << "PROGRESS stage=" << ids[STAGE] + 1 << " evaluations=" << ids[VISITS]
                      << " elapsed=" << seconds(begin) << std::endl;
    }
    const auto loop   = seconds(begin);
    auto       result = MakeResult(problem, ids, v);
    result.update(Json{{"iterations_s", loop},
                       {"solve_s", loop},
                       {"workers", threads},
                       {"device", "OpenMP CPU"},
                       {"memory", "host"},
                       {"buffer_bytes", bytes},
                       {"linear_solver", m.krylov ? "bicgstab" : "direct"},
                       {"refinements", m.krylov ? 0 : refinements},
                       {"timing_s",
                        {{"ordering", ordering_s},
                         {"materials", materials},
                         {"assembly", assembly},
                         {"linear", linear},
                         {"loop", loop},
                         {"setup", std::chrono::duration<double>(begin - start).count()}}}});
    SaveResult(out, problem, result, v + m.records, v + m.samples, v + m.u, v + m.accepted,
               v + m.history + (ids[ACCEPTED] & 1) * m.points * m.history_width);
    std::cout << "RESULT completed=" << ids[COMPLETED] << " accepted=" << ids[ACCEPTED]
              << " evaluations=" << ids[VISITS] << " corrections=" << ids[NEWTON]
              << " retries=" << ids[RETRIES] << " fault=" << ids[FAULT]
              << " linear_error=" << ids[LINEAR_ERROR] << " loop=" << loop
              << " total=" << seconds(start) << std::endl;
    return ids[STATUS] == 1 && ids[COMPLETED] == m.nstage ? 0 : 3;
}
} // namespace Resident::Cpu

int main(int argc, char** argv)
{
    try {
        if (argc < 3 || argc > 4)
            throw std::runtime_error("usage: fem_cpu model.json result.json [refinements]");
        int refinements = argc > 3 ? std::stoi(argv[3]) : 2;
        Resident::require(refinements >= 0 && refinements <= 4, "Expected 0 to 4 refinements");
        return Resident::Cpu::run(std::filesystem::absolute(argv[0]).parent_path(), argv[1], argv[2], refinements);
    } catch (const std::exception& e) {
        std::cerr << "ERROR " << e.what() << std::endl;
        return 1;
    }
}
