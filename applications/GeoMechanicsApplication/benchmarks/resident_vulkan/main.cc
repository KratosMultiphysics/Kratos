// Host orchestration shared by the native Metal, CUDA and Vulkan executables.
#if defined(FEM_METAL)
#include "metal_device.h"
#elif defined(FEM_CUDA)
#include "cuda_device.h"
#else
#include "vulkan_device.h"
#endif
#include "dissection.h"
#include "results.h"
#include <cstdlib>
#include <iomanip>
#include <optional>

namespace Resident
{
using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point started)
{
    return std::chrono::duration<double>(Clock::now() - started).count();
}

template <class T>
int run(const std::filesystem::path& folder,
        const std::string&           model,
        const std::string&           out,
        const std::string&           selector,
        int                          batch,
        int                          refinements)
{
    const auto start = Clock::now();
    Device     d;
    d.Open(folder, sizeof(T) == 8, selector);
    const auto  load_start = Clock::now();
    Model       problem(read_json(model), read_json(folder / "geometry.json"), true);
    auto&       s = problem.system;
    const auto& m = s.m;
    for (double a : s.data)
        require(std::isfinite(T(a)), "Nonfinite input or precision overflow");
    const auto                plan_start = Clock::now();
    std::optional<Dissection> plan;
    if (m.krylov) s.data[KRYLOV_TOL] = sizeof(T) == 4 ? 5.e-4 : 1.e-7;
    else if (m.n > 32) plan.emplace(s);
    const size_t scalar_bytes = s.data.size() * sizeof(T);
    const auto   upload_start = Clock::now();
    s.Upload<T>(d);
    const auto init_start = Clock::now();
    d.Begin();
    d.Clear(scalar_bytes);
    d.Run("quadrature", groups(m.points));
    d.Run("average", groups(m.cells));
    constexpr size_t status_offset = sizeof(Layout) + STATUS * sizeof(int);
    d.End(status_offset);
    d.Execute();
    int status = d.Status(status_offset);
    require(!(status & 16), "Inadmissible initial soil stress or cap");
    require(!status, "Degenerate, inverted or nonfinite geometry");
    const double init_seconds = elapsed(init_start);

    const auto record_start = Clock::now();
#if !defined(FEM_METAL) && !defined(FEM_CUDA)
    if (std::getenv("FEM_VK_PROFILE")) d.EnableProfiling();
#endif
    d.Begin();
#if defined(FEM_CUDA)
    // One recorded evaluation is replayed by the outer device-side WHILE.
    batch = 1;
#endif
    for (int ticket = 0; ticket < batch; ++ticket) {
        d.Run("prediction", groups(m.n));
        d.Run("storage", groups(m.cells));
        d.Mark("prediction");
        if (problem.has_hardening) d.Run("hardening", groups(m.points, 64));
        if (problem.has_cam) d.Run("cam", groups(m.points, 64));
        if (problem.has_soft) d.Run("soft", groups(m.points, 64));
        d.Run("elastic", groups(m.points));
        d.Mark("materials");
        d.Run((m.axis || m.hydraulic) ? "coupled" : "assembly", groups(m.n));
        d.Mark("assembly");
        d.Run("decide", 1);
        d.Mark("equilibrium");
        d.BeginSolve();
        if (m.krylov) {
            const int size = groups(m.n);
            d.Run("kinit", size);
            d.Run("reduce_k", 1, 1, 1, {0, 0, 0, 0});
            d.BeginKrylov();
            for (int k = 0; k < 16; ++k) {
                d.Run("project_k", size);
                d.Run("reduce_k", 1, 1, 1, {0, 0, 0, 1});
                d.Run("second_k", size);
                d.Run("minimize_k", size);
                d.Run("reduce_k", 1, 1, 1, {0, 0, 0, 2});
                d.Run("update_k", size);
                d.Run("reduce_k", 1, 1, 1, {0, 0, 0, 3});
                d.Run("search_k", size);
            }
            d.EndKrylov();
            d.Mark("bicgstab");
        } else if (plan) plan->Record(d, refinements);
        else {
            d.Run("tiny", 1, 1, 1, {0, 0, 0, refinements});
            d.Mark("dense");
        }
        d.EndSolve();
        d.Run("commit_step", groups(m.n));
        d.Run("capture", groups(std::max(m.cells, m.ncapture)));
        d.Run("advance", 1);
        d.Mark("commit");
    }
    d.End(status_offset);
    const double record_seconds = elapsed(record_start);
    d.Guard();
    const double setup = elapsed(start);
    std::cout << std::setprecision(9) << "MODEL bits=" << sizeof(T) * 8 << " equations=" << m.n
              << " nnz=" << m.nnz << " elements=" << m.cells << " points=" << m.points << " batch=" << batch
              << " recorded=" << d.dispatches << " setup=" << setup << " initialize=" << init_seconds
              << " gpu_allocation_bytes=" << d.Peak() << " input_bytes=" << d.uploads << std::endl;
    int        polls          = 0;
    const auto began          = Clock::now();
    double     status_seconds = 0;
    while (status == 0 && polls <= (m.max_iterations ? 1000000 : 100000) / batch + 1) {
        d.Execute();
        const auto poll_start = Clock::now();
        status                = d.Status(status_offset);
        status_seconds += elapsed(poll_start);
        ++polls;
        if (polls % 64 == 0) d.Guard();
        if (polls % 256 == 0)
            std::cout << "PROGRESS polls=" << polls << " elapsed=" << elapsed(began) << std::endl;
    }
    const double          loop           = elapsed(began);
    const auto            download_start = Clock::now();
    std::array<int, HEAD> control{};
    std::array<T, HEAD>   values{};
    d.Read({{0, sizeof(Layout), control.data(), sizeof(control)}, {1, 0, values.data(), sizeof(values)}});
    const int accepted = control[ACCEPTED], completed = control[COMPLETED];
    require(accepted >= 0 && accepted <= m.capacity && completed >= 0 && completed <= m.nstage,
            "Invalid GPU counters");
    std::vector<T> records(size_t(accepted) * RECORD_SIZE);
    std::vector<T> samples(size_t(completed) * (m.ncapture + m.supports));
    std::vector<T> u(status == 1 && problem.output_fields ? m.n : 0), reactions(u.size());
    std::vector<T> points(status == 1 && problem.output_points ? size_t(m.points) * m.history_width : 0);
    const auto region = [](int offset, std::vector<T>& data) {
        return Download{1, sizeof(T) * size_t(offset), data.data(), data.size() * sizeof(T)};
    };
    d.Read({region(m.records, records), region(m.samples, samples),
            region(m.history + (accepted & 1) * m.points * m.history_width, points), region(m.u, u),
            region(m.accepted, reactions)});
    const double download_seconds = elapsed(download_start);
    const double solve            = elapsed(began);
    d.Guard();
    const bool ok = status == 1 && completed == m.nstage;
    if (ok) {
        for (const auto* data : {&records, &samples, &u, &reactions, &points})
            require(std::all_of(data->begin(), data->end(), [](T x) { return std::isfinite(x); }),
                    "Nonfinite GPU result");
    }
    auto result = MakeResult(problem, control.data(), values.data());
    result.update(Json{{"iterations_s", loop},
                       {"solve_s", solve},
                       {"polls", polls},
                       {"input_bytes", d.uploads},
                       {"input_scalar_bytes", scalar_bytes},
                       {"read_bytes", d.reads},
                       {"buffer_bytes", d.Peak()},
                       {"batch", batch},
                       {"refinements", m.krylov ? 0 : refinements}});
    result["linear_solver"]            = m.krylov ? "bicgstab" : "direct";
    result["device"]                   = d.Name();
    result["sampled_local_heap_bytes"] = d.HeapPeak();
    result["memory"]                   = d.Shared() ? "unified" : "staged";
    result["transfer_submissions"]     = d.transfer_submits;
    result["status_bytes"]             = sizeof(int) * (polls + 1);
    result["result_bytes"]             = d.reads - sizeof(int) * (polls + 1);
    const auto seconds                 = [](auto from, auto to) {
        return std::chrono::duration<double>(to - from).count();
    };
    result["timing_s"] = {{"device", seconds(start, load_start)},
                          {"parse_and_pattern", seconds(load_start, plan_start)},
                          {"ordering", seconds(plan_start, upload_start)},
                          {"allocation_and_upload", seconds(upload_start, init_start)},
                          {"initialize", init_seconds},
                          {"record", record_seconds},
                          {"setup", setup},
                          {"loop", loop},
                          {"status_reads_within_loop", status_seconds},
                          {"result_download", download_seconds}};
#if !defined(FEM_METAL) && !defined(FEM_CUDA)
    if (d.ProfileBytes()) {
        result["gpu_intervals_s"] = d.Intervals();
        result["profile_bytes"]   = d.ProfileBytes();
    }
#endif
    result["backend"] = Device::backend;
    SaveResult(out, problem, result, records.data(), samples.data(), u.data(), reactions.data(),
               points.data());
    std::cout << "RESULT completed=" << completed << " accepted=" << accepted
              << " evaluations=" << control[VISITS] << " corrections=" << control[NEWTON]
              << " retries=" << control[RETRIES] << " bad_point=" << control[BAD]
              << " fault=" << control[FAULT] << " linear_error=" << control[LINEAR_ERROR]
              << " polls=" << polls << " read_bytes=" << d.reads << " loop=" << loop << " solve=" << solve
              << " transfer_submits=" << d.transfer_submits << " total=" << elapsed(start) << std::endl;
    return ok ? 0 : 3;
}
} // namespace Resident

int main(int argc, char** argv)
{
    using namespace Resident;
    try {
        require(argc >= 4 && argc <= 7,
                "usage: fem model.json result.json 32|64 [batch=4] [refinements=2] [device]");
#if defined(__APPLE__) && !defined(FEM_METAL)
        // Keep NaN checks and small mechanical increments valid on MoltenVK.
        setenv("MVK_CONFIG_FAST_MATH_ENABLED", "0", 1);
#endif
        const std::filesystem::path folder = std::filesystem::absolute(argv[0]).parent_path();
        const std::string           bits = argv[3], selector = argc >= 7 ? argv[6] : "";
        const int                   batch       = argc >= 5 ? std::stoi(argv[4]) : 4;
        const int                   refinements = argc >= 6 ? std::stoi(argv[5]) : 2;
        require((bits == "32" || bits == "64") && batch >= 1 && batch <= 64 && refinements >= 0 && refinements <= 4,
                "Expected 32 or 64, batch 1..64, refinements 0..4");
#if defined(FEM_METAL)
        require(bits == "32", "Metal on Apple Silicon requires FP32");
        @autoreleasepool {
            return run<float>(folder, argv[1], argv[2], selector, batch, refinements);
        }
#else
        if (bits == "32") return run<float>(folder, argv[1], argv[2], selector, batch, refinements);
        return run<double>(folder, argv[1], argv[2], selector, batch, refinements);
#endif
    } catch (const std::exception& error) {
        std::cerr << "ERROR " << error.what() << std::endl;
        return 1;
    }
}
