// Standalone benchmark driver for the Kratos staged North footing case.
#include "engine.h"

namespace North
{
struct Mesh {
    Layout            c{};
    std::vector<Real> grid;
    std::size_t       bytes = 0;

    Mesh(const std::string& path, double mm, double step, const std::string& checkpoints)
    {
        std::ifstream input(path);
        std::string   tag;
        input >> tag >> c.nx >> c.nz >> c.bed >> c.water >> c.clay;
        if (!input || tag != "North1" || c.nx < 3 || c.nz < 4 || c.nx > 2048 || c.nz > 2048 ||
            c.bed < 1 || c.bed >= c.nx - 1 || c.water < 1 || c.clay <= c.water || c.clay >= c.nz - 1)
            throw std::runtime_error("Invalid structured footing mesh");
        grid.resize(c.nx + c.nz);
        for (auto& x : grid)
            input >> x;
        for (int j = 1; j < c.nx + c.nz; ++j)
            if (j != c.nx && !(grid[j] > grid[j - 1]))
                throw std::runtime_error("Grid must be strictly increasing");
        input >> c.natural >> c.submerged >> c.deep >> c.cover >> c.concrete >> c.grading;
        input >> c.clay_e >> c.clay_nu >> c.clay_k0;
        if (!input || !(c.natural > 0 && c.submerged > 0 && c.deep > 0 && c.cover >= 0 && c.concrete > 0 &&
                        c.grading >= 0 && c.clay_e > 0 && c.clay_nu >= 0 && c.clay_nu < 0.5 && c.clay_k0 > 0))
            throw std::runtime_error("Invalid layer properties");
        auto&  m = c.sand;
        double e50, oed, eur, nu, cohesion, phi, psi, rf, pref, k0, pmin;
        if (!(input >> e50 >> oed >> eur >> nu >> cohesion >> phi >> psi >> rf >> pref >> k0 >> pmin))
            throw std::runtime_error("Missing material card");
        if (!(eur > 2 * e50 && e50 > 0 && oed > 0 && nu >= 0 && nu < 0.5 && cohesion > 0 &&
              phi > 0 && phi < 90 && psi >= 0 && psi < phi && rf > 0 && rf < 1 && pref > 0 &&
              k0 > 0 && k0 < 1 && pmin > 0 && k0 * pref > pmin))
            throw std::runtime_error("Unsupported Hardening Soil card");
        // One-time card calibration, identical in both precision modes.
        const double rad = std::acos(-1.) / 180., sp = std::sin(phi * rad), sd = std::sin(psi * rad);
        const double shift = cohesion / std::tan(phi * rad), critical = (sp - sd) / (1 - sp * sd);
        if (critical < 0.75 * sp)
            throw std::runtime_error("Dilatancy jump is outside the continuous Rowe branch");
        const double strength = 2 * sp / (1 - sp), minor = k0 * pref, q = pref - minor;
        if (q >= strength * (minor + shift)) throw std::runtime_error("K0 violates strength");
        const double k = (minor + shift) / (pref + shift), avg = (1 + 2 * k) / 3,
                     unload = eur * std::sqrt(k);
        const double shear =
            q * ((2 - rf) / (e50 * (1 - rf * q / (strength * (minor + shift)))) - 2 / eur) / std::sqrt(k);
        const double rate = 0.5 * shear / (pref + shift), u = q / (q + 2 * (minor + shift));
        const double dilation = std::max(0., (u - critical) / (1 - u * critical));
        const double axial    = 1 / oed - (1 - 2 * nu * k) / unload - 0.5 * (1 - dilation) * rate;
        const double volume   = 1 / oed - (1 - 2 * nu) * (1 + 2 * k) / unload + dilation * rate;
        if (!(volume > 0 && axial > volume / 3))
            throw std::runtime_error("Infeasible cap calibration");
        const double inv_m2 = avg * (axial / volume - 1. / 3) / (1 - k);
        m.eur               = eur;
        m.e50               = e50;
        m.nu                = nu;
        m.shift             = shift;
        m.strength          = strength;
        m.failure           = rf;
        m.critical          = critical;
        m.alpha             = (3 + sp) / (3 - sp);
        m.inv_m2            = inv_m2;
        m.href              = std::sqrt(std::sqrt(avg * avg + (1 - k) * (1 - k) * inv_m2)) / volume;
        m.pref              = pref;
        m.k0                = k0;
        m.pmin              = pmin;
        const std::size_t n = c.nx, z = c.nz, N = n * n * z, E = (n - 1) * (n - 1) * (z - 1), G = 8 * E;
        c.step       = Real(step);
        c.bed_area   = grid[c.bed] * grid[c.bed];
        c.total_area = grid[c.nx - 1] * grid[c.nx - 1];
        if (mm / step > 100000 || mm < 1.e-6 || mm > 1.e5 || step > 1.e5)
            throw std::runtime_error("Too many load stations");
        std::vector<Real> targets;
        for (int i = 0; i * step < mm - 1.e-10; ++i)
            targets.push_back(Real(i * step));
        targets.push_back(Real(mm));
        if (!checkpoints.empty()) {
            std::ifstream extra(checkpoints);
            if (!extra) throw std::runtime_error("Missing additional checkpoints");
            double value;
            while (extra >> value) {
                if (value > 0 && value < mm) targets.push_back(Real(value));
                if (targets.size() > 100000) throw std::runtime_error("Too many checkpoints");
            }
            if (!extra.eof()) throw std::runtime_error("Invalid checkpoint file");
            std::sort(targets.begin(), targets.end());
            targets.erase(std::unique(targets.begin(), targets.end()), targets.end());
        }
        c.station_count = int(targets.size());
        c.capacity      = 4 * (c.station_count + 32);
        grid.insert(grid.end(), targets.begin(), targets.end());
        std::size_t offset  = 64;
        auto        reserve = [&](std::size_t count) {
            const auto begin = offset;
            offset += (count + 31) / 32 * 32;
            if (offset > std::numeric_limits<int>::max() || offset * sizeof(Real) > budget)
                throw std::runtime_error("Grid exceeds 32-bit index range or 24 GB budget");
            return int(begin);
        };
        c.xy            = reserve(grid.size());
        c.stations      = c.xy + n + z;
        c.records       = reserve((c.capacity + 1) * RecordSize);
        c.depth         = c.xy + c.nx;
        c.geometry      = reserve(4 * E);
        c.accepted      = reserve(9 * G);
        c.trial         = reserve(9 * G);
        c.stress_change = reserve(6 * G);
        c.tangent       = reserve(36 * G);
        c.invalid       = reserve(G);
        c.area          = reserve(2 * N);
        c.predictor     = reserve(N);
        c.increment     = reserve(3 * N);
        c.previous      = reserve(3 * N);
        c.balance       = reserve(3 * N);
        c.residual      = reserve(3 * N);
        c.stiffness     = reserve(27 * 9 * N);
        c.scale         = reserve(3 * N);
        c.x             = reserve(3 * N);
        c.r             = reserve(3 * N);
        c.shadow        = reserve(3 * N);
        c.p             = reserve(3 * N);
        c.v             = reserve(3 * N);
        c.s             = reserve(3 * N);
        c.t             = reserve(3 * N);
        bytes           = sizeof(Real) * offset;
        c.cells         = E;
        c.points        = G;
        c.nodes         = N;
        c.tolerance     = sizeof(Real) == 8 ? Real(1.e-7) : Real(5.e-4);
        c.linear_limit  = 1000;
    }
};

} // namespace North

int benchmark(int argc, char** argv)
{
    using namespace North;
    if (argc < 3)
        throw std::runtime_error("usage: solver mesh.in curve.csv [settlement_mm=25] [step_mm=0.5] "
                                 "[extra_stations.txt]");
    const double mm   = argc > 3 ? std::stod(argv[3]) : 25;
    const double step = argc > 4 ? std::stod(argv[4]) : 0.5;
    if (!(mm > 0 && step > 0 && std::isfinite(mm) && std::isfinite(step)))
        throw std::runtime_error("Invalid load settings");
    const auto  start = Clock::now();
    Mesh        mesh(argv[1], mm, step, argc > 5 ? argv[5] : "");
    const char* source = std::getenv("FOOTING_SRC");
    Engine      engine(mesh.c, mesh.bytes, mesh.grid, source ? source : ".");
    const auto  computing = Clock::now();
#ifdef METAL_HOST
    // Submit more work per command buffer without changing the numerical loop.
    const int batch = 16, tickets = 256;
#else
    const int batch = 32, tickets = 32;
#endif
    std::cout << std::setprecision(8) << "device=" << engine.name << " bits=" << 8 * sizeof(Real)
              << " nodes=" << mesh.c.nodes << " cells=" << mesh.c.cells
              << " workspace=" << mesh.bytes << " setup=" << seconds(start) << std::endl;
    engine.run(batch, tickets);
    const double  solve = seconds(computing);
    std::ofstream csv(argv[2]), trace(std::string(argv[2]) + ".steps");
    if (!csv || !trace) throw std::runtime_error("Cannot open output");
    csv << "settlement_mm,load_kN,imbalance_kN\n" << std::setprecision(15);
    trace << "phase,position,load_kN,imbalance_kN,residual_kN,newton,linear_cumulative,cutbacks,"
             "vertical_effective_kPa,lateral_effective_kPa,dt\n"
          << std::setprecision(15);
    const char* stages[] = {"K0", "Grade", "Excavate", "Place", "Load"};
    for (std::size_t j = 0; j < engine.records.size(); j += RecordSize) {
        const Real* r = engine.records.data() + j;
        trace << stages[int(r[Phase]) + 1];
        for (int k = 1; k < RecordSize; ++k)
            trace << ',' << r[k];
        trace << '\n';
        if (r[Phase] == Load)
            csv << r[StagePosition] << ',' << r[LoadValue] << ',' << r[Imbalance] << '\n';
    }
    csv.close();
    trace.close();
    if (!csv || !trace) throw std::runtime_error("Output write failed");
    std::cout << "RESULT total=" << seconds(start) << " solve=" << solve
              << " steps=" << (1 + engine.status[StepCount]) << " newton=" << engine.status[NewtonCount]
              << " linear=" << engine.status[KrylovCount] << " cutbacks=" << engine.status[Retries]
              << " gpu_seconds=" << engine.gpu_time << " commands=" << engine.dispatches
              << " workspace_bytes=" << engine.allocated << " device_bytes=" << engine.device_bytes
              << " input_bytes=" << engine.uploaded + sizeof(Layout) << " polls=" << engine.polls
              << " poll_bytes=" << engine.polls * sizeof(Real)
              << " output_bytes=" << (ControlSize + engine.records.size()) * sizeof(Real)
              << " load_kN=" << engine.records[engine.records.size() - RecordSize + LoadValue] << std::endl;
    return 0;
}

int main(int argc, char** argv)
{
    try {
#ifdef METAL_HOST
        @autoreleasepool {
            return benchmark(argc, argv);
        }
#else
        return benchmark(argc, argv);
#endif
    } catch (const std::exception& error) {
        std::cerr << "ERROR: " << error.what() << std::endl;
        return 1;
    }
}
