// Case C, round 1. Compare direct I69 and I70 movement from wall installation.
#include "engine.h"
#ifdef RESIDENT_GRAPH
#include "resident_loop.h"
#endif

namespace Section
{
int run(const std::string& card_path, const std::string& model, int n, int steps, const std::string& output)
{
    const auto start = Clock::now();
    if ((model != "hs" && model != "hss") || n < 1 || n > 8 || steps < 1 || steps > 4096)
        throw std::runtime_error("Expected hs or hss, 1-8 divisions and 1-4096 steps");
    Storage           memory;
    std::vector<Real> depth;
    const Grid        g = build(memory, depth, n, steps, card_path, model == "hss");
#ifdef RESIDENT_GRAPH
    StageGraph graph;
#endif
    Factorization factor(g);
    launch<begin>(g, 1);
    launch<initialize_element>(g, g.cells);
    int        stage = 1, phase = Begin, polls = 0;
    const auto started = Clock::now();
    std::cout << std::setprecision(10) << "SG model=" << model << " bits=" << 8 * sizeof(Real)
              << " n=" << n << " cells=" << g.cells << " equations=" << g.ndof << " nnz=" << g.nnz
              << " bytes=" << memory.bytes << " setup=" << seconds(start) << std::endl;
    Controller c{};
#ifdef RESIDENT_GRAPH
    graph.run(g, factor, memory, polls);
    memory.read(&c, g.control);
    phase = c.phase;
    stage = phase == Done ? 8 : c.stage;
    std::cout << "GRAPH evaluations=" << c.evaluations << " polls=" << polls << std::endl;
    if (c.evaluations > 100000) {
        std::cerr << "LIMIT stage=" << c.stage << " fraction=" << c.fraction
                  << " total=" << seconds(start) << std::endl;
        return 4;
    }
#else
    while (phase != Failed && phase != Done) {
        if (polls > 100000) {
            Controller stopped{};
            memory.read(&stopped, g.control);
            std::cerr << "LIMIT stage=" << stopped.stage << " fraction=" << stopped.fraction
                      << " accepted=" << stopped.accepted << " retries=" << stopped.retries
                      << " norm=" << stopped.norm << " total=" << seconds(start) << std::endl;
            return 4;
        }
        if (polls > 0 && polls % 5000 == 0)
            std::cout << "PROGRESS stage=" << stage << " evaluations=" << polls
                      << " time=" << seconds(started) << std::endl;
        if (phase == Linear) factor.solve(g);
        if (phase == Reset || phase == Correct) assemble_system<true>(g, false);
        else assemble_system<false>(g, phase == Begin);
        memory.read(&phase, &g.control->phase);
        if (++polls % 64 == 0 || polls < 4) memory.guard();
        if (phase == Commit || phase == Change) {
            launch<commit>(g, g.ndof);
            if (phase == Change) launch<record_wall>(g, 2 * (g.toe + 1));
            launch<next_phase>(g, 1);
            if (phase == Change) {
                std::cout << "COMPLETE stage=" << stage << " elapsed=" << seconds(started)
                          << " polls=" << polls << std::endl;
                phase = ++stage == 8 ? Done : Begin;
            } else phase = Reset;
        }
    }
    memory.read(&c, g.control);
    if (c.phase != phase) throw std::runtime_error("Controller and host disagree");
#endif
    std::vector<Record> records(stage - 1);
    std::vector<Real>   profile(4 * (stage - 1) * (g.toe + 1));
    if (!records.empty()) {
        memory.read(records.data(), g.stages, records.size());
        memory.read(profile.data(), g.profile, profile.size());
    }
    memory.guard();
    const double  solve = seconds(started);
    std::ofstream file(output + ".csv"), checks(output + "-stages.csv");
    file << std::setprecision(15) << "stage,fraction,instrument,rl_m,depth_m,inward_mm,down_mm\n";
    checks << std::setprecision(15) << "stage,fraction,residual,scale,base_kNm,applied_kNm,horizontal_kNm,s1_kNm,s2_kNm,s3_kNm,s4_kNm,steps,retries,newton\n";
    for (int s = 0; s < stage - 1; ++s) {
        const auto& r = records[s];
        checks << s + 1 << ',' << r.fraction << ',' << r.norm << ',' << r.scale << ',' << r.base
               << ',' << r.applied << ',' << r.side;
        for (Real force : r.bar)
            checks << ',' << force;
        checks << ',' << r.steps << ',' << r.retries << ',' << r.corrections << '\n';
        if (s == 0) continue;
        for (int side = 0; side < 2; ++side)
            for (int j = 0; j <= g.toe; ++j) {
                const int k = 2 * ((2 * s + side) * (g.toe + 1) + j);
                file << s + 1 << ",1," << (side ? "I70" : "I69") << ',' << 119 - depth[j] << ','
                     << depth[j] << ',' << profile[k] << ',' << profile[k + 1] << '\n';
            }
    }
    file.close();
    checks.close();
    if (!file || !checks) throw std::runtime_error("Section output failed");
    std::cout << (phase == Done ? "RESULT" : "STOPPED") << " completed=" << stage - 1
              << " stage=" << c.stage << " fraction=" << c.fraction << " accepted=" << c.accepted
              << " retries=" << c.retries << " newton=" << c.corrections << " norm=" << c.norm
              << " scale=" << c.scale << " last_retry_reason=" << c.last_fault
              << " last_invalid=" << c.fault << " solve=" << solve << " total=" << seconds(start)
              << " polls=" << polls << " uploaded=" << memory.uploaded << " downloaded=" << memory.downloaded
              << " device_bytes=" << memory.device_peak << std::endl;
    return phase == Done ? 0 : 3;
}
} // namespace Section

int main(int argc, char** argv)
{
    try {
        if (argc != 6)
            throw std::runtime_error("usage: section cards.in hs|hss divisions steps output_stem");
        return Section::run(argv[1], argv[2], std::stoi(argv[3]), std::stoi(argv[4]), argv[5]);
    } catch (const std::exception& error) {
        std::cerr << "ERROR: " << error.what() << std::endl;
        return 1;
    }
}
