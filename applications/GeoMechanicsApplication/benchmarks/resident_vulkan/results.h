// Shared CPU and Vulkan output schema. Result fields are only written after convergence.
#pragma once
#include "model.h"

namespace Resident
{
template <class T>
Json MakeResult(const Model& problem, const int* control, const T* values)
{
    const auto& m         = problem.system.m;
    const int   completed = control[COMPLETED], accepted = control[ACCEPTED];
    const bool  ok = control[STATUS] == 1 && completed == m.nstage;
    Json        result{{"success", ok},
                       {"precision", sizeof(T) * 8},
                       {"completed", completed},
                       {"stages", problem.names},
                       {"accepted", accepted},
                       {"newton", control[NEWTON]},
                       {"retries", control[RETRIES]},
                       {"evaluations", control[VISITS]},
                       {"last_fault", control[FAULT]},
                       {"bad_point", control[BAD]},
                       {"linear_error", control[LINEAR_ERROR]},
                       {"equations", m.n},
                       {"elements", m.cells},
                       {"stage", control[STAGE] + 1},
                       {"fraction", values[FRACTION]},
                       {"residual", values[NORM]},
                       {"linear_iterations", control[LINEAR_ITERATIONS]}};
    return result;
}

template <class T>
void SaveResult(const std::string& out,
                const Model&       problem,
                Json&              result,
                const T*           records,
                const T*           samples,
                const T*           u,
                const T*           reactions,
                const T*           points)
{
    const auto&  m         = problem.system.m;
    const int    completed = result.at("completed"), accepted = result.at("accepted");
    const bool   ok          = result.at("success");
    const size_t point_count = ok && problem.output_points ? size_t(m.points) * m.history_width : 0;
    const std::array<std::string, RECORD_SIZE> fields{
        "stage",        "fraction",     "residual",   "scale",          "base",         "side",
        "imposed",      "corrections",  "iterations", "retries",        "increment",    "tolerance",
        "initial_norm", "surface_load", "outflow",    "fluid_residual", "peak_pressure"};
    auto& steps = result["steps"] = Json::array();
    for (int i = 0; i < accepted; ++i) {
        Json record;
        for (int k = 0; k < RECORD_SIZE; ++k)
            record[fields[k]] = records[i * RECORD_SIZE + k];
        steps.push_back(record);
    }
    for (int i : problem.selected)
        result["capture"].push_back(problem.equations[i]);
    for (int t = 0; t < completed; ++t) {
        if (!m.ncapture && !m.supports) {
            result["samples"].push_back(Json::array());
            result["bar_forces"].push_back(Json::array());
            continue;
        }
        const auto start_sample = samples + t * (m.ncapture + m.supports);
        result["samples"].push_back(std::vector<T>(start_sample, start_sample + m.ncapture));
        result["bar_forces"].push_back(
            std::vector<T>(start_sample + m.ncapture, start_sample + m.ncapture + m.supports));
    }
    if (ok && problem.output_fields) {
        for (int i = 0; i < m.n; ++i)
            result["fields"].push_back(
                {problem.equations[i].first, problem.equations[i].second, u[i], reactions[i]});
    }
    for (size_t i = 0; i < point_count; i += m.history_width)
        result["points"].push_back(std::vector<T>(points + i, points + i + m.history_width));
    std::ofstream file(out);
    file << result.dump() << '\n';
    file.close();
    require(bool(file), "Cannot write results " + out);
}
} // namespace Resident
