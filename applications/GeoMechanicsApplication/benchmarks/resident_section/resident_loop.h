// Keep all residual evaluations between sparse solves in one conditional graph.
#pragma once
#include "engine.h"

namespace Section
{
SG bool needs_tangent(const Grid& g)
{
    return g.control->phase == Reset || g.control->phase == Correct;
}

template <bool Tangent>
SG void eval_point(const Grid& g, int i)
{
    if (g.control->phase != Begin && needs_tangent(g) == Tangent) point<Tangent>(g, i);
}

SG void eval_element(const Grid& g, int i)
{
    if (needs_tangent(g)) element<true>(g, i);
    else element<false>(g, i);
}

SG void eval_row(const Grid& g, int i)
{
    if (needs_tangent(g)) assemble<true>(g, i);
    else assemble<false>(g, i);
}

SG void accept_trial(const Grid& g, int i)
{
    if (g.control->phase == Commit || g.control->phase == Change) commit(g, i);
}

SG void save_stage(const Grid& g, int i)
{
    if (g.control->phase == Change) record_wall(g, i);
}

SG bool repeat_evaluation(const Grid& g)
{
    auto& c = *g.control;
    if (c.phase == Commit || c.phase == Change) next_phase(g, 0);
    if (++c.evaluations > 100000) c.phase = Failed;
    return c.phase != Linear && c.phase != Done && c.phase != Failed;
}

#ifdef __CUDACC__
__global__ void check_phase(cudaGraphConditionalHandle repeat)
{
    cudaGraphSetConditional(repeat, repeat_evaluation(device_grid));
}
#endif

class StageGraph
{
    Stream stream = nullptr;
#ifdef __CUDACC__
    cudaGraph_t graph = nullptr;
    cudaGraphExec_t plan = nullptr;
    cudaGraphConditionalHandle repeat;
#endif

    void evaluate(const Grid& g)
    {
        launch<prepare>(g, g.ndof, stream);
        launch<eval_point<true>>(g, 4 * g.cells, stream);
        launch<eval_point<false>>(g, 4 * g.cells, stream);
        launch<eval_element>(g, g.cells, stream);
        launch<eval_row>(g, g.ndof, stream);
#ifdef __CUDACC__
        reduction<<<1, 256, 0, stream>>>();
        check(cudaPeekAtLastError());
#else
        int failure = 0;
        const auto sum = accumulate(g, 0, 1, failure);
        decide(g, sum, failure);
#endif
        launch<accept_trial>(g, g.ndof, stream);
        launch<save_stage>(g, 2 * (g.toe + 1), stream);
    }

public:
    StageGraph() = default;
    StageGraph(const StageGraph&) = delete;
    StageGraph& operator=(const StageGraph&) = delete;

    ~StageGraph()
    {
#ifdef __CUDACC__
        if (plan) cudaGraphExecDestroy(plan);
        if (graph) cudaGraphDestroy(graph);
        if (stream) cudaStreamDestroy(stream);
#endif
    }

    void run(const Grid& g, Factorization& factor, Storage& memory, int& polls)
    {
#ifdef __CUDACC__
        // Initialization was queued on the default stream.
        check(cudaStreamSynchronize(nullptr));
        check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
        check(cudaGraphCreate(&graph, 0));
        check(cudaGraphConditionalHandleCreate(&repeat, graph, 1, cudaGraphCondAssignDefault));
        cudaGraphNodeParams loop{};
        loop.type = cudaGraphNodeTypeConditional;
        loop.conditional.handle = repeat;
        loop.conditional.type = cudaGraphCondTypeWhile;
        loop.conditional.size = 1;
        cudaGraphNode_t node;
        check(cudaGraphAddNode(&node, graph, nullptr, nullptr, 0, &loop));
        auto body = loop.conditional.phGraph_out[0];
        check(cudaStreamBeginCaptureToGraph(stream, body, nullptr, nullptr, 0, cudaStreamCaptureModeThreadLocal));
        evaluate(g);
        check_phase<<<1, 1, 0, stream>>>(repeat);
        check(cudaPeekAtLastError());
        check(cudaStreamEndCapture(stream, &body));
        check(cudaGraphInstantiate(&plan, graph, nullptr, nullptr, 0));
        factor.set_stream(stream);
        memory.guard();
#endif
        int phase = Begin;
        while (phase == Begin || phase == Linear) {
            if (phase == Linear) factor.solve(g);
#ifdef __CUDACC__
            check(cudaGraphLaunch(plan, stream));
            check(cudaStreamSynchronize(stream));
#else
            do evaluate(g); while (repeat_evaluation(g));
#endif
            memory.read(&phase, &g.control->phase);
            if (++polls % 64 == 0 || polls < 4) memory.guard();
        }
#ifdef __CUDACC__
        factor.set_stream(nullptr);
#endif
        if (phase != Done && phase != Failed) throw std::runtime_error("Unexpected graph stop");
        memory.guard();
    }
};
} // namespace Section
