// Catmull-Clark limit evaluation with OpenSubdiv (Far API), pybind11 wrapper.
//
// Strategy (avoids StencilTable::GetStencil and LimitStencilTableFactory entirely):
//   * adaptive TopologyRefiner + PatchTable (Gregory basis end caps) + PatchMap
//   * eval(): per location, PatchTable::EvaluateBasis -> weights over the patch's points
//             (point numbering = [control | refined levels | local points])
//   * stencils(): raw CSR data of (a) refined-point stencils and (b) local-point stencils,
//             composed on the Python side into points -> control vertices.
// OpenSubdiv weights are single precision (float).

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

#include <opensubdiv/far/topologyDescriptor.h>
#include <opensubdiv/far/topologyRefiner.h>
#include <opensubdiv/far/stencilTable.h>
#include <opensubdiv/far/stencilTableFactory.h>
#include <opensubdiv/far/patchTable.h>
#include <opensubdiv/far/patchTableFactory.h>
#include <opensubdiv/far/patchMap.h>
#include <opensubdiv/sdc/options.h>

#include <memory>
#include <string>
#include <stdexcept>
#include <vector>

namespace py = pybind11;
using namespace OpenSubdiv;

using Desc       = Far::TopologyDescriptor;
using RefFactory = Far::TopologyRefinerFactory<Desc>;
using IntArr = py::array_t<int,    py::array::c_style | py::array::forcecast>;
using DblArr = py::array_t<double, py::array::c_style | py::array::forcecast>;

template <typename T>
static py::array_t<double> to_dbl(const std::vector<T>& v) {
    py::array_t<double> a((py::ssize_t)v.size());
    auto r = a.mutable_unchecked<1>();
    for (size_t i = 0; i < v.size(); ++i) r(i) = (double)v[i];
    return a;
}
static py::array_t<int> to_int(const std::vector<int>& v) {
    py::array_t<int> a((py::ssize_t)v.size());
    auto r = a.mutable_unchecked<1>();
    for (size_t i = 0; i < v.size(); ++i) r(i) = v[i];
    return a;
}

struct Packed {                    // CSR copy of a stencil table (no GetStencil calls)
    std::vector<int> indptr{0}, idx;
    std::vector<float> w;
};
static Packed pack(Far::StencilTable const& t, const char* name) {
    Packed p;
    std::vector<int>   const& sizes = t.GetSizes();
    std::vector<int>   const& offs  = t.GetOffsets();
    std::vector<int>   const& cidx  = t.GetControlIndices();
    std::vector<float> const& wts   = t.GetWeights();
    const size_t n = sizes.size();
    const bool haveOffsets = (offs.size() == n);

    long run = 0;                                   // running start if offsets are missing
    for (size_t i = 0; i < n; ++i) {
        long start = haveOffsets ? (long)offs[i] : run;
        long end   = start + sizes[i];
        run = end;
        if (start < 0 || end > (long)cidx.size() || end > (long)wts.size())
            throw std::runtime_error(std::string("stencil table '") + name +
                "' inconsistent: stencil " + std::to_string(i) + " needs [" + std::to_string(start) +
                "," + std::to_string(end) + ") but indices=" + std::to_string(cidx.size()) +
                ", weights=" + std::to_string(wts.size()) + ", offsets=" + std::to_string(offs.size()) +
                ", sizes=" + std::to_string(n));
        for (long k = start; k < end; ++k) { p.idx.push_back(cidx[k]); p.w.push_back(wts[k]); }
        p.indptr.push_back((int)p.idx.size());
    }
    return p;
}

class CCLimitCore {
public:
    // boundary: 0 = none, 1 = edge only, 2 = edge and corner
    CCLimitCore(IntArr face_counts, IntArr face_verts, int n_verts,
                IntArr crease_pairs, DblArr crease_weights, int boundary, int isolation)
        : nCtrl_(n_verts)
    {
        Sdc::Options sdc;
        sdc.SetVtxBoundaryInterpolation(
            boundary == 0 ? Sdc::Options::VTX_BOUNDARY_NONE :
            boundary == 1 ? Sdc::Options::VTX_BOUNDARY_EDGE_ONLY :
                            Sdc::Options::VTX_BOUNDARY_EDGE_AND_CORNER);

        std::vector<int> counts(face_counts.data(), face_counts.data() + face_counts.size());
        std::vector<int> verts (face_verts.data(),  face_verts.data()  + face_verts.size());
        std::vector<int> cpairs(crease_pairs.data(), crease_pairs.data() + crease_pairs.size());
        std::vector<float> cw(crease_weights.size());
        for (py::ssize_t i = 0; i < crease_weights.size(); ++i) cw[i] = (float)crease_weights.data()[i];

        Desc desc;
        desc.numVertices        = n_verts;
        desc.numFaces           = (int)counts.size();
        desc.numVertsPerFace    = counts.data();
        desc.vertIndicesPerFace = verts.data();
        desc.numCreases         = (int)cw.size();
        desc.creaseVertexIndexPairs = cpairs.empty() ? nullptr : cpairs.data();
        desc.creaseWeights          = cw.empty() ? nullptr : cw.data();

        Far::TopologyRefiner* r =
            RefFactory::Create(desc, RefFactory::Options(Sdc::SCHEME_CATMARK, sdc));
        if (!r) throw std::runtime_error("OpenSubdiv: refiner creation failed (non-manifold control mesh?)");
        refiner_.reset(r);
        refiner_->RefineAdaptive(Far::TopologyRefiner::AdaptiveOptions(isolation));

        Far::StencilTableFactory::Options so;
        so.generateOffsets            = true;
        so.generateIntermediateLevels = true;      // needed for adaptive patches
        std::unique_ptr<Far::StencilTable const> st(Far::StencilTableFactory::Create(*refiner_, so));
        ref_  = pack(*st, "refinement");
        nRef_ = st->GetNumStencils();

        Far::PatchTableFactory::Options po(isolation);
        po.SetEndCapType(Far::PatchTableFactory::Options::ENDCAP_GREGORY_BASIS);
        patchTable_.reset(Far::PatchTableFactory::Create(*refiner_, po));
        patchMap_.reset(new Far::PatchMap(*patchTable_));

        if (Far::StencilTable const* lt = patchTable_->GetLocalPointStencilTable()) {
            loc_  = pack(*lt, "local points");
            nLoc_ = lt->GetNumStencils();
        }
        nPtex_ = patchTable_->GetNumPtexFaces();
    }

    int n_ctrl()   const { return nCtrl_; }
    int n_ptex()   const { return nPtex_; }
    int n_points() const { return nCtrl_ + nRef_ + nLoc_; }

    // raw stencil data: (nRef, ref_indptr, ref_idx, ref_w, nLoc, loc_indptr, loc_idx, loc_w)
    py::tuple stencils() const {
        return py::make_tuple(nRef_, to_int(ref_.indptr), to_int(ref_.idx), to_dbl(ref_.w),
                              nLoc_, to_int(loc_.indptr), to_int(loc_.idx), to_dbl(loc_.w));
    }

    // Patch basis at (ptex,s,t): CSR over the combined point numbering, original order.
    py::tuple eval(IntArr ptex, DblArr s, DblArr t) const {
        const py::ssize_t n = ptex.size();
        if (s.size() != n || t.size() != n) throw std::invalid_argument("size mismatch");
        std::vector<int> indptr(n + 1, 0), indices;
        std::vector<float> W, Wu, Wv;
        std::vector<float> wp(64), wds(64), wdt(64);

        for (py::ssize_t i = 0; i < n; ++i) {
            int p = ptex.data()[i];
            if (p < 0 || p >= nPtex_) throw std::out_of_range("ptex index out of range");
            float sf = (float)std::min(1.0, std::max(0.0, s.data()[i]));
            float tf = (float)std::min(1.0, std::max(0.0, t.data()[i]));
            Far::PatchTable::PatchHandle const* h = patchMap_->FindPatch(p, sf, tf);
            if (!h) throw std::runtime_error("FindPatch failed (hole or invalid ptex face)");
            Far::ConstIndexArray cvs = patchTable_->GetPatchVertices(*h);
            if (cvs.size() > (int)wp.size()) { wp.resize(cvs.size()); wds.resize(cvs.size()); wdt.resize(cvs.size()); }
            patchTable_->EvaluateBasis(*h, sf, tf, wp.data(), wds.data(), wdt.data());
            for (int k = 0; k < cvs.size(); ++k) {
                indices.push_back(cvs[k]);
                W.push_back(wp[k]); Wu.push_back(wds[k]); Wv.push_back(wdt[k]);
            }
            indptr[i + 1] = (int)indices.size();
        }
        return py::make_tuple(to_int(indptr), to_int(indices), to_dbl(W), to_dbl(Wu), to_dbl(Wv));
    }

private:
    int nCtrl_ = 0, nRef_ = 0, nLoc_ = 0, nPtex_ = 0;
    Packed ref_, loc_;
    std::unique_ptr<Far::TopologyRefiner> refiner_;
    std::unique_ptr<Far::PatchTable const> patchTable_;
    std::unique_ptr<Far::PatchMap const> patchMap_;
};

PYBIND11_MODULE(_osd_cc, m) {
    m.doc() = "Catmull-Clark limit evaluation via OpenSubdiv patch basis";
    py::class_<CCLimitCore>(m, "CCLimitCore")
        .def(py::init<IntArr, IntArr, int, IntArr, DblArr, int, int>(),
             py::arg("face_counts"), py::arg("face_verts"), py::arg("n_verts"),
             py::arg("crease_pairs"), py::arg("crease_weights"),
             py::arg("boundary") = 2, py::arg("isolation") = 3)
        .def_property_readonly("n_ctrl", &CCLimitCore::n_ctrl)
        .def_property_readonly("n_ptex", &CCLimitCore::n_ptex)
        .def_property_readonly("n_points", &CCLimitCore::n_points)
        .def("stencils", &CCLimitCore::stencils)
        .def("eval", &CCLimitCore::eval, py::arg("ptex"), py::arg("s"), py::arg("t"));
}
