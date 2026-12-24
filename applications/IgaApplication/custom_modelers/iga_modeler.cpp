//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//


// System includes
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <unordered_map>

// Project includes
#include "iga_modeler.h"
#include "custom_conditions/coupling_nitsche_condition.h"
#include "custom_conditions/support_nitsche_condition.h"
#include "spatial_containers/bins_dynamic.h"
#include "geometries/brep_curve_on_surface.h"
#include "geometries/coupling_geometry.h"
#include "geometries/brep_surface.h"


namespace Kratos
{
// Helper functions for the corner terms of the Nitsche conditions
namespace
{
    using CornerBrepCurveType = BrepCurveOnSurface<PointerVector<Node>, false, PointerVector<Point>>;

    using CornerBrepSurfaceType = BrepSurface<PointerVector<Node>, false, PointerVector<Point>>;

    array_1d<double, 3> CurveMidpoint(const CornerBrepCurveType* pCurve)
    {
        const NurbsInterval interval = pCurve->DomainInterval();
        array_1d<double, 3> local = ZeroVector(3), point = ZeroVector(3);
        local[0] = 0.5 * (interval.MinParameter() + interval.MaxParameter());
        pCurve->GlobalCoordinates(point, local);
        return point;
    }

    // Midpoints of all curves with a Support or Coupling Nitsche condition. Curves are compared by their midpoints,
    // since the same edge can exist as an edge and as a trimming curve.
    std::vector<array_1d<double, 3>> ConstrainedCurves(ModelPart& rRoot)
    {
        std::vector<array_1d<double, 3>> midpoints;
        std::set<const CornerBrepCurveType*> curves;
        for (auto& r_condition : rRoot.Conditions()) {
            if (dynamic_cast<SupportNitscheCondition*>(&r_condition) != nullptr) {
                const auto* p = dynamic_cast<const CornerBrepCurveType*>(&r_condition.GetGeometry().GetGeometryParent(0));
                if (p != nullptr) curves.insert(p);
            }
            else if (dynamic_cast<CouplingNitscheCondition*>(&r_condition) != nullptr) {
                for (IndexType part = 0; part < 2; ++part) {
                    const auto* p = dynamic_cast<const CornerBrepCurveType*>(
                        &r_condition.GetGeometry().GetGeometryPart(part).GetGeometryParent(0));
                    if (p != nullptr) curves.insert(p);
                }
            }
        }
        for (const auto* p : curves) midpoints.push_back(CurveMidpoint(p));
        return midpoints;
    }

    // Midpoints of the curves with a Support Nitsche condition.
    std::vector<array_1d<double, 3>> SupportCurves(ModelPart& rRoot)
    {
        std::vector<array_1d<double, 3>> midpoints;
        std::set<const CornerBrepCurveType*> curves;
        for (auto& r_condition : rRoot.Conditions())
            if (dynamic_cast<SupportNitscheCondition*>(&r_condition) != nullptr) {
                const auto* p = dynamic_cast<const CornerBrepCurveType*>(&r_condition.GetGeometry().GetGeometryParent(0));
                if (p != nullptr) curves.insert(p);
            }
        for (const auto* p : curves) midpoints.push_back(CurveMidpoint(p));
        return midpoints;
    }

    // Tangent (parameter space) of the other boundary curve of the same surface that ends at rPoint.
    // Returns false if this curve is not unique or is one of the curves rConstrained.
    bool FindFreeEdgeTangent(
        ModelPart& rCadModelPart,
        const CornerBrepCurveType* pOwn,
        const array_1d<double, 3>& rPoint,
        const std::vector<array_1d<double, 3>>& rConstrained,
        array_1d<double, 3>& rTangent,
        const double Tolerance)
    {
        const auto p_surface_own = pOwn->pGetGeometryPart(Geometry<Node>::BACKGROUND_GEOMETRY_INDEX);
        std::vector<const CornerBrepCurveType*> curves;
        for (auto& r_geom : rCadModelPart.GetRootModelPart().Geometries()) {
            if (const auto* p_curve = dynamic_cast<const CornerBrepCurveType*>(&r_geom))
                curves.push_back(p_curve);
            else if (const auto* p_brep_surface = dynamic_cast<const CornerBrepSurfaceType*>(&r_geom)) {
                for (const auto* p_loops : {&p_brep_surface->GetOuterLoops(), &p_brep_surface->GetInnerLoops()})
                    for (IndexType l = 0; l < p_loops->size(); ++l)
                        for (IndexType c = 0; c < (*p_loops)[l].size(); ++c)
                            curves.push_back((*p_loops)[l][c].get());
            }
        }

        const array_1d<double, 3> mid_own = CurveMidpoint(pOwn);
        std::vector<array_1d<double, 3>> found_mid;
        const CornerBrepCurveType* p_free = nullptr;
        double t_free = 0.0;
        for (const auto* p_curve : curves) {
            if (p_curve->pGetGeometryPart(Geometry<Node>::BACKGROUND_GEOMETRY_INDEX) != p_surface_own) continue;
            const array_1d<double, 3> mid = CurveMidpoint(p_curve);
            if (norm_2(mid - mid_own) < Tolerance) continue; // own curve
            bool duplicate = false;
            for (const auto& r_m : found_mid) duplicate = duplicate || norm_2(r_m - mid) < Tolerance;
            if (duplicate) continue;
            const NurbsInterval interval = p_curve->DomainInterval();
            for (const double t_end : {interval.MinParameter(), interval.MaxParameter()}) {
                array_1d<double, 3> local = ZeroVector(3), point = ZeroVector(3);
                local[0] = t_end;
                p_curve->GlobalCoordinates(point, local);
                if (norm_2(point - rPoint) < Tolerance) {
                    p_free = p_curve; t_free = t_end; found_mid.push_back(mid);
                    break;
                }
            }
        }
        if (found_mid.size() > 1)
            KRATOS_WARNING("IgaModeler") << "ambiguous adjacent edge at an unpaired corner - corner term omitted." << std::endl;
        if (found_mid.size() != 1) return false;
        for (const auto& r_m : rConstrained)
            if (norm_2(r_m - found_mid[0]) < Tolerance) return false; // not free

        Geometry<Node>::GeometriesArrayType quadrature_geometries;
        Geometry<Node>::IntegrationPointsArrayType integration_points(1);
        integration_points[0] = IntegrationPoint<3>(t_free, 0.0, 0.0, 0.0);
        IntegrationInfo integration_info = p_free->GetDefaultIntegrationInfo();
        const_cast<CornerBrepCurveType*>(p_free)->CreateQuadraturePointGeometries(
            quadrature_geometries, 2, integration_points, integration_info);
        rTangent = ZeroVector(3);
        quadrature_geometries(0)->Calculate(LOCAL_TANGENT, rTangent);
        return true;
    }

    // Adds pNew to the same sub model parts as the condition with TemplateId.
    bool AddLikeTemplate(ModelPart& rPart, IndexType TemplateId, Condition::Pointer pNew)
    {
        bool added_below = false;
        for (auto& r_sub : rPart.SubModelParts())
            if (r_sub.HasCondition(TemplateId))
                added_below = AddLikeTemplate(r_sub, TemplateId, pNew) || added_below;
        if (!added_below) rPart.AddCondition(pNew);
        return true;
    }

    // Curve parameter of the end of pCurve at rPoint, NaN if the curve does not end there.
    double CurveEndAt(const CornerBrepCurveType* pCurve, const array_1d<double, 3>& rPoint, const double Tolerance)
    {
        const NurbsInterval interval = pCurve->DomainInterval();
        for (const double t_end : {interval.MinParameter(), interval.MaxParameter()}) {
            array_1d<double, 3> local = ZeroVector(3), point = ZeroVector(3);
            local[0] = t_end;
            pCurve->GlobalCoordinates(point, local);
            if (norm_2(point - rPoint) < Tolerance) return t_end;
        }
        return std::numeric_limits<double>::quiet_NaN();
    }
} // namespace

    ///@name Stages
    ///@{

    void IgaModeler::SetupModelPart()
    {
        KRATOS_ERROR_IF_NOT(mParameters.Has("cad_model_part_name"))
            << "Missing \"cad_model_part\" section" << std::endl;
        ModelPart& cad_model_part = mpModel->GetModelPart(mParameters["cad_model_part_name"].GetString());
        KRATOS_ERROR_IF_NOT(mParameters.Has("analysis_model_part_name"))
            << "Missing \"analysis_model_part_name\" section" << std::endl;
        ModelPart& analysis_model_part = mpModel->GetModelPart(mParameters["analysis_model_part_name"].GetString());

        const std::string& rDataFileName = mParameters.Has("physics_file_name")
            ? mParameters["physics_file_name"].GetString()
            : "physics.iga.json";

        const Parameters iga_physics_parameters = ReadParamatersFile(rDataFileName);

        CreateIntegrationDomain(
            cad_model_part,
            analysis_model_part,
            iga_physics_parameters);
    }

    ///@}

    void IgaModeler::CreateIntegrationDomain(
        ModelPart& rCadModelPart,
        ModelPart& rModelPart,
        const Parameters rParameters) const
    {
        KRATOS_ERROR_IF_NOT(rParameters.Has("element_condition_list"))
            << "Missing \"element_condition_list\" section" << std::endl;

        KRATOS_ERROR_IF_NOT(rParameters["element_condition_list"].IsArray())
            << "\"element_condition_list\" needs to be an array." << std::endl;

        for (SizeType i = 0; i < rParameters["element_condition_list"].size(); ++i)
        {
            CreateIntegrationDomainPerUnit(
                rCadModelPart,
                rModelPart,
                rParameters["element_condition_list"][i]);
        }

        // corner terms of the Nitsche conditions
        IdentifyCouplingCorners(rCadModelPart, rModelPart);
        IdentifySupportCorners(rCadModelPart, rModelPart);
    }

    // Corner terms at the ends of the interfaces
    void IgaModeler::IdentifyCouplingCorners(
        ModelPart& rCadModelPart,
        ModelPart& rModelPart) const
    {
        struct CornerCandidate
        {
            Condition::Pointer pCondition;
            array_1d<double, 3> Point;
        };

        // coupling conditions of each interface, sorted by master curve
        using BrepCurveType = BrepCurveOnSurface<PointerVector<Node>, false, PointerVector<Point>>;
        std::unordered_map<const BrepCurveType*, std::vector<std::pair<double, Condition*>>> conditions_per_curve;

        ModelPart& r_root_model_part = rModelPart.GetRootModelPart();
        for (auto& r_condition : r_root_model_part.Conditions())
        {
            auto* p_coupling_condition = dynamic_cast<CouplingNitscheCondition*>(&r_condition);
            if (p_coupling_condition == nullptr) continue;

            const auto& r_geometry_master = p_coupling_condition->GetGeometry().GetGeometryPart(0);
            const auto* p_brep_master = dynamic_cast<const BrepCurveType*>(
                &r_geometry_master.GetGeometryParent(0));
            if (p_brep_master == nullptr) continue;

            const double own_t = r_geometry_master.IntegrationPoints()[0][0];
            conditions_per_curve[p_brep_master].emplace_back(own_t, &r_condition);
        }

        const auto constrained_curves = ConstrainedCurves(r_root_model_part);
        IndexType max_condition_id = 0;
        for (const auto& r_condition : r_root_model_part.Conditions())
            max_condition_id = std::max<IndexType>(max_condition_id, r_condition.Id());

        // candidates: both ends of each interface, represented by the condition closest to the end
        std::vector<CornerCandidate> candidates;
        for (auto& item : conditions_per_curve)
        {
            const BrepCurveType* p_brep_master = item.first;
            auto& conditions = item.second;

            const auto min_it = std::min_element(conditions.begin(), conditions.end(),
                [](const auto& a, const auto& b){ return a.first < b.first; });
            const auto max_it = std::max_element(conditions.begin(), conditions.end(),
                [](const auto& a, const auto& b){ return a.first < b.first; });

            const NurbsInterval domain_interval = p_brep_master->DomainInterval();

            array_1d<double, 3> point_t0 = ZeroVector(3);
            array_1d<double, 3> local_t0 = ZeroVector(3);
            local_t0[0] = domain_interval.MinParameter();
            p_brep_master->GlobalCoordinates(point_t0, local_t0);
            candidates.push_back({min_it->second, point_t0});

            // a curve with a single condition represents only its first end
            if (max_it->second != min_it->second) {
                array_1d<double, 3> point_t1 = ZeroVector(3);
                array_1d<double, 3> local_t1 = ZeroVector(3);
                local_t1[0] = domain_interval.MaxParameter();
                p_brep_master->GlobalCoordinates(point_t1, local_t1);
                candidates.push_back({max_it->second, point_t1});
            }
        }

        if (candidates.size() < 2) return;

        using PointType = Node;
        using PointVector = std::vector<PointType::Pointer>;
        using PointIterator = PointVector::iterator;
        using DistanceVector = std::vector<double>;
        using DistanceIterator = DistanceVector::iterator;
        using DynamicBins = BinsDynamic<3, PointType, PointVector, PointType::Pointer, PointIterator, DistanceIterator>;

        PointVector points(candidates.size());
        for (SizeType i = 0; i < candidates.size(); ++i) {
            points[i] = Kratos::make_intrusive<PointType>(
                i + 1, candidates[i].Point[0], candidates[i].Point[1], candidates[i].Point[2]);
        }

        DynamicBins bins(points.begin(), points.end());
        const double tolerance = 1.0e-6;
        const SizeType max_results = 10;

        // quadrature point with weight zero at the curve parameter T
        auto make_point_geometry = [](const BrepCurveType* pBrep, const double T) {
            GeometriesArrayType geoms;
            typename Geometry<Node>::IntegrationPointsArrayType ips(1);
            ips[0] = IntegrationPoint<3>(T, 0.0, 0.0, 0.0); // weight 0
            IntegrationInfo info = pBrep->GetDefaultIntegrationInfo();
            const_cast<BrepCurveType*>(pBrep)->CreateQuadraturePointGeometries(geoms, 4, ips, info);
            return geoms(0);
        };

        // Interface end on a free edge of both patches: condition with weight zero at the end of the interface, with the
        // tangents of the free edges (TANGENT_XI: master, TANGENT_ETA: slave).
        auto create_end_condition = [&](const SizeType I) {
            Condition* p_template = candidates[I].pCondition.get();
            const auto* p_brep_m = dynamic_cast<const BrepCurveType*>(
                &p_template->GetGeometry().GetGeometryPart(0).GetGeometryParent(0));
            const auto* p_brep_s = dynamic_cast<const BrepCurveType*>(
                &p_template->GetGeometry().GetGeometryPart(1).GetGeometryParent(0));
            if (p_brep_m == nullptr || p_brep_s == nullptr) return;
            const double t_m = CurveEndAt(p_brep_m, candidates[I].Point, tolerance);
            const double t_s = CurveEndAt(p_brep_s, candidates[I].Point, tolerance);
            array_1d<double, 3> tangent_m, tangent_s;
            if (std::isnan(t_m) || std::isnan(t_s)
                || !FindFreeEdgeTangent(rCadModelPart, p_brep_m, candidates[I].Point, constrained_curves, tangent_m, tolerance)
                || !FindFreeEdgeTangent(rCadModelPart, p_brep_s, candidates[I].Point, constrained_curves, tangent_s, tolerance))
                return;

            auto p_geometry = Kratos::make_shared<CouplingGeometry<Node>>(
                make_point_geometry(p_brep_m, t_m), make_point_geometry(p_brep_s, t_s));
            Condition::Pointer p_new = p_template->Create(
                ++max_condition_id, p_geometry, p_template->pGetProperties());
            p_new->Set(p_template->GetFlags());
            p_new->SetValue(TANGENT_XI, tangent_m);
            p_new->SetValue(TANGENT_ETA, tangent_s);
            AddLikeTemplate(r_root_model_part, p_template->Id(), p_new);
        };

        // Junction of N >= 3 patches, or corner of two interfaces between the same two patches (N = 2):
        // one condition with weight zero for each pair of patches, with the factor 1/N (JUNCTION_VALENCE = N).
        // Pairs without a common interface get no point penalty. All patches are assumed to have the same material.
        std::vector<char> handled(candidates.size(), 0);
        std::vector<const BrepCurveType*> support_breps;
        for (auto& r_condition : r_root_model_part.Conditions())
            if (dynamic_cast<SupportNitscheCondition*>(&r_condition) != nullptr)
                if (const auto* p = dynamic_cast<const BrepCurveType*>(&r_condition.GetGeometry().GetGeometryParent(0)))
                    if (std::find(support_breps.begin(), support_breps.end(), p) == support_breps.end())
                        support_breps.push_back(p);
        for (SizeType i = 0; i < candidates.size(); ++i)
        {
            if (handled[i]) continue;
            PointVector results(max_results);
            DistanceVector distances(max_results);
            const SizeType number_of_results = bins.SearchInRadius(
                *points[i], tolerance, results.begin(), distances.begin(), max_results);
            std::vector<SizeType> group;
            for (SizeType r = 0; r < number_of_results; ++r) group.push_back(results[r]->Id() - 1);

            struct JunctionPatch { const void* pSurface; const BrepCurveType* pBrep; double T; array_1d<double, 3> Tangent; };
            std::vector<JunctionPatch> patches;
            for (const SizeType g : group)
                for (IndexType part = 0; part < 2; ++part) {
                    const auto* p_brep = dynamic_cast<const BrepCurveType*>(
                        &candidates[g].pCondition->GetGeometry().GetGeometryPart(part).GetGeometryParent(0));
                    if (p_brep == nullptr) continue;
                    const void* p_surface = p_brep->pGetGeometryPart(Geometry<Node>::BACKGROUND_GEOMETRY_INDEX).get();
                    bool known = false;
                    for (const auto& r_p : patches) known = known || r_p.pSurface == p_surface;
                    if (!known) patches.push_back({p_surface, p_brep, CurveEndAt(p_brep, candidates[i].Point, tolerance), ZeroVector(3)});
                }
            const bool two_curve_corner = patches.size() == 2 && group.size() >= 2;
            if (patches.size() < 3 && !two_curve_corner) continue;
            for (const SizeType g : group) handled[g] = 1;

            bool on_dirichlet = false;
            for (const auto* p_s : support_breps) on_dirichlet = on_dirichlet || !std::isnan(CurveEndAt(p_s, candidates[i].Point, tolerance));
            if (on_dirichlet) {
                KRATOS_WARNING("IgaModeler::IdentifyCouplingCorners") << "junction of " << patches.size()
                    << " patches on a Dirichlet edge - interface corner terms omitted (support corners only)." << std::endl;
                continue;
            }
            bool ok = true;
            const std::vector<array_1d<double, 3>> no_constraint;
            for (auto& r_p : patches)
                ok = ok && !std::isnan(r_p.T) && FindFreeEdgeTangent(rCadModelPart, r_p.pBrep, candidates[i].Point, no_constraint, r_p.Tangent, tolerance);
            if (!ok) {
                KRATOS_WARNING("IgaModeler::IdentifyCouplingCorners") << "junction of " << patches.size()
                    << " patches: adjacent curves not unique - corner terms omitted." << std::endl;
                continue;
            }
            const int valence = static_cast<int>(patches.size());
            // surface of one side of the interface g
            auto candidate_surface = [&](const SizeType g, const IndexType part) -> const void* {
                const auto* p_brep = dynamic_cast<const BrepCurveType*>(
                    &candidates[g].pCondition->GetGeometry().GetGeometryPart(part).GetGeometryParent(0));
                return p_brep == nullptr ? nullptr : p_brep->pGetGeometryPart(Geometry<Node>::BACKGROUND_GEOMETRY_INDEX).get();
            };
            for (SizeType a = 0; a < patches.size(); ++a)
                for (SizeType b = a + 1; b < patches.size(); ++b) {
                    // a pair with a common interface uses the model part of this interface (stabilization factor)
                    Condition* p_template = candidates[i].pCondition.get();
                    for (const SizeType g : group) {
                        const void* s0 = candidate_surface(g, 0);
                        const void* s1 = candidate_surface(g, 1);
                        if ((s0 == patches[a].pSurface && s1 == patches[b].pSurface)
                            || (s0 == patches[b].pSurface && s1 == patches[a].pSurface)) {
                            p_template = candidates[g].pCondition.get();
                            break;
                        }
                    }
                    auto p_geometry = Kratos::make_shared<CouplingGeometry<Node>>(
                        make_point_geometry(patches[a].pBrep, patches[a].T), make_point_geometry(patches[b].pBrep, patches[b].T));
                    Condition::Pointer p_new = p_template->Create(++max_condition_id, p_geometry, p_template->pGetProperties());
                    p_new->Set(p_template->GetFlags());
                    p_new->SetValue(TANGENT_XI, patches[a].Tangent);
                    p_new->SetValue(TANGENT_ETA, patches[b].Tangent);
                    p_new->SetValue(JUNCTION_VALENCE, valence);
                    AddLikeTemplate(r_root_model_part, p_template->Id(), p_new);
                }
        }

        // remaining interface ends
        for (SizeType i = 0; i < candidates.size(); ++i)
        {
            if (handled[i]) continue;

            PointVector results(max_results);
            DistanceVector distances(max_results);
            const SizeType number_of_results = bins.SearchInRadius(
                *points[i], tolerance, results.begin(), distances.begin(), max_results);

            std::vector<SizeType> matches;
            for (SizeType r = 0; r < number_of_results; ++r) {
                const SizeType matched_index = results[r]->Id() - 1;
                if (matched_index != i) matches.push_back(matched_index);
            }

            if (!matches.empty()) {
                KRATOS_WARNING("IgaModeler::IdentifyCouplingCorners")
                    << "Coupling condition " << candidates[i].pCondition->Id()
                    << ": several interface ends of a patch coupled to itself - corner term omitted." << std::endl;
            }
            else {
                create_end_condition(i);
            }
        }
    }

    // Corner terms at the ends of the Dirichlet edges
    void IgaModeler::IdentifySupportCorners(
        ModelPart& rCadModelPart,
        ModelPart& rModelPart) const
    {
        using BrepCurveType = BrepCurveOnSurface<PointerVector<Node>, false, PointerVector<Point>>;
        struct CornerCandidate
        {
            Condition::Pointer pCondition;
            array_1d<double, 3> Point;
            const BrepCurveType* pBrep;
        };

        std::unordered_map<const BrepCurveType*, std::vector<std::pair<double, Condition*>>> conditions_per_curve;

        ModelPart& r_root_model_part = rModelPart.GetRootModelPart();
        for (auto& r_condition : r_root_model_part.Conditions())
        {
            auto* p_support_condition = dynamic_cast<SupportNitscheCondition*>(&r_condition);
            if (p_support_condition == nullptr) continue;

            const auto& r_geometry = p_support_condition->GetGeometry();
            const auto* p_brep = dynamic_cast<const BrepCurveType*>(
                &r_geometry.GetGeometryParent(0));
            if (p_brep == nullptr) continue;

            const double own_t = r_geometry.IntegrationPoints()[0][0];
            conditions_per_curve[p_brep].emplace_back(own_t, &r_condition);
        }

        // curves with a support condition; a free edge and an interface are both valid neighbours of a Dirichlet edge
        const auto constrained_curves = SupportCurves(r_root_model_part);

        // The corner term is evaluated at the corner itself: a condition with weight zero is created at both ends
        // of each Dirichlet edge.
        IndexType max_condition_id = 0;
        for (const auto& r_condition : r_root_model_part.Conditions())
            max_condition_id = std::max<IndexType>(max_condition_id, r_condition.Id());

        auto create_corner_condition = [&](const BrepCurveType* pBrep, Condition* pTemplate, const double T) {
            GeometriesArrayType quadrature_geometries;
            typename Geometry<Node>::IntegrationPointsArrayType integration_points(1);
            integration_points[0] = IntegrationPoint<3>(T, 0.0, 0.0, 0.0); // weight 0
            IntegrationInfo integration_info = pBrep->GetDefaultIntegrationInfo();
            const_cast<BrepCurveType*>(pBrep)->CreateQuadraturePointGeometries(
                quadrature_geometries, 4, integration_points, integration_info);
            Condition::Pointer p_new = pTemplate->Create(
                ++max_condition_id, quadrature_geometries(0), pTemplate->pGetProperties());
            p_new->Set(pTemplate->GetFlags());
            AddLikeTemplate(r_root_model_part, pTemplate->Id(), p_new);
            return p_new;
        };

        std::vector<CornerCandidate> candidates;
        for (auto& item : conditions_per_curve)
        {
            const BrepCurveType* p_brep = item.first;
            auto& conditions = item.second;

            const auto min_it = std::min_element(conditions.begin(), conditions.end(),
                [](const auto& a, const auto& b){ return a.first < b.first; });

            const NurbsInterval domain_interval = p_brep->DomainInterval();

            array_1d<double, 3> point_t0 = ZeroVector(3);
            array_1d<double, 3> local_t0 = ZeroVector(3);
            local_t0[0] = domain_interval.MinParameter();
            p_brep->GlobalCoordinates(point_t0, local_t0);
            candidates.push_back({create_corner_condition(p_brep, min_it->second, local_t0[0]), point_t0, p_brep});

            array_1d<double, 3> point_t1 = ZeroVector(3);
            array_1d<double, 3> local_t1 = ZeroVector(3);
            local_t1[0] = domain_interval.MaxParameter();
            p_brep->GlobalCoordinates(point_t1, local_t1);
            candidates.push_back({create_corner_condition(p_brep, min_it->second, local_t1[0]), point_t1, p_brep});
        }

        if (candidates.size() < 2) return;

        using PointType = Node;
        using PointVector = std::vector<PointType::Pointer>;
        using PointIterator = PointVector::iterator;
        using DistanceVector = std::vector<double>;
        using DistanceIterator = DistanceVector::iterator;
        using DynamicBins = BinsDynamic<3, PointType, PointVector, PointType::Pointer, PointIterator, DistanceIterator>;

        PointVector points(candidates.size());
        for (SizeType i = 0; i < candidates.size(); ++i) {
            points[i] = Kratos::make_intrusive<PointType>(
                i + 1, candidates[i].Point[0], candidates[i].Point[1], candidates[i].Point[2]);
        }

        DynamicBins bins(points.begin(), points.end());
        const double tolerance = 1.0e-6;
        const SizeType max_results = 10;

        for (SizeType i = 0; i < candidates.size(); ++i)
        {
            if (candidates[i].pCondition->Has(NEIGHBOUR_CONDITIONS)) continue;

            PointVector results(max_results);
            DistanceVector distances(max_results);
            const SizeType number_of_results = bins.SearchInRadius(
                *points[i], tolerance, results.begin(), distances.begin(), max_results);

            // two Dirichlet edges form a corner only if they belong to the same surface
            std::vector<SizeType> matches;
            const auto* p_surface_i = candidates[i].pBrep->pGetGeometryPart(Geometry<Node>::BACKGROUND_GEOMETRY_INDEX).get();
            for (SizeType r = 0; r < number_of_results; ++r) {
                const SizeType matched_index = results[r]->Id() - 1;
                if (matched_index == i) continue;
                if (candidates[matched_index].pBrep->pGetGeometryPart(Geometry<Node>::BACKGROUND_GEOMETRY_INDEX).get() != p_surface_i) continue;
                matches.push_back(matched_index);
            }

            if (matches.size() == 1) {
                const SizeType j = matches[0];
                candidates[i].pCondition->SetValue(
                    NEIGHBOUR_CONDITIONS, GlobalPointersVector<Condition>({candidates[j].pCondition}));
                candidates[j].pCondition->SetValue(
                    NEIGHBOUR_CONDITIONS, GlobalPointersVector<Condition>({candidates[i].pCondition}));
            }
            else if (matches.size() > 1) {
                KRATOS_WARNING("IgaModeler::IdentifySupportCorners")
                    << "Support condition " << candidates[i].pCondition->Id()
                    << " has " << matches.size() << " candidate corner neighbours (3+-way "
                    << "junction) - not supported yet, leaving unpaired." << std::endl;
            }
            else {
                // corner of a Dirichlet edge with a free edge or an interface: store the tangent of this curve
                array_1d<double, 3> free_tangent;
                if (FindFreeEdgeTangent(rCadModelPart, candidates[i].pBrep, candidates[i].Point,
                                        constrained_curves, free_tangent, tolerance))
                    candidates[i].pCondition->SetValue(LOCAL_TANGENT, free_tangent);
            }
        }
    }

    void IgaModeler::CreateIntegrationDomainPerUnit(
        ModelPart& rCadModelPart,
        ModelPart& rModelPart,
        const Parameters rParameters) const
    {
        KRATOS_ERROR_IF_NOT(rParameters.Has("iga_model_part"))
            << "\"iga_model_part\" need to be specified." << std::endl;

        KRATOS_ERROR_IF_NOT(rParameters.Has("parameters"))
            << "\"parameters\" need to be specified." << std::endl;

        std::string sub_model_part_name = rParameters["iga_model_part"].GetString();

        ModelPart& sub_model_part = rModelPart.HasSubModelPart(sub_model_part_name)
            ? rModelPart.GetSubModelPart(sub_model_part_name)
            : rModelPart.CreateSubModelPart(sub_model_part_name);

        // Generate the list of geometries, which are needed, here.
        GeometriesArrayType geometry_list;
        GetCadGeometryList(geometry_list, rCadModelPart, rParameters);

        if (!rParameters.Has("geometry_type")) {
            CreateQuadraturePointGeometries(
                geometry_list, sub_model_part, rParameters["parameters"], std::string{});
        }
        else {
            std::string geometry_type = rParameters["geometry_type"].GetString();
            if (geometry_type == "GeometrySurfaceNodes"
                || geometry_type == "GeometrySurfaceVariationNodes"
                || geometry_type == "GeometryCurveNodes"
                || geometry_type == "GeometryCurveVariationNodes") {
                GetPointsAt(geometry_list, geometry_type, rParameters["parameters"], sub_model_part);
            }
            else {
                CreateQuadraturePointGeometries(
                    geometry_list, sub_model_part, rParameters["parameters"], geometry_type);
            }
        }
        KRATOS_INFO_IF("CreateIntegrationDomainElementCondition", mEchoLevel > 3)
            << "Creation of elements/ conditions finished in: " << sub_model_part << std::endl;
    }

    void IgaModeler::CreateQuadraturePointGeometries(
        GeometriesArrayType& rGeometryList,
        ModelPart& rModelPart,
        const Parameters rParameters,
        std::string GeometryType) const
    {
        KRATOS_ERROR_IF_NOT(rParameters.Has("type"))
            << "\"type\" need to be specified." << std::endl;
        std::string type = rParameters["type"].GetString();
        KRATOS_ERROR_IF_NOT(rParameters.Has("name"))
            << "\"name\" need to be specified." << std::endl;
        std::string name = rParameters["name"].GetString();

        SizeType shape_function_derivatives_order = 1;
        if (rParameters.Has("shape_function_derivatives_order")) {
            shape_function_derivatives_order = rParameters["shape_function_derivatives_order"].GetInt();
        }
        else {
            KRATOS_INFO_IF("CreateQuadraturePointGeometries", mEchoLevel > 4)
                << "shape_function_derivatives_order is not provided and thus being considered as 1. " << std::endl;
        }

        std::string quadrature_method = rParameters.Has("quadrature_method")
            ? rParameters["quadrature_method"].GetString()
            : "GAUSS";

        // Integration of trimmed knot spans
        using TrimmingMethod = IntegrationInfo::TrimmingMethod;
        const std::map<std::string, TrimmingMethod> trimming_methods = {
            {"ruled", TrimmingMethod::RULED},
            {"gaussgreen", TrimmingMethod::GAUSS_GREEN},
            {"kim", TrimmingMethod::KIM},
            {"agip", TrimmingMethod::AGIP},
            {"triangulation", TrimmingMethod::TRIANGULATION},
            {"agip_original", TrimmingMethod::AGIP_ORIGINAL},
            {"triangulation_original", TrimmingMethod::TRIANGULATION_ORIGINAL}};
        const std::string trimming_method = rParameters.Has("trimming_method")
            ? rParameters["trimming_method"].GetString()
            : "ruled";
        KRATOS_ERROR_IF(trimming_methods.find(trimming_method) == trimming_methods.end())
            << "\"trimming_method\": \"" << trimming_method << "\" is not available. Available options are \"ruled\", \"gaussgreen\", "
            << "\"kim\", \"agip\", \"triangulation\", \"agip_original\" and \"triangulation_original\"." << std::endl;
        const bool compress_trimmed_integration_points = rParameters.Has("compress_trimmed_integration_points")
            ? rParameters["compress_trimmed_integration_points"].GetBool()
            : false;

        KRATOS_INFO_IF("CreateQuadraturePointGeometries", mEchoLevel > 0)
            << "Creating " << name << "s of type: " << type
            << " for " << rGeometryList.size() << " geometries"
            << " in " << rModelPart.Name() << "-SubModelPart." << std::endl;

        for (SizeType i = 0; i < rGeometryList.size(); ++i)
        {
            GeometriesArrayType geometries;
            IntegrationInfo integration_info = rGeometryList[i].GetDefaultIntegrationInfo();
            for (IndexType i = 0; i < integration_info.LocalSpaceDimension(); ++i) {
                if (quadrature_method == "GAUSS") {
                    integration_info.SetQuadratureMethod(0, IntegrationInfo::QuadratureMethod::GAUSS);
                }
                else if (quadrature_method == "GRID") {
                    integration_info.SetQuadratureMethod(0, IntegrationInfo::QuadratureMethod::GRID);
                }
                else {
                    KRATOS_INFO("CreateQuadraturePointGeometries") << "Quadrature method: " << quadrature_method
                        << " is not available. Available options are \"GAUSS\" and \"GRID\". Default quadrature method is being considered." << std::endl;
                }
            }

            integration_info.SetTrimmingMethod(trimming_methods.at(trimming_method));
            integration_info.SetCompressTrimmedIntegrationPoints(compress_trimmed_integration_points);

            if (rParameters.Has("number_of_integration_points_per_span")) {
                for (IndexType i = 0; i < integration_info.LocalSpaceDimension(); ++i) {
                    integration_info.SetNumberOfIntegrationPointsPerSpan(i, rParameters["number_of_integration_points_per_span"].GetInt());
                }
            }

            if (GeometryType == "SurfaceEdge"
                && rGeometryList[i].GetGeometryType() == GeometryData::KratosGeometryType::Kratos_Coupling_Geometry)
            {
                rGeometryList[i].GetGeometryPart(0).CreateQuadraturePointGeometries(
                    geometries, shape_function_derivatives_order, integration_info);
            }
            else
            {
                rGeometryList[i].CreateQuadraturePointGeometries(
                    geometries, shape_function_derivatives_order, integration_info);
            }

            KRATOS_INFO_IF("CreateQuadraturePointGeometries", mEchoLevel > 1)
                << geometries.size() << " quadrature point geometries have been created." << std::endl;

            if (type == "element" || type == "Element") {
                SizeType id = 1;
                if (rModelPart.GetRootModelPart().Elements().size() > 0)
                    id = rModelPart.GetRootModelPart().Elements().back().Id() + 1;

                this->CreateElements(
                    geometries.ptr_begin(), geometries.ptr_end(),
                    rModelPart, name, id, PropertiesPointerType());
            }
            else if (type == "condition" || type == "Condition") {
                SizeType id = 1;
                if (rModelPart.GetRootModelPart().Conditions().size() > 0)
                    id = rModelPart.GetRootModelPart().Conditions().back().Id() + 1;

                this->CreateConditions(
                    geometries.ptr_begin(), geometries.ptr_end(),
                    rModelPart, name, id, PropertiesPointerType());
            }
            else {
                KRATOS_ERROR << "\"type\" does not exist: " << type
                    << ". Possible types are \"element\" and \"condition\"." << std::endl;
            }
        }
    }

    ///@}
    ///@name CAD functionalities
    ///@{

    void IgaModeler::GetCadGeometryList(
        GeometriesArrayType& rGeometryList,
        ModelPart& rModelPart,
        const Parameters rParameters) const
    {
        if (rParameters.Has("brep_id")) {
            rGeometryList.push_back(rModelPart.pGetGeometry(rParameters["brep_id"].GetInt()));
        }
        if (rParameters.Has("brep_ids")) {
            for (SizeType i = 0; i < rParameters["brep_ids"].size(); ++i) {
                rGeometryList.push_back(rModelPart.pGetGeometry(rParameters["brep_ids"][i].GetInt()));
            }
        }
        if (rParameters.Has("brep_name")) {
            rGeometryList.push_back(rModelPart.pGetGeometry(rParameters["brep_name"].GetString()));
        }
        if (rParameters.Has("brep_names")) {
            for (SizeType i = 0; i < rParameters["brep_names"].size(); ++i) {
                rGeometryList.push_back(rModelPart.pGetGeometry(rParameters["brep_names"][i].GetString()));
            }
        }

        KRATOS_ERROR_IF(rGeometryList.size() == 0)
            << "Empty geometry list. Either \"brep_id\", \"brep_ids\", \"brep_name\" or \"brep_names\" are the possible options." << std::endl;
    }

    ///@}
    ///@name Generate Elements and Conditions
    ///@{

    void IgaModeler::CreateElements(
        typename GeometriesArrayType::ptr_iterator rGeometriesBegin,
        typename GeometriesArrayType::ptr_iterator rGeometriesEnd,
        ModelPart& rModelPart,
        std::string& rElementName,
        SizeType& rIdCounter,
        PropertiesPointerType pProperties) const
    {
        KRATOS_ERROR_IF(!KratosComponents<Element>::Has(rElementName))
            << rElementName << " not registered." << std::endl;

        const Element& rReferenceElement = KratosComponents<Element>::Get(rElementName);

        ElementsContainerType new_element_list;

        KRATOS_INFO_IF("CreateElements", mEchoLevel > 2)
            << "Creating elements of type " << rElementName
            << " in " << rModelPart.Name() << "-SubModelPart." << std::endl;

        for (auto it = rGeometriesBegin; it != rGeometriesEnd; ++it)
        {
            new_element_list.push_back(
                rReferenceElement.Create(rIdCounter, (*it), pProperties));
            for (SizeType i = 0; i < (*it)->size(); ++i) {
                rModelPart.AddNode((*it)->pGetPoint(i));
            }
            rIdCounter++;
        }

        rModelPart.AddElements(new_element_list.begin(), new_element_list.end());
    }

    void IgaModeler::CreateConditions(
        typename GeometriesArrayType::ptr_iterator rGeometriesBegin,
        typename GeometriesArrayType::ptr_iterator rGeometriesEnd,
        ModelPart& rModelPart,
        std::string& rConditionName,
        SizeType& rIdCounter,
        PropertiesPointerType pProperties) const
    {
        const Condition& rReferenceCondition = KratosComponents<Condition>::Get(rConditionName);

        ModelPart::ConditionsContainerType new_condition_list;

        KRATOS_INFO_IF("CreateConditions", mEchoLevel > 2)
            << "Creating conditions of type " << rConditionName
            << " in " << rModelPart.Name() << "-SubModelPart." << std::endl;

        for (auto it = rGeometriesBegin; it != rGeometriesEnd; ++it)
        {
            new_condition_list.push_back(
                rReferenceCondition.Create(rIdCounter, (*it), pProperties));
            for (SizeType i = 0; i < (*it)->size(); ++i) {
                rModelPart.AddNode((*it)->pGetPoint(i));
            }
            rIdCounter++;
        }

        rModelPart.AddConditions(new_condition_list.begin(), new_condition_list.end());
    }

    /// Reads in a json formatted file and returns its KratosParameters instance.
    Parameters IgaModeler::ReadParamatersFile(
        const std::string& rDataFileName) const
    {
        // Check if rDataFileName ends with ".cad.json" and add it if needed.
        const std::string data_file_name = (rDataFileName.compare(rDataFileName.size() - 9, 9, ".iga.json") != 0)
            ? rDataFileName + ".iga.json"
            : rDataFileName;

        std::ifstream infile(data_file_name);
        KRATOS_ERROR_IF_NOT(infile.good()) << "Physics fil: "
            << data_file_name << " cannot be found." << std::endl;
        KRATOS_INFO_IF("ReadParamatersFile", mEchoLevel > 3)
            << "Reading file: \"" << data_file_name << "\"" << std::endl;

        std::stringstream buffer;
        buffer << infile.rdbuf();

        return Parameters(buffer.str());
    }

    ///@}
    ///@name Get Points at Boundaries
    ///@{

    /// Searches points at boundaries of nurbs geometries.
    void IgaModeler::GetPointsAt(
        GeometriesArrayType& rGeometryList,
        const std::string& rGeometryType,
        const Parameters rParameters,
        ModelPart& rModelPart) const
    {
        for (auto& geom : rGeometryList) {

            // local_coordinates 0->Beginn
            //                   1->End
            //                  -1->All nodes in this dimension
            Vector local_coordinates = rParameters["local_parameters"].GetVector();

            auto p_background_geometry = geom.pGetGeometryPart(GeometryType::BACKGROUND_GEOMETRY_INDEX);

            if (rGeometryType == "GeometryCurveNodes") {
                KRATOS_DEBUG_ERROR_IF(geom.LocalSpaceDimension() != 1) << "Geometry #" << geom.Id()
                    << " needs to have a dimension of 1 for type GeometryCurveNodes. LocalSpaceDimension: " << geom.LocalSpaceDimension()
                    << ". Geometry" << geom << std::endl;

                SizeType number_of_cps = p_background_geometry->size();

                IndexType t_start = 0;
                IndexType t_end = number_of_cps;

                if (local_coordinates[0] >= 0) {
                    t_start = local_coordinates[0] * (number_of_cps - 1);
                    t_end = local_coordinates[0] * (number_of_cps - 1) + 1;
                }

                for (IndexType i = t_start; i < t_end; ++i) {
                    rModelPart.AddNode(p_background_geometry->pGetPoint(i));
                }
            }
            else if (rGeometryType == "GeometryCurveVariationNodes") {
                KRATOS_DEBUG_ERROR_IF(geom.LocalSpaceDimension() != 1) << "Geometry #" << geom.Id()
                    << " needs to have a dimension of 1 for type GeometryCurveVariationNodes. LocalSpaceDimension: " << geom.LocalSpaceDimension()
                    << ". Geometry" << geom << std::endl;

                SizeType number_of_cps = p_background_geometry->size();

                KRATOS_ERROR_IF(number_of_cps < 3)
                    << "GetPointsAt: Not enough control points to get second row of nodes."
                    << std::endl;

                if (local_coordinates[0] == 0) {
                    rModelPart.AddNode(p_background_geometry->pGetPoint(1));
                }
                else if (local_coordinates[0] == 1) {
                    rModelPart.AddNode(p_background_geometry->pGetPoint(number_of_cps - 1));
                }
                else {
                    KRATOS_ERROR << "GetPointsAt: GeometrySurfaceVariationNodes and local coordinates: " << local_coordinates[0]
                        << " is no available option. Only 0 and 1 are possible with this combination." << std::endl;
                }
            }
            else if (rGeometryType == "GeometrySurfaceNodes"
                || rGeometryType == "GeometrySurfaceVariationNodes") {
                KRATOS_DEBUG_ERROR_IF(geom.LocalSpaceDimension() != 2) << "Geometry #" << geom.Id()
                    << " needs to have a dimension of 2 for type " << rGeometryType << ". LocalSpaceDimension: "
                    << geom.LocalSpaceDimension() << ". Geometry" << geom << std::endl;

                SizeType number_of_cps_u = geom.PointsNumberInDirection(0);
                SizeType number_of_cps_v = geom.PointsNumberInDirection(1);

                IndexType u_start = 0;
                IndexType u_end = number_of_cps_u;
                IndexType v_start = 0;
                IndexType v_end = number_of_cps_v;

                if (rGeometryType == "GeometrySurfaceNodes") {
                    if (local_coordinates[0] >= 0) {
                        u_start = local_coordinates[0] * (number_of_cps_u - 1);
                        u_end = local_coordinates[0] * (number_of_cps_u - 1) + 1;
                    }
                    if (local_coordinates[1] >= 0) {
                        v_start = local_coordinates[1] * (number_of_cps_v - 1);
                        v_end = local_coordinates[1] * (number_of_cps_v - 1) + 1;
                    }
                }
                else if (rGeometryType == "GeometrySurfaceVariationNodes") {
                    if (local_coordinates[0] == 0) {
                        u_start = 1;
                        u_end = 2;
                    }
                    if (local_coordinates[0] == 1) {
                        u_start = number_of_cps_u - 2;
                        u_end = number_of_cps_u - 1;
                    }
                    if (local_coordinates[1] == 0) {
                        v_start = 1;
                        v_end = 2;
                    }
                    if (local_coordinates[1] == 1) {
                        v_start = number_of_cps_v - 2;
                        v_end = number_of_cps_v - 1;
                    }
                }

                for (IndexType i = u_start; i < u_end; ++i) {
                    for (IndexType j = v_start; j < v_end; ++j) {
                        rModelPart.AddNode(p_background_geometry->pGetPoint(i + j * number_of_cps_u));
                    }
                }
            }
        }
    }

    ///@}
}
