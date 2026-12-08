//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Nicolò Antonelli

// System includes
#include <cmath>
#include <fstream>

// External includes

// Project includes
#include "custom_modelers/multipatch_modeler.h"
#include "iga_application_variables.h"
#include "custom_processes/patch_intersection_process.h"
#include "custom_processes/ref_patch_coupling_process.h"
#include "geometries/nurbs_curve_geometry.h"
#include "includes/node.h"
#include "containers/pointer_vector.h"

namespace Kratos
{

namespace
{
using RectangleType = MultipatchModeler::RectangleType;

constexpr std::size_t U_MIN = 0;
constexpr std::size_t U_MAX = 1;
constexpr std::size_t V_MIN = 2;
constexpr std::size_t V_MAX = 3;

Parameters GetSbmGeometryParameters(const Parameters& rParameters, const bool IsGapSbm = false)
{
    Parameters parameters = rParameters.Clone();
    if (parameters.Has("lower_point_uvw")) {
        parameters.RemoveValue("lower_point_uvw");
    }
    if (parameters.Has("upper_point_uvw")) {
        parameters.RemoveValue("upper_point_uvw");
    }
    if (IsGapSbm) {
        if (parameters.Has("lambda_inner")) {
            parameters.RemoveValue("lambda_inner");
        }
        if (parameters.Has("lambda_outer")) {
            parameters.RemoveValue("lambda_outer");
        }
    }
    return parameters;
}

enum class GeometryModelerType
{
    Sbm,
    GapSbm
};

ModelPart& GetOrCreateModelPartByName(Model& rModel, const std::string& rName)
{
    if (rModel.HasModelPart(rName)) {
        return rModel.GetModelPart(rName);
    }

    const auto dot_pos = rName.find('.');
    if (dot_pos == std::string::npos) {
        return rModel.CreateModelPart(rName);
    }

    // Create root model part, then submodelparts along the dotted path.
    const std::string root_name = rName.substr(0, dot_pos);
    ModelPart& r_root = rModel.HasModelPart(root_name)
        ? rModel.GetModelPart(root_name)
        : rModel.CreateModelPart(root_name);

    ModelPart* p_current = &r_root;
    std::size_t start = dot_pos + 1;
    while (start < rName.size()) {
        const std::size_t next_dot = rName.find('.', start);
        const std::string token = rName.substr(start, next_dot - start);
        if (!token.empty()) {
            p_current = p_current->HasSubModelPart(token)
                ? &p_current->GetSubModelPart(token)
                : &p_current->CreateSubModelPart(token);
        }
        if (next_dot == std::string::npos) break;
        start = next_dot + 1;
    }

    return *p_current;
}

GeometryModelerType GetGeometryModelerType(const Parameters& rParameters)
{
    if (rParameters.Has("geometry_modeler_type") && rParameters["geometry_modeler_type"].IsString()) {
        const std::string t = rParameters["geometry_modeler_type"].GetString();
        if (t == "gap-sbm" || t == "gap_sbm" || t == "gapsbm") {
            return GeometryModelerType::GapSbm;
        }
    }
    return GeometryModelerType::Sbm;
}

void ConfigureGapSbmParams(Parameters& rParams)
{
    // Keep an explicit ProjectParameters value so the mesh setup is editable
    // from the input file. Fall back to a small import sample only when absent.
    if (!rParams.Has("number_initial_points_if_importing_nurbs")) {
        rParams.AddEmptyValue("number_initial_points_if_importing_nurbs").SetInt(2);
    }
    // Mark parameters as coming from multipatch workflow
    if (rParams.Has("use_for_multipatch")) {
        rParams["use_for_multipatch"].SetBool(true);
    } else {
        rParams.AddEmptyValue("use_for_multipatch").SetBool(true);
    }
}

void EnsureGapKeyFromBase(Parameters& rGapParams, const Parameters& rGeometryBase, const std::string& rKey)
{
    if (!rGapParams.Has(rKey) && rGeometryBase.Has(rKey)) {
        rGapParams.AddValue(rKey, rGeometryBase[rKey]);
    }
}

void SetOrAddIntValue(Parameters& rParams, const std::string& rKey, const int Value)
{
    if (rParams.Has(rKey)) {
        rParams[rKey].SetInt(Value);
    } else {
        rParams.AddEmptyValue(rKey).SetInt(Value);
    }
}

void SetOrAddDoubleValue(Parameters& rParams, const std::string& rKey, const double Value)
{
    if (rParams.Has(rKey)) {
        rParams[rKey].SetDouble(Value);
    } else {
        rParams.AddEmptyValue(rKey).SetDouble(Value);
    }
}

void SetOrAddStringValue(Parameters& rParams, const std::string& rKey, const std::string& rValue)
{
    if (rParams.Has(rKey)) {
        rParams[rKey].SetString(rValue);
    } else {
        rParams.AddEmptyValue(rKey).SetString(rValue);
    }
}

int GetMinimumDegree(const Vector& rDegrees)
{
    KRATOS_ERROR_IF(rDegrees.size() == 0)
        << "MultipatchModeler: polynomial_order array is empty." << std::endl;

    int min_degree = static_cast<int>(rDegrees[0]);
    for (IndexType i = 1; i < rDegrees.size(); ++i) {
        min_degree = std::min(min_degree, static_cast<int>(rDegrees[i]));
    }
    return min_degree;
}

int GetMinimumDegree(const std::vector<int>& rDegrees)
{
    KRATOS_ERROR_IF(rDegrees.empty())
        << "MultipatchModeler: polynomial_order array is empty." << std::endl;

    int min_degree = rDegrees[0];
    for (std::size_t i = 1; i < rDegrees.size(); ++i) {
        min_degree = std::min(min_degree, rDegrees[i]);
    }
    return min_degree;
}

RectangleType ClipRectangle(const RectangleType& rRectangle, const RectangleType& rBounds)
{
    RectangleType result;
    result[U_MIN] = std::max(rRectangle[U_MIN], rBounds[U_MIN]);
    result[U_MAX] = std::min(rRectangle[U_MAX], rBounds[U_MAX]);
    result[V_MIN] = std::max(rRectangle[V_MIN], rBounds[V_MIN]);
    result[V_MAX] = std::min(rRectangle[V_MAX], rBounds[V_MAX]);
    return result;
}

bool HasPositiveArea(const RectangleType& rRectangle)
{
    return (rRectangle[U_MAX] - rRectangle[U_MIN] > 0.0) &&
           (rRectangle[V_MAX] - rRectangle[V_MIN] > 0.0);
}

std::string RectangleToString(const RectangleType& rRectangle)
{
    std::ostringstream buffer;
    buffer << "[" << rRectangle[U_MIN] << ", " << rRectangle[U_MAX]
           << "] x [" << rRectangle[V_MIN] << ", " << rRectangle[V_MAX] << "]";
    return buffer.str();
}

void SetDefaultSbmProjectionType(Parameters& rAnalysisParameters)
{
    if (!rAnalysisParameters.Has("element_condition_list") ||
        !rAnalysisParameters["element_condition_list"].IsArray()) {
        return;
    }

    Parameters condition_list = rAnalysisParameters["element_condition_list"];
    for (IndexType i = 0; i < condition_list.size(); ++i) {
        Parameters condition = condition_list[i];
        if (!condition.Has("sbm_parameters") || !condition["sbm_parameters"].IsSubParameter()) {
            continue;
        }

        Parameters sbm_parameters = condition["sbm_parameters"];
        if (!sbm_parameters.Has("projection_type")) {
            sbm_parameters.AddEmptyValue("projection_type").SetString("analytical");
        }
    }
}

} // namespace


void MultipatchModeler::SetupModelPart()
{
    auto& r_parameters = mParameters;

    Parameters geometry_base;
    Parameters analysis_base;
    std::vector<std::string> analysis_target_submodel_parts;
    std::unordered_map<std::string, std::vector<std::string>> condition_name_to_model_parts;

    // Centralized validation, logging, subdivision, and global corners write.
    ModelPart& r_model_part = InitializeSetup(
        r_parameters,
        geometry_base,
        analysis_base,
        analysis_target_submodel_parts,
        condition_name_to_model_parts);

    SetDefaultSbmProjectionType(analysis_base);

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 0)
        << "SetupModelPart begin for model_part_name='"
        << r_parameters["model_part_name"].GetString() << "'" << std::endl;

    // If no geometry parameters were provided, the original code returns early.
    const bool has_geometry_params =
        r_parameters.Has("geometry_parameters") &&
        r_parameters["geometry_parameters"].Has("model_part_name");
    if (!has_geometry_params) {
        KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 0)
            << "No geometry_parameters provided; skipping geometry generation." << std::endl;
        return;
    }

    // Select coupling type from project parameters: "body-fitted" (default) or "gap-sbm"
    bool body_fitted_coupling = true; // default
    bool no_immersed_loop = false;
    if (mParameters.Has("coupling_type") && mParameters["coupling_type"].IsString()) {
        const std::string coupling_type = mParameters["coupling_type"].GetString();
        if (coupling_type == "gap-sbm" || coupling_type == "gap_sbm" || coupling_type == "gapsbm") {
            body_fitted_coupling = false;
        } else if (coupling_type == "solo-gap-sbm" || coupling_type == "solo_gap_sbm" || coupling_type == "sologapsbm") {
            body_fitted_coupling = false;
            no_immersed_loop = true;
        }
        else {
            body_fitted_coupling = true;
        }
    }

    const bool use_gap_sbm_geometry_modeler =
        (GetGeometryModelerType(mParameters) == GeometryModelerType::GapSbm);

    const std::string prefix = r_parameters["child_patch_prefix"].GetString();
    ModelPart& r_parent_model_part = r_model_part;

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 0)
        << "Coupling type: " << (body_fitted_coupling ? "body-fitted" : "gap-sbm")
        << " | geometry_modeler_type: " << (use_gap_sbm_geometry_modeler ? "gap-sbm" : "sbm")
        << " | child_patch_prefix: '" << prefix << "'" << std::endl;


    // check if there are immersed boundaries
    std::string skin_model_part_inner_initial_name = "****not_defined";
    std::string skin_model_part_outer_initial_name = "****not_defined";
    if (geometry_base.Has("skin_model_part_inner_initial_name"))
        skin_model_part_inner_initial_name = geometry_base["skin_model_part_inner_initial_name"].GetString();
    if (geometry_base.Has("skin_model_part_outer_initial_name")) 
        skin_model_part_outer_initial_name = geometry_base["skin_model_part_outer_initial_name"].GetString();

    const bool is_immersed_inner = mpModel->HasModelPart(skin_model_part_inner_initial_name);
    const bool is_immersed_outer = mpModel->HasModelPart(skin_model_part_outer_initial_name);

    const std::string refinement_boundary = r_parameters["refinement_boundary"].GetString();
    KRATOS_ERROR_IF(refinement_boundary != "auto" && refinement_boundary != "inner" && refinement_boundary != "outer")
        << "MultipatchModeler: refinement_boundary must be 'auto', 'inner' or 'outer'." << std::endl;
    KRATOS_ERROR_IF(!body_fitted_coupling && refinement_boundary == "auto" &&
                    is_immersed_inner && is_immersed_outer)
        << "MultipatchModeler: both inner and outer skins are present; "
        << "set refinement_boundary to 'inner' or 'outer'." << std::endl;
    KRATOS_ERROR_IF(!body_fitted_coupling && refinement_boundary == "inner" && !is_immersed_inner)
        << "MultipatchModeler: inner refinement requires the initial inner skin." << std::endl;
    KRATOS_ERROR_IF(!body_fitted_coupling && refinement_boundary == "outer" && !is_immersed_outer)
        << "MultipatchModeler: outer refinement requires the initial outer skin." << std::endl;
    const bool refine_inner = refinement_boundary == "inner" ||
        (refinement_boundary == "auto" && is_immersed_inner);
    const bool refine_outer = refinement_boundary == "outer" ||
        (refinement_boundary == "auto" && !is_immersed_inner && is_immersed_outer);
    
    if (!body_fitted_coupling) {
        KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 0)
            << "Entering GAP-SBM coupling path." << std::endl;
        // Refinement patch
        //----------------------------------------------------------------------------------------------------------------------------------------------
        Parameters patch_geometry_refinement_patch = geometry_base.Clone();
        if (patch_geometry_refinement_patch.Has("align_surrogate_with_base_knot_spans") &&
            patch_geometry_refinement_patch["align_surrogate_with_base_knot_spans"].GetBool()) {
            if (patch_geometry_refinement_patch.Has("base_number_of_knot_spans")) {
                patch_geometry_refinement_patch["base_number_of_knot_spans"].SetVector(
                    geometry_base["number_of_knot_spans"].GetVector());
            } else {
                patch_geometry_refinement_patch.AddEmptyValue("base_number_of_knot_spans")
                    .SetVector(geometry_base["number_of_knot_spans"].GetVector());
            }
        }
        // Remove GAP-SBM specific keys from the generic patch geometry,
        // so that when used with NurbsGeometryModelerSbm (e.g. for refinement patch),
        // it doesn't carry GAP-only options.

        if (!use_gap_sbm_geometry_modeler)
        {
            const std::array<const char*, 6> gap_only_keys = {
                "gap_approximation_order",
                "number_internal_divisions",
                "gap_relative_tolerance_for_subdivisions",
                "gap_sbm_type",
                "gap_element_name",
                "gap_interface_condition_name"
            };
            for (const char* key : gap_only_keys) {
                if (patch_geometry_refinement_patch.Has(key)) {
                    patch_geometry_refinement_patch.RemoveValue(key);
                }
            }
        } else{
            const auto& r_refinement_regions = r_parameters["refinement_regions"];
            KRATOS_ERROR_IF(r_refinement_regions.size() == 0)
                << "MultipatchModeler: gap-sbm refinement patch requested but refinement_regions is empty." << std::endl;

            const Parameters& r_refinement_region = r_refinement_regions[0];
            int gap_approximation_order = GetMinimumDegree(
                patch_geometry_refinement_patch["polynomial_order"].GetVector());
            if (r_refinement_region.Has("polynomial_order")) {
                gap_approximation_order = GetMinimumDegree(
                    r_refinement_region["polynomial_order"].GetVector());
            }

            int number_internal_divisions = gap_approximation_order;
            if (r_refinement_region.Has("number_internal_divisions")) {
                number_internal_divisions = r_refinement_region["number_internal_divisions"].GetInt();
            }

            SetOrAddIntValue(
                patch_geometry_refinement_patch,
                "number_internal_divisions",
                number_internal_divisions);
            SetOrAddIntValue(
                patch_geometry_refinement_patch,
                "gap_approximation_order",
                gap_approximation_order);

            if (r_refinement_region.Has("gap_relative_tolerance_for_subdivisions")) {
                SetOrAddDoubleValue(
                    patch_geometry_refinement_patch,
                    "gap_relative_tolerance_for_subdivisions",
                    r_refinement_region["gap_relative_tolerance_for_subdivisions"].GetDouble());
            }
        }  

        // One between inner and outer must be true
        std::string skin_model_part_inner_initial_name = "****not_defined";
        std::string skin_model_part_outer_initial_name = "****not_defined";
        if (patch_geometry_refinement_patch.Has("skin_model_part_inner_initial_name"))
            skin_model_part_inner_initial_name = patch_geometry_refinement_patch["skin_model_part_inner_initial_name"].GetString();
        if (patch_geometry_refinement_patch.Has("skin_model_part_outer_initial_name")) 
            skin_model_part_outer_initial_name = patch_geometry_refinement_patch["skin_model_part_outer_initial_name"].GetString();

        // A refinement patch receives only the physical skin being refined.
        // The other physical skin remains in geometry_base for the base patch.
        const char* excluded_skin = refine_inner ? "skin_model_part_outer_initial_name"
                                                : "skin_model_part_inner_initial_name";
        if (patch_geometry_refinement_patch.Has(excluded_skin)) {
            patch_geometry_refinement_patch.RemoveValue(excluded_skin);
        }
        if (refine_inner) {
            if (!patch_geometry_refinement_patch.Has("create_surr_outer_from_surr_inner"))
                patch_geometry_refinement_patch.AddEmptyValue("create_surr_outer_from_surr_inner");
            patch_geometry_refinement_patch["create_surr_outer_from_surr_inner"].SetBool(true);
        } else if (refine_outer) {
            if (!patch_geometry_refinement_patch.Has("create_surr_inner_from_surr_outer"))
                patch_geometry_refinement_patch.AddEmptyValue("create_surr_inner_from_surr_outer");
            patch_geometry_refinement_patch["create_surr_inner_from_surr_outer"].SetBool(true);
        }

        // for only coupling (STUPID)
        if (no_immersed_loop) {
            if (patch_geometry_refinement_patch.Has("skin_model_part_inner_initial_name")) {
                patch_geometry_refinement_patch.RemoveValue("skin_model_part_inner_initial_name");
            }
            if (patch_geometry_refinement_patch.Has("create_surr_outer_from_surr_inner")) {
                patch_geometry_refinement_patch["create_surr_outer_from_surr_inner"].SetBool(false);
            } else {
                patch_geometry_refinement_patch.AddEmptyValue("create_surr_outer_from_surr_inner").SetBool(false);
            }
            // Ensure initial outer skin model part matches the inner one
            const std::string inner_initial_mp_name = "initial_skin_model_part_in";
            const std::string outer_initial_mp_name = "initial_skin_model_part_out";
            if (mpModel->HasModelPart(inner_initial_mp_name)) {
                ModelPart& r_immersed_initial = mpModel->GetModelPart(inner_initial_mp_name);
                ModelPart& r_outer_initial = mpModel->HasModelPart(outer_initial_mp_name)
                    ? mpModel->GetModelPart(outer_initial_mp_name)
                    : mpModel->CreateModelPart(outer_initial_mp_name);

                r_outer_initial.Geometries().clear();

                r_outer_initial.AddGeometries(
                    r_immersed_initial.GeometriesBegin(),
                    r_immersed_initial.GeometriesEnd());
            }  
        } 

        // Call NurbsGeometryModelerSbm for the refinement patch 
        if (mSubdomains.size() > 1) {
            const auto& ref_rect = mSubdomains[1];
            // Inside it calls the NurbsGeometryModelerSbm and the IgaModeler
            ProcessRefPatch(ref_rect, patch_geometry_refinement_patch, analysis_base, r_parent_model_part, prefix);
        }
    
    }


    // Base domain
    //------------------------------------------------------------------------------------------------------------------------------------------
    // Process only the base domain patch with SBM and the just-created inner skin

    // Create skin_coupling_model_part initial loops:
    // - inner: union of refinement rectangles
    // - outer: base rectangle
    const std::string skin_name = mParameters["skin_coupling_model_part_name"].GetString();
    const std::string immersed_initial_name = skin_name + "_initial";
    
    // Build inner loop:
    // - body-fitted: from refinement regions (rectangular loops)
    // - GAP-SBM: from refinement patch surrogate outer as NURBS curves
    ModelPart* p_immersed_initial = nullptr;
    if (body_fitted_coupling) {
        p_immersed_initial = &CreateSkinCouplingModelPartForRefinements(immersed_initial_name);
    } else {
        if (refine_inner)
            p_immersed_initial = &CreateSkinInnerInitialFromRefinementSurrogateOuter(immersed_initial_name);
        else if (refine_outer)
            p_immersed_initial = &CreateSkinOuterInitialFromRefinementSurrogateInner(immersed_initial_name);
        else 
            KRATOS_ERROR << "::[MultipatchModeler]:: Simoultaneous inner/outer loop not implemented." << std::endl;
    }
    ModelPart& r_immersed_initial = *p_immersed_initial;




    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "Built inner initial skin '" << immersed_initial_name << "' with "
        << r_immersed_initial.NumberOfConditions() << " conditions." << std::endl;

    // Note: do NOT set coupling skin names on geometry_base.
    // Base patch will use these names directly in its local patch_geometry.


    /// Process base domain Patch
    const std::string patch_suffix = prefix + std::to_string(1); // Patch naming 
    ModelPart& r_patch_model_part = r_parent_model_part.HasSubModelPart(patch_suffix)
        ? r_parent_model_part.GetSubModelPart(patch_suffix)
        : r_parent_model_part.CreateSubModelPart(patch_suffix);
    const std::string patch_full_name = r_patch_model_part.FullName();

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "Processing base patch '" << patch_full_name << "'" << std::endl;

    if (mEchoLevel > 2) {
        KRATOS_INFO("MultipatchModeler") << "-- Created " << patch_full_name << std::endl;
    }

    // Clone base geometry parameters, scope to this patch
    Parameters patch_geometry = geometry_base.Clone();
    patch_geometry["model_part_name"].SetString(patch_full_name);

    // Replace only the refined physical skin with the coupling interface;
    // retain the other physical boundary on the base patch.
    const char* coupling_skin_key = refine_inner ? "skin_model_part_inner_initial_name"
                                                 : "skin_model_part_outer_initial_name";
    if (patch_geometry.Has(coupling_skin_key)) patch_geometry.RemoveValue(coupling_skin_key);
    if (patch_geometry.Has("skin_model_part_name")) patch_geometry.RemoveValue("skin_model_part_name");
    if (refine_inner || refine_outer)
        patch_geometry.AddEmptyValue(coupling_skin_key).SetString(immersed_initial_name);

    patch_geometry.AddEmptyValue("skin_model_part_name").SetString(skin_name);

    // Skin model parts are prepared in SetupModelPart; read skin name if present
    std::string sbm_skin_name_for_base;
    if (patch_geometry.Has("skin_model_part_name")) {
        sbm_skin_name_for_base = patch_geometry["skin_model_part_name"].GetString();
        KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
            << "SBM skin for base patch: '" << sbm_skin_name_for_base << "'" << std::endl;
    }

    // Decide SBM/body-fitted policy:
    // - Base (external) patch: use SBM if skin is provided and fully inside
    const bool has_skin_data = patch_geometry.Has("skin_model_part_name") &&
                               (patch_geometry.Has("skin_model_part_outer_initial_name") ||
                                patch_geometry.Has("skin_model_part_inner_initial_name"));

    bool skin_fully_inside = true;
    // For the moment only for inner boundaries
    if (patch_geometry.Has("skin_model_part_inner_initial_name")) {
        const std::string inner_skin_name = patch_geometry["skin_model_part_inner_initial_name"].GetString();
        // For base domain containment check use the base rectangle
        skin_fully_inside = IsSkinFullyInsidePatch(inner_skin_name, mBaseRect, geometry_base);
        KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 2)
            << "  Skin containment (inner='" << inner_skin_name << "'): "
            << (skin_fully_inside ? "inside" : "outside") << std::endl;
    }


    // enable SBM on base patch only
    bool use_sbm_for_this_patch = has_skin_data && skin_fully_inside;
    if (mEchoLevel > 2) {
        KRATOS_INFO("MultipatchModeler")
            << "Creating/Updating patch '" << patch_full_name << "' from subdomain "
            << RectangleToString(mBaseRect) << std::endl;
        KRATOS_INFO("MultipatchModeler")
            << "  Patch classification ....: " << (use_sbm_for_this_patch ? "SBM" : "body-fitted") << std::endl;
        if (!has_skin_data) {
            KRATOS_INFO("MultipatchModeler")
                << "  Note: missing skin_model_part definitions -> surrogate workflow disabled for base patch." << std::endl;
        }
    }
    

    // Prepare variables needed later regardless of coupling choice
    std::vector<ModelPart::IndexType> patch_geometry_ids_before;
    Parameters patch_geometry_for_sbm_coupling = patch_geometry.Clone();


    if (body_fitted_coupling) {
        if (use_gap_sbm_geometry_modeler) {
            KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
                << "Preparing GAP-SBM geometry for base patch '" << patch_full_name << "'" << std::endl;
            const auto prep = PreparePatchGeometryAndDataGapSbm(
                r_patch_model_part,
                patch_geometry,
                geometry_base,
                mBaseRect,
                use_sbm_for_this_patch,
                patch_full_name,
                true);

            patch_geometry_ids_before = prep.GeometryIdsBefore;
            patch_geometry_for_sbm_coupling = prep.PatchGeometryForSbmCoupling;
        } else {
            KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
                << "Preparing SBM geometry for base patch '" << patch_full_name << "'" << std::endl;
            // Prepare patch bounds, mappings, spans and per-patch values
            const auto prep = PreparePatchGeometryAndData(
                r_patch_model_part,
                patch_geometry,
                geometry_base,
                mBaseRect,
                use_sbm_for_this_patch,
                patch_full_name,
                true);

            patch_geometry_ids_before = prep.GeometryIdsBefore;
            patch_geometry_for_sbm_coupling = prep.PatchGeometryForSbmCoupling;

            // Generate geometry for this patch using the adjusted parameters
            {
                const Parameters geometry_parameters = GetSbmGeometryParameters(patch_geometry_for_sbm_coupling);
                NurbsGeometryModelerSbm geometry_modeler(*mpModel, geometry_parameters);
                geometry_modeler.SetupGeometryModel();
                geometry_modeler.PrepareGeometryModel();
                geometry_modeler.SetupModelPart();
            }
        }
    } else {
        KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
            << "Preparing GAP-SBM geometry for base patch '" << patch_full_name << "'" << std::endl;
        // GAP-SBM coupling path: prepare geometry and run GAP-SBM modeler inside helper
        const auto prep = PreparePatchGeometryAndDataGapSbm(
            r_patch_model_part,
            patch_geometry,
            geometry_base,
            mBaseRect,
            use_sbm_for_this_patch,
            patch_full_name,
            true);
        patch_geometry_ids_before = prep.GeometryIdsBefore;
        patch_geometry_for_sbm_coupling = prep.PatchGeometryForSbmCoupling;
        // Remove GAP-SBM specific keys from the generic patch geometry,
        // so that when used with NurbsGeometryModelerSbm (e.g. for refinement patch),
        // it doesn't carry GAP-only options.
        const std::array<const char*, 5> gap_only_keys = {
            "gap_approximation_order",
            "number_internal_divisions",
            "gap_sbm_type",
            "gap_element_name",
            "gap_interface_condition_name"
        };
        for (const char* key : gap_only_keys) {
            if (geometry_base.Has(key)) {
                geometry_base.RemoveValue(key);
            }
        }
        
    }

    Parameters patch_analysis = analysis_base.Clone();
    patch_analysis["analysis_model_part_name"].SetString(patch_full_name);

    // Rebuild element_condition_list for this patch:
    // - normalize iga_model_part names to patch scope
    // - for body-fitted patches: set brep_ids internal/external split

    if (patch_analysis.Has("element_condition_list") && patch_analysis["element_condition_list"].IsArray()) {
        Parameters condition_list = patch_analysis["element_condition_list"];
        Parameters reduced("[]");

        // --- keep elements as-is (ensure geometry_type)
        for (IndexType i = 0; i < condition_list.size(); ++i) {
            const Parameters e = condition_list[i];
            if (e.Has("type") && e["type"].IsString() && e["type"].GetString() == "element") {
                Parameters elem = e.Clone();
                if (!elem.Has("geometry_type")) elem.AddEmptyValue("geometry_type").SetString("GeometrySurface");
                reduced.Append(elem);
            }
        }

        if (is_immersed_outer) {
            patch_analysis["element_condition_list"] = reduced;
        } else {
        // --- pick ONE external and ONE internal template from the original list
        auto is_edge_cond = [](const Parameters& c)->bool {
            return c.Has("type") && c["type"].IsString() && c["type"].GetString() == "condition";
        };
        auto has_mp = [](const Parameters& c)->bool {
            return c.Has("iga_model_part") && c["iga_model_part"].IsString();
        };

        Parameters ext_tmpl, int_tmpl;
        bool has_ext = false, has_int = false;

        // First: prefer explicit boundary_role if provided ("external" or "internal")
        for (IndexType i = 0; i < condition_list.size(); ++i) {
            const Parameters c = condition_list[i];
            if (!is_edge_cond(c)) continue;
            if (c.Has("boundary_role") && c["boundary_role"].IsString()) {
                const std::string role = c["boundary_role"].GetString();
                if (!has_ext && role == "external") { ext_tmpl = c.Clone(); has_ext = true; }
                else if (!has_int && role == "internal") { int_tmpl = c.Clone(); has_int = true; }
            }
        }

        // Then: heuristic by name contains "outer/external" vs "inner/internal", else by first/second occurrence
        for (IndexType i = 0; i < condition_list.size(); ++i) {
            const Parameters c = condition_list[i];
            if (!is_edge_cond(c) || !has_mp(c)) continue;
            const std::string mp = c["iga_model_part"].GetString();
            if (!has_ext && (mp.find("outer") != std::string::npos || mp.find("external") != std::string::npos)) {
                ext_tmpl = c.Clone(); has_ext = true; continue;
            }
            if (!has_int && (mp.find("inner") != std::string::npos || mp.find("internal") != std::string::npos)) {
                int_tmpl = c.Clone(); has_int = true; continue;
            }
        }
        // positional fallback if keywords not found
        for (IndexType i = 0; (i < condition_list.size()) && (!has_ext || !has_int); ++i) {
            const Parameters c = condition_list[i];
            if (!is_edge_cond(c) || !has_mp(c)) continue;
            if (!has_ext) { ext_tmpl = c.Clone(); has_ext = true; }
            else if (!has_int) { int_tmpl = c.Clone(); has_int = true; }
        }
        if (!has_ext && !has_int) { patch_analysis["element_condition_list"] = reduced; /* nothing to add */ return; }
        if (!has_ext && has_int)  { ext_tmpl = int_tmpl.Clone(); has_ext = true; }
        if (!has_int && has_ext)  { int_tmpl = ext_tmpl.Clone(); has_int = true; }

        // --- classify edges once per patch (do NOT sort IDs, keep creation order)
        const auto is_close = [](double a, double b) {
            constexpr double tol = 1e-10;
            return std::abs(a - b) <= tol * (1.0 + std::max(std::abs(a), std::abs(b)));
        };
        // Retrieve current patch UVW bounds and base UVW bounds for edge classification
        const Vector patch_lower_uvw_class = patch_geometry["lower_point_uvw"].GetVector();
        const Vector patch_upper_uvw_class = patch_geometry["upper_point_uvw"].GetVector();
        const Vector base_lower_uvw_class  = geometry_base["lower_point_uvw"].GetVector();
        const Vector base_upper_uvw_class  = geometry_base["upper_point_uvw"].GetVector();

        const bool is_bottom_external = is_close(patch_lower_uvw_class[1], base_lower_uvw_class[1]);
        const bool is_top_external    = is_close(patch_upper_uvw_class[1], base_upper_uvw_class[1]);
        const bool is_right_external  = is_close(patch_upper_uvw_class[0], base_upper_uvw_class[0]);
        const bool is_left_external   = is_close(patch_lower_uvw_class[0], base_lower_uvw_class[0]);

        ModelPart::IndexType surface_id = 0;
        std::vector<ModelPart::IndexType> brep_ids;
        brep_ids.reserve(r_patch_model_part.NumberOfGeometries());
        for (const auto& r_geom : r_patch_model_part.Geometries()) {
            const int ws_dim = r_geom.WorkingSpaceDimension(); // 2 for surface, 1 for edge
            if (ws_dim >= 2 && surface_id == 0) { surface_id = r_geom.Id(); continue; }
            brep_ids.push_back(r_geom.Id());
        }

        std::vector<ModelPart::IndexType> external_ids, internal_ids;
        for (std::size_t edge_idx = 0; edge_idx < brep_ids.size(); ++edge_idx) {
            const auto id = brep_ids[edge_idx];
            bool ext = false;
            switch (edge_idx) {
                case 0: ext = is_bottom_external; break;
                case 1: ext = is_right_external;  break;
                case 2: ext = is_top_external;    break;
                case 3: ext = is_left_external;   break;
                default: ext = false;             break;
            }
            (ext ? external_ids : internal_ids).push_back(id);
        }

        const auto set_brep_ids = [](Parameters& p, const std::vector<ModelPart::IndexType>& ids){
            if (p.Has("brep_ids")) p.RemoveValue("brep_ids");
            if (!ids.empty()) {
                Vector v(static_cast<int>(ids.size()));
                for (std::size_t i = 0; i < ids.size(); ++i) v[i] = static_cast<double>(ids[i]);
                p.AddEmptyValue("brep_ids").SetVector(v);
            }
        };
        if (!external_ids.empty()) {
            Parameters ext = ext_tmpl.Clone();
            if (!ext.Has("geometry_type")) ext.AddEmptyValue("geometry_type").SetString("SurfaceEdge");
            // keep whatever condition "name" and order the external template specified
            set_brep_ids(ext, external_ids);
            reduced.Append(ext);
        }
        if (!internal_ids.empty()) {
            Parameters in = int_tmpl.Clone();
            if (!in.Has("geometry_type")) in.AddEmptyValue("geometry_type").SetString("SurfaceEdge");
            // keep internal template "name" and order (can differ from external)
            set_brep_ids(in, internal_ids);
        }
        patch_analysis["element_condition_list"] = reduced;
        }
        
    }

    // Run IGA modeler for this patch
    {
        // For SBM-base-patch, also inform IgaModelerSbm which skin to use
        if (use_sbm_for_this_patch) {
            if (!patch_analysis.Has("skin_model_part_name"))
                patch_analysis.AddEmptyValue("skin_model_part_name");
            if (!sbm_skin_name_for_base.empty())
                patch_analysis["skin_model_part_name"].SetString(sbm_skin_name_for_base);
        }

        KRATOS_INFO_IF("MultipatchModeler::  \n", mEchoLevel > 3)
            << patch_analysis << std::endl;
        IgaModelerSbm iga_modeler(*mpModel, patch_analysis);
        iga_modeler.SetupModelPart();
        KRATOS_INFO_IF("MultipatchModeler:: called IgaModelerSbm", mEchoLevel > 1) << std::endl;
    }


    if (body_fitted_coupling) {
        // REFINEMENT PATCH
        // --------------------------------------------------------------------------------------------------------------------------------------------
        // Create one simple refinement patch (body-fitted) if a refinement region exists
        if (mSubdomains.size() > 1) {
            const auto& ref_rect = mSubdomains[1];
            // Inside it calls the NurbsGeometryModelerSbm
            ProcessRefPatch(ref_rect, geometry_base, analysis_base, r_parent_model_part, prefix);
        }
        // Call the intersection process with matching echo level and requested coupling condition
        std::string coupling_condition_name = "";
        if (mParameters.Has("coupling_conditions_name") && mParameters["coupling_conditions_name"].IsString()) {
            coupling_condition_name = mParameters["coupling_conditions_name"].GetString();
        } else {
            KRATOS_ERROR << "MultipatchModeler: no coupling_conditions_name defined" << std::endl;
        }
        // TODO: extend to more than 1 ref region
        // For the multipatch layout (base + one refinement), build coupling only around the refinement patch
        if (mSubdomains.size() > 1) {
            RefPatchCouplingProcess ref_coupling_process(
                r_parent_model_part,
                static_cast<int>(mEchoLevel),
                1e-12,
                prefix,
                /*base_patch_index*/1,
                /*ref_patch_index*/2,
                coupling_condition_name);
            ref_coupling_process.Execute();
        }
    }

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 0)
        << "SetupModelPart end for model_part_name='"
        << r_parameters["model_part_name"].GetString() << "'" << std::endl;
    
}

void MultipatchModeler::ProcessRefPatch(
    const RectType& rect,
    const Parameters& geometry_base,
    const Parameters& analysis_base,
    ModelPart& r_parent_model_part,
    const std::string& prefix)
{
    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "ProcessRefPatch begin for rect " << RectangleToString(rect) << std::endl;

    const std::string patch_suffix = prefix + std::to_string(2);
    ModelPart& r_patch_model_part = r_parent_model_part.HasSubModelPart(patch_suffix)
        ? r_parent_model_part.GetSubModelPart(patch_suffix)
        : r_parent_model_part.CreateSubModelPart(patch_suffix);
    const std::string patch_full_name = r_patch_model_part.FullName();

    // Geometry parameters cloned and set to rect (body-fitted)
    Parameters patch_geometry = geometry_base.Clone();
    patch_geometry["model_part_name"].SetString(patch_full_name);

    Vector patch_lower_uvw = patch_geometry["lower_point_uvw"].GetVector();
    Vector patch_upper_uvw = patch_geometry["upper_point_uvw"].GetVector();
    patch_lower_uvw[0] = rect[U_MIN]; patch_upper_uvw[0] = rect[U_MAX];
    patch_lower_uvw[1] = rect[V_MIN]; patch_upper_uvw[1] = rect[V_MAX];
    patch_geometry["lower_point_uvw"].SetVector(patch_lower_uvw);
    patch_geometry["upper_point_uvw"].SetVector(patch_upper_uvw);

    const auto& base_lower_xyz = geometry_base["lower_point_xyz"].GetVector();
    const auto& base_upper_xyz = geometry_base["upper_point_xyz"].GetVector();
    const auto& base_lower_uvw = geometry_base["lower_point_uvw"].GetVector();
    const auto& base_upper_uvw = geometry_base["upper_point_uvw"].GetVector();
    const auto& base_spans    = geometry_base["number_of_knot_spans"].GetVector();
    const double base_u_length = base_upper_uvw[0] - base_lower_uvw[0];
    const double base_v_length = base_upper_uvw[1] - base_lower_uvw[1];

    Vector patch_lower_xyz = patch_geometry["lower_point_xyz"].GetVector();
    Vector patch_upper_xyz = patch_geometry["upper_point_xyz"].GetVector();
    const double u_fraction_min = (rect[U_MIN] - base_lower_uvw[0]) / base_u_length;
    const double u_fraction_max = (rect[U_MAX] - base_lower_uvw[0]) / base_u_length;
    const double v_fraction_min = (rect[V_MIN] - base_lower_uvw[1]) / base_v_length;
    const double v_fraction_max = (rect[V_MAX] - base_lower_uvw[1]) / base_v_length;
    patch_lower_xyz[0] = base_lower_xyz[0] + u_fraction_min * (base_upper_xyz[0] - base_lower_xyz[0]);
    patch_upper_xyz[0] = base_lower_xyz[0] + u_fraction_max * (base_upper_xyz[0] - base_lower_xyz[0]);
    patch_lower_xyz[1] = base_lower_xyz[1] + v_fraction_min * (base_upper_xyz[1] - base_lower_xyz[1]);
    patch_upper_xyz[1] = base_lower_xyz[1] + v_fraction_max * (base_upper_xyz[1] - base_lower_xyz[1]);
    patch_lower_xyz[2] = base_lower_xyz[2];
    patch_upper_xyz[2] = base_upper_xyz[2];
    patch_geometry["lower_point_xyz"].SetVector(patch_lower_xyz);
    patch_geometry["upper_point_xyz"].SetVector(patch_upper_xyz);

    // Determine if this ref patch should use SBM (skin exists and is fully inside rect)
    const bool has_skin_name = geometry_base.Has("skin_model_part_name");
    bool skin_name_ok = false;
    if (has_skin_name) {
        const std::string skin_name = geometry_base["skin_model_part_name"].GetString();
        if (mpModel->HasModelPart(skin_name)) {
            const ModelPart& r_skin = mpModel->GetModelPart(skin_name);
            skin_name_ok = (r_skin.NumberOfGeometries() > 0 || r_skin.NumberOfConditions() > 0);
        }
        if (!skin_name_ok && mEchoLevel > 0) {
            KRATOS_WARNING("MultipatchModeler")
                << "[RefPatch] skin_model_part_name '" << skin_name
                << "' not found or empty. Disabling SBM for ref patch." << std::endl;
        }
    }

    const bool inner_defined = geometry_base.Has("skin_model_part_inner_initial_name");
    const bool outer_defined = geometry_base.Has("skin_model_part_outer_initial_name");
    bool inner_ok = !inner_defined;
    bool outer_ok = !outer_defined;
    if (inner_defined) {
        const std::string inner_name = geometry_base["skin_model_part_inner_initial_name"].GetString();
        if (mpModel->HasModelPart(inner_name)) {
            const ModelPart& r_inner = mpModel->GetModelPart(inner_name);
            inner_ok = (r_inner.NumberOfGeometries() > 0 || r_inner.NumberOfConditions() > 0);
        } else {
            inner_ok = false;
        }
        if (!inner_ok && mEchoLevel > 0) {
            KRATOS_ERROR << "MultipatchModeler"
                << "[RefPatch] skin_model_part_inner_initial_name '" << inner_name
                << "' not found or empty. Disabling SBM for ref patch." << std::endl;
        }
    }
    if (outer_defined) {
        const std::string outer_name = geometry_base["skin_model_part_outer_initial_name"].GetString();
        if (mpModel->HasModelPart(outer_name)) {
            const ModelPart& r_outer = mpModel->GetModelPart(outer_name);
            outer_ok = (r_outer.NumberOfGeometries() > 0 || r_outer.NumberOfConditions() > 0);
        } else {
            outer_ok = false;
        }
        if (!outer_ok && mEchoLevel > 0) {
            KRATOS_ERROR << "MultipatchModeler"
                << "[RefPatch] skin_model_part_outer_initial_name '" << outer_name
                << "' not found or empty. Disabling SBM for ref patch." << std::endl;
        }
    }

    const bool has_skin_data = ((inner_defined && inner_ok) || (outer_defined && outer_ok));
    bool skin_fully_inside_ref = true;
    if (geometry_base.Has("skin_model_part_inner_initial_name")) {
        const std::string inner_skin_name = geometry_base["skin_model_part_inner_initial_name"].GetString();
        const bool inner_inside = IsSkinFullyInsidePatch(inner_skin_name, rect, geometry_base);
        KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 2)
            << "[RefPatch] Skin containment (inner='" << inner_skin_name << "'): "
            << (inner_inside ? "inside" : "outside") << std::endl;
        skin_fully_inside_ref = skin_fully_inside_ref && inner_inside;
    }
    if (geometry_base.Has("skin_model_part_outer_initial_name")) {
        const std::string outer_skin_name = geometry_base["skin_model_part_outer_initial_name"].GetString();
        const bool outer_inside = IsSkinFullyInsidePatch(outer_skin_name, rect, geometry_base);
        KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 2)
            << "[RefPatch] Skin containment (outer='" << outer_skin_name << "'): "
            << (outer_inside ? "inside" : "outside") << std::endl;
        skin_fully_inside_ref = skin_fully_inside_ref && outer_inside;
    }
    const bool use_sbm_for_ref_patch = has_skin_data && skin_fully_inside_ref;
    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "[RefPatch] use_sbm_for_ref_patch=" << (use_sbm_for_ref_patch ? "true" : "false")
        << " | has_skin_data=" << (has_skin_data ? "true" : "false") << std::endl;

    // If not using SBM, strip skin keys so body-fitted path is used
    if (!use_sbm_for_ref_patch) {
        if (patch_geometry.Has("skin_model_part_inner_initial_name")) patch_geometry.RemoveValue("skin_model_part_inner_initial_name");
        if (patch_geometry.Has("skin_model_part_outer_initial_name")) patch_geometry.RemoveValue("skin_model_part_outer_initial_name");
        if (patch_geometry.Has("skin_model_part_name")) patch_geometry.RemoveValue("skin_model_part_name");
    }

    // Proportional spans (baseline)
    Vector patch_spans = patch_geometry["number_of_knot_spans"].GetVector();
    const int base_span_u = static_cast<int>(base_spans[0]);
    const int base_span_v = static_cast<int>(base_spans[1]);
    const double u_ratio  = (rect[U_MAX] - rect[U_MIN]) / base_u_length;
    const double v_ratio  = (rect[V_MAX] - rect[V_MIN]) / base_v_length;
    patch_spans[0] = std::max(1, static_cast<int>(std::round(u_ratio * base_span_u)));
    patch_spans[1] = std::max(1, static_cast<int>(std::round(v_ratio * base_span_v)));

    const bool use_gap_sbm_geometry_modeler =
        (GetGeometryModelerType(mParameters) == GeometryModelerType::GapSbm);

    // Override from refinement_regions if a matching region is found
    auto rect_matches = [&](const RectType& r) -> bool {
        const double tol = 1e-12;
        return std::abs(r[U_MIN] - rect[U_MIN]) <= tol &&
               std::abs(r[U_MAX] - rect[U_MAX]) <= tol &&
               std::abs(r[V_MIN] - rect[V_MIN]) <= tol &&
               std::abs(r[V_MAX] - rect[V_MAX]) <= tol;
    };
    for (const auto& reg : mRefinementRegions) {
        if (!rect_matches(reg.Rectangle)) continue;
        if (reg.HasNumberOfKnotSpans && reg.NumberOfKnotSpans.size() >= 2) {
            patch_spans[0] = std::max(1, reg.NumberOfKnotSpans[0]);
            patch_spans[1] = std::max(1, reg.NumberOfKnotSpans[1]);
            KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
                << "[RefPatch] Using explicit spans from refinement_regions: ("
                << patch_spans[0] << ", " << patch_spans[1] << ")" << std::endl;
        }
        if (reg.HasPolynomialOrder && !reg.PolynomialOrder.empty()) {
            Parameters poly_param = patch_geometry["polynomial_order"].Clone();
            for (IndexType d = 0; d < poly_param.size() && d < reg.PolynomialOrder.size(); ++d) {
                poly_param.GetArrayItem(d).SetInt(reg.PolynomialOrder[d]);
            }
            patch_geometry["polynomial_order"] = poly_param;
            KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
                << "[RefPatch] Overriding polynomial_order from refinement_regions" << std::endl;
        }
        if (reg.HasOffsetForRefinementInPhysicalCoord) {
            SetOrAddDoubleValue(
                patch_geometry,
                "offset_for_refinement_in_physical_coord",
                reg.OffsetForRefinementInPhysicalCoord);
        }
        if (use_gap_sbm_geometry_modeler) {
            // Refinement patches always use the interpolation GAP-SBM construction.
            // This deliberately overrides the value inherited from
            // geometry_parameters (e.g. "default" or "sbm").
            SetOrAddStringValue(patch_geometry, "gap_sbm_type", "interpolation");

            const int gap_approximation_order = reg.HasPolynomialOrder && !reg.PolynomialOrder.empty()
                ? GetMinimumDegree(reg.PolynomialOrder)
                : GetMinimumDegree(patch_geometry["polynomial_order"].GetVector());
            const int number_internal_divisions = reg.HasNumberOfInternalDivisions
                ? reg.NumberOfInternalDivisions
                : gap_approximation_order;

            SetOrAddIntValue(patch_geometry, "gap_approximation_order", gap_approximation_order);
            SetOrAddIntValue(patch_geometry, "number_internal_divisions", number_internal_divisions);
            if (reg.HasGapRelativeToleranceForSubdivisions) {
                SetOrAddDoubleValue(
                    patch_geometry,
                    "gap_relative_tolerance_for_subdivisions",
                    reg.GapRelativeToleranceForSubdivisions);
            }

            if (reg.HasGapRelativeToleranceForSubdivisions) {
                KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
                    << "[RefPatch] Using "
                    << (reg.HasNumberOfInternalDivisions ? "explicit" : "default")
                    << " number_internal_divisions=" << number_internal_divisions
                    << " | gap_approximation_order=" << gap_approximation_order
                    << " | explicit gap_relative_tolerance_for_subdivisions="
                    << reg.GapRelativeToleranceForSubdivisions << std::endl;
            } else {
                KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
                    << "[RefPatch] Using "
                    << (reg.HasNumberOfInternalDivisions ? "explicit" : "default")
                    << " number_internal_divisions=" << number_internal_divisions
                    << " | gap_approximation_order=" << gap_approximation_order << std::endl;
            }
        }
        break;
    }
    for (IndexType i = 0; i < patch_spans.size(); ++i) {
        patch_geometry["number_of_knot_spans"].GetArrayItem(i).SetInt(static_cast<int>(patch_spans[i]));
    }

    // Store span sizes
    if (patch_spans.size() >= 2) {
        Vector patch_span_sizes(patch_spans.size());
        double span_length_u = (patch_upper_uvw[0] - patch_lower_uvw[0]);
        double span_length_v = (patch_upper_uvw[1] - patch_lower_uvw[1]);
        patch_span_sizes[0] = patch_spans[0] > 0.0 ? span_length_u / patch_spans[0] : 0.0;
        patch_span_sizes[1] = patch_spans[1] > 0.0 ? span_length_v / patch_spans[1] : 0.0;
        r_patch_model_part.SetValue(KNOT_SPAN_SIZES, patch_span_sizes);
    }

    // Write PARAMETER_SPACE_CORNERS
    {
        std::vector<Vector> patch_parameter_corners(2);
        patch_parameter_corners[0].resize(2);
        patch_parameter_corners[1].resize(2);
        patch_parameter_corners[0][0] = patch_lower_uvw[0];
        patch_parameter_corners[0][1] = patch_upper_uvw[0];
        patch_parameter_corners[1][0] = patch_lower_uvw[1];
        patch_parameter_corners[1][1] = patch_upper_uvw[1];
        r_patch_model_part.SetValue(PARAMETER_SPACE_CORNERS, patch_parameter_corners);

        Matrix patch_parameter_corners_matrix(2, 2, 0.0);
        patch_parameter_corners_matrix(0,0) = patch_lower_uvw[0];
        patch_parameter_corners_matrix(0,1) = patch_upper_uvw[0];
        patch_parameter_corners_matrix(1,0) = patch_lower_uvw[1];
        patch_parameter_corners_matrix(1,1) = patch_upper_uvw[1];
        r_patch_model_part.SetValue(PATCH_PARAMETER_SPACE_CORNERS, patch_parameter_corners_matrix);
    }



    // KRATOS_WATCH("nurbs Geom Modeler for ref patch")
    // KRATOS_WATCH(patch_geometry)

    // Create geometry
    {
        if (use_gap_sbm_geometry_modeler) {
            Parameters gap_params = patch_geometry.Clone();

            KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
                << "[RefPatch] Running NurbsGeometryModelerGapSbm for '" << patch_full_name << "'" << std::endl;

            const Parameters geometry_parameters = GetSbmGeometryParameters(gap_params, true);
            NurbsGeometryModelerGapSbm geometry_modeler(*mpModel, geometry_parameters);
            geometry_modeler.SetupGeometryModel();
            geometry_modeler.PrepareGeometryModel();
            geometry_modeler.SetupModelPart();
        } else {
            KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
                << "[RefPatch] Running NurbsGeometryModelerSbm for '" << patch_full_name << "'" << std::endl;
            const Parameters geometry_parameters = GetSbmGeometryParameters(patch_geometry);
            NurbsGeometryModelerSbm geometry_modeler(*mpModel, geometry_parameters);
            geometry_modeler.SetupGeometryModel();
            geometry_modeler.PrepareGeometryModel();
            geometry_modeler.SetupModelPart();
        }
    }

    // KRATOS_WATCH("nurbs Geom Modeler for ref patch END!!")

    // Analysis: elements only by default; if SBM, append sbm-conditions for inner hole
    if (analysis_base.Has("analysis_model_part_name")) {
        Parameters patch_analysis = analysis_base.Clone();
        patch_analysis["analysis_model_part_name"].SetString(patch_full_name);

        if (patch_analysis.Has("element_condition_list") && patch_analysis["element_condition_list"].IsArray()) {
            Parameters condition_list = patch_analysis["element_condition_list"];
            Parameters reduced_elements("[]");
            for (IndexType i = 0; i < condition_list.size(); ++i) {
                const Parameters e = condition_list[i];
                if (e.Has("type") && e["type"].IsString() && e["type"].GetString() == "element") {
                    Parameters elem = e.Clone();
                    if (!elem.Has("geometry_type")) elem.AddEmptyValue("geometry_type").SetString("GeometrySurface");
                    reduced_elements.Append(elem);
                }
            }
            if (use_sbm_for_ref_patch) {
                for (IndexType i = 0; i < condition_list.size(); ++i) {
                    Parameters c = condition_list[i].Clone();
                    if (!(c.Has("type") && c["type"].IsString() && c["type"].GetString() == "condition")) continue;
                    if (!c.Has("sbm_parameters")) continue;
                    if (!c.Has("geometry_type")) c.AddEmptyValue("geometry_type").SetString("SurfaceEdge");
                    reduced_elements.Append(c);
                }
            }
            patch_analysis["element_condition_list"] = reduced_elements;
        }

        if (use_sbm_for_ref_patch && geometry_base.Has("skin_model_part_name")) {
            if (!patch_analysis.Has("skin_model_part_name"))
                patch_analysis.AddEmptyValue("skin_model_part_name");
            patch_analysis["skin_model_part_name"].SetString(geometry_base["skin_model_part_name"].GetString());
        }

        // KRATOS_WATCH(patch_analysis)
        // exit(0);
        // patch_analysis.AddEmptyValue("echo_level");
        // patch_analysis["echo_level"].SetInt(4);

        IgaModelerSbm iga_modeler(*mpModel, patch_analysis);
        iga_modeler.SetupModelPart();
    } else {
        KRATOS_ERROR << "MultipatchModeler: missing analysis parameters in input." << std::endl;
    }

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "ProcessRefPatch end for '" << patch_full_name << "'" << std::endl;
}

// Validates inputs, prepares defaults, gathers analysis targets,
// logs, generates subdivision, and writes PARAMETER_SPACE_CORNERS on the main ModelPart.
ModelPart& MultipatchModeler::InitializeSetup(
    Parameters& r_parameters,
    Parameters& rGeometryBaseOut,
    Parameters& rAnalysisBaseOut,
    std::vector<std::string>& rAnalysisTargetsOut,
    std::unordered_map<std::string, std::vector<std::string>>& rCondNameToPartsOut)
{
    // Required: model part name
    const std::string& model_part_name = r_parameters["model_part_name"].GetString();
    KRATOS_ERROR_IF(model_part_name.empty())
        << "MultipatchModeler: \"model_part_name\" must be specified." << std::endl;

    ModelPart& r_model_part = GetOrCreateModelPartByName(*mpModel, model_part_name);

    // Ensure DOMAIN_SIZE is set on the root process info (some solvers set it later).
    // For surface IGA in this modeler, default to 2 if unset/zero.
    {
        auto& r_process_info = r_model_part.GetProcessInfo();
        int current_domain_size = 0;
        if (r_process_info.Has(DOMAIN_SIZE)) {
            current_domain_size = static_cast<int>(r_process_info[DOMAIN_SIZE]);
        }
        if (current_domain_size == 0) {
            r_process_info.SetValue(DOMAIN_SIZE, 2);
        }
    }

    // Echo level
    const int echo_level_input = r_parameters["echo_level"].GetInt();
    mEchoLevel = static_cast<SizeType>(echo_level_input);
    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 0)
        << "InitializeSetup for model_part_name='" << model_part_name
        << "' | echo_level=" << mEchoLevel << std::endl;

    // Presence flags for geometry/analysis blocks
    const bool has_geometry_params =
        r_parameters.Has("geometry_parameters") &&
        r_parameters["geometry_parameters"].Has("model_part_name");

    const bool has_analysis_params =
        r_parameters.Has("analysis_parameters") &&
        r_parameters["analysis_parameters"].Has("analysis_model_part_name");

    // Copy base parameter blocks as working templates
    if (has_geometry_params) rGeometryBaseOut = r_parameters["geometry_parameters"];
    if (has_analysis_params) rAnalysisBaseOut = r_parameters["analysis_parameters"];

    if (r_parameters.Has("align_surrogate_with_base_knot_spans")) {
        const bool align_surrogate = r_parameters["align_surrogate_with_base_knot_spans"].GetBool();
        if (rGeometryBaseOut.Has("align_surrogate_with_base_knot_spans")) {
            rGeometryBaseOut["align_surrogate_with_base_knot_spans"].SetBool(align_surrogate);
        } else {
            rGeometryBaseOut.AddEmptyValue("align_surrogate_with_base_knot_spans").SetBool(align_surrogate);
        }
    }

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "has_geometry_params=" << (has_geometry_params ? "true" : "false")
        << " | has_analysis_params=" << (has_analysis_params ? "true" : "false") << std::endl;

    // Small utility: set default vector if missing or empty
    const auto assign_default_vector = [](Parameters& p, const std::string& key, const Vector& def) {
        if (!p.Has(key)) { p.AddEmptyValue(key).SetVector(def); return; }
        const auto cur = p[key].GetVector();
        if (cur.size() == 0) p[key].SetVector(def);
    };

    // Ensure geometry base has consistent UVW/XYZ bounds defaults
    if (has_geometry_params) {
        const Vector base_lower_uvw = r_parameters["base_domain"]["lower_point_uvw"].GetVector();
        const Vector base_upper_uvw = r_parameters["base_domain"]["upper_point_uvw"].GetVector();

        if (!rGeometryBaseOut.Has("model_part_name") ||
            rGeometryBaseOut["model_part_name"].GetString().empty()) {
            rGeometryBaseOut.AddEmptyValue("model_part_name").SetString(model_part_name);
        }

        // Keep behavior: use UVW defaults also for XYZ if missing
        assign_default_vector(rGeometryBaseOut, "lower_point_uvw", base_lower_uvw);
        assign_default_vector(rGeometryBaseOut, "upper_point_uvw", base_upper_uvw);
        assign_default_vector(rGeometryBaseOut, "lower_point_xyz", base_lower_uvw);
        assign_default_vector(rGeometryBaseOut, "upper_point_xyz", base_upper_uvw);

        if (rGeometryBaseOut.Has("align_surrogate_with_base_knot_spans") &&
            rGeometryBaseOut["align_surrogate_with_base_knot_spans"].GetBool()) {
            const Vector lower = rGeometryBaseOut["lower_point_uvw"].GetVector();
            const Vector upper = rGeometryBaseOut["upper_point_uvw"].GetVector();
            KRATOS_ERROR_IF(lower.size() < 2 || upper.size() < 2 ||
                std::abs(lower[0] - base_lower_uvw[0]) > 1e-12 ||
                std::abs(lower[1] - base_lower_uvw[1]) > 1e-12 ||
                std::abs(upper[0] - base_upper_uvw[0]) > 1e-12 ||
                std::abs(upper[1] - base_upper_uvw[1]) > 1e-12)
                << "MultipatchModeler: surrogate alignment requires geometry bounds to match base_domain bounds." << std::endl;
        }
    }

    // Collect unique analysis target submodel parts and map condition-name -> parts
    if (has_analysis_params) {
        const auto& elem_cond_list = rAnalysisBaseOut["element_condition_list"];
        std::vector<std::string> targets;
        for (IndexType i = 0; i < elem_cond_list.size(); ++i) {
            if (elem_cond_list[i].Has("iga_model_part")) {
                targets.push_back(elem_cond_list[i]["iga_model_part"].GetString());
            }
            if (elem_cond_list[i].Has("name")) {
                const std::string cond_name = elem_cond_list[i]["name"].GetString();
                if (!cond_name.empty()) {
                    rCondNameToPartsOut[cond_name].push_back(
                        elem_cond_list[i].Has("iga_model_part")
                            ? elem_cond_list[i]["iga_model_part"].GetString()
                            : std::string());
                }
            }
        }
        std::sort(targets.begin(), targets.end());
        targets.erase(std::unique(targets.begin(), targets.end()), targets.end());
        rAnalysisTargetsOut.swap(targets);
    }

    // Verbose logging (unchanged semantics)
    if (mEchoLevel > 2) {
        KRATOS_INFO("MultipatchModeler")
            << "SetupModelPart for model part '" << model_part_name << "'" << std::endl;
        KRATOS_INFO("MultipatchModeler")
            << "  echo_level ............: " << mEchoLevel << std::endl;

        const auto& base_lower = r_parameters["base_domain"]["lower_point_uvw"].GetVector();
        const auto& base_upper = r_parameters["base_domain"]["upper_point_uvw"].GetVector();
        KRATOS_INFO("MultipatchModeler")
            << "  base_domain UV ........: [" << base_lower[0] << ", " << base_upper[0]
            << "] x [" << base_lower[1] << ", " << base_upper[1] << "]" << std::endl;

        const auto& refinement_array = r_parameters["refinement_regions"];
        KRATOS_INFO("MultipatchModeler")
            << "  refinement_regions ....: " << refinement_array.size() << std::endl;
        for (IndexType i = 0; i < refinement_array.size(); ++i) {
            const auto& lower = refinement_array[i]["lower_point_uvw"].GetVector();
            const auto& upper = refinement_array[i]["upper_point_uvw"].GetVector();
            KRATOS_INFO("MultipatchModeler")
                << "    - region " << i + 1 << " -> [" << lower[0] << ", " << upper[0]
                << "] x [" << lower[1] << ", " << upper[1] << "]" << std::endl;
        }

        KRATOS_INFO("MultipatchModeler")
            << "  geometry_parameters ...: " << (has_geometry_params ? "provided" : "not provided") << std::endl;
        if (has_geometry_params)
            KRATOS_INFO("MultipatchModeler") << rGeometryBaseOut.PrettyPrintJsonString() << std::endl;

        KRATOS_INFO("MultipatchModeler")
            << "  analysis_parameters ...: " << (has_analysis_params ? "provided" : "not provided") << std::endl;
        if (has_analysis_params)
            KRATOS_INFO("MultipatchModeler") << rAnalysisBaseOut.PrettyPrintJsonString() << std::endl;
    }

    // Build subdomains based on inputs
    GenerateSubdivision();

    if (mEchoLevel > 0) {
        KRATOS_INFO("MultipatchModeler")
            << "Generated " << mSubdomains.size() << " subdomains" << std::endl;

        if (mEchoLevel > 1) {
            for (std::size_t i = 0; i < mSubdomains.size(); ++i) {
                const auto& rect = mSubdomains[i];
                KRATOS_INFO("MultipatchModeler")
                    << "  Subdomain " << i + 1 << ": " << RectangleToString(rect) << std::endl;
            }
        }
    }

    // Write all rectangles to PARAMETER_SPACE_CORNERS on the main model part
    std::vector<Vector> rectangles_data;
    rectangles_data.reserve(mSubdomains.size());
    for (const auto& rect : mSubdomains) {
        Vector data(4);
        data[0] = rect[U_MIN]; data[1] = rect[U_MAX];
        data[2] = rect[V_MIN]; data[3] = rect[V_MAX];
        rectangles_data.push_back(std::move(data));
    }
    if (mEchoLevel > 2) {
        KRATOS_INFO("MultipatchModeler")
            << "Assigning " << rectangles_data.size()
            << " rectangles to PARAMETER_SPACE_CORNERS" << std::endl;
    }
    r_model_part.SetValue(PARAMETER_SPACE_CORNERS, rectangles_data);

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 0)
        << "InitializeSetup completed. Subdomains=" << mSubdomains.size() << std::endl;

    return r_model_part;
}


MultipatchModeler::PatchPreparationResult MultipatchModeler::PreparePatchGeometryAndData(
    ModelPart& r_patch_model_part,
    Parameters& r_patch_geometry,
    const Parameters& r_geometry_base,
    const RectangleType& rect,
    const bool use_sbm_for_this_patch,
    const std::string& patch_full_name,
    const bool is_base_patch) const
{
    PatchPreparationResult result;

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "PreparePatchGeometryAndData for '" << patch_full_name
        << "' | use_sbm_for_this_patch=" << (use_sbm_for_this_patch ? "true" : "false")
        << " | rect=" << RectangleToString(rect) << std::endl;

    // Snapshot geometry IDs before generation (to detect new ones)
    result.GeometryIdsBefore.reserve(r_patch_model_part.NumberOfGeometries());
    for (const auto& r_geom : r_patch_model_part.Geometries()) {
        result.GeometryIdsBefore.push_back(r_geom.Id());
    }

    // Assign UVW bounds for the patch
    Vector patch_lower_uvw = r_patch_geometry["lower_point_uvw"].GetVector();
    Vector patch_upper_uvw = r_patch_geometry["upper_point_uvw"].GetVector();
    patch_lower_uvw[0] = rect[U_MIN]; patch_upper_uvw[0] = rect[U_MAX];
    patch_lower_uvw[1] = rect[V_MIN]; patch_upper_uvw[1] = rect[V_MAX];
    r_patch_geometry["lower_point_uvw"].SetVector(patch_lower_uvw);
    r_patch_geometry["upper_point_uvw"].SetVector(patch_upper_uvw);

    // Map UVW fractions into XYZ using base box and base UVW
    const auto& base_lower_xyz = r_geometry_base["lower_point_xyz"].GetVector();
    const auto& base_upper_xyz = r_geometry_base["upper_point_xyz"].GetVector();
    const auto& base_lower_uvw = r_geometry_base["lower_point_uvw"].GetVector();
    const auto& base_upper_uvw = r_geometry_base["upper_point_uvw"].GetVector();
    const auto& base_spans     = r_geometry_base["number_of_knot_spans"].GetVector();

    const double base_u_length = base_upper_uvw[0] - base_lower_uvw[0];
    const double base_v_length = base_upper_uvw[1] - base_lower_uvw[1];

    Vector patch_lower_xyz = r_patch_geometry["lower_point_xyz"].GetVector();
    Vector patch_upper_xyz = r_patch_geometry["upper_point_xyz"].GetVector();

    const double u_fraction_min = (rect[U_MIN] - base_lower_uvw[0]) / base_u_length;
    const double u_fraction_max = (rect[U_MAX] - base_lower_uvw[0]) / base_u_length;
    const double v_fraction_min = (rect[V_MIN] - base_lower_uvw[1]) / base_v_length;
    const double v_fraction_max = (rect[V_MAX] - base_lower_uvw[1]) / base_v_length;

    // Keep Z as-is, interpolate X and Y
    patch_lower_xyz[0] = base_lower_xyz[0] + u_fraction_min * (base_upper_xyz[0] - base_lower_xyz[0]);
    patch_upper_xyz[0] = base_lower_xyz[0] + u_fraction_max * (base_upper_xyz[0] - base_lower_xyz[0]);
    patch_lower_xyz[1] = base_lower_xyz[1] + v_fraction_min * (base_upper_xyz[1] - base_lower_xyz[1]);
    patch_upper_xyz[1] = base_lower_xyz[1] + v_fraction_max * (base_upper_xyz[1] - base_lower_xyz[1]);
    patch_lower_xyz[2] = base_lower_xyz[2];
    patch_upper_xyz[2] = base_upper_xyz[2];

    r_patch_geometry["lower_point_xyz"].SetVector(patch_lower_xyz);
    r_patch_geometry["upper_point_xyz"].SetVector(patch_upper_xyz);

    // If SBM is not applicable to this patch (either no region matched or containment failed),
    // remove SBM-related keys so NurbsGeometryModelerSbm goes body-fitted for this patch.
    if (!use_sbm_for_this_patch) {
        if (r_patch_geometry.Has("skin_model_part_inner_initial_name")) r_patch_geometry.RemoveValue("skin_model_part_inner_initial_name");
        if (r_patch_geometry.Has("skin_model_part_outer_initial_name")) r_patch_geometry.RemoveValue("skin_model_part_outer_initial_name");
        if (r_patch_geometry.Has("skin_model_part_name")) r_patch_geometry.RemoveValue("skin_model_part_name");
        if (mEchoLevel > 1) {
            KRATOS_INFO("MultipatchModeler")
                << "  Disabling SBM for patch '" << patch_full_name << "' ("
                << (is_base_patch ? "base patch (no/invalid skin)" : "refinement patch") << ")." << std::endl;
        }
    }

    // Compute per-patch knot spans proportionally
    Vector patch_spans = r_patch_geometry["number_of_knot_spans"].GetVector();
    const int base_span_u = static_cast<int>(base_spans[0]);
    const int base_span_v = static_cast<int>(base_spans[1]);
    const double u_ratio  = (rect[U_MAX] - rect[U_MIN]) / base_u_length;
    const double v_ratio  = (rect[V_MAX] - rect[V_MIN]) / base_v_length;
    patch_spans[0] = std::max(1, static_cast<int>(std::round(u_ratio * base_span_u)));
    patch_spans[1] = std::max(1, static_cast<int>(std::round(v_ratio * base_span_v)));

    // Store span sizes as KNOT_SPAN_SIZES on the patch model part
    if (patch_spans.size() >= 2) {
        Vector patch_span_sizes(patch_spans.size());
        for (IndexType span_index = 0; span_index < patch_spans.size(); ++span_index) {
            const double span_count = patch_spans[span_index];
            double span_length = 0.0;
            // First two dimensions are U and V
            span_length = (span_index == 0)
                ? (patch_upper_uvw[0] - patch_lower_uvw[0])
                : (span_index == 1)
                    ? (patch_upper_uvw[1] - patch_lower_uvw[1])
                    : (patch_upper_uvw[span_index] - patch_lower_uvw[span_index]);
            patch_span_sizes[span_index] = span_count > 0.0 ? span_length / span_count : 0.0;
        }
        r_patch_model_part.SetValue(KNOT_SPAN_SIZES, patch_span_sizes);
    }

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 2)
        << "Patch spans: [" << patch_spans[0] << ", " << patch_spans[1]
        << "] | KNOT_SPAN_SIZES set on '" << patch_full_name << "'" << std::endl;

    // Write PARAMETER_SPACE_CORNERS for this patch (vector and matrix forms)
    std::vector<Vector> patch_parameter_corners(2);
    patch_parameter_corners[0].resize(2);
    patch_parameter_corners[1].resize(2);
    patch_parameter_corners[0][0] = patch_lower_uvw[0];
    patch_parameter_corners[0][1] = patch_upper_uvw[0];
    patch_parameter_corners[1][0] = patch_lower_uvw[1];
    patch_parameter_corners[1][1] = patch_upper_uvw[1];
    r_patch_model_part.SetValue(PARAMETER_SPACE_CORNERS, patch_parameter_corners);

    Matrix patch_parameter_corners_matrix(2, 2, 0.0);
    patch_parameter_corners_matrix(0,0) = patch_lower_uvw[0];
    patch_parameter_corners_matrix(0,1) = patch_upper_uvw[0];
    patch_parameter_corners_matrix(1,0) = patch_lower_uvw[1];
    patch_parameter_corners_matrix(1,1) = patch_upper_uvw[1];
    r_patch_model_part.SetValue(PATCH_PARAMETER_SPACE_CORNERS, patch_parameter_corners_matrix);

    if (mEchoLevel > 0) {
        KRATOS_INFO("MultipatchModeler")
            << "  Divisions (u, v) .......: ["
            << static_cast<int>(patch_spans[0]) << ", "
            << static_cast<int>(patch_spans[1]) << "]"
            << (use_sbm_for_this_patch ? " [refined]" : "") << std::endl;
    }

    // Adjust number_of_inner_loops = #refinement regions
    result.PatchGeometryForSbmCoupling = r_patch_geometry.Clone();
    {
        const int n_inner = static_cast<int>(mRefinementRegions.size());
        if (result.PatchGeometryForSbmCoupling.Has("number_of_inner_loops")) {
            result.PatchGeometryForSbmCoupling["number_of_inner_loops"].SetInt(n_inner);
        } else {
            result.PatchGeometryForSbmCoupling.AddEmptyValue("number_of_inner_loops").SetInt(n_inner);
        }
    }

    return result;
}


MultipatchModeler::PatchPreparationResult MultipatchModeler::PreparePatchGeometryAndDataGapSbm(
    ModelPart& r_patch_model_part,
    Parameters& r_patch_geometry,
    const Parameters& r_geometry_base,
    const RectangleType& rect,
    const bool use_sbm_for_this_patch,
    const std::string& patch_full_name,
    const bool is_base_patch) const
{
    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "PreparePatchGeometryAndDataGapSbm for '" << patch_full_name << "'" << std::endl;

    // Reuse standard preparation to compute bounds, spans and ids
    auto prep = PreparePatchGeometryAndData(
        r_patch_model_part,
        r_patch_geometry,
        r_geometry_base,
        rect,
        use_sbm_for_this_patch,
        patch_full_name,
        is_base_patch);

    // Build parameters for GAP-SBM modeler from prepared geometry
    Parameters gap_params = prep.PatchGeometryForSbmCoupling.Clone();
    if (is_base_patch && gap_params.Has("align_surrogate_with_base_knot_spans") &&
        gap_params["align_surrogate_with_base_knot_spans"].GetBool()) {
        if (gap_params.Has("base_number_of_knot_spans")) {
            gap_params["base_number_of_knot_spans"].SetVector(gap_params["number_of_knot_spans"].GetVector());
        } else {
            gap_params.AddEmptyValue("base_number_of_knot_spans")
                .SetVector(gap_params["number_of_knot_spans"].GetVector());
        }
    }

    // Ensure GAP-SBM-specific keys are forwarded if they exist on base geometry
    EnsureGapKeyFromBase(gap_params, r_geometry_base, "gap_sbm_type");
    EnsureGapKeyFromBase(gap_params, r_geometry_base, "gap_interface_condition_name");
    EnsureGapKeyFromBase(gap_params, r_geometry_base, "gap_element_name");
    EnsureGapKeyFromBase(gap_params, r_geometry_base, "gap_approximation_order");
    EnsureGapKeyFromBase(gap_params, r_geometry_base, "number_internal_divisions");
    EnsureGapKeyFromBase(gap_params, r_geometry_base, "gap_relative_tolerance_for_subdivisions");

    ConfigureGapSbmParams(gap_params);
    
    // Run GAP-SBM geometry modeler
    {
        KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
            << "Running NurbsGeometryModelerGapSbm for '" << patch_full_name << "'" << std::endl;
        const Parameters geometry_parameters = GetSbmGeometryParameters(gap_params, true);
        NurbsGeometryModelerGapSbm geometry_modeler(*mpModel, geometry_parameters);
        geometry_modeler.SetupGeometryModel();
        geometry_modeler.PrepareGeometryModel();
        geometry_modeler.SetupModelPart();
    }

    // KRATOS_WATCH("end NurbsGeometryModelerGapSbm")

    return prep;
}

ModelPart& MultipatchModeler::CreateOrResetModelPart_(const std::string& rName) const
{
    ModelPart& r_mp = mpModel->HasModelPart(rName)
        ? mpModel->GetModelPart(rName)
        : mpModel->CreateModelPart(rName);

    r_mp.Nodes().clear();
    r_mp.Elements().clear();
    r_mp.Conditions().clear();
    r_mp.Geometries().clear();
    if (!r_mp.RecursivelyHasProperties(0)) {
        r_mp.CreateNewProperties(0);
    }
    return r_mp;
}

void MultipatchModeler::AppendRectangleSkinLoop(ModelPart& rModelPart, const RectType& rect) const
{
    // Rectangle corners
    const double u0 = rect[U_MIN];
    const double u1 = rect[U_MAX];
    const double v0 = rect[V_MIN];
    const double v1 = rect[V_MAX];

    // Ensure submodelpart exists for coupling entities
    ModelPart& r_coupling_sub = rModelPart.HasSubModelPart("CuplingConditions")
        ? rModelPart.GetSubModelPart("CuplingConditions")
        : rModelPart.CreateSubModelPart("CuplingConditions");

    // Create and add NURBS curves for each edge (straight lines)
    const int degree = 1;
    const int ncp_side = 2;
    Vector weights(ncp_side);
    weights[0] = 1.0; weights[1] = 1.0;

    auto make_knots = [&](int ncp){
        Vector kv(ncp + degree + 1);
        kv[0]=0.0; kv[1]=0.0;
        for(int i=2;i<kv.size()-2;++i) kv[i] = static_cast<double>(i-1)/(ncp-1);
        kv[kv.size()-2]=1.0; kv[kv.size()-1]=1.0;
        return kv;
    };

    auto add_curve = [&](const std::vector<std::pair<double,double>>& pts_uv, const std::string& id){
        PointerVector<Node> control_points;
        control_points.reserve(pts_uv.size());
        for (const auto& uv : pts_uv) {
            Vector xyz(3); xyz[0]=uv.first; xyz[1]=uv.second; xyz[2]=0.0;
            control_points.push_back(Kratos::make_intrusive<Node>(0, xyz));
        }
        Vector kv = make_knots(static_cast<int>(control_points.size()));
        typedef NurbsCurveGeometry<2, PointerVector<Node>> CurveType;
        typename CurveType::Pointer p_curve(new CurveType(control_points, degree, kv, weights));
        // Set identifiers and condition name
        p_curve->SetValue(IDENTIFIER, "Layer1"); // TODO: change this???

        if (mParameters.Has("coupling_conditions_name") && mParameters["coupling_conditions_name"].IsString()) {
            const std::string cond_name = mParameters["coupling_conditions_name"].GetString();

            if (!cond_name.empty()) {
                p_curve->SetValue(CONDITION_NAME, cond_name);
            }
        }
        p_curve->SetId(static_cast<unsigned>(rModelPart.NumberOfGeometries()));
        r_coupling_sub.AddGeometry(p_curve);
    };

    std::vector<std::pair<double,double>> bottom, right, top, left;
    bottom.reserve(ncp_side); right.reserve(ncp_side); top.reserve(ncp_side); left.reserve(ncp_side);
    bottom.emplace_back(u0, v0); bottom.emplace_back(u1, v0);
    right.emplace_back(u1, v0);  right.emplace_back(u1, v1);
    top.emplace_back(u1, v1);    top.emplace_back(u0, v1);
    left.emplace_back(u0, v1);   left.emplace_back(u0, v0);
    add_curve(bottom, "bottom");
    add_curve(right,  "right");
    add_curve(top,    "top");
    add_curve(left,   "left");
}

ModelPart& MultipatchModeler::CreateSkinCouplingModelPartForRefinements(const std::string& rSkinModelPartName) const
{
    ModelPart& r_skin = CreateOrResetModelPart_(rSkinModelPartName);
    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "CreateSkinCouplingModelPartForRefinements -> '" << rSkinModelPartName
        << "' | regions=" << mRefinementRegions.size() << std::endl;
    // Create one rectangular loop per refinement region
    for (const auto& r_reg : mRefinementRegions) {
        AppendRectangleSkinLoop(r_skin, r_reg.Rectangle);
    }
    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 2)
        << "Created skin coupling model part '" << rSkinModelPartName
        << "' with geometries=" << r_skin.NumberOfGeometries()
        << ", conditions=" << r_skin.NumberOfConditions() << std::endl;
    return r_skin;
}

ModelPart& MultipatchModeler::CreateSkinInnerInitialFromRefinementSurrogateOuter(const std::string& rSkinModelPartName) const
{
    // Prepare/clear target skin model part
    ModelPart& r_skin = CreateOrResetModelPart_(rSkinModelPartName);
    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "CreateSkinInnerInitialFromRefinementSurrogateOuter -> '" << rSkinModelPartName << "'" << std::endl;

    // Locate the refinement patch (assumed suffix "<prefix>2") and its surrogate outer loop
    const std::string root_name = mParameters["model_part_name"].GetString();
    const std::string prefix = mParameters["child_patch_prefix"].GetString();
    const std::string patch_suffix = prefix + std::to_string(2);

    KRATOS_ERROR_IF_NOT(mpModel->HasModelPart(root_name))
        << "MultipatchModeler: root model part '" << root_name << "' not found." << std::endl;
    ModelPart& r_root = mpModel->GetModelPart(root_name);
    KRATOS_ERROR_IF_NOT(r_root.HasSubModelPart(patch_suffix))
        << "MultipatchModeler: refinement patch '" << patch_suffix << "' not found under '" << root_name << "'." << std::endl;
    ModelPart& r_ref_patch = r_root.GetSubModelPart(patch_suffix);
    KRATOS_ERROR_IF_NOT(r_ref_patch.HasSubModelPart("surrogate_outer"))
        << "MultipatchModeler: submodelpart 'surrogate_outer' not found in refinement patch '" << patch_suffix << "'." << std::endl;
    const ModelPart& r_surrogate_outer = r_ref_patch.GetSubModelPart("surrogate_outer");

    r_skin.SetValue(KNOT_SPAN_SIZES, r_ref_patch.GetValue(KNOT_SPAN_SIZES)); // pass span sizes to skin for consistent curve generation

    // Ensure coupling submodelpart exists on the destination skin
    ModelPart& r_coupling_sub = r_skin.HasSubModelPart("CuplingConditions")
        ? r_skin.GetSubModelPart("CuplingConditions")
        : r_skin.CreateSubModelPart("CuplingConditions");

    // Curve settings: degree-1 NURBS with two control points per segment
    const int degree = 1;
    const int ncp = 2;
    Vector weights(ncp);
    weights[0] = 1.0; weights[1] = 1.0;
    auto make_knots = [&]() {
        Vector kv(ncp + degree + 1);
        kv[0] = 0.0; kv[1] = 0.0; kv[2] = 1.0; kv[3] = 1.0;
        return kv;
    };

    // Optional condition name to tag curves
    std::string cond_name;
    if (mParameters.Has("coupling_conditions_name") && mParameters["coupling_conditions_name"].IsString()) {
        cond_name = mParameters["coupling_conditions_name"].GetString();
    }

    // Collect all segments from surrogate conditions, carrying also the BREP_ID
    struct Segment {
        double x0, y0, x1, y1;
        int brep_id;
        std::string brep_model_part_full_name;
    };
    std::vector<Segment> segments;
    segments.reserve(r_surrogate_outer.NumberOfConditions());
    for (const auto& r_cond : r_surrogate_outer.Conditions()) {
        const auto& g = r_cond.GetGeometry();
        if (g.size() != 2) continue;
        const int brep_id = r_cond.GetValue(BREP_ID);

        const std::string brep_model_part_full_name = r_cond.Has(BREP_MODEL_PART_FULL_NAME)
            ? r_cond.GetValue(BREP_MODEL_PART_FULL_NAME)
            : r_surrogate_outer.GetParentModelPart().FullName();
        segments.push_back({g[0].X(), g[0].Y(), g[1].X(), g[1].Y(), brep_id, brep_model_part_full_name});
    }

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 2)
        << "Surrogate outer conditions=" << r_surrogate_outer.NumberOfConditions()
        << " | segments=" << segments.size() << std::endl;

    // Order segments to form a continuous loop and enforce clockwise orientation
    std::vector<Segment> ordered;
    ordered.reserve(segments.size());
    if (!segments.empty()) {
        const auto same_point = [](double ax, double ay, double bx, double by) {
            const double tol = 1e-10;
            return std::abs(ax - bx) <= tol * (1.0 + std::max(std::abs(ax), std::abs(bx))) &&
                   std::abs(ay - by) <= tol * (1.0 + std::max(std::abs(ay), std::abs(by)));
        };

        // Pick start: the endpoint with smallest (y, then x)
        std::size_t start_idx = 0; bool start_is_first = true;
        double best_y = segments[0].y0, best_x = segments[0].x0;
        auto consider = [&](std::size_t idx, bool first){
            const double xx = first ? segments[idx].x0 : segments[idx].x1;
            const double yy = first ? segments[idx].y0 : segments[idx].y1;
            if (yy < best_y || (yy == best_y && xx < best_x)) {
                best_y = yy; best_x = xx; start_idx = idx; start_is_first = first;
            }
        };
        for (std::size_t i = 0; i < segments.size(); ++i) { consider(i, true); consider(i, false); }

        std::vector<char> used(segments.size(), 0);
        // Orient the starting segment so that it starts at the chosen point
        Segment s0 = segments[start_idx];
        if (!start_is_first) std::swap(s0.x0, s0.x1), std::swap(s0.y0, s0.y1);
        ordered.push_back(s0);
        used[start_idx] = 1;

        // Greedily chain the remaining segments by matching endpoints
        double cx = s0.x1, cy = s0.y1;
        for (std::size_t k = 1; k < segments.size(); ++k) {
            std::size_t next_idx = segments.size();
            bool flip = false;
            for (std::size_t j = 0; j < segments.size(); ++j) {
                if (used[j]) continue;
                const auto& sj = segments[j];
                if (same_point(cx, cy, sj.x0, sj.y0)) { next_idx = j; flip = false; break; }
                if (same_point(cx, cy, sj.x1, sj.y1)) { next_idx = j; flip = true;  break; }
            }
            if (next_idx == segments.size()) break; // cannot chain further
            Segment sj = segments[next_idx];
            if (flip) std::swap(sj.x0, sj.x1), std::swap(sj.y0, sj.y1);
            ordered.push_back(sj);
            used[next_idx] = 1;
            cx = sj.x1; cy = sj.y1;
        }

        // Compute signed area to detect orientation (positive = CCW)
        if (!ordered.empty()) {
            double area = 0.0;
            double px = ordered.front().x0, py = ordered.front().y0;
            for (const auto& s : ordered) {
                const double qx = s.x1, qy = s.y1;
                area += px * qy - qx * py;
                px = qx; py = qy;
            }
            // Enforce anticlockwise (CCW) orientation
            if (area < 0.0) {
                std::reverse(ordered.begin(), ordered.end());
                for (auto& s : ordered) {
                    std::swap(s.x0, s.x1);
                    std::swap(s.y0, s.y1);
                }
            }
        }
    }

    // Create curves in the ordered, anticlockwise sequence
    // int layer_id = 1;
    for (const auto& s : ordered) {
        PointerVector<Node> control_points;
        control_points.reserve(ncp);
        {
            Vector xyz(3); xyz[0] = s.x0; xyz[1] = s.y0; xyz[2] = 0.0;
            control_points.push_back(Kratos::make_intrusive<Node>(0, xyz));
        }
        {
            Vector xyz(3); xyz[0] = s.x1; xyz[1] = s.y1; xyz[2] = 0.0;
            control_points.push_back(Kratos::make_intrusive<Node>(0, xyz));
        }

        Vector kv = make_knots();
        using CurveType = NurbsCurveGeometry<2, PointerVector<Node>>;
        CurveType::Pointer p_curve(new CurveType(control_points, degree, kv, weights));
        // propagate Brep id from the originating surrogate condition
        p_curve->SetValue(BREP_ID, s.brep_id);
        p_curve->SetValue(BREP_MODEL_PART_FULL_NAME, s.brep_model_part_full_name);
        p_curve->SetValue(IDENTIFIER, "Layer1");
        // const std::string layer_name = std::string("Layer") + std::to_string(layer_id++);
        if (!cond_name.empty()) {
            p_curve->SetValue(CONDITION_NAME, cond_name);
        }
        p_curve->SetId(static_cast<unsigned>(r_skin.NumberOfGeometries()));
        r_coupling_sub.AddGeometry(p_curve);
    }

    // // Write created coupling curves (as line segments) to a txt file
    // {
    //     std::ofstream fout("generated_coupling_curves.txt", std::ios::out | std::ios::trunc);
    //     if (fout.good()) {
    //         for (const auto& r_geom : r_coupling_sub.Geometries()) {
    //             if (r_geom.size() < 2) continue;
    //             const auto& n0 = r_geom[0];
    //             const auto& n1 = r_geom[1];
    //             fout << n0.X() << ' ' << n0.Y() << ' ' << n1.X() << ' ' << n1.Y() << '\n';
    //         }
    //     }
    // }

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 2)
        << "Created skin inner initial '" << rSkinModelPartName
        << "' with geometries=" << r_skin.NumberOfGeometries()
        << ", conditions=" << r_skin.NumberOfConditions() << std::endl;

    return r_skin;
}

ModelPart& MultipatchModeler::CreateSkinOuterInitialFromRefinementSurrogateInner(const std::string& rSkinModelPartName) const
{
    ModelPart& r_skin = CreateOrResetModelPart_(rSkinModelPartName);
    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "CreateSkinOuterInitialFromRefinementSurrogateInner -> '" << rSkinModelPartName << "'" << std::endl;

    const std::string root_name = mParameters["model_part_name"].GetString();
    const std::string prefix = mParameters["child_patch_prefix"].GetString();
    const std::string patch_suffix = prefix + std::to_string(2);

    KRATOS_ERROR_IF_NOT(mpModel->HasModelPart(root_name))
        << "MultipatchModeler: root model part '" << root_name << "' not found." << std::endl;
    ModelPart& r_root = mpModel->GetModelPart(root_name);

    KRATOS_ERROR_IF_NOT(r_root.HasSubModelPart(patch_suffix))
        << "MultipatchModeler: refinement patch '" << patch_suffix << "' not found under '" << root_name << "'." << std::endl;
    ModelPart& r_ref_patch = r_root.GetSubModelPart(patch_suffix);
    KRATOS_ERROR_IF_NOT(r_ref_patch.HasSubModelPart("surrogate_inner"))
        << "MultipatchModeler: submodelpart 'surrogate_inner' not found in refinement patch '" << patch_suffix << "'." << std::endl;
    const ModelPart& r_surrogate_inner = r_ref_patch.GetSubModelPart("surrogate_inner");

    r_skin.SetValue(KNOT_SPAN_SIZES, r_ref_patch.GetValue(KNOT_SPAN_SIZES));

    ModelPart& r_coupling_sub = r_skin.HasSubModelPart("CuplingConditions")
        ? r_skin.GetSubModelPart("CuplingConditions")
        : r_skin.CreateSubModelPart("CuplingConditions");

    const int degree = 1;
    const int ncp = 2;
    Vector weights(ncp);
    weights[0] = 1.0; weights[1] = 1.0;
    auto make_knots = [&]() {
        Vector kv(ncp + degree + 1);
        kv[0] = 0.0; kv[1] = 0.0; kv[2] = 1.0; kv[3] = 1.0;
        return kv;
    };

    std::string cond_name;
    if (mParameters.Has("coupling_conditions_name") && mParameters["coupling_conditions_name"].IsString()) {
        cond_name = mParameters["coupling_conditions_name"].GetString();
    }

    struct Segment {
        double x0, y0, x1, y1;
        int brep_id;
        bool has_brep_id;
        std::string brep_model_part_full_name;
    };
    std::vector<Segment> segments;
    segments.reserve(r_surrogate_inner.NumberOfConditions());
    for (const auto& r_cond : r_surrogate_inner.Conditions()) {
        const auto& g = r_cond.GetGeometry();
        if (g.size() != 2) continue;
        const bool has_brep_id = r_cond.Has(BREP_ID);
        const int brep_id = has_brep_id ? r_cond.GetValue(BREP_ID) : 0;
        const std::string brep_model_part_full_name = r_cond.Has(BREP_MODEL_PART_FULL_NAME)
            ? r_cond.GetValue(BREP_MODEL_PART_FULL_NAME)
            : r_surrogate_inner.GetParentModelPart().FullName();
        segments.push_back({
            g[0].X(), g[0].Y(), g[1].X(), g[1].Y(), brep_id, has_brep_id, brep_model_part_full_name});
    }

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 2)
        << "Surrogate inner conditions=" << r_surrogate_inner.NumberOfConditions()
        << " | segments=" << segments.size() << std::endl;

    std::vector<Segment> ordered;
    ordered.reserve(segments.size());
    if (!segments.empty()) {
        const auto same_point = [](double ax, double ay, double bx, double by) {
            const double tol = 1e-10;
            return std::abs(ax - bx) <= tol * (1.0 + std::max(std::abs(ax), std::abs(bx))) &&
                   std::abs(ay - by) <= tol * (1.0 + std::max(std::abs(ay), std::abs(by)));
        };

        std::size_t start_idx = 0; bool start_is_first = true;
        double best_y = segments[0].y0, best_x = segments[0].x0;
        auto consider = [&](std::size_t idx, bool first){
            const double xx = first ? segments[idx].x0 : segments[idx].x1;
            const double yy = first ? segments[idx].y0 : segments[idx].y1;
            if (yy < best_y || (yy == best_y && xx < best_x)) {
                best_y = yy; best_x = xx; start_idx = idx; start_is_first = first;
            }
        };
        for (std::size_t i = 0; i < segments.size(); ++i) { consider(i, true); consider(i, false); }

        std::vector<char> used(segments.size(), 0);
        Segment s0 = segments[start_idx];
        if (!start_is_first) std::swap(s0.x0, s0.x1), std::swap(s0.y0, s0.y1);
        ordered.push_back(s0);
        used[start_idx] = 1;

        double cx = s0.x1, cy = s0.y1;
        for (std::size_t k = 1; k < segments.size(); ++k) {
            std::size_t next_idx = segments.size();
            bool flip = false;
            for (std::size_t j = 0; j < segments.size(); ++j) {
                if (used[j]) continue;
                const auto& sj = segments[j];
                if (same_point(cx, cy, sj.x0, sj.y0)) { next_idx = j; flip = false; break; }
                if (same_point(cx, cy, sj.x1, sj.y1)) { next_idx = j; flip = true;  break; }
            }
            if (next_idx == segments.size()) break;
            Segment sj = segments[next_idx];
            if (flip) std::swap(sj.x0, sj.x1), std::swap(sj.y0, sj.y1);
            ordered.push_back(sj);
            used[next_idx] = 1;
            cx = sj.x1; cy = sj.y1;
        }

        if (!ordered.empty()) {
            double area = 0.0;
            double px = ordered.front().x0, py = ordered.front().y0;
            for (const auto& s : ordered) {
                const double qx = s.x1, qy = s.y1;
                area += px * qy - qx * py;
                px = qx; py = qy;
            }
            if (area < 0.0) {
                std::reverse(ordered.begin(), ordered.end());
                for (auto& s : ordered) {
                    std::swap(s.x0, s.x1);
                    std::swap(s.y0, s.y1);
                }
            }
        }
    }

    for (const auto& s : ordered) {
        PointerVector<Node> control_points;
        control_points.reserve(ncp);
        {
            Vector xyz(3); xyz[0] = s.x0; xyz[1] = s.y0; xyz[2] = 0.0;
            control_points.push_back(Kratos::make_intrusive<Node>(0, xyz));
        }
        {
            Vector xyz(3); xyz[0] = s.x1; xyz[1] = s.y1; xyz[2] = 0.0;
            control_points.push_back(Kratos::make_intrusive<Node>(0, xyz));
        }

        Vector kv = make_knots();
        using CurveType = NurbsCurveGeometry<2, PointerVector<Node>>;
        CurveType::Pointer p_curve(new CurveType(control_points, degree, kv, weights));
        if (s.has_brep_id) {
            p_curve->SetValue(BREP_ID, s.brep_id);
            p_curve->SetValue(BREP_MODEL_PART_FULL_NAME, s.brep_model_part_full_name);
        }
        p_curve->SetValue(IDENTIFIER, "Layer1");
        if (!cond_name.empty()) {
            p_curve->SetValue(CONDITION_NAME, cond_name);
        }
        p_curve->SetId(static_cast<unsigned>(r_skin.NumberOfGeometries()));
        r_coupling_sub.AddGeometry(p_curve);
    }

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 2)
        << "Created skin outer initial '" << rSkinModelPartName
        << "' with geometries=" << r_skin.NumberOfGeometries()
        << ", conditions=" << r_skin.NumberOfConditions() << std::endl;

    return r_skin;
}

MultipatchModeler::MultipatchModeler(Model& rModel, const Parameters ModelParameters)
    : Modeler(rModel, ModelParameters)
    , mpModel(&rModel)
{
    mParameters.ValidateAndAssignDefaults(GetDefaultParameters());
}

Modeler::Pointer MultipatchModeler::Create(Model& rModel, const Parameters ModelParameters) const
{
    return Kratos::make_shared<MultipatchModeler>(rModel, ModelParameters);
}

const Parameters MultipatchModeler::GetDefaultParameters() const
{
    return Parameters(R"({
        "model_part_name" : "",
        "base_domain" : {
            "lower_point_uvw" : [0.0, 0.0, 0.0],
            "upper_point_uvw" : [1.0, 1.0, 0.0]
        },
        "refinement_regions" : [],
        "refinement_boundary" : "auto",
        "align_surrogate_with_base_knot_spans" : false,
        "child_patch_prefix" : "Patch",
        "geometry_parameters" : {},
        "analysis_parameters" : {},
        "skin_coupling_model_part_name": "skin_coupling_model_part",
        "coupling_conditions_name": "",
        "coupling_type": "body-fitted" ,
        "geometry_modeler_type": "sbm",
        "echo_level" : 0
    })");
}

const std::vector<MultipatchModeler::RectangleType>& MultipatchModeler::GetSubdomains() const
{
    return mSubdomains;
}















void MultipatchModeler::GenerateSubdivision()
{
    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "GenerateSubdivision begin" << std::endl;
    // New strategy:
    // - Always create ONE external patch equal to the base domain
    // - For each refinement region, create ONE body-fitted patch equal to the region (clipped to base)
    // No grid subdivision into many small patches.

    mSubdomains.clear();
    mRefinementRegions.clear();

    const auto& r_parameters = mParameters;

    const auto& base_lower = r_parameters["base_domain"]["lower_point_uvw"].GetVector();
    const auto& base_upper = r_parameters["base_domain"]["upper_point_uvw"].GetVector();

    mBaseRect = RectangleType{base_lower[0], base_upper[0], base_lower[1], base_upper[1]};

    if (mEchoLevel > 2) {
        KRATOS_INFO("MultipatchModeler")
            << "GenerateSubdivision (embedded) -> base rectangle: " << RectangleToString(mBaseRect) << std::endl;
    }

    // 1) Add the external/base patch
    if (HasPositiveArea(mBaseRect)) {
        mSubdomains.push_back(mBaseRect);
    } else {
        KRATOS_ERROR << "MultipatchModeler: base_domain has non-positive area." << std::endl;
    }

    // 2) Add one patch per refinement region
    const auto& refinement_array = r_parameters["refinement_regions"];
    for (IndexType i = 0; i < refinement_array.size(); ++i) {
        const auto& ref_lower = refinement_array[i]["lower_point_uvw"].GetVector();
        const auto& ref_upper = refinement_array[i]["upper_point_uvw"].GetVector();

        RectangleType region{ref_lower[0], ref_upper[0], ref_lower[1], ref_upper[1]};
        RectangleType clipped = ClipRectangle(region, mBaseRect);

        if (mEchoLevel > 2) {
            KRATOS_INFO("MultipatchModeler")
                << "  Refinement region " << i + 1 << " requested: " << RectangleToString(region) << std::endl;
            if (!HasPositiveArea(clipped)) {
                KRATOS_INFO("MultipatchModeler")
                    << "    -> skipped (no overlap with base domain)." << std::endl;
            } else if (clipped != region) {
                KRATOS_INFO("MultipatchModeler")
                    << "    -> clipped to: " << RectangleToString(clipped) << std::endl;
            } else {
                KRATOS_INFO("MultipatchModeler")
                    << "    -> used as provided." << std::endl;
            }
        }
        if (!HasPositiveArea(clipped)) {
            continue;
        }

        // Store refinement-region-specific overrides
        RefinementRegionData region_data;
        region_data.Rectangle = clipped;

        if (refinement_array[i].Has("polynomial_order")) {
            Parameters poly_param = refinement_array[i]["polynomial_order"];
            const std::size_t size = poly_param.size();
            KRATOS_ERROR_IF(size == 0)
                << "MultipatchModeler: refinement region polynomial_order array is empty." << std::endl;
            region_data.HasPolynomialOrder = true;
            region_data.PolynomialOrder.resize(size);
            for (IndexType j = 0; j < size; ++j) {
                region_data.PolynomialOrder[j] = poly_param.GetArrayItem(j).GetInt();
            }
        }

        if (refinement_array[i].Has("number_of_knot_spans")) {
            Parameters span_param = refinement_array[i]["number_of_knot_spans"];
            const std::size_t size = span_param.size();
            KRATOS_ERROR_IF(size == 0)
                << "MultipatchModeler: refinement region number_of_knot_spans array is empty." << std::endl;
            region_data.HasNumberOfKnotSpans = true;
            region_data.NumberOfKnotSpans.resize(size);
            for (IndexType j = 0; j < size; ++j) {
                region_data.NumberOfKnotSpans[j] = span_param.GetArrayItem(j).GetInt();
            }
        }

        if (refinement_array[i].Has("number_internal_divisions")) {
            const int number_internal_divisions = refinement_array[i]["number_internal_divisions"].GetInt();
            KRATOS_ERROR_IF(number_internal_divisions < 0)
                << "MultipatchModeler: refinement region number_internal_divisions must be >= 0." << std::endl;
            region_data.HasNumberOfInternalDivisions = true;
            region_data.NumberOfInternalDivisions = number_internal_divisions;
        }

        if (refinement_array[i].Has("gap_relative_tolerance_for_subdivisions")) {
            const double gap_relative_tolerance =
                refinement_array[i]["gap_relative_tolerance_for_subdivisions"].GetDouble();
            KRATOS_ERROR_IF(gap_relative_tolerance < 0.0)
                << "MultipatchModeler: refinement region gap_relative_tolerance_for_subdivisions must be >= 0.0." << std::endl;
            region_data.HasGapRelativeToleranceForSubdivisions = true;
            region_data.GapRelativeToleranceForSubdivisions = gap_relative_tolerance;
        }

        if (refinement_array[i].Has("offset_for_refinement_in_physical_coord")) {
            const double offset =
                refinement_array[i]["offset_for_refinement_in_physical_coord"].GetDouble();
            KRATOS_ERROR_IF(!std::isfinite(offset) || offset < 0.0)
                << "MultipatchModeler: refinement region "
                << "offset_for_refinement_in_physical_coord must be finite and >= 0.0."
                << std::endl;
            region_data.HasOffsetForRefinementInPhysicalCoord = true;
            region_data.OffsetForRefinementInPhysicalCoord = offset;
        }

        mRefinementRegions.push_back(region_data);
        mSubdomains.push_back(clipped);
    }

    if (mEchoLevel > 2) {
        KRATOS_INFO("MultipatchModeler")
            << "GenerateSubdivision (embedded) -> total patches: " << mSubdomains.size() << std::endl;
        for (std::size_t i = 0; i < mSubdomains.size(); ++i) {
            KRATOS_INFO("MultipatchModeler")
                << "  Patch[" << i << "] = " << RectangleToString(mSubdomains[i]) << std::endl;
        }
    }

    KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 1)
        << "GenerateSubdivision end | subdomains=" << mSubdomains.size()
        << " | refinement_regions=" << mRefinementRegions.size() << std::endl;
}

bool MultipatchModeler::IsSkinFullyInsidePatch(
    const std::string& rSkinModelPartName,
    const RectType& rect,
    const Parameters& geometry_base) const
{
    // physical == parameter space: use (u,v) directly
    const double patch_min_u = rect[U_MIN];
    const double patch_max_u = rect[U_MAX];
    const double patch_min_v = rect[V_MIN];
    const double patch_max_v = rect[V_MAX];

    const ModelPart& r_skin_mp = mpModel->GetModelPart(rSkinModelPartName);
    if (r_skin_mp.NumberOfGeometries() == 0 && r_skin_mp.NumberOfConditions() == 0) {
        return false;
    }

    // Sample each curve geometry to build skin bounds in (u,v)
    double skin_min_u = std::numeric_limits<double>::max();
    double skin_max_u = std::numeric_limits<double>::lowest();
    double skin_min_v = std::numeric_limits<double>::max();
    double skin_max_v = std::numeric_limits<double>::lowest();

    if (r_skin_mp.NumberOfGeometries() > 0) {
        const int samples_per_curve = 100; // few points are enough
        for (const auto& rGeom : r_skin_mp.Geometries()) {
            for (int s = 0; s <= samples_per_curve; ++s) {
                const double t = static_cast<double>(s) / samples_per_curve;
                array_1d<double,3> local; local[0] = t; local[1] = 0.0; local[2] = 0.0;
                array_1d<double,3> global;
                rGeom.GlobalCoordinates(global, local); // (x,y) == (u,v)
                const double u = global[0];
                const double v = global[1];
                if (u < skin_min_u) skin_min_u = u;
                if (u > skin_max_u) skin_max_u = u;
                if (v < skin_min_v) skin_min_v = v;
                if (v > skin_max_v) skin_max_v = v;
            }
        }
    }
    if (r_skin_mp.NumberOfConditions() > 0) {
        for (const auto& rCond : r_skin_mp.Conditions()) {
            const auto& g = rCond.GetGeometry();
            for (std::size_t i = 0; i < g.size(); ++i) {
                const auto& P = g[i];
                const double u = P.X();
                const double v = P.Y();
                if (u < skin_min_u) skin_min_u = u;
                if (u > skin_max_u) skin_max_u = u;
                if (v < skin_min_v) skin_min_v = v;
                if (v > skin_max_v) skin_max_v = v;
            }
        }
    }
    // Tolerance
    const double tol = 1e-12;
    const bool inside_u = (skin_min_u >= patch_min_u - tol) && (skin_max_u <= patch_max_u + tol);
    const bool inside_v = (skin_min_v >= patch_min_v - tol) && (skin_max_v <= patch_max_v + tol);

    return inside_u && inside_v;
}

void MultipatchModeler::BuildGlobalSubModelParts(ModelPart& r_parent_model_part, const std::vector<std::string>& rTargetNames) const
{
    ModelPart& r_root = r_parent_model_part; // your main "IgaModelPart"

    for (const std::string& target_name : rTargetNames) {
        // Create/get the global submodelpart for this target
        ModelPart& r_global = r_root.HasSubModelPart(target_name)
            ? r_root.GetSubModelPart(target_name)
            : r_root.CreateSubModelPart(target_name);

        // Clear previous memberships (does not delete entities from the root)
        r_global.Elements().clear();
        r_global.Conditions().clear();
        r_global.Nodes().clear();

        std::size_t added_elems = 0;
        std::size_t added_conds = 0;
        std::size_t added_nodes = 0;

        // Loop all Patch* submodel parts
        for (auto& rPatch : r_root.SubModelParts()) {
            const std::string& patch_name = rPatch.Name();
            if (patch_name.rfind("Patch", 0) != 0) continue; // only Patch*

            // Each patch should have a submodelpart with this target name
            if (!rPatch.HasSubModelPart(target_name)) {
                KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 2)
                    << "Patch '" << patch_name << "' has no '" << target_name << "' — skipping.\n";
                continue;
            }

            ModelPart& r_src = rPatch.GetSubModelPart(target_name);
            if (r_src.NumberOfGeometries() > 0) {
                r_global.AddGeometries(r_src.GeometriesBegin(), r_src.GeometriesEnd());
            }

            // 1) Nodes (prefer direct copy; otherwise harvest from elems/conds)
            if (r_src.NumberOfNodes() > 0) {
                r_global.AddNodes(r_src.NodesBegin(), r_src.NodesEnd());
                added_nodes += r_src.NumberOfNodes();
            } else {
                // Fallback: gather nodes from geometries (avoid duplicates)
                std::set<ModelPart::IndexType> seen_ids;
                for (const auto& rElem : r_src.Elements()) {
                    const auto& g = rElem.GetGeometry();
                    for (std::size_t i = 0; i < g.size(); ++i) {
                        const auto pN = g.pGetPoint(i);
                        if (pN && seen_ids.insert(pN->Id()).second) {
                            r_global.Nodes().push_back(pN);
                        }
                    }
                }
                for (const auto& rCond : r_src.Conditions()) {
                    const auto& g = rCond.GetGeometry();
                    for (std::size_t i = 0; i < g.size(); ++i) {
                        const auto pN = g.pGetPoint(i);
                        if (pN && seen_ids.insert(pN->Id()).second) {
                            r_global.Nodes().push_back(pN);
                        }
                    }
                }
                added_nodes += seen_ids.size();
            }
            // 2) Elements
            if (r_src.NumberOfElements() > 0) {
                r_global.AddElements(r_src.ElementsBegin(), r_src.ElementsEnd());
                added_elems += r_src.NumberOfElements();
            }
            // 3) Conditions
            if (r_src.NumberOfConditions() > 0) {
                r_global.AddConditions(r_src.ConditionsBegin(), r_src.ConditionsEnd());
                added_conds += r_src.NumberOfConditions();
            }


            KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 2)
                << "Collected from '" << rPatch.FullName() << "' into global '"
                << r_global.FullName() << "': elems=" << r_src.NumberOfElements()
                << ", conds=" << r_src.NumberOfConditions()
                << ", nodes~=" << r_src.NumberOfNodes() << "\n";
        }

        KRATOS_INFO_IF("MultipatchModeler", mEchoLevel > 0)
            << "[Global '" << target_name << "'] SubModelPart '" << r_global.FullName()
            << "' now has " << r_global.NumberOfElements() << " elements, "
            << r_global.NumberOfConditions() << " conditions and "
            << r_global.NumberOfNodes() << " nodes (inserted ~"
            << added_elems << " elems, ~" << added_conds << " conds, ~"
            << added_nodes << " nodes).\n";

    }

}

} // namespace Kratos
