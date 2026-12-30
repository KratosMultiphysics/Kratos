// Calibrate inputs once through Kratos. Optional point histories are only
// generated in a separate verification invocation after the Vulkan run.
#include "custom_constitutive/hardening_soil/hardening_soil_integrator.h"
#include "custom_constitutive/three_dimensional.h"
#include "geo_mechanics_application_variables.h"
#include "json/json.hpp"
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>

namespace
{
using Json = nlohmann::json;
using namespace Kratos;

Json read_json(const char* file)
{
    std::ifstream stream(file);
    return Json::parse(stream);
}

Json convert(const Json& rInput, int id, const Json& rPath)
{
    Json definition;
    for (const auto& rEntry : rInput.at("properties")) {
        if (rEntry.at("properties_id") == id) {
            if (!definition.is_null()) throw std::runtime_error("Duplicate material id");
            definition = rEntry.at("Material");
        }
    }
    const auto law   = definition.at("constitutive_law").at("name").get<std::string>();
    const bool small = law == "GeoHardeningSoilSmallStrainLaw3D" ||
                       law == "GeoHardeningSoilSmallStrainLawPlaneStrain";
    if (!small && law != "GeoHardeningSoilLaw3D" && law != "GeoHardeningSoilLawPlaneStrain")
        throw std::runtime_error("Expected an HS or HS-Small property");
    const auto& v = definition.at("Variables");
    // Refuse a law input that the card cannot carry. Density and flow inputs are not part
    // of the soil law. The model file supplies them per block and in hydraulics.
    const std::set<std::string> law_inputs{"GEO_HS_E50_REF",
                                           "GEO_HS_EOED_REF",
                                           "GEO_HS_EUR_REF",
                                           "GEO_STRESS_DEPENDENCY_EXPONENT",
                                           "GEO_HS_FAILURE_RATIO",
                                           "GEO_PRESSURE_REFERENCE",
                                           "GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS",
                                           "GEO_COHESION",
                                           "GEO_FRICTION_ANGLE",
                                           "GEO_DILATANCY_ANGLE",
                                           "POISSON_UNLOADING_RELOADING",
                                           "K0_NC",
                                           "GEO_HS_G0_REF",
                                           "GEO_HS_GAMMA_0_7",
                                           "GEO_TENSILE_STRENGTH",
                                           "GEO_PRECONSOLIDATION_STRESS",
                                           "GEO_HS_INITIAL_VOID_RATIO",
                                           "GEO_HS_CRITICAL_VOID_RATIO"};
    const std::set<std::string> other_inputs{"IGNORE_UNDRAINED",
                                             "GEO_DRAINAGE_TYPE",
                                             "DENSITY_SOLID",
                                             "DENSITY_WATER",
                                             "POROSITY",
                                             "BULK_MODULUS_SOLID",
                                             "BULK_MODULUS_FLUID",
                                             "PERMEABILITY_XX",
                                             "PERMEABILITY_YY",
                                             "PERMEABILITY_ZZ",
                                             "PERMEABILITY_XY",
                                             "PERMEABILITY_YZ",
                                             "PERMEABILITY_ZX",
                                             "DYNAMIC_VISCOSITY",
                                             "BIOT_COEFFICIENT",
                                             "RETENTION_LAW",
                                             "SATURATED_SATURATION",
                                             "PERMEABILITY_CHANGE_INVERSE_FACTOR"};
    for (const auto& [name, value] : v.items()) {
        if (other_inputs.count(name)) std::cerr << "Not in the card: " << name << '\n';
        else if (!law_inputs.count(name)) throw std::runtime_error("Unsupported input " + name);
    }
    if (v.value("GEO_TENSILE_STRENGTH", 0.) != 0 ||
        (v.contains("GEO_HS_CRITICAL_VOID_RATIO") && v.at("GEO_DILATANCY_ANGLE") != 0.))
        throw std::runtime_error(
            "Nonzero tensile strength and void-limited dilation are unsupported");
    Properties props(id);
    for (const auto* p : {&GEO_HS_E50_REF, &GEO_HS_EOED_REF, &GEO_HS_EUR_REF,
                          &GEO_STRESS_DEPENDENCY_EXPONENT, &GEO_HS_FAILURE_RATIO, &GEO_PRESSURE_REFERENCE,
                          &GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, &GEO_COHESION, &GEO_FRICTION_ANGLE,
                          &GEO_DILATANCY_ANGLE, &POISSON_UNLOADING_RELOADING, &K0_NC}) {
        props.SetValue(*p, v.at(p->Name()).get<double>());
    }
    if (small) {
        props.SetValue(GEO_HS_G0_REF, v.at("GEO_HS_G0_REF").get<double>());
        props.SetValue(GEO_HS_GAMMA_0_7, v.at("GEO_HS_GAMMA_0_7").get<double>());
    }
    if (v.contains("GEO_PRECONSOLIDATION_STRESS"))
        props.SetValue(GEO_PRECONSOLIDATION_STRESS, v.at("GEO_PRECONSOLIDATION_STRESS").get<double>());
    if (v.contains("GEO_TENSILE_STRENGTH")) props.SetValue(GEO_TENSILE_STRENGTH, 0.);
    using ModelType                     = HardeningSoilMaterial::Model;
    const auto                  variant = small ? ModelType::SmallStrain : ModelType::Standard;
    const HardeningSoilMaterial mat(props, variant);
    if (!small && (mat.PeakDilatancy() < 0 || mat.CriticalFrictionSine() < mat.DilatancyThreshold()))
        throw std::runtime_error("Discontinuous dilation is unsupported");
    if (rPath.is_null()) {
        Json card = {{"law", small ? "hardening_soil_small_strain" : "hardening_soil"},
                {"e50", props[GEO_HS_E50_REF]},
                {"young", mat.ReferenceEur()},
                {"nu", mat.PoissonRatio()},
                {"k0", props[K0_NC]},
                {"sin_critical", mat.CriticalFrictionSine()},
                {"shift", mat.CohesionShift()},
                {"strength", mat.FailureSlope()},
                {"alpha", mat.Alpha()},
                {"aspect", mat.CapAspectRatio()},
                {"href", mat.ReferenceCapModulus()},
                {"eur_over_ei", mat.InitialModulusRatio()},
                {"g0_over_gur", mat.StiffnessRatio()},
                {"gamma07", mat.ThresholdStrain()},
                {"void_ratio", v.value("GEO_HS_INITIAL_VOID_RATIO", 0.)},
                {"rf", mat.FailureRatio()},
                {"pref", mat.ReferencePressure()},
                {"pmin", mat.PressureFloor()},
                {"exponent", mat.PressureExponent()}};
        if (mat.HasTensionCutOff()) card["tensile_strength"] = 0.;
        if (props.Has(GEO_PRECONSOLIDATION_STRESS)) card["pc"] = props[GEO_PRECONSOLIDATION_STRESS];
        return card;
    }
    const HardeningSoilIntegrator integrator(props, ThreeDimensional{}, variant);
    Vector                        initial = ZeroVector(6);
    initial[2]                            = -rPath.at("vertical").get<double>();
    initial[0] = initial[1] = initial[2] * props[K0_NC];
    auto      state         = integrator.Initialize(initial);
    Json      result        = Json::array();
    const int order[]       = {0, 1, 2, 4, 5, 3};
    for (const auto& row : rPath.at("strain_increments")) {
        Vector increment(6);
        for (size_t j = 0; j < 6; ++j)
            increment[order[j]] = row.at(j).get<double>();
        Matrix tangent;
        state = integrator.Integrate(state, increment, &tangent);
        std::vector<double> point;
        for (int j : order)
            point.push_back(-state.mStressVector[j]);
        point.push_back(state.mPlasticShearStrain);
        point.push_back(state.mPreconsolidationStress);
        if (small) {
            point.push_back(state.mSmallStrain.mMinimum);
            for (int j : order)
                point.push_back(state.mSmallStrain.mTensor[j]);
        }
        result.push_back(point);
    }
    return result;
}
} // namespace

int main(int argc, char** argv)
{
    try {
        if (argc != 4 && argc != 5)
            throw std::runtime_error(
                "usage: export_hardening Materials.json property_id output.json [point_path.json]");
        const auto output =
            convert(read_json(argv[1]), std::stoi(argv[2]), argc == 5 ? read_json(argv[4]) : Json{});
        std::ofstream file(argv[3]);
        file << output.dump() << '\n';
        file.close();
        if (!file) throw std::runtime_error("Cannot save material");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
