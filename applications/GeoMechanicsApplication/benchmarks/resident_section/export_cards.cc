// Regenerate cards.in using the installed Kratos calibration, before running
// the independent Section A-A solver. Input stresses and stiffnesses are kPa.
#include "custom_constitutive/hardening_soil/hardening_soil_material.h"
#include "geo_mechanics_application_variables.h"

#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>

int main()
{
    using namespace Kratos;
    constexpr std::array<double, 4> friction{28., 35., 35., 40.};
    constexpr std::array<double, 4> cohesion{30., 15., 15., 0.};
    constexpr std::array<double, 4> stiffness{34500., 37000., 150000., 200000.};

    for (const bool small : {false, true}) {
        for (std::size_t i = 0; i < stiffness.size(); ++i) {
            const auto k0     = 1. - std::sin(friction[i] * std::numbers::pi / 180.);
            const auto reload = stiffness[i] * (i < 2 ? 2.5 : 3.);
            Properties p(i + 1);
            p.SetValue(GEO_HS_E50_REF, stiffness[i]);
            p.SetValue(GEO_HS_EOED_REF, i < 2 ? .5 * stiffness[i] : stiffness[i]);
            p.SetValue(GEO_HS_EUR_REF, reload);
            p.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, .8);
            p.SetValue(GEO_HS_FAILURE_RATIO, .9);
            p.SetValue(GEO_PRESSURE_REFERENCE, 100.);
            p.SetValue(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, -.01);
            p.SetValue(GEO_COHESION, cohesion[i]);
            p.SetValue(GEO_FRICTION_ANGLE, friction[i]);
            p.SetValue(GEO_DILATANCY_ANGLE, 0.);
            p.SetValue(POISSON_UNLOADING_RELOADING, .2);
            p.SetValue(K0_NC, k0);
            if (small) {
                p.SetValue(GEO_HS_G0_REF, (i == 0 ? 3. : 2.) * reload);
                p.SetValue(GEO_HS_GAMMA_0_7, .0001);
            }
            using Model = HardeningSoilMaterial::Model;
            const HardeningSoilMaterial m(p, small ? Model::SmallStrain : Model::Standard);
            std::cout << std::setprecision(17) << i << ' ' << small << ' ' << stiffness[i] << ' '
                      << m.ReferenceEur() << ' ' << k0 << ' ' << m.CriticalFrictionSine() << ' '
                      << m.CohesionShift() << ' ' << m.FailureSlope() << ' ' << m.Alpha() << ' '
                      << m.CapAspectRatio() << ' ' << m.ReferenceCapModulus() << ' '
                      << m.InitialModulusRatio() << ' ' << m.StiffnessRatio() << '\n';
        }
    }
}
