/////////////////////////////////////////////////
// Author: Chengshun Shang (Utrecht University)
// Email: chengshun.shang1996@gmail.com
// Date: Dec 2026
/////////////////////////////////////////////////

#include "DEM_D_Linear_viscous_Coulomb_pressure_solution_2D_CL.h"
#include "custom_elements/spheric_particle.h"

namespace Kratos {

    DEMDiscontinuumConstitutiveLaw::Pointer DEM_D_Linear_viscous_Coulomb_pressure_solution_2D::Clone() const {
        DEMDiscontinuumConstitutiveLaw::Pointer p_clone(new DEM_D_Linear_viscous_Coulomb_pressure_solution_2D(*this));
        return p_clone;
    }

    std::unique_ptr<DEMDiscontinuumConstitutiveLaw> DEM_D_Linear_viscous_Coulomb_pressure_solution_2D::CloneUnique() {
        return Kratos::make_unique<DEM_D_Linear_viscous_Coulomb_pressure_solution_2D>();
    }

    double DEM_D_Linear_viscous_Coulomb_pressure_solution_2D::CalculateContactArea(SphericParticle* element1,SphericParticle* element2) {
    
        const double my_radius = element1->GetRadius();
        const double other_radius = element2->GetRadius();
        const array_1d<double, 3>& r_my_coordinates = element1->GetGeometry()[0].Coordinates();
        const array_1d<double, 3>& r_other_coordinates = element2->GetGeometry()[0].Coordinates();
        const double distance = norm_2(r_other_coordinates - r_my_coordinates);
        const double height = (distance * distance + my_radius * my_radius - other_radius * other_radius) / (2.0 * distance);
        const double a_squared = std::max(0.0, my_radius * my_radius - height * height);
        const double a = std::sqrt(a_squared);
        const double thickness = 1.0; //default thickness for 2D DEM
        const double contact_area = 2.0 * a * thickness;

        return contact_area;

    }

    double DEM_D_Linear_viscous_Coulomb_pressure_solution_2D::CalculateActualIncrementFromPressureSolution(const ProcessInfo& r_process_info, 
                                                                                                        double indentation,
                                                                                                        double contact_area,
                                                                                                        double LocalElasticContactForce2,
                                                                                                        SphericParticle* element1,
                                                                                                        SphericParticle* element2){
        
        Properties& properties_of_this_contact = element1->GetProperties().GetSubProperties(element2->GetProperties().Id());
        const double pressure_solution_constant_Zd = properties_of_this_contact[PRESSURE_SOLUTION_CONSTANT];
        
        const double effective_indentation = std::max(0.0, indentation - mPressureSolutionIndentation);
        const double pressure_solution_normal_force =std::max(0.0, LocalElasticContactForce2);

        double pressure_solution_rate = 0.0;
        double proposed_increment = 0.0;
        double actual_increment = 0.0;

        if (pressure_solution_constant_Zd > 0.0 && pressure_solution_normal_force > 0.0 && effective_indentation > 0.0 && contact_area > std::numeric_limits<double>::epsilon()) {
            
            pressure_solution_rate = 3.0 * pressure_solution_constant_Zd * pressure_solution_normal_force / (contact_area * contact_area  * contact_area); //h^2 is not shown here as it is equal to 1.0
            //In the reference paper, Zd := 4(DCS)\Omega / RT. So the pressure_solution_rate here is for one-side of the contact.
            //Thus, we need a 2-times of pressure_solution_rate
            proposed_increment = 2 * pressure_solution_rate * r_process_info[DELTA_TIME];
            actual_increment = std::min(proposed_increment, effective_indentation);

        }

        return actual_increment;
    }

} // namespace Kratos
