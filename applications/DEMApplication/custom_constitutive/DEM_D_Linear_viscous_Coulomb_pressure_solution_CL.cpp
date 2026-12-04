/////////////////////////////////////////////////
// Author: Chengshun Shang (Utrecht University)
// Email: chengshun.shang1996@gmail.com
// Date: Dec 2026
/////////////////////////////////////////////////

//Reference: Van den Ende, M. P. A., Marketos, G., Niemeijer, A. R., & Spiers, C. J. (2018). 
//Investigating compaction by intergranular pressure solution using the discrete element method. Journal of Geophysical Research: Solid Earth, 123(1), 107-124. 


#include "DEM_D_Linear_viscous_Coulomb_pressure_solution_CL.h"
#include "custom_elements/spheric_particle.h"

namespace Kratos {

    DEMDiscontinuumConstitutiveLaw::Pointer DEM_D_Linear_viscous_Coulomb_pressure_solution::Clone() const {
        DEMDiscontinuumConstitutiveLaw::Pointer p_clone(new DEM_D_Linear_viscous_Coulomb_pressure_solution(*this));
        return p_clone;
    }

    std::unique_ptr<DEMDiscontinuumConstitutiveLaw> DEM_D_Linear_viscous_Coulomb_pressure_solution::CloneUnique() {
        return Kratos::make_unique<DEM_D_Linear_viscous_Coulomb_pressure_solution>();
    }

    void DEM_D_Linear_viscous_Coulomb_pressure_solution::Check(Properties::Pointer pProp) const {
        
        DEM_D_Linear_viscous_Coulomb::Check(pProp);

        if(!pProp->Has(K_NORMAL)) {
            KRATOS_WARNING("DEM")<<std::endl;
            KRATOS_WARNING("DEM")<<"WARNING: Variable K_NORMAL should be present in the properties when using DEM_D_Linear_viscous_Coulomb_pressure_solution. 1e7 value assigned by default."<<std::endl;
            KRATOS_WARNING("DEM")<<std::endl;
            pProp->GetValue(K_NORMAL) = 1e7;
        }

        if(!pProp->Has(K_TANGENTIAL)) {
            KRATOS_WARNING("DEM")<<std::endl;
            KRATOS_WARNING("DEM")<<"WARNING: Variable K_TANGENTIAL should be present in the properties when using DEM_D_Linear_viscous_Coulomb_pressure_solution. 1e7 value assigned by default."<<std::endl;
            KRATOS_WARNING("DEM")<<std::endl;
            pProp->GetValue(K_TANGENTIAL) = 1e7;
        }

        if(!pProp->Has(PRESSURE_SOLUTION_CONSTANT)) {
            KRATOS_WARNING("DEM")<<std::endl;
            KRATOS_WARNING("DEM")<<"WARNING: Variable PRESSURE_SOLUTION_CONSTANT should be present in the properties when using DEM_D_Linear_viscous_Coulomb_pressure_solution. 1e-13 value assigned by default."<<std::endl;
            KRATOS_WARNING("DEM")<<std::endl;
            pProp->GetValue(PRESSURE_SOLUTION_CONSTANT) = 1e-13;
        }
    }

    void DEM_D_Linear_viscous_Coulomb_pressure_solution::InitializeContact(SphericParticle* const element1, SphericParticle* const element2, const double indentation) {

        //Normal and Tangent elastic constants
        Properties& properties_of_this_contact = element1->GetProperties().GetSubProperties(element2->GetProperties().Id());
        mKn = properties_of_this_contact[K_NORMAL];
        mKt = properties_of_this_contact[K_TANGENTIAL];
    }

    void DEM_D_Linear_viscous_Coulomb_pressure_solution::InitializeContactWithFEM(SphericParticle* const element, Condition* const wall, const double indentation, const double ini_delta) {

        //Normal and Tangent elastic constants
        Properties& properties_of_this_contact = element->GetProperties().GetSubProperties(wall->GetProperties().Id());
        mKn = properties_of_this_contact[K_NORMAL];
        mKt = properties_of_this_contact[K_TANGENTIAL];
    }

    double DEM_D_Linear_viscous_Coulomb_pressure_solution::CalculateNormalForce(const double indentation) {
        const double effective_indentation = std::max( 0.0, indentation - mPressureSolutionIndentation);
        return mKn * effective_indentation;
    }

    void DEM_D_Linear_viscous_Coulomb_pressure_solution::CalculateForces(const ProcessInfo& r_process_info,
                                                       const double OldLocalElasticContactForce[3],
                                                       double LocalElasticContactForce[3],
                                                       double LocalDeltDisp[3],
                                                       double LocalRelVel[3],
                                                       double indentation,
                                                       double previous_indentation,
                                                       double ViscoDampingLocalContactForce[3],
                                                       double& cohesive_force,
                                                       SphericParticle* element1,
                                                       SphericParticle* element2,
                                                       bool& sliding, double LocalCoordSystem[3][3]) {

        InitializeContact(element1, element2, indentation);

        double& r_pressure_solution_indentation = element1->GetPressureSolutionIndentation(element2->Id());
        mPressureSolutionIndentation = r_pressure_solution_indentation;

        LocalElasticContactForce[2]  = CalculateNormalForce(element1, element2, indentation, LocalCoordSystem);
        cohesive_force               = CalculateCohesiveNormalForce(element1, element2, indentation);

        CalculateViscoDampingForce(LocalRelVel, ViscoDampingLocalContactForce, element1, element2);

        double normal_contact_force = LocalElasticContactForce[2] + ViscoDampingLocalContactForce[2];

        if (normal_contact_force < 0.0) {
            normal_contact_force = 0.0;
            ViscoDampingLocalContactForce[2] = -1.0 * LocalElasticContactForce[2];
        }

        double ElasticShearForceModulus;
        double MaximumAdmisibleShearForce;

        CalculateTangentialForceWithNeighbour(normal_contact_force, OldLocalElasticContactForce, LocalElasticContactForce, ViscoDampingLocalContactForce, LocalDeltDisp,
                                              LocalRelVel, sliding, element1, element2, indentation, previous_indentation, ElasticShearForceModulus, MaximumAdmisibleShearForce);

        double& elastic_energy = element1->GetElasticEnergy();
        CalculateElasticEnergyDEM(elastic_energy, indentation, LocalElasticContactForce);

        if (ElasticShearForceModulus > MaximumAdmisibleShearForce && MaximumAdmisibleShearForce != 0.0){
            double& inelastic_frictional_energy = element1->GetInelasticFrictionalEnergy();
            CalculateInelasticFrictionalEnergyDEM(inelastic_frictional_energy, ElasticShearForceModulus, LocalElasticContactForce);
        }

        double& inelastic_viscodamping_energy = element1->GetInelasticViscodampingEnergy();
        CalculateInelasticViscodampingEnergyDEM(inelastic_viscodamping_energy, ViscoDampingLocalContactForce, LocalDeltDisp);

        const double contact_area = CalculateContactArea(element1, element2);
        const double actual_increment_from_pressure_solution = CalculateActualIncrementFromPressureSolution(r_process_info, indentation, contact_area, LocalElasticContactForce[2], element1, element2);
        mPressureSolutionIndentation += actual_increment_from_pressure_solution;
        r_pressure_solution_indentation = mPressureSolutionIndentation;

    }

    double DEM_D_Linear_viscous_Coulomb_pressure_solution::CalculateContactArea(SphericParticle* element1,SphericParticle* element2) {
    
        const double my_radius = element1->GetRadius();
        const double other_radius = element2->GetRadius();
        const array_1d<double, 3>& r_my_coordinates = element1->GetGeometry()[0].Coordinates();
        const array_1d<double, 3>& r_other_coordinates = element2->GetGeometry()[0].Coordinates();
        const double distance = norm_2(r_other_coordinates - r_my_coordinates);
        const double h = (distance * distance + my_radius * my_radius - other_radius * other_radius) / (2.0 * distance);
        const double contact_area = Globals::Pi * std::max(0.0, my_radius * my_radius - h * h);

        return contact_area;

    }

    double DEM_D_Linear_viscous_Coulomb_pressure_solution::CalculateActualIncrementFromPressureSolution(const ProcessInfo& r_process_info, 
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
            
            pressure_solution_rate = Globals::Pi * pressure_solution_constant_Zd * pressure_solution_normal_force / (contact_area * contact_area);
            //In the reference paper, Zd := 4(DCS)\Omega / RT. So the pressure_solution_rate here is for one-side of the contact.
            //Thus, we need a 2-times of pressure_solution_rate
            proposed_increment = 2 * pressure_solution_rate * r_process_info[DELTA_TIME];
            actual_increment = std::min(proposed_increment, effective_indentation);

        }

        return actual_increment;
    }

} // namespace Kratos
