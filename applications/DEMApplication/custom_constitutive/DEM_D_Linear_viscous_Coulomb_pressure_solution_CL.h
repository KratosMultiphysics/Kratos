/////////////////////////////////////////////////
// Author: Chengshun Shang (Utrecht University)
// Email: chengshun.shang1996@gmail.com
// Date: Dec 2026
/////////////////////////////////////////////////

//Reference: Van den Ende, M. P. A., Marketos, G., Niemeijer, A. R., & Spiers, C. J. (2018). 
//Investigating compaction by intergranular pressure solution using the discrete element method. Journal of Geophysical Research: Solid Earth, 123(1), 107-124. 

#if !defined(DEM_D_LINEAR_VISCOUS_COULOMB_PRESSURE_SOLUTION_CL_H_INCLUDED)
#define DEM_D_LINEAR_VISCOUS_COULOMB_PRESSURE_SOLUTION_CL_H_INCLUDED

#include "DEM_D_Linear_viscous_Coulomb_CL.h"

namespace Kratos {

    class KRATOS_API(DEM_APPLICATION) DEM_D_Linear_viscous_Coulomb_pressure_solution : public DEM_D_Linear_viscous_Coulomb {

    public:

        KRATOS_CLASS_POINTER_DEFINITION(DEM_D_Linear_viscous_Coulomb_pressure_solution);

        using DEM_D_Linear_viscous_Coulomb::CalculateNormalForce;

        DEM_D_Linear_viscous_Coulomb_pressure_solution() {}

        ~DEM_D_Linear_viscous_Coulomb_pressure_solution() {}

        DEMDiscontinuumConstitutiveLaw::Pointer Clone() const override;

        std::unique_ptr<DEMDiscontinuumConstitutiveLaw> CloneUnique() override;

        void Check(Properties::Pointer pProp) const override;

        void InitializeContact(SphericParticle* const element1, SphericParticle* const element2, const double indentation) override;
        void InitializeContactWithFEM(SphericParticle* const element, Condition* const wall, const double indentation, const double ini_delta = 0.0) override;
        double CalculateNormalForce(const double indentation) override;
        void CalculateForces(const ProcessInfo& r_process_info,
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
                            bool& sliding, double LocalCoordSystem[3][3]) override;
        
        virtual double CalculateContactArea(SphericParticle* element1,SphericParticle* element2);
        virtual double CalculateActualIncrementFromPressureSolution(const ProcessInfo& r_process_info, 
                                                                    double indentation,
                                                                    double contact_area,
                                                                    double LocalElasticContactForce2,
                                                                    SphericParticle* element1,
                                                                    SphericParticle* element2);

        double mPressureSolutionIndentation = 0.0;

    private:

        friend class Serializer;

        virtual void save(Serializer& rSerializer) const override {
            KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, DEMDiscontinuumConstitutiveLaw)
            //rSerializer.save("MyMemberName",myMember);
        }

        virtual void load(Serializer& rSerializer) override {
            KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, DEMDiscontinuumConstitutiveLaw)
            //rSerializer.load("MyMemberName",myMember);
        }
    };
} // namespace Kratos
#endif // DEM_D_LINEAR_VISCOUS_COULOMB_PRESSURE_SOLUTION_CL_H_INCLUDED defined
