/////////////////////////////////////////////////
// Author: Chengshun Shang (Utrecht University)
// Email: chengshun.shang1996@gmail.com
// Date: Dec 2026
/////////////////////////////////////////////////

#if !defined(DEM_D_LINEAR_VISCOUS_COULOMB_PRESSURE_SOLUTION_2D_CL_H_INCLUDED)
#define DEM_D_LINEAR_VISCOUS_COULOMB_PRESSURE_SOLUTION_2D_CL_H_INCLUDED

#include "DEM_D_Linear_viscous_Coulomb_pressure_solution_CL.h"

namespace Kratos {

    class KRATOS_API(DEM_APPLICATION) DEM_D_Linear_viscous_Coulomb_pressure_solution_2D : public DEM_D_Linear_viscous_Coulomb_pressure_solution {

    public:

        KRATOS_CLASS_POINTER_DEFINITION(DEM_D_Linear_viscous_Coulomb_pressure_solution_2D);

        //using DEM_D_Linear_viscous_Coulomb::CalculateNormalForce;

        DEM_D_Linear_viscous_Coulomb_pressure_solution_2D() {}

        ~DEM_D_Linear_viscous_Coulomb_pressure_solution_2D() {}

        DEMDiscontinuumConstitutiveLaw::Pointer Clone() const override;

        std::unique_ptr<DEMDiscontinuumConstitutiveLaw> CloneUnique() override;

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
#endif // DEM_D_LINEAR_VISCOUS_COULOMB_PRESSURE_SOLUTION_2D_CL_H_INCLUDED defined
