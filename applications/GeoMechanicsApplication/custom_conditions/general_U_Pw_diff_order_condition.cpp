// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//
//  Main authors:    Ignasi de Pouplana,
//                   Vahid Galavi
//

#include "custom_conditions/general_U_Pw_diff_order_condition.h"
#include "custom_utilities/dof_utilities.hpp"
#include "includes/serializer.h"

namespace Kratos
{

GeneralUPwDiffOrderCondition::GeneralUPwDiffOrderCondition()
    : GeneralUPwDiffOrderCondition(0, nullptr, nullptr) {};

GeneralUPwDiffOrderCondition::GeneralUPwDiffOrderCondition(IndexType NewId, GeometryType::Pointer pGeometry)
    : GeneralUPwDiffOrderCondition(NewId, std::move(pGeometry), nullptr)
{
}

GeneralUPwDiffOrderCondition::GeneralUPwDiffOrderCondition(IndexType               NewId,
                                                           GeometryType::Pointer   pGeometry,
                                                           PropertiesType::Pointer pProperties)
    : Condition(NewId, std::move(pGeometry), std::move(pProperties))
{
}

Condition::Pointer GeneralUPwDiffOrderCondition::Create(IndexType               NewId,
                                                        NodesArrayType const&   ThisNodes,
                                                        PropertiesType::Pointer pProperties) const
{
    return Create(NewId, GetGeometry().Create(ThisNodes), std::move(pProperties));
}

Condition::Pointer GeneralUPwDiffOrderCondition::Create(IndexType               NewId,
                                                        GeometryType::Pointer   pGeom,
                                                        PropertiesType::Pointer pProperties) const
{
    return make_intrusive<GeneralUPwDiffOrderCondition>(NewId, std::move(pGeom), std::move(pProperties));
}

void GeneralUPwDiffOrderCondition::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    mPressureBasis = LowerOrderPressureBasis{GetGeometry()};

    KRATOS_CATCH("")
}

void GeneralUPwDiffOrderCondition::GetDofList(DofsVectorType& rConditionDofList, const ProcessInfo&) const
{
    rConditionDofList = GetDofs();
}

void GeneralUPwDiffOrderCondition::CalculateLocalSystem(Matrix& rLeftHandSideMatrix,
                                                        Vector& rRightHandSideVector,
                                                        const ProcessInfo&)
{
    KRATOS_TRY

    const auto&    r_geom         = GetGeometry();
    const SizeType condition_size = r_geom.PointsNumber() * r_geom.WorkingSpaceDimension() +
                                    mPressureBasis.GetNumberOfPressureNodes();

    rLeftHandSideMatrix  = ZeroMatrix(condition_size, condition_size);
    rRightHandSideVector = ZeroVector(condition_size);

    constexpr auto CalculateResidualVectorFlag = true;
    CalculateAll(rRightHandSideVector, CalculateResidualVectorFlag);

    KRATOS_CATCH("")
}

void GeneralUPwDiffOrderCondition::CalculateRightHandSide(Vector& rRightHandSideVector, const ProcessInfo&)
{
    const auto& r_geom         = GetGeometry();
    const auto  condition_size = r_geom.PointsNumber() * r_geom.WorkingSpaceDimension() +
                                mPressureBasis.GetNumberOfPressureNodes();

    // Resetting the RHS
    rRightHandSideVector = ZeroVector(condition_size);

    // calculation flags
    bool CalculateResidualVectorFlag = true;

    CalculateAll(rRightHandSideVector, CalculateResidualVectorFlag);
}

void GeneralUPwDiffOrderCondition::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo&) const
{
    rResult = Geo::DofUtilities::ExtractEquationIdsFrom(GetDofs());
}

void GeneralUPwDiffOrderCondition::CalculateAll(Vector& rRightHandSideVector, bool CalculateResidualVectorFlag)
{
    KRATOS_TRY

    ConditionVariables Variables;
    InitializeConditionVariables(Variables);

    const GeometryType::IntegrationPointsArrayType& IntegrationPoints =
        GetGeometry().IntegrationPoints(this->GetIntegrationMethod());

    for (unsigned int PointNumber = 0; PointNumber < IntegrationPoints.size(); PointNumber++) {
        CalculateKinematics(Variables, PointNumber);

        CalculateConditionVector(Variables, PointNumber);

        Variables.IntegrationCoefficient =
            CalculateIntegrationCoefficient(PointNumber, Variables.JContainer, IntegrationPoints);

        if (CalculateResidualVectorFlag) this->CalculateAndAddRHS(rRightHandSideVector, Variables);
    }

    KRATOS_CATCH("")
}

void GeneralUPwDiffOrderCondition::InitializeConditionVariables(ConditionVariables& rVariables)
{
    const auto& r_geom      = GetGeometry();
    const auto  num_u_nodes = r_geom.PointsNumber();
    const auto  num_p_nodes = mPressureBasis.GetNumberOfPressureNodes();
    const auto number_of_integration_points = r_geom.IntegrationPointsNumber(this->GetIntegrationMethod());

    rVariables.NuContainer = r_geom.ShapeFunctionsValues(this->GetIntegrationMethod());

    rVariables.NpContainer = mPressureBasis.CalculateShapeFunctionsValues(rVariables.NuContainer);

    rVariables.Nu.resize(num_u_nodes, false);
    rVariables.Np.resize(num_p_nodes, false);

    rVariables.JContainer.resize(number_of_integration_points, false);
    for (auto& j : rVariables.JContainer)
        j.resize(r_geom.WorkingSpaceDimension(), r_geom.LocalSpaceDimension(), false);
    r_geom.Jacobian(rVariables.JContainer, this->GetIntegrationMethod());
}

void GeneralUPwDiffOrderCondition::CalculateKinematics(ConditionVariables& rVariables, unsigned int PointNumber)
{
    KRATOS_TRY

    // Setting the shape function vector
    noalias(rVariables.Nu) = row(rVariables.NuContainer, PointNumber);
    noalias(rVariables.Np) = row(rVariables.NpContainer, PointNumber);

    KRATOS_CATCH("")
}

void GeneralUPwDiffOrderCondition::CalculateConditionVector(ConditionVariables& rVariables, unsigned int PointNumber)
{
    KRATOS_TRY

    KRATOS_ERROR << "calling the default CalculateConditionVector method for a particular "
                    "condition ... illegal operation!!"
                 << std::endl;

    KRATOS_CATCH("")
}

double GeneralUPwDiffOrderCondition::CalculateIntegrationCoefficient(
    IndexType                                       PointNumber,
    const GeometryType::JacobiansType&              JContainer,
    const GeometryType::IntegrationPointsArrayType& IntegrationPoints) const
{
    KRATOS_TRY

    KRATOS_ERROR << "calling the default CalculateIntegrationCoefficient method for a particular "
                    "condition ... illegal operation!!"
                 << std::endl;

    KRATOS_CATCH("")
}

void GeneralUPwDiffOrderCondition::CalculateAndAddRHS(Vector& rRightHandSideVector, ConditionVariables& rVariables)
{
    KRATOS_TRY

    CalculateAndAddConditionForce(rRightHandSideVector, rVariables);

    KRATOS_CATCH("")
}

void GeneralUPwDiffOrderCondition::CalculateAndAddConditionForce(Vector& rRightHandSideVector,
                                                                 ConditionVariables& rVariables)
{
    KRATOS_TRY

    KRATOS_ERROR << "calling the default CalculateAndAddConditionForce method for a particular "
                    "condition ... illegal operation!!"
                 << std::endl;

    KRATOS_CATCH("")
}

Condition::DofsVectorType GeneralUPwDiffOrderCondition::GetDofs() const
{
    const auto& r_geometry = this->GetGeometry();
    return Geo::DofUtilities::ExtractUPwDofsFromNodes(r_geometry, mPressureBasis.GetPressureNodes(),
                                                      r_geometry.WorkingSpaceDimension());
}

std::string GeneralUPwDiffOrderCondition::Info() const { return "GeneralUPwDiffOrderCondition"; }

void GeneralUPwDiffOrderCondition::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition)
}

void GeneralUPwDiffOrderCondition::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition)

    mPressureBasis = LowerOrderPressureBasis{GetGeometry()};
}

} // Namespace Kratos.
