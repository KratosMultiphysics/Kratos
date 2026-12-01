#pragma once

#include "includes/condition.h"

namespace Kratos
{
// A dead GLOBAL physical moment, mapped to the current trial-increment rotational DOFs.
class KRATOS_API(IGA_APPLICATION) TimoshenkoBeamPointMomentCondition final : public Condition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(TimoshenkoBeamPointMomentCondition);
    TimoshenkoBeamPointMomentCondition() = default;
    TimoshenkoBeamPointMomentCondition(IndexType Id, GeometryType::Pointer pGeometry)
        : Condition(Id, pGeometry) {}
    TimoshenkoBeamPointMomentCondition(IndexType Id, GeometryType::Pointer pGeometry,
                                      PropertiesType::Pointer pProperties)
        : Condition(Id, pGeometry, pProperties) {}
    Condition::Pointer Create(IndexType Id, const NodesArrayType& rNodes,
                               PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<TimoshenkoBeamPointMomentCondition>(Id, GetGeometry().Create(rNodes), pProperties);
    }
    Condition::Pointer Create(IndexType Id, GeometryType::Pointer pGeometry,
                               PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<TimoshenkoBeamPointMomentCondition>(Id, pGeometry, pProperties);
    }
    Condition::Pointer Clone(IndexType Id, const NodesArrayType& rNodes) const override
    {
        // Create the derived point moment condition when cloning onto new nodes.
        auto p_condition = Create(Id, rNodes, pGetProperties());
        p_condition->SetData(GetData());
        p_condition->SetFlags(GetFlags());
        return p_condition;
    }
    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rInfo) const override;
    void GetDofList(DofsVectorType& rDofs, const ProcessInfo& rInfo) const override;
    void CalculateLocalSystem(MatrixType& rLHS, VectorType& rRHS, const ProcessInfo& rInfo) override;
    void CalculateRightHandSide(VectorType& rRHS, const ProcessInfo& rInfo) override;
    void CalculateLeftHandSide(MatrixType& rLHS, const ProcessInfo& rInfo) override;
    int Check(const ProcessInfo& rInfo) const override;

private:
    friend class Serializer;
    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition);
    }
    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition);
    }
};
} // namespace Kratos
