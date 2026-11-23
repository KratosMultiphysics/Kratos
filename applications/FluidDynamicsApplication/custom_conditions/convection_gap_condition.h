// BSD License, Kratos default license: kratos/license.txt
#pragma once

#include "includes/condition.h"

namespace Kratos {

/// Upwind coupling of fractional-velocity parent traces on a gap seam, or
/// accepted-water inflow on a physical free-surface segment.
class KRATOS_API(FLUID_DYNAMICS_APPLICATION) ConvectionGapCondition2D : public Condition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(ConvectionGapCondition2D);
    using Condition::Condition;
    Condition::Pointer Create(IndexType Id, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const override;
    Condition::Pointer Create(IndexType Id, const NodesArrayType& rNodes, PropertiesType::Pointer pProperties) const override;
    void CalculateLocalSystem(MatrixType& rLHS, VectorType& rRHS, const ProcessInfo& rInfo) override;
    void EquationIdVector(EquationIdVectorType& rIds, const ProcessInfo& rInfo) const override;
    void GetDofList(DofsVectorType& rDofs, const ProcessInfo& rInfo) const override;
    int Check(const ProcessInfo& rInfo) const override;
};
}
