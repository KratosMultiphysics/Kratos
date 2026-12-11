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
//

#pragma once

// Project includes
#include "custom_conditions/sbm_fluid_neumann_condition.h"

namespace Kratos {

/** Inflow energy correction relative to the velocity transporting the free surface. */
class KRATOS_API(FLUID_DYNAMICS_APPLICATION) SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N
    : public SbmFluidNeumannCondition2D4N
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N);
    using BaseType = SbmFluidNeumannCondition2D4N;
    using BaseType::BaseType;

    Condition::Pointer Create(
        IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const override;

    Condition::Pointer Create(
        IndexType NewId, NodesArrayType const& rNodes, PropertiesType::Pointer pProperties) const override;

    void CalculateLocalSystem(MatrixType& rLhs, VectorType& rRhs, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(MatrixType& rLhs, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(VectorType& rRhs, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override;

private:
    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType);
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType);
    }

    void CalculateFlux(MatrixType* pLhs, VectorType* pRhs) const;
};

} // namespace Kratos
