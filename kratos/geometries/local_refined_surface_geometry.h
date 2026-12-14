//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Wataru Fukuda
//                   Juan Ignacio Camarotti
//

#pragma once

// System includes
#include <array>
#include <vector>

// External includes

// Project includes
#include "geometries/geometry.h"

namespace Kratos {

class ModelPart;

template <int TWorkingSpaceDimension, class TContainerPointType>
class LocalRefinedSurfaceGeometry : public Geometry<typename TContainerPointType::value_type>
{
public:
    ///@name Type Definitions
    ///@{

    typedef typename TContainerPointType::value_type NodeType;

    typedef Geometry<NodeType> BaseType;

    typedef typename BaseType::IndexType IndexType;
    typedef typename BaseType::SizeType SizeType;

    typedef typename BaseType::CoordinatesArrayType CoordinatesArrayType;
    typedef typename BaseType::PointsArrayType PointsArrayType;
    typedef typename BaseType::GeometriesArrayType GeometriesArrayType;
    typedef typename BaseType::IntegrationPointsArrayType IntegrationPointsArrayType;

    using BaseType::CreateQuadraturePointGeometries;
    using BaseType::pGetPoint;
    using BaseType::GetPoint;

    KRATOS_CLASS_POINTER_DEFINITION(LocalRefinedSurfaceGeometry);

    ///@}
    ///@name Life Cycle
    ///@{

    /// Constructor using an array of points
    explicit LocalRefinedSurfaceGeometry(const PointsArrayType& rThisPoints)
        : BaseType(rThisPoints, &msGeometryData)
    {}

    ~LocalRefinedSurfaceGeometry() override = default;

    ///@}
    ///@name Parent
    ///@{

    BaseType& GetGeometryParent(IndexType Index) const override
    {
        return *mpGeometryParent;
    }

    void SetGeometryParent(BaseType* pGeometryParent) override
    {
        mpGeometryParent = pGeometryParent;
    }

    ///@}
    ///@name Interface for locally refined geometries
    ///@{

    /// Active cells [u0, u1, v0, v1] of the refined mesh with the degrees {p, q} used on each cell
    /// (e.g. for the integration of trimmed surfaces).
    virtual void GetActiveCells(
        std::vector<std::array<double, 4>>& rCells,
        std::vector<std::array<SizeType, 2>>& rDegrees) const = 0;

    /// Global refinement: inserts NbPerSpanU / NbPerSpanV knots into every span of the whole
    /// refined geometry; new control points are created in rModelPart.
    virtual void InsertKnotsGlobal(
        const SizeType NbPerSpanU,
        const SizeType NbPerSpanV,
        ModelPart& rModelPart) = 0;

    virtual void GetActiveBoundaryPoints(
        double LocalCoordinateU,
        double LocalCoordinateV,
        IndexType VariationU,
        IndexType VariationV,
        std::vector<typename NodeType::Pointer>& rPoints) const = 0;

    SizeType PolynomialDegree(IndexType LocalDirectionIndex) const override = 0;

    SizeType PointsNumberInDirection(IndexType LocalDirectionIndex) const override = 0;

    void SpansLocalSpace(
        std::vector<double>& rSpans,
        IndexType DirectionIndex) const override = 0;

    /// Spans in direction DirectionIndex along the line at PositionOtherDirection in the other direction
    /// (the knot lines of the active cells crossed by that line).
    virtual void SpansLocalSpace(
        std::vector<double>& rSpans,
        IndexType DirectionIndex,
        double PositionOtherDirection) const = 0;

    /// Shape function values (and derivatives) at rCoordinates together with the active (nonzero)
    /// control points; their number and identity vary with the position on a locally refined geometry.
    /// pShapeFunctionDerivatives[nd] is a matrix (number of nonzero control points, nd + 2) with the
    /// derivatives of order nd + 1; nullptr if DerivativeOrder == 0.
    virtual void ShapeFunctionsValuesAndCPNodes(
        const CoordinatesArrayType& rCoordinates,
        PointsArrayType& rNonzeroControlPoints,
        Vector& rShapeFunctionsValues,
        const IndexType DerivativeOrder = 0,
        DenseVector<Matrix>* pShapeFunctionDerivatives = nullptr) const = 0;

    void CreateIntegrationPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        IntegrationInfo& rIntegrationInfo) const override = 0;

    void CreateQuadraturePointGeometries(
        GeometriesArrayType& rResultGeometries,
        IndexType NumberOfShapeFunctionDerivatives,
        const IntegrationPointsArrayType& rIntegrationPoints,
        IntegrationInfo& rIntegrationInfo) override = 0;

    CoordinatesArrayType& GlobalCoordinates(
        CoordinatesArrayType& rResult,
        const CoordinatesArrayType& rLocalCoordinates) const override = 0;

    void GlobalSpaceDerivatives(
        std::vector<CoordinatesArrayType>& rGlobalSpaceDerivatives,
        const CoordinatesArrayType& rLocalCoordinates,
        const SizeType DerivativeOrder) const override = 0;

    ///@}

private:
    ///@name Private Static Member Variables
    ///@{

    static const GeometryData msGeometryData;

    static const GeometryDimension msGeometryDimension;

    ///@}
    ///@name Private Member Variables
    ///@{

    /// Pointer to the wrapping BrepSurface (or LocalRefinedBrepSurface).
    BaseType* mpGeometryParent = nullptr;

    ///@}

}; // class LocalRefinedSurfaceGeometry

template<int TWorkingSpaceDimension, class TContainerPointType>
const GeometryData LocalRefinedSurfaceGeometry<TWorkingSpaceDimension, TContainerPointType>::msGeometryData(
    &msGeometryDimension,
    GeometryData::IntegrationMethod::GI_GAUSS_1,
    {}, {}, {});

template<int TWorkingSpaceDimension, class TContainerPointType>
const GeometryDimension LocalRefinedSurfaceGeometry<TWorkingSpaceDimension, TContainerPointType>::msGeometryDimension(
    TWorkingSpaceDimension, 2);

} // namespace Kratos

