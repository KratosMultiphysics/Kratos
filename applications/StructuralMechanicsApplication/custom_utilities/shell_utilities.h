// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Riccardo Rossi (porting from utility made by Fabio Petracca and Peter Wilson)
//					 Philipp Bucher  (https://github.com/philbucher)
//

#pragma once

// System includes

// External includes

// Project includes
#include "includes/define.h"
#include "includes/properties.h"
#include "containers/array_1d.h"
#include "utilities/quaternion.h"

namespace Kratos {

class ShellQ4_LocalCoordinateSystem; // forward declare to avoid circular includes

namespace ShellUtilities {

using SizeType = std::size_t;
using IndexType = std::size_t;

// A restored mode changes the nodal DOFs without moving the mesh.
template<SizeType TNumNodes>
inline auto GetPositionsForOutput(const Geometry<Node>& rGeometry)
{
    array_1d<array_1d<double, 3>, TNumNodes> positions;
    for (IndexType i = 0; i < TNumNodes; ++i) {
        noalias(positions[i]) = rGeometry[i].GetInitialPosition() + rGeometry[i].FastGetSolutionStepValue(DISPLACEMENT);
    }
    return positions;
}

template<class TLocalCoordinateSystem, SizeType TNumNodes>
inline Vector CalculateLocalDisplacementsForOutput(
    const Geometry<Node>& rGeometry,
    const TLocalCoordinateSystem& rReference,
    const TLocalCoordinateSystem& rCurrent,
    const array_1d<array_1d<double, 3>, TNumNodes>& rLastRotations,
    const array_1d<Quaternion<double>, TNumNodes>& rOrientations)
{
    const auto reference_inverse = Quaternion<double>::FromRotationMatrix(rReference.Orientation()).conjugate();
    const auto current = Quaternion<double>::FromRotationMatrix(rCurrent.Orientation());
    Vector result(6 * TNumNodes);
    for (IndexType i = 0; i < TNumNodes; ++i) {
        const IndexType offset = 6 * i;
        noalias(subrange(result, offset, offset + 3)) = rCurrent.Nodes()[i] - rReference.Nodes()[i];

        // Apply the pending increment as in FinalizeNonLinearIteration, leaving the stored orientation intact.
        const array_1d<double, 3> increment = rGeometry[i].FastGetSolutionStepValue(ROTATION) - rLastRotations[i];
        const auto orientation = Quaternion<double>::FromRotationVector(increment) * rOrientations[i];
        const auto local = current * orientation * reference_inverse;
        local.ToRotationVector(result[offset + 3], result[offset + 4], result[offset + 5]);
    }
    return result;
}

/** \brief JacobianOperator
 *
 * This class is a utility to compute at a given integration point,
 * the Jacobian, its inverse, its determinant
 * and the derivatives of the shape functions in the local
 * cartesian coordinate system.
 */
class JacobianOperator
{
public:

    JacobianOperator();

    template<class TLocalCoordinateSystem>
    void Calculate(const TLocalCoordinateSystem& CS, const Matrix& dN)
    {
        KRATOS_ERROR << "This function should not be called, this type of coordinate transformation is unknown!" << std::endl;
    }

    void Calculate(const ShellQ4_LocalCoordinateSystem& CS, const Matrix& dN);

    inline const Matrix& Jacobian()const
    {
        return mJac;
    }

    inline const Matrix& Inverse()const
    {
        return mInv;
    }

    inline const Matrix& XYDerivatives()const
    {
        return mXYDeriv;
    }

    inline double Determinant()const
    {
        return mDet;
    }

private:

    Matrix mJac;     /*!< Jacobian matrix */
    Matrix mInv;     /*!< Inverse of the Jacobian matrix */
    Matrix mXYDeriv; /*!< Shape function derivatives in cartesian coordinates */
    double mDet;     /*!< Determinant of the Jacobian matrix */
};

template<class TVec>
inline void ShapeFunc(double Xi, double Eta, TVec& rN)
{
    rN(0) = 0.25 * (1.0 - Xi) * (1.0 - Eta); // node 1
    rN(1) = 0.25 * (1.0 + Xi) * (1.0 - Eta); // node 2
    rN(2) = 0.25 * (1.0 + Xi) * (1.0 + Eta); // node 3
    rN(3) = 0.25 * (1.0 - Xi) * (1.0 + Eta); // node 4
}

template<class TMat>
inline void ShapeFunc_NaturalDerivatives(double Xi, const double Eta, TMat& rDN)
{
    rDN(0, 0) = -(1.0 - Eta) * 0.25;
    rDN(1, 0) = (1.0 - Eta) * 0.25;
    rDN(2, 0) = (1.0 + Eta) * 0.25;
    rDN(3, 0) = -(1.0 + Eta) * 0.25;

    rDN(0, 1) = -(1.0 - Xi)  * 0.25;
    rDN(1, 1) = -(1.0 + Xi)  * 0.25;
    rDN(2, 1) = (1.0 + Xi)  * 0.25;
    rDN(3, 1) = (1.0 - Xi)  * 0.25;
}

double dN_seren_dxi(const int nNode, const double Xi, const double Eta);

double dN_seren_deta(const int nNode, const double Xi, const double Eta);

void InterpToStandardGaussPoints(double& rV1, double& rV2, double& rV3);

void InterpToStandardGaussPoints(std::vector< double >& rV);

void InterpToStandardGaussPoints(std::vector< array_1d<double, 3> >& rV);

void InterpToStandardGaussPoints(std::vector< array_1d<double, 6> >& rV);

void InterpToStandardGaussPoints(std::vector< Vector >& rV);

void InterpToStandardGaussPoints(std::vector< Matrix >& rV);

bool IsOrthotropic(const Properties& rProps);

double GetThickness(const Properties& rProps);

double GetThickness(const Properties& rProps, const IndexType Index);

double GetDensity(const Properties& rProps, const IndexType Index);

double GetOrientationAngle(const Properties& rProps, const IndexType Index);

double GetOffset(const Properties& rProps);

}  // namespace Shell Utilities.

}  // namespace Kratos.


