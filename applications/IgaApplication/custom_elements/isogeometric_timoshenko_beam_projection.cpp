#include "custom_elements/isogeometric_timoshenko_beam_element.h"
#include <iomanip>
#include <locale>
#include <sstream>

namespace Kratos
{
void IsogeometricTimoshenkoBeamElement::CheckProjectionSetupAllowed() const
{
    KRATOS_ERROR_IF(mStepActive || !mCommitted.empty())
        << "Projection regions must be constructed before rotation-history initialization.";
}

void IsogeometricTimoshenkoBeamElement::SetProjectionBasis(const Matrix& rBasis)
{
    CheckProjectionSetupAllowed();
    // Validate the original nodal/section interface before reading reference fields.
    Check(ProcessInfo{});
    const auto previous_data = GetData();
    try {
        SetValue(TIMOSHENKO_PROJECTION_BASIS, rBasis);
        SetValue(TIMOSHENKO_PROJECTION_REFERENCE, ProjectionReferenceSignature());
        // Factor/rank check now, before the new region is used by a strategy.
        EvaluateProjected(false, false);
    } catch (...) {
        SetData(previous_data);
        throw;
    }
}

std::string IsogeometricTimoshenkoBeamElement::ProjectionReferenceSignature() const
{
    const auto& g = GetGeometry();
    const auto& s = GetValue(TIMOSHENKO_PROJECTION_BASIS);
    const auto q_count = g.IntegrationPointsNumber();
    KRATOS_ERROR_IF(q_count == 0 || s.size1() != q_count || s.size2() == 0 || s.size2() > q_count)
        << "Invalid projection basis dimensions; expected all original samples and full column rank.";
    KRATOS_ERROR_IF(g.ShapeFunctionsValues().size1() != q_count ||
        g.ShapeFunctionsValues().size2() != g.size() || g.ShapeFunctionsLocalGradients().size() != q_count)
        << "Malformed grouped reference shape data.";
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << "TimoshenkoReferenceL2-v1 " << std::hexfloat << g.size() << ' ' << q_count << ' '
        << s.size2() << ' ' << static_cast<int>(g.GetDefaultIntegrationMethod()) << ' ' << GetProperties().Id() << ' ';
    const auto value = [&out](double x) {
        KRATOS_ERROR_IF(!std::isfinite(x)) << "Nonfinite projection reference data.";
        out << x << ' ';
    };
    for (const auto& node : g) {
        out << node.Id() << ' '; // Integer IDs are not rounded through double.
        for (std::size_t a=0; a<3; ++a) value(node.GetInitialPosition()[a]);
    }
    for (std::size_t q=0; q<q_count; ++q) {
        const auto& ip=g.IntegrationPoints()[q];
        for (std::size_t a=0; a<3; ++a) value(ip[a]);
        value(ip.Weight());
        const auto& dn=g.ShapeFunctionDerivatives(1,q);
        KRATOS_ERROR_IF(dn.size1() != g.size() || dn.size2() != 1) << "Malformed reference derivatives.";
        for (std::size_t i=0; i<g.size(); ++i) {
            value(g.ShapeFunctionsValues()(q,i));
            value(dn(i,0));
        }
        double partition=0.0;
        for (std::size_t i=0; i<s.size2(); ++i) { value(s(q,i)); partition += s(q,i); }
        KRATOS_ERROR_IF(std::abs(partition-1.0) > 64.0*std::numeric_limits<double>::epsilon()*s.size2())
            << "Projection basis must reproduce constants by partition of unity.";
    }
    const auto& props=GetProperties();
    for (const auto* variable : {&YOUNG_MODULUS, &POISSON_RATIO, &CROSS_AREA, &I_T, &I_N, &I_V,
                                &TIMOSHENKO_SHEAR_AREA_2, &TIMOSHENKO_SHEAR_AREA_3}) value(props[*variable]);
    if (props.Has(LOCAL_AXIS_ORIENTATION)) {
        const auto& axes=props[LOCAL_AXIS_ORIENTATION];
        out << "axes " << axes.size1() << ' ' << axes.size2() << ' ';
        for (std::size_t i=0; i<axes.size1(); ++i)
            for (std::size_t j=0; j<axes.size2(); ++j) value(axes(i,j));
    } else {
        const auto& normal=props[N_0];
        out << "normal " << normal.size() << ' ';
        for (std::size_t i=0; i<normal.size(); ++i) value(normal[i]);
    }
    return out.str();
}

void IsogeometricTimoshenkoBeamElement::ValidateProjectionConfiguration() const
{
    const bool enabled=Has(TIMOSHENKO_PROJECTION_BASIS);
    KRATOS_ERROR_IF(enabled != Has(TIMOSHENKO_PROJECTION_REFERENCE))
        << "Use SetProjectionBasis during fresh model construction; incomplete projection data.";
    KRATOS_ERROR_IF(mProjectionModeCaptured && enabled != mProjectionExpected)
        << "Projection mode cannot change after history initialization.";
    if (enabled) {
        KRATOS_ERROR_IF(ProjectionReferenceSignature() != GetValue(TIMOSHENKO_PROJECTION_REFERENCE))
            << "Projection reference, basis, point order or uniform section changed. Rebuild a fresh region.";
    }
}

TimoshenkoBeamStrainProjection::Result IsogeometricTimoshenkoBeamElement::EvaluateProjected(
    bool Gradient, bool Hessian) const
{
    ValidateProjectionConfiguration();
    using namespace TimoshenkoBeamStrainProjection;
    const auto n=6*GetGeometry().size();
    std::vector<Sample> samples(GetGeometry().IntegrationPointsNumber());
    for (std::size_t q=0; q<samples.size(); ++q) {
        Matrix map;
        samples[q].Raw=EvaluatePoint(q,map,samples[q].Weight);
        samples[q].Map.resize(9*n);
        for (std::size_t a=0; a<9; ++a)
            for (std::size_t i=0; i<n; ++i) samples[q].Map[a*n+i]=map(a,i);
    }
    const auto& basis=GetValue(TIMOSHENKO_PROJECTION_BASIS);
    Dense s(basis.size1()*basis.size2());
    for (std::size_t q=0; q<basis.size1(); ++q)
        for (std::size_t i=0; i<basis.size2(); ++i) s[q*basis.size2()+i]=basis(q,i);
    return Evaluate(samples,s,basis.size2(),SectionStiffness(),n,Gradient,Hessian);
}

void IsogeometricTimoshenkoBeamElement::CalculateProjected(MatrixType& rLHS, VectorType& rRHS,
    const ProcessInfo& rInfo, bool ComputeLHS, bool ComputeRHS) const
{
    const int level=rInfo.Has(BUILD_LEVEL) ? rInfo[BUILD_LEVEL] : 0;
    KRATOS_ERROR_IF(level < 0 || level > 2) << "BUILD_LEVEL must be 0, 1, or 2.";
    const auto response=EvaluateProjected(ComputeRHS || ComputeLHS,ComputeLHS);
    const auto n=6*GetGeometry().size();
    if (ComputeLHS) {
        rLHS=ZeroMatrix(n,n);
        for (std::size_t i=0; i<n; ++i)
            for (std::size_t j=0; j<n; ++j) {
                if (level != 2) rLHS(i,j) += response.Material[i*n+j];
                if (level != 1) rLHS(i,j) += response.Geometric[i*n+j];
            }
    }
    if (ComputeRHS) {
        rRHS.resize(n,false);
        for (std::size_t i=0; i<n; ++i) rRHS[i]=-response.Force[i];
    }
}
} // namespace Kratos
