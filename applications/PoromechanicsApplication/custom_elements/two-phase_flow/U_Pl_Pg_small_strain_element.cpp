//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Danilo Cavalcanti
//                   Lorena Casallas
//                   Ignasi de Pouplana
//


// Application includes
#include "custom_elements/two-phase_flow/U_Pl_Pg_small_strain_element.hpp"

namespace Kratos
{

namespace {

template<class TPropertiesType, class TGeometryType>
void CalculateDynamicElementalMobility(double& rkrl, double& rkrg, const TPropertiesType& Prop, const TGeometryType& Geom)
{
    const double Slr = Prop.Has(RESIDUAL_LIQUID_SATURATION) ? Prop[RESIDUAL_LIQUID_SATURATION] : 0.02;
    const double Sgr = Prop.Has(RESIDUAL_GAS_SATURATION) ? Prop[RESIDUAL_GAS_SATURATION] : 0.001;
    const double pb = Prop.Has(GAS_ENTRY_PRESSURE) ? Prop[GAS_ENTRY_PRESSURE] : 5000.0;
    const double lambda = Prop.Has(PORE_SIZE_FACTOR) ? Prop[PORE_SIZE_FACTOR] : 3.0;
    const double krmin = Prop.Has(MINIMUM_RELATIVE_PERMEABILITY) ? Prop[MINIMUM_RELATIVE_PERMEABILITY] : 1.0e-9;
    const bool is_vangenuchten = Prop.Has(SATURATION_LAW_NAME) && (Prop[SATURATION_LAW_NAME] == "VanGenuchtenLaw");

    const unsigned int num_nodes = Geom.size();
    double Sl_sum = 0.0;
    if (is_vangenuchten) {
        const double n_vg = 1.0 / (1.0 - lambda);
        for (unsigned int i = 0; i < num_nodes; ++i) {
            const double pc_i = Geom[i].FastGetSolutionStepValue(GAS_PRESSURE) - Geom[i].FastGetSolutionStepValue(LIQUID_PRESSURE);
            double Sl_i = 1.0 - Sgr;
            if (pc_i > 0.0) {
                const double Se_i = std::pow(1.0 + std::pow(pc_i / pb, n_vg), -lambda);
                Sl_i = (1.0 - Sgr - Slr) * Se_i + Slr;
            }
            Sl_sum += Sl_i;
        }
    } else {
        for (unsigned int i = 0; i < num_nodes; ++i) {
            const double pc_i = Geom[i].FastGetSolutionStepValue(GAS_PRESSURE) - Geom[i].FastGetSolutionStepValue(LIQUID_PRESSURE);
            double Sl_i = 1.0 - Sgr;
            if (pc_i > pb) {
                Sl_i = (1.0 - Sgr - Slr) * std::pow(pb / pc_i, lambda) + Slr;
            }
            Sl_sum += Sl_i;
        }
    }
    const double Sl_mean = Sl_sum / static_cast<double>(num_nodes);
    const double Se_mean = (Sl_mean - Slr) / (1.0 - Sgr - Slr);

    if (Se_mean >= 1.0) {
        rkrl = 1.0;
        rkrg = krmin;
    } else if (Se_mean <= 0.0) {
        rkrl = krmin;
        rkrg = 1.0;
    } else {
        if (is_vangenuchten) {
            const double inv_m = 1.0 / lambda;
            const double term = 1.0 - std::pow(Se_mean, inv_m);
            rkrl = std::max(krmin, std::sqrt(Se_mean) * std::pow(1.0 - std::pow(term, lambda), 2.0));
            rkrg = std::max(krmin, std::pow(1.0 - Se_mean, 1.0 / 3.0) * std::pow(term, 2.0 * lambda));
        } else {
            const double nl = (2.0 + 3.0 * lambda) / lambda;
            const double ng = (2.0 + lambda) / lambda;
            rkrl = std::max(krmin, std::pow(Se_mean, nl));
            rkrg = std::max(krmin, (1.0 - Se_mean) * (1.0 - Se_mean) * (1.0 - std::pow(Se_mean, ng)));
        }
    }
}

}

template< unsigned int TDim, unsigned int TNumNodes >
Element::Pointer UPlPgSmallStrainElement<TDim,TNumNodes>::Create( IndexType NewId, NodesArrayType const& ThisNodes, PropertiesType::Pointer pProperties ) const
{
    return Element::Pointer( new UPlPgSmallStrainElement( NewId, this->GetGeometry().Create( ThisNodes ), pProperties ) );
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
Element::Pointer UPlPgSmallStrainElement<TDim,TNumNodes>::Create(IndexType NewId, GeometryType::Pointer pGeom, PropertiesType::Pointer pProperties) const
{
    return Element::Pointer( new UPlPgSmallStrainElement( NewId, pGeom, pProperties ) );
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
int UPlPgSmallStrainElement<TDim,TNumNodes>::Check( const ProcessInfo& rCurrentProcessInfo ) const
{
    KRATOS_TRY

    const PropertiesType& Prop = this->GetProperties();
    const GeometryType& Geom = this->GetGeometry();

    // Base class checks for positive area and Id > 0
    int ierr = Element::Check(rCurrentProcessInfo);
    if(ierr != 0) return ierr;

    if(Geom.DomainSize() < 1.0e-15)
        KRATOS_THROW_ERROR( std::logic_error, "DomainSize < 1.0e-15 for the element ", this->Id() )

    // Verify generic variables
    ierr = UPlPgElement<TDim,TNumNodes>::Check(rCurrentProcessInfo);
    if(ierr != 0) return ierr;

    // Verify specific properties
    if ( PERMEABILITY_XX.Key() == 0 || Prop.Has( PERMEABILITY_XX ) == false || Prop[PERMEABILITY_XX] < 0.0 )
        KRATOS_THROW_ERROR( std::invalid_argument,"PERMEABILITY_XX has Key zero, is not defined or has an invalid value at element", this->Id() )
    if ( PERMEABILITY_YY.Key() == 0 || Prop.Has( PERMEABILITY_YY ) == false || Prop[PERMEABILITY_YY] < 0.0 )
        KRATOS_THROW_ERROR( std::invalid_argument,"PERMEABILITY_YY has Key zero, is not defined or has an invalid value at element", this->Id() )
    if ( PERMEABILITY_XY.Key() == 0 || Prop.Has( PERMEABILITY_XY ) == false || Prop[PERMEABILITY_XY] < 0.0 )
        KRATOS_THROW_ERROR( std::invalid_argument,"PERMEABILITY_XY has Key zero, is not defined or has an invalid value at element", this->Id() )
    if constexpr (TDim > 2)
    {
        if ( PERMEABILITY_ZZ.Key() == 0 || Prop.Has( PERMEABILITY_ZZ ) == false || Prop[PERMEABILITY_ZZ] < 0.0 )
            KRATOS_THROW_ERROR( std::invalid_argument,"PERMEABILITY_ZZ has Key zero, is not defined or has an invalid value at element", this->Id() )
        if ( PERMEABILITY_YZ.Key() == 0 || Prop.Has( PERMEABILITY_YZ ) == false || Prop[PERMEABILITY_YZ] < 0.0 )
            KRATOS_THROW_ERROR( std::invalid_argument,"PERMEABILITY_YZ has Key zero, is not defined or has an invalid value at element", this->Id() )
        if ( PERMEABILITY_ZX.Key() == 0 || Prop.Has( PERMEABILITY_ZX ) == false || Prop[PERMEABILITY_ZX] < 0.0 )
            KRATOS_THROW_ERROR( std::invalid_argument,"PERMEABILITY_ZX has Key zero, is not defined or has an invalid value at element", this->Id() )
    }
    if ( BIOT_COEFFICIENT.Key() == 0 || Prop.Has( BIOT_COEFFICIENT ) == false || Prop[BIOT_COEFFICIENT] < 0.0 )
        KRATOS_THROW_ERROR( std::invalid_argument,"BIOT_COEFFICIENT has Key zero, is not defined or has an invalid value at element", this->Id() )
    if ( GAS_DIFFUSION_COEFF.Key() == 0 || Prop.Has( GAS_DIFFUSION_COEFF ) == false || Prop[GAS_DIFFUSION_COEFF] < 0.0 )
        KRATOS_THROW_ERROR( std::invalid_argument,"GAS_DIFFUSION_COEFF has Key zero, is not defined or has an invalid value at element", this->Id() )

    // Verify the constitutive law
    if ( CONSTITUTIVE_LAW.Key() == 0 || Prop.Has( CONSTITUTIVE_LAW ) == false )
        KRATOS_THROW_ERROR( std::invalid_argument, "CONSTITUTIVE_LAW has Key zero or is not defined at element ", this->Id() )
    if ( Prop[CONSTITUTIVE_LAW] != NULL )
    {
        // Verify compatibility of the element with the constitutive law
        ConstitutiveLaw::Features LawFeatures;
        Prop[CONSTITUTIVE_LAW]->GetLawFeatures(LawFeatures);
        bool correct_strain_measure = false;
        for(unsigned int i=0; i<LawFeatures.mStrainMeasures.size(); i++)
        {
            if(LawFeatures.mStrainMeasures[i] == ConstitutiveLaw::StrainMeasure_Infinitesimal)
                correct_strain_measure = true;
        }
        if( correct_strain_measure == false )
            KRATOS_THROW_ERROR( std::logic_error, "constitutive law is not compatible with the element type", " StrainMeasure_Infinitesimal " );

        // Check constitutive law
        ierr = Prop[CONSTITUTIVE_LAW]->Check( Prop, Geom, rCurrentProcessInfo );
    }
    else
        KRATOS_THROW_ERROR( std::logic_error, "A constitutive law needs to be specified for the element ", this->Id() )

    // Verify the saturation law
    if ( SATURATION_LAW_NAME.Key() == 0 || Prop.Has( SATURATION_LAW_NAME ) == false ) {
        KRATOS_THROW_ERROR( std::invalid_argument, "SATURATION_LAW_NAME has Key zero or is not defined at element ", this->Id() )
    } else {
        // Check saturation law
        ierr = mSaturationLawVector[0]->Check( Prop, Geom, rCurrentProcessInfo );
    }

    return ierr;

    KRATOS_CATCH( "" );
}

//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::InitializeNonLinearIteration(const ProcessInfo& rCurrentProcessInfo)
{
    //Defining necessary variables
    const GeometryType& Geom = this->GetGeometry();
    const unsigned int NumGPoints = Geom.IntegrationPointsNumber( mThisIntegrationMethod );
    const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
    GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
    Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);

    const unsigned int strain_size = this->GetProperties().GetValue( CONSTITUTIVE_LAW )->GetStrainSize();
    Matrix B(strain_size,TNumNodes*TDim);
    noalias(B) = ZeroMatrix(strain_size,TNumNodes*TDim);
    array_1d<double,TNumNodes*TDim> DisplacementVector;
    PoroElementUtilities::GetNodalVariableVector(DisplacementVector,Geom,DISPLACEMENT);

    //Create constitutive law parameters:
    Vector StrainVector(strain_size);
    Vector StressVector(strain_size);
    Matrix ConstitutiveMatrix(strain_size,strain_size);
    Vector Np(TNumNodes);
    Matrix GradNpT(TNumNodes,TDim);
    Matrix F = identity_matrix<double>(TDim);
    double detF = 1.0;
    ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,this->GetProperties(),rCurrentProcessInfo);
    ConstitutiveParameters.Set(ConstitutiveLaw::COMPUTE_STRESS);
    ConstitutiveParameters.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);
    ConstitutiveParameters.Set(ConstitutiveLaw::INITIALIZE_MATERIAL_RESPONSE); //Note: this is for nonlocal damage
    ConstitutiveParameters.SetConstitutiveMatrix(ConstitutiveMatrix);
    ConstitutiveParameters.SetStressVector(StressVector);
    ConstitutiveParameters.SetStrainVector(StrainVector);
    ConstitutiveParameters.SetShapeFunctionsValues(Np);
    ConstitutiveParameters.SetShapeFunctionsDerivatives(GradNpT);
    ConstitutiveParameters.SetDeformationGradientF(F);
    ConstitutiveParameters.SetDeterminantF(detF);

    //Loop over integration points
    for( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++)
    {
        noalias(Np) = row(NContainer,GPoint);

        this->CalculateKinematics(GradNpT,B,StrainVector,DN_DXContainer,DisplacementVector,GPoint);

        // Compute Stress
        mConstitutiveLawVector[GPoint]->CalculateMaterialResponseCauchy(ConstitutiveParameters);
    }
}

//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::FinalizeNonLinearIteration(const ProcessInfo& rCurrentProcessInfo)
{
    this->InitializeNonLinearIteration(rCurrentProcessInfo);
}

//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::FinalizeSolutionStep( const ProcessInfo& rCurrentProcessInfo )
{
    KRATOS_TRY

    //Defining necessary variables
    const GeometryType& Geom = this->GetGeometry();
    const unsigned int NumGPoints = Geom.IntegrationPointsNumber( mThisIntegrationMethod );
    const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
    GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
    Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);

    const unsigned int strain_size = this->GetProperties().GetValue( CONSTITUTIVE_LAW )->GetStrainSize();
    Matrix B(strain_size,TNumNodes*TDim);
    noalias(B) = ZeroMatrix(strain_size,TNumNodes*TDim);
    array_1d<double,TNumNodes*TDim> DisplacementVector;
    PoroElementUtilities::GetNodalVariableVector(DisplacementVector,Geom,DISPLACEMENT);

    //Create constitutive law parameters:
    Vector StrainVector(strain_size);
    Vector StressVector(strain_size);
    Matrix ConstitutiveMatrix(strain_size,strain_size);
    Vector Np(TNumNodes);
    Matrix GradNpT(TNumNodes,TDim);
    Matrix F = identity_matrix<double>(TDim);
    double detF = 1.0;
    ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,this->GetProperties(),rCurrentProcessInfo);
    ConstitutiveParameters.SetConstitutiveMatrix(ConstitutiveMatrix);
    ConstitutiveParameters.SetStressVector(StressVector);
    ConstitutiveParameters.SetStrainVector(StrainVector);
    ConstitutiveParameters.SetShapeFunctionsValues(Np);
    ConstitutiveParameters.SetShapeFunctionsDerivatives(GradNpT);
    ConstitutiveParameters.SetDeterminantF(detF);
    ConstitutiveParameters.SetDeformationGradientF(F);
    ConstitutiveParameters.Set(ConstitutiveLaw::COMPUTE_STRESS);
    ConstitutiveParameters.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);

    if(rCurrentProcessInfo[NODAL_SMOOTHING] == true)
    {
        Matrix StressContainer(NumGPoints,strain_size);

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            this->CalculateKinematics(GradNpT,B,StrainVector,DN_DXContainer,DisplacementVector,GPoint);

            noalias(Np) = row(NContainer,GPoint);

            //compute constitutive tensor and/or stresses
            mConstitutiveLawVector[GPoint]->FinalizeMaterialResponseCauchy(ConstitutiveParameters);
            this->SaveGPStress(StressContainer,StressVector,strain_size,GPoint);
        }
        this->ExtrapolateGPValues(StressContainer,strain_size);
    }
    else
    {
        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            this->CalculateKinematics(GradNpT,B,StrainVector,DN_DXContainer,DisplacementVector,GPoint);

            noalias(Np) = row(NContainer,GPoint);

            //compute constitutive tensor and/or stresses
            mConstitutiveLawVector[GPoint]->FinalizeMaterialResponseCauchy(ConstitutiveParameters);
        }
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateOnIntegrationPoints( const Variable<double>& rVariable,std::vector<double>& rOutput,
                                                                            const ProcessInfo& rCurrentProcessInfo )
{
    KRATOS_TRY

    const GeometryType& Geom = this->GetGeometry();
    const unsigned int NumGPoints = Geom.IntegrationPointsNumber( mThisIntegrationMethod );

    if ( rOutput.size() != NumGPoints )
        rOutput.resize( NumGPoints, false );

    if (rVariable == VON_MISES_STRESS) {
        //Defining necessary variables
        const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);
        const unsigned int strain_size = this->GetProperties().GetValue( CONSTITUTIVE_LAW )->GetStrainSize();

        Matrix B(strain_size,TNumNodes*TDim);
        noalias(B) = ZeroMatrix(strain_size,TNumNodes*TDim);
        array_1d<double,TNumNodes*TDim> DisplacementVector;
        PoroElementUtilities::GetNodalVariableVector(DisplacementVector,Geom,DISPLACEMENT);

        //Create constitutive law parameters:
        Vector StrainVector(strain_size);
        Vector StressVector(strain_size);
        Matrix ConstitutiveMatrix(strain_size,strain_size);
        Vector Np(TNumNodes);
        Matrix GradNpT(TNumNodes,TDim);
        Matrix F = identity_matrix<double>(TDim);
        double detF = 1.0;
        ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,this->GetProperties(),rCurrentProcessInfo);
        ConstitutiveParameters.Set(ConstitutiveLaw::COMPUTE_STRESS);
        ConstitutiveParameters.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);
        ConstitutiveParameters.SetConstitutiveMatrix(ConstitutiveMatrix);
        ConstitutiveParameters.SetStressVector(StressVector);
        ConstitutiveParameters.SetStrainVector(StrainVector);
        ConstitutiveParameters.SetShapeFunctionsValues(Np);
        ConstitutiveParameters.SetShapeFunctionsDerivatives(GradNpT);
        ConstitutiveParameters.SetDeterminantF(detF);
        ConstitutiveParameters.SetDeformationGradientF(F);

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            this->CalculateKinematics(GradNpT,B,StrainVector,DN_DXContainer,DisplacementVector,GPoint);

            noalias(Np) = row(NContainer,GPoint);

            //compute constitutive tensor and/or stresses
            mConstitutiveLawVector[GPoint]->CalculateMaterialResponseCauchy(ConstitutiveParameters);

            rOutput[GPoint] = ElementUtilities::CalculateVonMises(StressVector);
        }

    } else if (rVariable == LIQUID_SATURATION_DEGREE) {
        //Previous definitions
        const PropertiesType& Prop = this->GetProperties();

        //Containers of variables at all integration points
        const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);

        //Constitutive Law parameters
        ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);

        //Saturation Law paremeters
        SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

        //Element variables
        ElementVariables Variables;
        this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            //Compute GradNpT (passed to the SaturationLaw)
            this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

            //Compute Np
            noalias(Variables.Np) = row(NContainer,GPoint);

            //Compute Saturation Law variables: Sl, dSldPc
            mSaturationLawVector[GPoint]->CalculateSaturation(SaturationParameters);

            rOutput[GPoint] = Variables.Sl;
        }

    } else if (rVariable == GAS_SATURATION_DEGREE) {
        //Previous definitions
        const PropertiesType& Prop = this->GetProperties();

        //Containers of variables at all integration points
        const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);

        //Constitutive Law parameters
        ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);

        //Saturation Law paremeters
        SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

        //Element variables
        ElementVariables Variables;
        this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            //Compute GradNpT (passed to the SaturationLaw)
            this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

            //Compute Np
            noalias(Variables.Np) = row(NContainer,GPoint);

            //Compute Saturation Law variables: Sl, dSldPc
            mSaturationLawVector[GPoint]->CalculateSaturation(SaturationParameters);

            rOutput[GPoint] = 1.0-Variables.Sl;
        }
    
    } else if (rVariable == LIQUID_RELATIVE_PERMEABILITY) {
        //Previous definitions
        const PropertiesType& Prop = this->GetProperties();

        //Containers of variables at all integration points
        const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);

        //Constitutive Law parameters
        ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);

        //Saturation Law paremeters
        SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

        //Element variables
        ElementVariables Variables;
        this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            //Compute GradNpT (passed to the SaturationLaw)
            this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

            //Compute Np
            noalias(Variables.Np) = row(NContainer,GPoint);

            //Compute Saturation Law variables: Sl, dSldPc, krl and krg
            mSaturationLawVector[GPoint]->CalculateMaterialResponse(SaturationParameters);


            rOutput[GPoint] = Variables.krl;
        }

    } else if (rVariable == GAS_RELATIVE_PERMEABILITY) {
        //Previous definitions
        const PropertiesType& Prop = this->GetProperties();

        //Containers of variables at all integration points
        const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);

        //Constitutive Law parameters
        ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);

        //Saturation Law paremeters
        SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

        //Element variables
        ElementVariables Variables;
        this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            //Compute GradNpT (passed to the SaturationLaw)
            this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

            //Compute Np
            noalias(Variables.Np) = row(NContainer,GPoint);

            //Compute Saturation Law variables: Sl, dSldPc, krl and krg
            mSaturationLawVector[GPoint]->CalculateMaterialResponse(SaturationParameters);


            rOutput[GPoint] = Variables.krg;
        }

    } else {
        UPlPgElement<TDim,TNumNodes>::CalculateOnIntegrationPoints(rVariable,rOutput,rCurrentProcessInfo);
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateOnIntegrationPoints( const Variable<array_1d<double,3>>& rVariable,std::vector<array_1d<double,3>>& rOutput,
                                                                            const ProcessInfo& rCurrentProcessInfo )
{
    KRATOS_TRY

    const GeometryType& Geom = this->GetGeometry();
    const unsigned int NumGPoints = Geom.IntegrationPointsNumber( mThisIntegrationMethod );

    if ( rOutput.size() != NumGPoints )
        rOutput.resize( NumGPoints );

    if (rVariable == LIQUID_FLUX_VECTOR) {
        //Previous definitions
        const PropertiesType& Prop = this->GetProperties();

        //Containers of variables at all integration points
        const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);

        //Constitutive Law parameters
        ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);

        //Saturation Law paremeters
        SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

        //Element variables
        ElementVariables Variables;
        this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

        // Necessary variables
        array_1d<double,TDim> GradLiquidPressureTerm;
        array_1d<double,TDim> LiquidFlux;

        //Loop over integration points
        for( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++)
        {
            //Compute GradNpT, B and StrainVector
            this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

            //Compute Np, Nu and BodyAcceleration
            noalias(Variables.Np) = row(NContainer,GPoint);
            PoroElementUtilities::InterpolateVariableWithComponents(Variables.BodyAcceleration,NContainer,Variables.VolumeAcceleration,GPoint);

            //Compute Saturation Law variables: Sl, dSldPc, krl and krg
            mSaturationLawVector[GPoint]->CalculateMaterialResponse(SaturationParameters);

            // Dynamic elemental mobility (PorousLab scheme)
            CalculateDynamicElementalMobility(Variables.krl, Variables.krg, Prop, Geom);

            noalias(GradLiquidPressureTerm) = prod(trans(Variables.GradNpT),Variables.LiquidPressureVector);
            noalias(GradLiquidPressureTerm) += -Variables.LiquidDensity*Variables.BodyAcceleration;

            noalias(LiquidFlux) = -Variables.krl/(Variables.Porosity*Variables.Sl*Variables.LiquidDynamicViscosity)*
                                    prod(mIntrinsicPermeability,GradLiquidPressureTerm);

            PoroElementUtilities::FillArray1dOutput(rOutput[GPoint],LiquidFlux);
        }
        
    } else if (rVariable == GAS_FLUX_VECTOR) {
        //Previous definitions
        const PropertiesType& Prop = this->GetProperties();

        //Containers of variables at all integration points
        const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);

        //Constitutive Law parameters
        ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);

        //Saturation Law paremeters
        SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

        //Element variables
        ElementVariables Variables;
        this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

        // Necessary variables
        array_1d<double,TDim> GradGasPressureTerm;
        array_1d<double,TDim> GasFlux;

        //Loop over integration points
        for( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++)
        {
            //Compute GradNpT, B and StrainVector
            this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

            //Compute Np, Nu and BodyAcceleration
            noalias(Variables.Np) = row(NContainer,GPoint);
            PoroElementUtilities::InterpolateVariableWithComponents(Variables.BodyAcceleration,NContainer,Variables.VolumeAcceleration,GPoint);

            //Compute Saturation Law variables: Sl, dSldPc, krl and krg
            mSaturationLawVector[GPoint]->CalculateMaterialResponse(SaturationParameters);

            // Dynamic elemental mobility (PorousLab scheme)
            CalculateDynamicElementalMobility(Variables.krl, Variables.krg, Prop, Geom);

            noalias(GradGasPressureTerm) = prod(trans(Variables.GradNpT),Variables.GasPressureVector);
            noalias(GradGasPressureTerm) += -Variables.GasDensity*Variables.BodyAcceleration;

            noalias(GasFlux) = -Variables.krg/(Variables.Porosity*(1.0-Variables.Sl)*Variables.GasDynamicViscosity)*
                                    prod(mIntrinsicPermeability,GradGasPressureTerm);

            PoroElementUtilities::FillArray1dOutput(rOutput[GPoint],GasFlux);
        }

    } else if (rVariable == LIQUID_PRESSURE_GRADIENT) {

        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);

        //Defining necessary variables
        array_1d<double,TNumNodes> LiquidPressureVector;
        for(unsigned int i=0; i<TNumNodes; i++)
            LiquidPressureVector[i] = Geom[i].FastGetSolutionStepValue(LIQUID_PRESSURE);
        BoundedMatrix<double,TNumNodes, TDim> GradNpT;
        array_1d<double,TDim> GradLiquidPressure;

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            noalias(GradNpT) = DN_DXContainer[GPoint];

            noalias(GradLiquidPressure) = prod(trans(GradNpT),LiquidPressureVector);

            PoroElementUtilities::FillArray1dOutput(rOutput[GPoint],GradLiquidPressure);
        }

    } else if (rVariable == GAS_PRESSURE_GRADIENT) {
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);

        //Defining necessary variables
        array_1d<double,TNumNodes> GasPressureVector;
        for(unsigned int i=0; i<TNumNodes; i++)
            GasPressureVector[i] = Geom[i].FastGetSolutionStepValue(GAS_PRESSURE);
        BoundedMatrix<double,TNumNodes, TDim> GradNpT;
        array_1d<double,TDim> GradGasPressure;

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            noalias(GradNpT) = DN_DXContainer[GPoint];

            noalias(GradGasPressure) = prod(trans(GradNpT),GasPressureVector);

            PoroElementUtilities::FillArray1dOutput(rOutput[GPoint],GradGasPressure);
        }

    } else {
        UPlPgElement<TDim,TNumNodes>::CalculateOnIntegrationPoints(rVariable,rOutput,rCurrentProcessInfo);
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateOnIntegrationPoints( const Variable<Matrix>& rVariable, std::vector<Matrix>& rOutput,
                                                                                const ProcessInfo& rCurrentProcessInfo )
{
    KRATOS_TRY

    const GeometryType& Geom = this->GetGeometry();
    const unsigned int NumGPoints = Geom.IntegrationPointsNumber( mThisIntegrationMethod );

    if ( rOutput.size() != NumGPoints )
        rOutput.resize( NumGPoints );

    if(rVariable == EFFECTIVE_STRESS_TENSOR)
    {
        //Defining necessary variables
        const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);
        const unsigned int cl_dimension = this->GetProperties().GetValue( CONSTITUTIVE_LAW )->WorkingSpaceDimension();
        const unsigned int strain_size = this->GetProperties().GetValue( CONSTITUTIVE_LAW )->GetStrainSize();

        Matrix B(strain_size,TNumNodes*TDim);
        noalias(B) = ZeroMatrix(strain_size,TNumNodes*TDim);
        array_1d<double,TNumNodes*TDim> DisplacementVector;
        PoroElementUtilities::GetNodalVariableVector(DisplacementVector,Geom,DISPLACEMENT);

        //Create constitutive law parameters:
        Vector StrainVector(strain_size);
        Vector StressVector(strain_size);
        Matrix ConstitutiveMatrix(strain_size,strain_size);
        Vector Np(TNumNodes);
        Matrix GradNpT(TNumNodes,TDim);
        Matrix F = identity_matrix<double>(TDim);
        double detF = 1.0;
        ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,this->GetProperties(),rCurrentProcessInfo);
        ConstitutiveParameters.Set(ConstitutiveLaw::COMPUTE_STRESS);
        ConstitutiveParameters.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);
        ConstitutiveParameters.SetConstitutiveMatrix(ConstitutiveMatrix);
        ConstitutiveParameters.SetStressVector(StressVector);
        ConstitutiveParameters.SetStrainVector(StrainVector);
        ConstitutiveParameters.SetShapeFunctionsValues(Np);
        ConstitutiveParameters.SetShapeFunctionsDerivatives(GradNpT);
        ConstitutiveParameters.SetDeterminantF(detF);
        ConstitutiveParameters.SetDeformationGradientF(F);

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            this->CalculateKinematics(GradNpT,B,StrainVector,DN_DXContainer,DisplacementVector,GPoint);

            noalias(Np) = row(NContainer,GPoint);

            //compute constitutive tensor and/or stresses
            mConstitutiveLawVector[GPoint]->CalculateMaterialResponseCauchy(ConstitutiveParameters);

            rOutput[GPoint].resize(cl_dimension,cl_dimension,false );
            rOutput[GPoint] = MathUtils<double>::StressVectorToTensor(StressVector);
        }
    }
    else if(rVariable == TOTAL_STRESS_TENSOR)
    {
        //Defining necessary variables
        const PropertiesType& Prop = this->GetProperties();
        const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);
        const unsigned int cl_dimension = this->GetProperties().GetValue( CONSTITUTIVE_LAW )->WorkingSpaceDimension();

        //Constitutive Law parameters
        ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);
        ConstitutiveParameters.Set(ConstitutiveLaw::COMPUTE_STRESS);
        ConstitutiveParameters.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);

        //Saturation Law paremeters
        SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

        //Element variables
        ElementVariables Variables;
        this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

        // Total pressure (of the solid phase)
        double TotalPressure = 0.0;
        double LiquidPressure;
        double GasPressure;

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            //Compute GradNpT, B and StrainVector
            this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

            //Compute Np, Nu and BodyAcceleration
            noalias(Variables.Np) = row(NContainer,GPoint);
            PoroElementUtilities::CalculateNuMatrix(Variables.Nu,NContainer,GPoint);
            PoroElementUtilities::InterpolateVariableWithComponents(Variables.BodyAcceleration,NContainer,Variables.VolumeAcceleration,GPoint);

            //Compute Saturation Law variables: Sl, dSldPc, krl and krg
            mSaturationLawVector[GPoint]->CalculateMaterialResponse(SaturationParameters);


            // Update the density based on the new saturation degree
            this->UpdateDensity(Variables);

            //Compute constitutive tensor and stresses
            mConstitutiveLawVector[GPoint]->CalculateMaterialResponseCauchy(ConstitutiveParameters);

            LiquidPressure = 0.0;
            GasPressure = 0.0;
            for(unsigned int i = 0; i < TNumNodes; i++)
            {
                LiquidPressure += NContainer(GPoint,i)*Variables.LiquidPressureVector[i];
                GasPressure += NContainer(GPoint,i)*Variables.GasPressureVector[i];
            }
            TotalPressure = Variables.Sl*LiquidPressure + (1.0-Variables.Sl)*GasPressure;

            noalias(Variables.StressVector) += -Variables.BiotCoefficient*TotalPressure*Variables.VoigtVector;

            rOutput[GPoint].resize(cl_dimension,cl_dimension,false );
            rOutput[GPoint] = MathUtils<double>::StressVectorToTensor(Variables.StressVector);
        }
    }
    else if(rVariable == GREEN_LAGRANGE_STRAIN_TENSOR)
    {
        //Defining necessary variables
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);
        const unsigned int cl_dimension = this->GetProperties().GetValue( CONSTITUTIVE_LAW )->WorkingSpaceDimension();
        const unsigned int strain_size = this->GetProperties().GetValue( CONSTITUTIVE_LAW )->GetStrainSize();

        Matrix B(strain_size,TNumNodes*TDim);
        noalias(B) = ZeroMatrix(strain_size,TNumNodes*TDim);
        Matrix GradNpT(TNumNodes,TDim);
        array_1d<double,TNumNodes*TDim> DisplacementVector;
        PoroElementUtilities::GetNodalVariableVector(DisplacementVector,Geom,DISPLACEMENT);
        Vector StrainVector(strain_size);

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            this->CalculateKinematics(GradNpT,B,StrainVector,DN_DXContainer,DisplacementVector,GPoint);

            rOutput[GPoint].resize(cl_dimension,cl_dimension,false );
            rOutput[GPoint] = MathUtils<double>::StrainVectorToTensor(StrainVector);
        }
    }
    else if(rVariable == PERMEABILITY_MATRIX)
    {
        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            rOutput[GPoint].resize(TDim,TDim,false);
            noalias(rOutput[GPoint]) = mIntrinsicPermeability;
        }
    } else if(rVariable == LIQUID_PERMEABILITY_MATRIX)
    {
        //Previous definitions
        const PropertiesType& Prop = this->GetProperties();

        //Containers of variables at all integration points
        const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);

        //Constitutive Law parameters
        ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);

        //Saturation Law paremeters
        SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

        //Element variables
        ElementVariables Variables;
        this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            //Compute GradNpT (passed to the SaturationLaw)
            this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

            //Compute Np
            noalias(Variables.Np) = row(NContainer,GPoint);

            //Compute Saturation Law variables: Sl, dSldPc, krl and krg
            mSaturationLawVector[GPoint]->CalculateMaterialResponse(SaturationParameters);


            rOutput[GPoint].resize(TDim,TDim,false);
            noalias(rOutput[GPoint]) = Variables.krl*mIntrinsicPermeability;
        }
    } else if(rVariable == GAS_PERMEABILITY_MATRIX)
    {
        //Previous definitions
        const PropertiesType& Prop = this->GetProperties();

        //Containers of variables at all integration points
        const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
        GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
        Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,mThisIntegrationMethod);

        //Constitutive Law parameters
        ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);

        //Saturation Law paremeters
        SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

        //Element variables
        ElementVariables Variables;
        this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

        //Loop over integration points
        for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
        {
            //Compute GradNpT (passed to the SaturationLaw)
            this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

            //Compute Np
            noalias(Variables.Np) = row(NContainer,GPoint);

            //Compute Saturation Law variables: Sl, dSldPc, krl and krg
            mSaturationLawVector[GPoint]->CalculateMaterialResponse(SaturationParameters);


            rOutput[GPoint].resize(TDim,TDim,false);
            noalias(rOutput[GPoint]) = Variables.krg*mIntrinsicPermeability;
        }
    } else {
        UPlPgElement<TDim,TNumNodes>::CalculateOnIntegrationPoints(rVariable,rOutput,rCurrentProcessInfo);
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateStiffnessMatrix( MatrixType& rStiffnessMatrix, const ProcessInfo& rCurrentProcessInfo )
{
    KRATOS_TRY

    const unsigned int element_size = TNumNodes * (TDim + 2);

    //Resizing mass matrix
    if ( rStiffnessMatrix.size1() != element_size )
        rStiffnessMatrix.resize( element_size, element_size, false );
    noalias( rStiffnessMatrix ) = ZeroMatrix( element_size, element_size );

    //Previous definitions
    const PropertiesType& Prop = this->GetProperties();
    const GeometryType& Geom = this->GetGeometry();
    const GeometryType::IntegrationPointsArrayType& integration_points = Geom.IntegrationPoints( mThisIntegrationMethod );
    const unsigned int NumGPoints = integration_points.size();

    //Containers of variables at all integration points
    const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
    GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
    Vector detJContainer(NumGPoints);
    Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,detJContainer,mThisIntegrationMethod);

    //Constitutive Law parameters
    ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);
    ConstitutiveParameters.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
    ConstitutiveParameters.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);

    //Saturation Law paremeters
    SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

    //Element variables
    ElementVariables Variables;
    this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

    //Loop over integration points
    for( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++)
    {
        //Compute Np, GradNpT, B and StrainVector
        noalias(Variables.Np) = row(NContainer,GPoint);
        this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

        //Compute constitutive tensor
        mConstitutiveLawVector[GPoint]->CalculateMaterialResponseCauchy(ConstitutiveParameters);

        //Compute weighting coefficient for integration
        this->CalculateIntegrationCoefficient(Variables.IntegrationCoefficient, detJContainer[GPoint], integration_points[GPoint].Weight() );

        //Compute stiffness matrix
        this->CalculateAndAddStiffnessMatrix(rStiffnessMatrix, Variables);
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateMassMatrix( MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo )
{
    KRATOS_TRY

    const unsigned int element_size = TNumNodes * (TDim + 2);

    //Resizing mass matrix
    if ( rMassMatrix.size1() != element_size )
        rMassMatrix.resize( element_size, element_size, false );
    noalias( rMassMatrix ) = ZeroMatrix( element_size, element_size );

    //Previous definitions
    const PropertiesType& Prop = this->GetProperties();
    const GeometryType& Geom = this->GetGeometry();
    const GeometryType::IntegrationPointsArrayType& integration_points = Geom.IntegrationPoints( mThisIntegrationMethod );
    const unsigned int NumGPoints = integration_points.size();

    //Containers of variables at all integration points
    const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
    GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
    Vector detJContainer(NumGPoints);
    Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,detJContainer,mThisIntegrationMethod);

    //Constitutive Law parameters
    ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);

    //Saturation Law paremeters
    SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

    //Element variables
    ElementVariables Variables;
    this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

    //Loop over integration points
    for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
    {
        //Compute GradNpT (passed to the SaturationLaw)
        this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

        //Compute Np and Nu
        noalias(Variables.Np) = row(NContainer,GPoint);
        PoroElementUtilities::CalculateNuMatrix(Variables.Nu,NContainer,GPoint);

        //Compute Saturation Law variables: Sl, dSldPc
        mSaturationLawVector[GPoint]->CalculateSaturation(SaturationParameters);

        // Update the density based on the new saturation degree
        this->UpdateDensity(Variables);

        //Compute weighting coefficient for integration
        this->CalculateIntegrationCoefficient(Variables.IntegrationCoefficient, detJContainer[GPoint], integration_points[GPoint].Weight() );

        //Adding contribution to Mass matrix
        this->CalculateAndAddMassMatrix(rMassMatrix, Variables);
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateLumpedMassMatrix( MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo )
{
    KRATOS_TRY

    const unsigned int element_size = TNumNodes * (TDim + 2);

    //Resizing mass matrix
    if ( rLeftHandSideMatrix.size1() != element_size )
        rLeftHandSideMatrix.resize( element_size, element_size, false );
    noalias( rLeftHandSideMatrix ) = ZeroMatrix( element_size, element_size );

    //Previous definitions
    const PropertiesType& Prop = this->GetProperties();
    const GeometryType& Geom = this->GetGeometry();
    const GeometryType::IntegrationPointsArrayType& integration_points = Geom.IntegrationPoints( mThisIntegrationMethod );
    const unsigned int NumGPoints = integration_points.size();

    // Initialize elemenatal total mass
    double total_mass = 0.0;

    //Containers of variables at all integration points
    const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
    GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
    Vector detJContainer(NumGPoints);
    Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,detJContainer,mThisIntegrationMethod);

    //Constitutive Law parameters
    ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);

    //Saturation Law paremeters
    SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

    //Element variables
    ElementVariables Variables;
    this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

    //Loop over integration points
    for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
    {
        //Compute GradNpT (passed to the SaturationLaw)
        this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

        //Compute Np
        noalias(Variables.Np) = row(NContainer,GPoint);

        //Compute Saturation Law variables: Sl, dSldPc
        mSaturationLawVector[GPoint]->CalculateSaturation(SaturationParameters);

        // Update the density based on the new saturation degree
        this->UpdateDensity(Variables);

        //Compute weighting coefficient for integration
        this->CalculateIntegrationCoefficient(Variables.IntegrationCoefficient, detJContainer[GPoint], integration_points[GPoint].Weight() );

        total_mass += Variables.Density * Variables.IntegrationCoefficient;
    }

    // LUMPED MASS MATRIX
    Vector lumping_factors;
    lumping_factors = Geom.LumpingFactors( lumping_factors );

    for ( IndexType i = 0; i < TNumNodes; ++i ) {
        const double temp = lumping_factors[i] * total_mass;
        for ( IndexType j = 0; j < TDim; ++j ) {
            IndexType index = i * (TDim + 1) + j;
            rLeftHandSideMatrix(index,index) = temp;
        }
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddMassMatrix(MatrixType& rLeftHandSideMatrix, ElementVariables& rVariables)
{
    noalias(rVariables.UMatrix) = rVariables.Density*prod(trans(rVariables.Nu),rVariables.Nu)*rVariables.IntegrationCoefficient;

    //Distribute stiffness block matrix into the elemental matrix
    PoroElementUtilities::AssembleUBlockTwoPhaseFlowMatrix(rLeftHandSideMatrix,rVariables.UMatrix);
}

//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAll( MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo )
{

    KRATOS_TRY

    //Previous definitions
    const PropertiesType& Prop = this->GetProperties();
    const GeometryType& Geom = this->GetGeometry();
    const GeometryType::IntegrationPointsArrayType& integration_points = Geom.IntegrationPoints( mThisIntegrationMethod );
    const unsigned int NumGPoints = integration_points.size();

    //Containers of variables at all integration points
    const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
    GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
    Vector detJContainer(NumGPoints);
    Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,detJContainer,mThisIntegrationMethod);

    //Constitutive Law parameters
    ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);
    ConstitutiveParameters.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
    ConstitutiveParameters.Set(ConstitutiveLaw::COMPUTE_STRESS);
    ConstitutiveParameters.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);

    //Saturation Law paremeters
    SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

    //Element variables
    ElementVariables Variables;
    this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

    BoundedMatrix<double, TNumNodes, TNumNodes> ElemPermeabilityMatrix = ZeroMatrix(TNumNodes, TNumNodes);
    array_1d<double, TNumNodes> ElemFluidBodyFlow = ZeroVector(TNumNodes);
    double ElemVolume = 0.0;
    array_1d<double, TNumNodes> ElemVolumetricFlow = ZeroVector(TNumNodes);
    BoundedMatrix<double, TNumNodes*TDim, TNumNodes> ElemCouplingMatrix = ZeroMatrix(TNumNodes*TDim, TNumNodes);

    //Loop over integration points
    for( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++)
    {
        //Compute GradNpT, B and StrainVector
        this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

        //Compute Np, Nu and BodyAcceleration
        noalias(Variables.Np) = row(NContainer,GPoint);
        PoroElementUtilities::CalculateNuMatrix(Variables.Nu,NContainer,GPoint);
        PoroElementUtilities::InterpolateVariableWithComponents(Variables.BodyAcceleration,NContainer,Variables.VolumeAcceleration,GPoint);

        //Compute Saturation Law variables: Sl, dSldPc, krl and krg
        mSaturationLawVector[GPoint]->CalculateMaterialResponse(SaturationParameters);

        this->UpdateDensity(Variables);

        //Compute constitutive tensor and stresses
        mConstitutiveLawVector[GPoint]->CalculateMaterialResponseCauchy(ConstitutiveParameters);

        //Compute weighting coefficient for integration
        this->CalculateIntegrationCoefficient(Variables.IntegrationCoefficient, detJContainer[GPoint], integration_points[GPoint].Weight() );

        // Accumulate element permeability matrix, fluid body flow and volume
        noalias(Variables.PDimMatrix) = prod(Variables.GradNpT, mIntrinsicPermeability);
        noalias(ElemPermeabilityMatrix) += prod(Variables.PDimMatrix, trans(Variables.GradNpT)) * Variables.IntegrationCoefficient;
        noalias(ElemFluidBodyFlow) += prod(Variables.PDimMatrix, Variables.BodyAcceleration) * Variables.IntegrationCoefficient;
        ElemVolume += Variables.IntegrationCoefficient;

        // Volumetric strain flow and coupling matrix Q = \int B^T m Np d\Omega
        const array_1d<double, TNumNodes*TDim> Bu_m = prod(trans(Variables.B), Variables.VoigtVector);
        const double devdt = inner_prod(Bu_m, Variables.VelocityVector);
        noalias(ElemVolumetricFlow) += Variables.Np * devdt * Variables.IntegrationCoefficient;
        noalias(ElemCouplingMatrix) += outer_prod(Bu_m, Variables.Np) * Variables.IntegrationCoefficient;

        //Contributions to the left hand side (mechanics and HM coupling)
        this->CalculateAndAddLHS(rLeftHandSideMatrix, Variables);

        //Contributions to the right hand side (mechanics and HM coupling)
        this->CalculateAndAddRHS(rRightHandSideVector, Variables);
    }

    // Add exact PorousLab / CODE_BRIGHT fluid storage and advective terms (Appendices A & B)
    this->CalculateAndAddFluidTerms(rLeftHandSideMatrix, rRightHandSideVector, Variables, ElemPermeabilityMatrix, ElemFluidBodyFlow, ElemVolume, rCurrentProcessInfo, true, ElemVolumetricFlow, ElemCouplingMatrix);

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateRHS( VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo )
{

    KRATOS_TRY

    //Previous definitions
    const PropertiesType& Prop = this->GetProperties();
    const GeometryType& Geom = this->GetGeometry();
    const GeometryType::IntegrationPointsArrayType& integration_points = Geom.IntegrationPoints( mThisIntegrationMethod );
    const unsigned int NumGPoints = integration_points.size();

    //Containers of variables at all integration points
    const Matrix& NContainer = Geom.ShapeFunctionsValues( mThisIntegrationMethod );
    GeometryType::ShapeFunctionsGradientsType DN_DXContainer(NumGPoints);
    Vector detJContainer(NumGPoints);
    Geom.ShapeFunctionsIntegrationPointsGradients(DN_DXContainer,detJContainer,mThisIntegrationMethod);

    //Constitutive Law parameters
    ConstitutiveLaw::Parameters ConstitutiveParameters(Geom,Prop,rCurrentProcessInfo);
    ConstitutiveParameters.Set(ConstitutiveLaw::COMPUTE_STRESS);
    ConstitutiveParameters.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);

    //Saturation Law paremeters
    SaturationLaw::Parameters SaturationParameters(Geom,Prop,rCurrentProcessInfo);

    //Element variables
    ElementVariables Variables;
    this->InitializeElementVariables(Variables,ConstitutiveParameters,SaturationParameters,Geom,Prop,rCurrentProcessInfo);

    BoundedMatrix<double, TNumNodes, TNumNodes> ElemPermeabilityMatrix = ZeroMatrix(TNumNodes, TNumNodes);
    array_1d<double, TNumNodes> ElemFluidBodyFlow = ZeroVector(TNumNodes);
    double ElemVolume = 0.0;
    array_1d<double, TNumNodes> ElemVolumetricFlow = ZeroVector(TNumNodes);
    BoundedMatrix<double, TNumNodes*TDim, TNumNodes> ElemCouplingMatrix = ZeroMatrix(TNumNodes*TDim, TNumNodes);

    //Loop over integration points
    for( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++)
    {
        //Compute GradNpT, B and StrainVector
        this->CalculateKinematics(Variables.GradNpT,Variables.B,Variables.StrainVector,DN_DXContainer,Variables.DisplacementVector,GPoint);

        //Compute Np, Nu and BodyAcceleration
        noalias(Variables.Np) = row(NContainer,GPoint);
        PoroElementUtilities::CalculateNuMatrix(Variables.Nu,NContainer,GPoint);
        PoroElementUtilities::InterpolateVariableWithComponents(Variables.BodyAcceleration,NContainer,Variables.VolumeAcceleration,GPoint);

        //Compute Saturation Law variables: Sl, dSldPc, krl and krg
        mSaturationLawVector[GPoint]->CalculateMaterialResponse(SaturationParameters);
        
        // Update the density based on the new saturation degree
        this->UpdateDensity(Variables);

        //Compute stresses
        mConstitutiveLawVector[GPoint]->CalculateMaterialResponseCauchy(ConstitutiveParameters);

        //Compute weighting coefficient for integration
        this->CalculateIntegrationCoefficient(Variables.IntegrationCoefficient, detJContainer[GPoint], integration_points[GPoint].Weight() );

        // Accumulate element permeability matrix, fluid body flow and volume
        noalias(Variables.PDimMatrix) = prod(Variables.GradNpT, mIntrinsicPermeability);
        noalias(ElemPermeabilityMatrix) += prod(Variables.PDimMatrix, trans(Variables.GradNpT)) * Variables.IntegrationCoefficient;
        noalias(ElemFluidBodyFlow) += prod(Variables.PDimMatrix, Variables.BodyAcceleration) * Variables.IntegrationCoefficient;
        ElemVolume += Variables.IntegrationCoefficient;

        // Volumetric strain flow and coupling matrix Q = \int B^T m Np d\Omega
        const array_1d<double, TNumNodes*TDim> Bu_m = prod(trans(Variables.B), Variables.VoigtVector);
        const double devdt = inner_prod(Bu_m, Variables.VelocityVector);
        noalias(ElemVolumetricFlow) += Variables.Np * devdt * Variables.IntegrationCoefficient;
        noalias(ElemCouplingMatrix) += outer_prod(Bu_m, Variables.Np) * Variables.IntegrationCoefficient;

        //Contributions to the right hand side (mechanics and HM coupling)
        this->CalculateAndAddRHS(rRightHandSideVector, Variables);
    }

    // Add exact PorousLab / CODE_BRIGHT fluid storage and advective terms (Appendices A & B)
    MatrixType DummyLHS(0, 0);
    this->CalculateAndAddFluidTerms(DummyLHS, rRightHandSideVector, Variables, ElemPermeabilityMatrix, ElemFluidBodyFlow, ElemVolume, rCurrentProcessInfo, false, ElemVolumetricFlow, ElemCouplingMatrix);

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddLHS(MatrixType& rLeftHandSideMatrix, ElementVariables& rVariables)
{
    this->CalculateAndAddStiffnessMatrix(rLeftHandSideMatrix,rVariables);

    this->CalculateAndAddHydromechanicalCouplingMatrix(rLeftHandSideMatrix,rVariables);
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddFluidTerms(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    ElementVariables& rVariables,
    const BoundedMatrix<double, TNumNodes, TNumNodes>& rElemPermeabilityMatrix,
    const array_1d<double, TNumNodes>& rElemFluidBodyFlow,
    const double ElemVolume,
    const ProcessInfo& rCurrentProcessInfo,
    const bool CalculateLHS,
    const array_1d<double, TNumNodes>& rElemVolumetricFlow,
    const BoundedMatrix<double, TNumNodes*TDim, TNumNodes>& rElemCouplingMatrix)
{
    const PropertiesType& Prop = this->GetProperties();
    const GeometryType& Geom = this->GetGeometry();

    const bool is_liakopoulos = Prop.Has(SATURATION_LAW_NAME) && (Prop[SATURATION_LAW_NAME] == "LiakopoulosLaw");
    const bool is_piecewise_linear = Prop.Has(SATURATION_LAW_NAME) && (Prop[SATURATION_LAW_NAME] == "PiecewiseLinearLaw");
    const bool is_vangenuchten = Prop.Has(SATURATION_LAW_NAME) && (Prop[SATURATION_LAW_NAME] == "VanGenuchtenLaw");
    const bool is_ideal_gas = Prop.Has(GAS_MOLAR_WEIGHT) && (Prop[GAS_MOLAR_WEIGHT] > 0.0) &&
                              Prop.Has(TEMPERATURE) && (Prop[TEMPERATURE] > 0.0);

    const double Slr = Prop.Has(RESIDUAL_LIQUID_SATURATION) ? Prop[RESIDUAL_LIQUID_SATURATION] : 0.02;
    const double Sgr = Prop.Has(RESIDUAL_GAS_SATURATION) ? Prop[RESIDUAL_GAS_SATURATION] : 0.001;
    const double pb = Prop.Has(GAS_ENTRY_PRESSURE) ? Prop[GAS_ENTRY_PRESSURE] : 5000.0;
    const double lambda = Prop.Has(PORE_SIZE_FACTOR) ? Prop[PORE_SIZE_FACTOR] : 3.0;
    const double krmin = Prop.Has(MINIMUM_RELATIVE_PERMEABILITY) ? Prop[MINIMUM_RELATIVE_PERMEABILITY] : 1.0e-9;
    const double phi = Prop.Has(POROSITY) ? Prop[POROSITY] : 0.15;
    const double mu_l = Prop.Has(DYNAMIC_VISCOSITY_LIQUID) ? Prop[DYNAMIC_VISCOSITY_LIQUID] : 1.0e-3;
    const double mu_g = Prop.Has(DYNAMIC_VISCOSITY_GAS) ? Prop[DYNAMIC_VISCOSITY_GAS] : 5.0e-3;
    const double Kl = Prop.Has(BULK_MODULUS_LIQUID) ? Prop[BULK_MODULUS_LIQUID] : 1.0e12;
    const double Kg = is_ideal_gas ? 1.0e25 : (Prop.Has(BULK_MODULUS_GAS) ? Prop[BULK_MODULUS_GAS] : 1.0e12);
    const double rho_l0 = Prop.Has(DENSITY_LIQUID) ? Prop[DENSITY_LIQUID] : 1000.0;
    const double rho_g0 = Prop.Has(DENSITY_GAS) ? Prop[DENSITY_GAS] : 1.2;
    const double p_l_ref = Prop.Has(LIQUID_DENSITY_REF_PRESSURE) ? Prop[LIQUID_DENSITY_REF_PRESSURE] : 0.0;
    const double p_g_ref = 0.0;

    const double R_gas = 8.3144621;
    const double inv_RT = is_ideal_gas ? (Prop[GAS_MOLAR_WEIGHT] / (R_gas * Prop[TEMPERATURE])) : 0.0;

    const double Dt = rCurrentProcessInfo[DELTA_TIME];
    const double inv_Dt = (Dt > 1.0e-15) ? (1.0 / Dt) : 0.0;
    const double c_fact = (phi * ElemVolume * inv_Dt) / static_cast<double>(TNumNodes);

    // Nodal values
    array_1d<double, TNumNodes> pl_nodal;
    array_1d<double, TNumNodes> pg_nodal;
    array_1d<double, TNumNodes> Sl_nodal;
    array_1d<double, TNumNodes> Sg_nodal;
    array_1d<double, TNumNodes> dSldPc_nodal;
    array_1d<double, TNumNodes> rho_l_nodal;
    array_1d<double, TNumNodes> rho_g_nodal;

    array_1d<double, TNumNodes> pl_old_nodal;
    array_1d<double, TNumNodes> pg_old_nodal;
    array_1d<double, TNumNodes> Sl_old_nodal;
    array_1d<double, TNumNodes> Sg_old_nodal;
    array_1d<double, TNumNodes> rho_l_old_nodal;
    array_1d<double, TNumNodes> rho_g_old_nodal;

    double Sl_sum = 0.0;
    double rho_l_sum = 0.0;
    double rho_g_sum = 0.0;

    for (unsigned int i = 0; i < TNumNodes; ++i) {
        pl_nodal[i] = Geom[i].FastGetSolutionStepValue(LIQUID_PRESSURE);
        pg_nodal[i] = Geom[i].FastGetSolutionStepValue(GAS_PRESSURE);
        const double pc_i = pg_nodal[i] - pl_nodal[i];

        if (is_liakopoulos) {
            const double a_ret = 1.9722e-11;
            const double b_ret = 2.4279;
            const double Slmin = 0.2;
            if (pc_i <= 0.0) {
                Sl_nodal[i] = 1.0;
                dSldPc_nodal[i] = 0.0;
            } else {
                Sl_nodal[i] = std::max(Slmin, 1.0 - a_ret * std::pow(pc_i, b_ret));
                const double pc_max = std::pow((1.0 - Slmin) / a_ret, 1.0 / b_ret);
                if (pc_i >= pc_max) {
                    dSldPc_nodal[i] = 0.0;
                } else {
                    dSldPc_nodal[i] = -a_ret * b_ret * std::pow(pc_i, b_ret - 1.0);
                }
            }
        } else if (is_piecewise_linear) {
            const double Slmin = Slr;
            const double Slmax = 1.0 - Sgr;
            const double pc_min = 0.0;
            const double pc_max = (pb > 0.0) ? pb : 1.0;
            const double slope = -(Slmax - Slmin) / (pc_max - pc_min);
            if (pc_i <= pc_min) {
                Sl_nodal[i] = Slmax;
            } else if (pc_i >= pc_max) {
                Sl_nodal[i] = Slmin;
            } else {
                Sl_nodal[i] = Slmax + slope * (pc_i - pc_min);
            }
            dSldPc_nodal[i] = slope;
        } else if (is_vangenuchten) {
            if (pc_i <= 0.0) {
                Sl_nodal[i] = 1.0 - Sgr;
                dSldPc_nodal[i] = 0.0;
            } else {
                const double n_vg = 1.0 / (1.0 - lambda);
                const double pc_norm = pc_i / pb;
                const double inner = 1.0 + std::pow(pc_norm, n_vg);
                const double Se_i = std::pow(inner, -lambda);
                Sl_nodal[i] = (1.0 - Sgr - Slr) * Se_i + Slr;
                if (Sl_nodal[i] <= Slr) {
                    Sl_nodal[i] = Slr;
                    dSldPc_nodal[i] = 0.0;
                } else if (Sl_nodal[i] >= 1.0 - Sgr) {
                    Sl_nodal[i] = 1.0 - Sgr;
                    dSldPc_nodal[i] = 0.0;
                } else {
                    dSldPc_nodal[i] = -lambda * (1.0 - Sgr - Slr) *
                                      std::pow(inner, -(lambda + 1.0)) *
                                      std::pow(pc_norm, n_vg - 1.0) * (n_vg / pb);
                }
            }
        } else {
            if (pc_i <= pb) {
                Sl_nodal[i] = 1.0 - Sgr;
                dSldPc_nodal[i] = -lambda * (1.0 - Sgr - Slr) / pb;
            } else {
                const double ratio = pb / pc_i;
                const double p_pow = std::pow(ratio, lambda);
                Sl_nodal[i] = (1.0 - Sgr - Slr) * p_pow + Slr;
                dSldPc_nodal[i] = -lambda * (1.0 - Sgr - Slr) * p_pow / pc_i;
            }
        }
        Sg_nodal[i] = 1.0 - Sl_nodal[i];
        rho_l_nodal[i] = rho_l0 * (1.0 + (pl_nodal[i] - p_l_ref) / Kl);
        if (is_ideal_gas) {
            rho_g_nodal[i] = pg_nodal[i] * inv_RT;
        } else {
            rho_g_nodal[i] = rho_g0 * (1.0 + (pg_nodal[i] - p_g_ref) / Kg);
        }

        pl_old_nodal[i] = Geom[i].FastGetSolutionStepValue(LIQUID_PRESSURE, 1);
        pg_old_nodal[i] = Geom[i].FastGetSolutionStepValue(GAS_PRESSURE, 1);
        const double pc_old_i = pg_old_nodal[i] - pl_old_nodal[i];

        if (is_liakopoulos) {
            const double a_ret = 1.9722e-11;
            const double b_ret = 2.4279;
            const double Slmin = 0.2;
            if (pc_old_i <= 0.0) {
                Sl_old_nodal[i] = 1.0;
            } else {
                Sl_old_nodal[i] = std::max(Slmin, 1.0 - a_ret * std::pow(pc_old_i, b_ret));
            }
        } else if (is_piecewise_linear) {
            const double Slmin = Slr;
            const double Slmax = 1.0 - Sgr;
            const double pc_min = 0.0;
            const double pc_max = (pb > 0.0) ? pb : 1.0;
            const double slope = -(Slmax - Slmin) / (pc_max - pc_min);
            if (pc_old_i <= pc_min) {
                Sl_old_nodal[i] = Slmax;
            } else if (pc_old_i >= pc_max) {
                Sl_old_nodal[i] = Slmin;
            } else {
                Sl_old_nodal[i] = Slmax + slope * (pc_old_i - pc_min);
            }
        } else if (is_vangenuchten) {
            if (pc_old_i <= 0.0) {
                Sl_old_nodal[i] = 1.0 - Sgr;
            } else {
                const double n_vg = 1.0 / (1.0 - lambda);
                const double Se_old = std::pow(1.0 + std::pow(pc_old_i / pb, n_vg), -lambda);
                Sl_old_nodal[i] = std::max(Slr, std::min(1.0 - Sgr, (1.0 - Sgr - Slr) * Se_old + Slr));
            }
        } else {
            if (pc_old_i <= pb) {
                Sl_old_nodal[i] = 1.0 - Sgr;
            } else {
                const double ratio = pb / pc_old_i;
                Sl_old_nodal[i] = (1.0 - Sgr - Slr) * std::pow(ratio, lambda) + Slr;
            }
        }
        Sg_old_nodal[i] = 1.0 - Sl_old_nodal[i];
        rho_l_old_nodal[i] = rho_l0 * (1.0 + (pl_old_nodal[i] - p_l_ref) / Kl);
        if (is_ideal_gas) {
            rho_g_old_nodal[i] = pg_old_nodal[i] * inv_RT;
        } else {
            rho_g_old_nodal[i] = rho_g0 * (1.0 + (pg_old_nodal[i] - p_g_ref) / Kg);
        }

        Sl_sum += Sl_nodal[i];
        rho_l_sum += rho_l_nodal[i];
        rho_g_sum += rho_g_nodal[i];
    }

    const double Sl_mean = Sl_sum / static_cast<double>(TNumNodes);
    const double rho_l_mean = rho_l_sum / static_cast<double>(TNumNodes);
    const double rho_g_mean = rho_g_sum / static_cast<double>(TNumNodes);

    // Appendix A1: Mass storage terms (Eq. A7)
    array_1d<double, TNumNodes> RHS_l = ZeroVector(TNumNodes);
    array_1d<double, TNumNodes> RHS_g = ZeroVector(TNumNodes);

    for (unsigned int i = 0; i < TNumNodes; ++i) {
        const double r_l_m = c_fact * (rho_l_nodal[i] * Sl_nodal[i] - rho_l_old_nodal[i] * Sl_old_nodal[i]) / rho_l_nodal[i];
        const double r_g_m = c_fact * (rho_g_nodal[i] * Sg_nodal[i] - rho_g_old_nodal[i] * Sg_old_nodal[i]) / rho_g_nodal[i];
        RHS_l[i] -= r_l_m;
        RHS_g[i] -= r_g_m;
    }

    // Relative permeability computation
    double krl = 0.0;
    double krg = 0.0;
    double dkrl_dSl = 0.0;
    double dkrg_dSl = 0.0;

    if (is_liakopoulos) {
        const double a_perm = 2.207;
        const double b_perm = 1.0121;
        const double Slmin = 0.2;
        if (Sl_mean <= Slmin) {
            krl = krmin;
            dkrl_dSl = 0.0;
        } else if (Sl_mean >= 1.0) {
            krl = 1.0;
            dkrl_dSl = 0.0;
        } else {
            krl = std::max(krmin, 1.0 - a_perm * std::pow(1.0 - Sl_mean, b_perm));
            dkrl_dSl = a_perm * b_perm * std::pow(1.0 - Sl_mean, b_perm - 1.0);
        }

        const double S_lr = 0.2;
        const double S_gr = 0.0;
        const double lam = 3.0;
        const double Se_mean = (Sl_mean - S_lr) / (1.0 - S_lr - S_gr);
        const double dSe_dSl = 1.0 / (1.0 - S_lr - S_gr);
        const double n_g = (2.0 + lam) / lam;
        const double k_rg_min = Prop.Has(MINIMUM_RELATIVE_PERMEABILITY) ? Prop[MINIMUM_RELATIVE_PERMEABILITY] : 1.0e-4;

        if (Se_mean >= 1.0) {
            krg = k_rg_min;
            dkrg_dSl = 0.0;
        } else if (Se_mean <= 0.0) {
            krg = 1.0;
            dkrg_dSl = 0.0;
        } else {
            krg = std::max(k_rg_min, (1.0 - Se_mean) * (1.0 - Se_mean) * (1.0 - std::pow(Se_mean, n_g)));
            const double dkrg_dSe = -2.0 * (1.0 - Se_mean) * (1.0 - std::pow(Se_mean, n_g))
                                    - (1.0 - Se_mean) * (1.0 - Se_mean) * n_g * std::pow(Se_mean, n_g - 1.0);
            dkrg_dSl = dkrg_dSe * dSe_dSl;
        }
    } else if (is_vangenuchten) {
        const double Se_mean = (Sl_mean - Slr) / (1.0 - Sgr - Slr);
        const double dSe_dSl = 1.0 / (1.0 - Sgr - Slr);
        const double inv_m = 1.0 / lambda;

        if (Se_mean >= 1.0) {
            krl = 1.0;
            krg = krmin;
            dkrl_dSl = 0.0;
            dkrg_dSl = 0.0;
        } else if (Se_mean <= 0.0) {
            krl = krmin;
            krg = 1.0;
            dkrl_dSl = 0.0;
            dkrg_dSl = 0.0;
        } else {
            const double term = std::max(0.0, 1.0 - std::pow(Se_mean, inv_m));
            const double bracket = 1.0 - std::pow(term, lambda);
            const double krl_raw = std::sqrt(Se_mean) * bracket * bracket;
            krl = std::max(krmin, krl_raw);
            if (krl_raw > krmin) {
                const double term_safe = std::max(term, 1.0e-14);
                const double Se_safe = std::max(Se_mean, 1.0e-14);
                const double dbracket_dSe = lambda * std::pow(term_safe, lambda - 1.0) * inv_m * std::pow(Se_safe, inv_m - 1.0);
                const double dkrl_dSe = 0.5 * std::pow(Se_safe, -0.5) * bracket * bracket + 2.0 * std::sqrt(Se_safe) * bracket * dbracket_dSe;
                dkrl_dSl = dkrl_dSe * dSe_dSl;
            }

            const double krg_raw = std::pow(1.0 - Se_mean, 1.0 / 3.0) * std::pow(term, 2.0 * lambda);
            krg = std::max(krmin, krg_raw);
            if (krg_raw > krmin) {
                const double one_minus_Se_safe = std::max(1.0 - Se_mean, 1.0e-14);
                const double term_safe = std::max(term, 1.0e-14);
                const double Se_safe = std::max(Se_mean, 1.0e-14);
                const double dkrg_dSe = - (1.0 / 3.0) * std::pow(one_minus_Se_safe, -2.0 / 3.0) * std::pow(term_safe, 2.0 * lambda)
                                        - std::pow(one_minus_Se_safe, 1.0 / 3.0) * (2.0 * lambda) * std::pow(term_safe, 2.0 * lambda - 1.0) * inv_m * std::pow(Se_safe, inv_m - 1.0);
                dkrg_dSl = dkrg_dSe * dSe_dSl;
            }
        }
    } else {
        const double Se_mean = (Sl_mean - Slr) / (1.0 - Sgr - Slr);
        const double dSe_dSl = 1.0 / (1.0 - Sgr - Slr);
        const double nl = (2.0 + 3.0 * lambda) / lambda;
        const double ng = (2.0 + lambda) / lambda;

        if (Se_mean >= 1.0) {
            krl = 1.0;
            krg = krmin;
        } else if (Se_mean <= 0.0) {
            krl = krmin;
            krg = 1.0;
        } else {
            krl = std::max(krmin, std::pow(Se_mean, nl));
            if (krl > krmin) {
                dkrl_dSl = nl * std::pow(Se_mean, nl - 1.0) * dSe_dSl;
            }

            krg = std::max(krmin, (1.0 - Se_mean) * (1.0 - Se_mean) * (1.0 - std::pow(Se_mean, ng)));
            if (krg > krmin) {
                const double dkrg_dSe = -2.0 * (1.0 - Se_mean) * (1.0 - std::pow(Se_mean, ng))
                                        - (1.0 - Se_mean) * (1.0 - Se_mean) * ng * std::pow(Se_mean, ng - 1.0);
                dkrg_dSl = dkrg_dSe * dSe_dSl;
            }
        }
    }

    // Advective flow residuals (Eq. A8)
    const array_1d<double, TNumNodes> K_pl = prod(rElemPermeabilityMatrix, pl_nodal);
    const array_1d<double, TNumNodes> K_pg = prod(rElemPermeabilityMatrix, pg_nodal);

    noalias(RHS_l) -= (krl / mu_l) * K_pl;
    noalias(RHS_g) -= (krg / mu_g) * K_pg;

    // Gravity flow residuals (Eq. A9)
    noalias(RHS_l) += (krl * rho_l_mean / mu_l) * rElemFluidBodyFlow;
    noalias(RHS_g) += (krg * rho_g_mean / mu_g) * rElemFluidBodyFlow;

    // Assemble RHS
    PoroElementUtilities::AssemblePlBlockVector< array_1d<double,TNumNodes> >(rRightHandSideVector, RHS_l, TDim, TNumNodes);
    PoroElementUtilities::AssemblePgBlockVector< array_1d<double,TNumNodes> >(rRightHandSideVector, RHS_g, TDim, TNumNodes);

    if (CalculateLHS) {
        // Appendix B: Jacobian terms (Eq. B6, B7, B8, B14, B15, B16)
        BoundedMatrix<double, TNumNodes, TNumNodes> LHS_ll = (krl / mu_l) * rElemPermeabilityMatrix;
        BoundedMatrix<double, TNumNodes, TNumNodes> LHS_lg = ZeroMatrix(TNumNodes, TNumNodes);
        BoundedMatrix<double, TNumNodes, TNumNodes> LHS_gl = ZeroMatrix(TNumNodes, TNumNodes);
        BoundedMatrix<double, TNumNodes, TNumNodes> LHS_gg = (krg / mu_g) * rElemPermeabilityMatrix;

        // Diagonal storage Jacobian (Eq. B14)
        for (unsigned int i = 0; i < TNumNodes; ++i) {
            const double C_ll_i = c_fact * (-dSldPc_nodal[i] + (rho_l_old_nodal[i] * Sl_old_nodal[i]) / (rho_l_nodal[i] * rho_l_nodal[i] * Kl));
            const double C_lg_i = c_fact * ( dSldPc_nodal[i]);
            const double C_gl_i = c_fact * ( dSldPc_nodal[i]);
            const double C_gg_i = c_fact * (-dSldPc_nodal[i] + (rho_g_old_nodal[i] * Sg_old_nodal[i]) / (rho_g_nodal[i] * rho_g_nodal[i] * Kg));

            LHS_ll(i, i) += C_ll_i;
            LHS_lg(i, i) += C_lg_i;
            LHS_gl(i, i) += C_gl_i;
            LHS_gg(i, i) += C_gg_i;
        }

        // Auxiliary mean derivatives (Eq. B6, B7)
        array_1d<double, TNumNodes> dSl_bar_dpl;
        array_1d<double, TNumNodes> dSl_bar_dpg;
        array_1d<double, TNumNodes> drho_l_bar_dpl;
        array_1d<double, TNumNodes> drho_g_bar_dpg;

        for (unsigned int j = 0; j < TNumNodes; ++j) {
            dSl_bar_dpl[j] = -dSldPc_nodal[j] / static_cast<double>(TNumNodes);
            dSl_bar_dpg[j] =  dSldPc_nodal[j] / static_cast<double>(TNumNodes);
            drho_l_bar_dpl[j] = (rho_l_nodal[j] / Kl) / static_cast<double>(TNumNodes);
            drho_g_bar_dpg[j] = (rho_g_nodal[j] / Kg) / static_cast<double>(TNumNodes);
        }

        // Advective derivatives (Eq. B15)
        noalias(LHS_ll) += (dkrl_dSl / mu_l) * outer_prod(K_pl, dSl_bar_dpl);
        noalias(LHS_lg) += (dkrl_dSl / mu_l) * outer_prod(K_pl, dSl_bar_dpg);
        noalias(LHS_gl) += (dkrg_dSl / mu_g) * outer_prod(K_pg, dSl_bar_dpl);
        noalias(LHS_gg) += (dkrg_dSl / mu_g) * outer_prod(K_pg, dSl_bar_dpg);

        // Gravity derivatives (Eq. B16)
        for (unsigned int i = 0; i < TNumNodes; ++i) {
            for (unsigned int j = 0; j < TNumNodes; ++j) {
                const double d_grav_l_pl = (dkrl_dSl * dSl_bar_dpl[j] * rho_l_mean + krl * drho_l_bar_dpl[j]);
                const double d_grav_l_pg = (dkrl_dSl * dSl_bar_dpg[j] * rho_l_mean);
                LHS_ll(i, j) -= (1.0 / mu_l) * rElemFluidBodyFlow[i] * d_grav_l_pl;
                LHS_lg(i, j) -= (1.0 / mu_l) * rElemFluidBodyFlow[i] * d_grav_l_pg;

                const double d_grav_g_pl = (dkrg_dSl * dSl_bar_dpl[j] * rho_g_mean);
                const double d_grav_g_pg = (dkrg_dSl * dSl_bar_dpg[j] * rho_g_mean + krg * drho_g_bar_dpg[j]);
                LHS_gl(i, j) -= (1.0 / mu_g) * rElemFluidBodyFlow[i] * d_grav_g_pl;
                LHS_gg(i, j) -= (1.0 / mu_g) * rElemFluidBodyFlow[i] * d_grav_g_pg;
            }
        }

        // Volumetric strain forces cross-derivatives wrt pressures (PorousLab lines 284-287)
        if (norm_2(rElemVolumetricFlow) > 1.0e-15) {
            noalias(LHS_ll) += outer_prod(rElemVolumetricFlow, dSl_bar_dpl);
            noalias(LHS_lg) += outer_prod(rElemVolumetricFlow, dSl_bar_dpg);
            noalias(LHS_gl) -= outer_prod(rElemVolumetricFlow, dSl_bar_dpl);
            noalias(LHS_gg) -= outer_prod(rElemVolumetricFlow, dSl_bar_dpg);
        }

        // Mechanical derivatives wrt pressures (PorousLab lines 262-263: Q * pc * dSlmdpl' and Q * pc * dSlmdpg')
        if (is_liakopoulos) {
            array_1d<double, TNumNodes> pc_nodal;
            for (unsigned int i = 0; i < TNumNodes; ++i) {
                pc_nodal[i] = pg_nodal[i] - pl_nodal[i];
            }
            const array_1d<double, TNumNodes*TDim> Q_pc = prod(rElemCouplingMatrix, pc_nodal);
            const BoundedMatrix<double, TNumNodes*TDim, TNumNodes> dFiu_dPl = outer_prod(Q_pc, dSl_bar_dpl);
            const BoundedMatrix<double, TNumNodes*TDim, TNumNodes> dFiu_dPg = outer_prod(Q_pc, dSl_bar_dpg);

            PoroElementUtilities::AssembleUPlBlockMatrix(rLeftHandSideMatrix, dFiu_dPl);
            PoroElementUtilities::AssembleUPgBlockMatrix(rLeftHandSideMatrix, dFiu_dPg);
        }

        // Assemble LHS
        PoroElementUtilities::AssemblePlPlBlockMatrix< BoundedMatrix<double,TNumNodes,TNumNodes> >(rLeftHandSideMatrix, LHS_ll, TDim, TNumNodes);
        PoroElementUtilities::AssemblePlPgBlockMatrix< BoundedMatrix<double,TNumNodes,TNumNodes> >(rLeftHandSideMatrix, LHS_lg, TDim, TNumNodes);
        PoroElementUtilities::AssemblePgPlBlockMatrix< BoundedMatrix<double,TNumNodes,TNumNodes> >(rLeftHandSideMatrix, LHS_gl, TDim, TNumNodes);
        PoroElementUtilities::AssemblePgPgBlockMatrix< BoundedMatrix<double,TNumNodes,TNumNodes> >(rLeftHandSideMatrix, LHS_gg, TDim, TNumNodes);
    }
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddStiffnessMatrix(MatrixType& rLeftHandSideMatrix, ElementVariables& rVariables)
{
    noalias(rVariables.UVoigtMatrix) = prod(trans(rVariables.B),rVariables.ConstitutiveMatrix);
    noalias(rVariables.UMatrix) = prod(rVariables.UVoigtMatrix,rVariables.B)*rVariables.IntegrationCoefficient;

    //Distribute stiffness block matrix into the elemental matrix
    PoroElementUtilities::AssembleUBlockTwoPhaseFlowMatrix(rLeftHandSideMatrix,rVariables.UMatrix);
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddHydromechanicalCouplingMatrix(MatrixType& rLeftHandSideMatrix, ElementVariables& rVariables)
{
    // Compute intermediate auxiliary vector and matrix
    noalias(rVariables.UVector) = prod(trans(rVariables.B),rVariables.VoigtVector);
    noalias(rVariables.UPMatrixAux) = -outer_prod(rVariables.UVector,rVariables.Np)*rVariables.IntegrationCoefficient;

    // Get hydromechanical coupling coefficients
    double Clu, Cgu;
    this->GetHydromechanicalCouplingCoefficients(Clu, Cgu, rVariables);

    // Compute the liquid element coupling matrices
    noalias(rVariables.UPMatrix) = Clu*rVariables.UPMatrixAux;
    PoroElementUtilities::AssembleUPlBlockMatrix(rLeftHandSideMatrix,rVariables.UPMatrix);
    noalias(rVariables.PUMatrix) = -rVariables.VelocityCoefficient*trans(rVariables.UPMatrix);
    PoroElementUtilities::AssemblePlUBlockMatrix(rLeftHandSideMatrix,rVariables.PUMatrix);
    
    // Compute the gas element coupling matrices
    noalias(rVariables.UPMatrix) = Cgu*rVariables.UPMatrixAux;
    PoroElementUtilities::AssembleUPgBlockMatrix(rLeftHandSideMatrix,rVariables.UPMatrix);
    noalias(rVariables.PUMatrix) = -rVariables.VelocityCoefficient*trans(rVariables.UPMatrix);
    PoroElementUtilities::AssemblePgUBlockMatrix(rLeftHandSideMatrix,rVariables.PUMatrix);
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddCompressibilityMatrix(MatrixType& rLeftHandSideMatrix, ElementVariables& rVariables)
{
    // Diagonal lumped mass capacity matrix
    noalias(rVariables.PMatrixAux) = ZeroMatrix(TNumNodes, TNumNodes);
    for(unsigned int i = 0; i < TNumNodes; i++) {
        rVariables.PMatrixAux(i, i) = rVariables.Np[i] * rVariables.IntegrationCoefficient;
    }

    // Get compressibility coefficients
    double Cll, Clg, Cgl, Cgg;
    this->GetCompressibilityCoefficients(Cll, Clg, Cgl, Cgg, rVariables);

    // Compute the element compressibility sub-matrices
    noalias(rVariables.PMatrix) = rVariables.DtLiquidPressureCoefficient * Cll * rVariables.PMatrixAux;
    PoroElementUtilities::AssemblePlPlBlockMatrix< BoundedMatrix<double,TNumNodes,TNumNodes> >(rLeftHandSideMatrix,rVariables.PMatrix,TDim,TNumNodes);
    noalias(rVariables.PMatrix) = rVariables.DtGasPressureCoefficient * Clg * rVariables.PMatrixAux;
    PoroElementUtilities::AssemblePlPgBlockMatrix< BoundedMatrix<double,TNumNodes,TNumNodes> >(rLeftHandSideMatrix,rVariables.PMatrix,TDim,TNumNodes);
    noalias(rVariables.PMatrix) = rVariables.DtLiquidPressureCoefficient * Cgl * rVariables.PMatrixAux;
    PoroElementUtilities::AssemblePgPlBlockMatrix< BoundedMatrix<double,TNumNodes,TNumNodes> >(rLeftHandSideMatrix,rVariables.PMatrix,TDim,TNumNodes);
    noalias(rVariables.PMatrix) = rVariables.DtGasPressureCoefficient * Cgg * rVariables.PMatrixAux;
    PoroElementUtilities::AssemblePgPgBlockMatrix< BoundedMatrix<double,TNumNodes,TNumNodes> >(rLeftHandSideMatrix,rVariables.PMatrix,TDim,TNumNodes);
}
//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddPermeabilityMatrix(MatrixType& rLeftHandSideMatrix, ElementVariables& rVariables)
{


    // Compute the auxiliary matrix of the product between: gradNp^T * K * gradNp
    // where gradNp is the gradient of the shape function vector associated with the pressure fields,
    // and K is the permeability matrix.
    noalias(rVariables.PDimMatrix) = prod(rVariables.GradNpT,mIntrinsicPermeability);
    noalias(rVariables.PMatrixAux) = prod(rVariables.PDimMatrix,trans(rVariables.GradNpT))*rVariables.IntegrationCoefficient;

    // Compute the fluid-flow sub-matrices
    // Liquid (Hl)
    noalias(rVariables.PMatrix) = rVariables.krl/rVariables.LiquidDynamicViscosity * rVariables.PMatrixAux;
    PoroElementUtilities::AssemblePlPlBlockMatrix< BoundedMatrix<double,TNumNodes,TNumNodes> >(rLeftHandSideMatrix,rVariables.PMatrix,TDim,TNumNodes);
    // Gas (Hg)
    noalias(rVariables.PMatrix) = rVariables.krg/rVariables.GasDynamicViscosity * rVariables.PMatrixAux;
    PoroElementUtilities::AssemblePgPgBlockMatrix< BoundedMatrix<double,TNumNodes,TNumNodes> >(rLeftHandSideMatrix,rVariables.PMatrix,TDim,TNumNodes);

    //TODO(U_Pl_pg)
    // Add the permeability matrices associated with the diffusion of the gas into the liquid phase (Hgl and one term of Hg)
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddRHS(VectorType& rRightHandSideVector, ElementVariables& rVariables)
{
    this->CalculateAndAddStiffnessForce(rRightHandSideVector, rVariables);

    this->CalculateAndAddMixBodyForce(rRightHandSideVector, rVariables);

    this->CalculateAndAddHydromechanicalCouplingTerms(rRightHandSideVector, rVariables);
}

//----------------------------------------------------------------------------------------

// Integral of (B^T * sigma)
template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddStiffnessForce(VectorType& rRightHandSideVector, ElementVariables& rVariables)
{
    noalias(rVariables.UVector) = -1.0*prod(trans(rVariables.B),rVariables.StressVector)*rVariables.IntegrationCoefficient;

    //Distribute stiffness block vector into elemental vector
    PoroElementUtilities::AssembleUBlockTwoPhaseFlowVector(rRightHandSideVector,rVariables.UVector);
}

//----------------------------------------------------------------------------------------

// Integral of (N^T * rho * b)
template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddMixBodyForce(VectorType& rRightHandSideVector, ElementVariables& rVariables)
{
    noalias(rVariables.UVector) = rVariables.Density*prod(trans(rVariables.Nu),rVariables.BodyAcceleration)*rVariables.IntegrationCoefficient;

    //Distribute body force block vector into elemental vector
    PoroElementUtilities::AssembleUBlockTwoPhaseFlowVector(rRightHandSideVector,rVariables.UVector);
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddHydromechanicalCouplingTerms(VectorType& rRightHandSideVector, ElementVariables& rVariables)
{

    // Compute intermediate auxiliary vector and matrix
    noalias(rVariables.UVector) = prod(trans(rVariables.B),rVariables.VoigtVector);
    noalias(rVariables.UPMatrixAux) = outer_prod(rVariables.UVector,rVariables.Np)*rVariables.IntegrationCoefficient;

    // Get compressibility coefficients
    double Clu, Cgu;
    this->GetHydromechanicalCouplingCoefficients(Clu, Cgu, rVariables);

    // Compute the element coupling liquid hydromechanical matrices
    noalias(rVariables.UPMatrix) = Clu*rVariables.UPMatrixAux;
    //Add the contribution of the coupling between the displacement and the liquid pressure in the residual of the momentum equation: Qw * pl
    noalias(rVariables.UVector) = prod(rVariables.UPMatrix,rVariables.LiquidPressureVector);
    PoroElementUtilities::AssembleUBlockTwoPhaseFlowVector(rRightHandSideVector,rVariables.UVector);
    //Add the contribution of the coupling between the displacement and the liquid pressure in the residual of the mass balance of liquid equation: -Qw^T * v
    noalias(rVariables.PVector) = -1.0*prod(trans(rVariables.UPMatrix),rVariables.VelocityVector);
    PoroElementUtilities::AssemblePlBlockVector< array_1d<double,TNumNodes> >(rRightHandSideVector,rVariables.PVector,TDim,TNumNodes);

    // Compute the element coupling gas hydromechanical matrices
    noalias(rVariables.UPMatrix) = Cgu*rVariables.UPMatrixAux;
    //Add the contribution of the coupling between the displacement and the gas pressure in the residual of the momentum equation: Qg * pg
    noalias(rVariables.UVector) = prod(rVariables.UPMatrix,rVariables.GasPressureVector);
    PoroElementUtilities::AssembleUBlockTwoPhaseFlowVector(rRightHandSideVector,rVariables.UVector);
    //Add the contribution of the coupling between the displacement and the gas pressure in the residual of the mass balance of gas equation: -Qg^T * v
    noalias(rVariables.PVector) = -1.0*prod(trans(rVariables.UPMatrix),rVariables.VelocityVector);
    PoroElementUtilities::AssemblePgBlockVector< array_1d<double,TNumNodes> >(rRightHandSideVector,rVariables.PVector,TDim,TNumNodes);
}

//----------------------------------------------------------------------------------------
template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddCompressibilityFlow(VectorType& rRightHandSideVector, ElementVariables& rVariables)
{
    // Diagonal lumped mass capacity matrix for residual vector
    noalias(rVariables.PMatrixAux) = ZeroMatrix(TNumNodes, TNumNodes);
    for(unsigned int i = 0; i < TNumNodes; i++) {
        rVariables.PMatrixAux(i, i) = rVariables.Np[i] * rVariables.IntegrationCoefficient;
    }

    // Get compressibility coefficients
    double Cll, Clg, Cgl, Cgg;
    this->GetCompressibilityCoefficients(Cll, Clg, Cgl, Cgg, rVariables);

    //Add the contribution of the compressibility terms in the residual of the mass balance of liquid equation: -Sll * dpldt - Slg * dpgdt
    noalias(rVariables.PVector) = -Cll*prod(rVariables.PMatrixAux,rVariables.DtLiquidPressureVector) - Clg*prod(rVariables.PMatrixAux,rVariables.DtGasPressureVector);
    PoroElementUtilities::AssemblePlBlockVector< array_1d<double,TNumNodes> >(rRightHandSideVector,rVariables.PVector,TDim,TNumNodes);

    //Add the contribution of the compressibility terms in the residual of the mass balance of gas equation: -Sgl * dpldt - Sgg * dpgdt
    noalias(rVariables.PVector) = -Cgl*prod(rVariables.PMatrixAux,rVariables.DtLiquidPressureVector) - Cgg*prod(rVariables.PMatrixAux,rVariables.DtGasPressureVector);
    PoroElementUtilities::AssemblePgBlockVector< array_1d<double,TNumNodes> >(rRightHandSideVector,rVariables.PVector,TDim,TNumNodes);
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddPermeabilityFlow(VectorType& rRightHandSideVector, ElementVariables& rVariables)
{


    // Compute the auxiliary matrix of the product between: gradNp^T * K * gradNp
    // where gradNp is the gradient of the shape function vector associated with the pressure fields,
    // and K is the permeability matrix.
    noalias(rVariables.PDimMatrix) = prod(rVariables.GradNpT,mIntrinsicPermeability);
    noalias(rVariables.PMatrixAux) = prod(rVariables.PDimMatrix,trans(rVariables.GradNpT))*rVariables.IntegrationCoefficient;

    noalias(rVariables.PMatrix) = rVariables.krl/rVariables.LiquidDynamicViscosity * rVariables.PMatrixAux;
    //Add the contribution of the permeability term in the residual of the mass balance of liquid equation: -Hll * pl
    noalias(rVariables.PVector) = -1.0*prod(rVariables.PMatrix,rVariables.LiquidPressureVector);
    PoroElementUtilities::AssemblePlBlockVector< array_1d<double,TNumNodes> >(rRightHandSideVector,rVariables.PVector,TDim,TNumNodes);

    noalias(rVariables.PMatrix) = rVariables.krg/rVariables.GasDynamicViscosity * rVariables.PMatrixAux;
    //Add the contribution of the permeability term in the residual of the mass balance of liquid equation: -Hgg * pg
    noalias(rVariables.PVector) = -1.0*prod(rVariables.PMatrix,rVariables.GasPressureVector);
    PoroElementUtilities::AssemblePgBlockVector< array_1d<double,TNumNodes> >(rRightHandSideVector,rVariables.PVector,TDim,TNumNodes);

    //TODO(U_Pl_pg)
    // Add the permeability flow associated with the diffusion of the gas into the liquid phase (Hgl*Pl and one term of Hg*Pg)
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateAndAddFluidBodyFlow(VectorType& rRightHandSideVector, ElementVariables& rVariables)
{
    // Compute the auxiliary matrix of the product between: gradNp^T * K * gradNp
    // where gradNp is the gradient of the shape function vector associated with the pressure fields,
    // and K is the permeability matrix.
    noalias(rVariables.PDimMatrix) = prod(rVariables.GradNpT,mIntrinsicPermeability);
    noalias(rVariables.PVectorAux) = prod(rVariables.PDimMatrix,rVariables.BodyAcceleration)*rVariables.IntegrationCoefficient;

    //NOTE. Maybe it would be cleaner if these two terms were calculated in different methods

    noalias(rVariables.PVector) = (rVariables.krl * rVariables.LiquidDensity / rVariables.LiquidDynamicViscosity) * rVariables.PVectorAux;
    //Add the contribution of the fluid body flow block vector into the residual of the mass balance equation of liquid
    PoroElementUtilities::AssemblePlBlockVector< array_1d<double,TNumNodes> >(rRightHandSideVector,rVariables.PVector,TDim,TNumNodes);

    noalias(rVariables.PVector) = (rVariables.krg * rVariables.GasDensity   / rVariables.GasDynamicViscosity  ) * rVariables.PVectorAux;
    //Add the contribution of the fluid body flow block vector into the residual of the mass balance equation of gas
    PoroElementUtilities::AssemblePgBlockVector< array_1d<double,TNumNodes> >(rRightHandSideVector,rVariables.PVector,TDim,TNumNodes);

    //TODO(U_Pl_pg)
    // Add the term associated with the diffusion of the gas into the liquid phase
    // We are also missing the conditions associated with the diffusion of gas into liquid
}

//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::SaveGPStress(Matrix& rStressContainer, const Vector& StressVector, const unsigned int& VoigtSize, const unsigned int& GPoint)
{
    for(unsigned int i = 0; i < VoigtSize; i++)
    {
        rStressContainer(GPoint,i) = StressVector[i];
    }

    /* INFO: (Quadrilateral_2D_4 with GI_GAUSS_2)
     *
     *                      |S0-0 S1-0 S2-0|
     * rStressContainer =   |S0-1 S1-1 S2-1|
     *                      |S0-2 S1-2 S2-2|
     *                      |S0-3 S1-3 S2-3|
     *
     * S1-0 = S[1] at GP 0
    */
}

//----------------------------------------------------------------------------------------

template< >
void UPlPgSmallStrainElement<2,3>::ExtrapolateGPValues(const Matrix& StressContainer, const unsigned int& VoigtSize)
{
    KRATOS_TRY

    // Triangle_2d_3 with GI_GAUSS_2

    GeometryType& rGeom = this->GetGeometry();
    const double& Area = rGeom.Area();
    array_1d<array_1d<double,2>,3> NodalGradPressure; //List with 2D GradP at each node
    array_1d<Vector,3> NodalStressVector; //List with stresses at each node
    array_1d<Matrix,3> NodalStressTensor;
    const unsigned int cl_dimension = this->GetProperties().GetValue( CONSTITUTIVE_LAW )->WorkingSpaceDimension();

    for(unsigned int iNode = 0; iNode < 3; iNode++)
    {
        NodalStressVector[iNode].resize(VoigtSize);
        NodalStressTensor[iNode].resize(cl_dimension,cl_dimension);
    }

    BoundedMatrix<double,3,3> ExtrapolationMatrix;
    PoroElementUtilities::Calculate2DExtrapolationMatrix(ExtrapolationMatrix);

    Matrix AuxNodalStress(3,VoigtSize);
    noalias(AuxNodalStress) = prod(ExtrapolationMatrix,StressContainer);

    /* INFO:
        *
        *                  |S0-0 S1-0 S2-0|
        * AuxNodalStress = |S0-1 S1-1 S2-1|
        *                  |S0-2 S1-2 S2-2|
        *
        * S1-0 = S[1] at node 0
    */

    for(unsigned int i = 0; i < 3; i++) //TNumNodes
    {
        noalias(NodalStressVector[i]) = row(AuxNodalStress,i)*Area;
        noalias(NodalStressTensor[i]) = MathUtils<double>::StressVectorToTensor(NodalStressVector[i]);

        rGeom[i].SetLock();
        Matrix& rNodalStress = rGeom[i].FastGetSolutionStepValue(NODAL_EFFECTIVE_STRESS_TENSOR);
        for(unsigned int j = 0; j < cl_dimension; j++){
            for(unsigned int k = 0; k < cl_dimension; k++){
                rNodalStress(j,k) += NodalStressTensor[i](j,k);
            }
        }
        rGeom[i].FastGetSolutionStepValue(NODAL_AREA) += Area;
        rGeom[i].UnSetLock();
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< >
void UPlPgSmallStrainElement<2,4>::ExtrapolateGPValues(const Matrix& StressContainer, const unsigned int& VoigtSize)
{
    KRATOS_TRY

    // Quadrilateral_2d_4 with GI_GAUSS_2

    GeometryType& rGeom = this->GetGeometry();
    const double& Area = rGeom.Area();
    array_1d<Vector,4> NodalStressVector; //List with stresses at each node
    array_1d<Matrix,4> NodalStressTensor;
    const unsigned int cl_dimension = this->GetProperties().GetValue( CONSTITUTIVE_LAW )->WorkingSpaceDimension();

    for(unsigned int iNode = 0; iNode < 4; iNode ++)
    {
        NodalStressVector[iNode].resize(VoigtSize);
        NodalStressTensor[iNode].resize(cl_dimension,cl_dimension);
    }

    BoundedMatrix<double,4,4> ExtrapolationMatrix;
    PoroElementUtilities::Calculate2DExtrapolationMatrix(ExtrapolationMatrix);

    Matrix AuxNodalStress(4,VoigtSize);
    noalias(AuxNodalStress) = prod(ExtrapolationMatrix,StressContainer);

    /* INFO:
        *
        *                  |S0-0 S1-0 S2-0|
        * AuxNodalStress = |S0-1 S1-1 S2-1|
        *                  |S0-2 S1-2 S2-2|
        *                  |S0-3 S1-3 S2-3|
        *
        * S1-0 = S[1] at node 0
    */

    for(unsigned int i = 0; i < 4; i++) //TNumNodes
    {
        noalias(NodalStressVector[i]) = row(AuxNodalStress,i)*Area;
        noalias(NodalStressTensor[i]) = MathUtils<double>::StressVectorToTensor(NodalStressVector[i]);

        rGeom[i].SetLock();
        Matrix& rNodalStress = rGeom[i].FastGetSolutionStepValue(NODAL_EFFECTIVE_STRESS_TENSOR);
        for(unsigned int j = 0; j < cl_dimension; j++){
            for(unsigned int k = 0; k < cl_dimension; k++){
                rNodalStress(j,k) += NodalStressTensor[i](j,k);
            }
        }
        rGeom[i].FastGetSolutionStepValue(NODAL_AREA) += Area;
        rGeom[i].UnSetLock();
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< >
void UPlPgSmallStrainElement<3,4>::ExtrapolateGPValues(const Matrix& StressContainer, const unsigned int& VoigtSize)
{
    KRATOS_TRY

    // Tetrahedra_3d_4 with GI_GAUSS_2

    GeometryType& rGeom = this->GetGeometry();
    const double& Area = rGeom.Area(); // In 3D this is Volume
    array_1d<Vector,4> NodalStressVector; //List with stresses at each node
    array_1d<Matrix,4> NodalStressTensor;

    for(unsigned int iNode = 0; iNode < 4; iNode ++)
    {
        NodalStressVector[iNode].resize(VoigtSize);
        NodalStressTensor[iNode].resize(3,3);
    }

    BoundedMatrix<double,4,4> ExtrapolationMatrix;
    PoroElementUtilities::Calculate3DExtrapolationMatrix(ExtrapolationMatrix);

    BoundedMatrix<double,4,6> AuxNodalStress;
    noalias(AuxNodalStress) = prod(ExtrapolationMatrix,StressContainer);

    for(unsigned int i = 0; i < 4; i++) //TNumNodes
    {
        noalias(NodalStressVector[i]) = row(AuxNodalStress,i)*Area;
        noalias(NodalStressTensor[i]) = MathUtils<double>::StressVectorToTensor(NodalStressVector[i]);

        rGeom[i].SetLock();
        noalias(rGeom[i].FastGetSolutionStepValue(NODAL_EFFECTIVE_STRESS_TENSOR)) += NodalStressTensor[i];
        rGeom[i].FastGetSolutionStepValue(NODAL_AREA) += Area;
        rGeom[i].UnSetLock();
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< >
void UPlPgSmallStrainElement<3,8>::ExtrapolateGPValues(const Matrix& StressContainer, const unsigned int& VoigtSize)
{
    KRATOS_TRY

    // Hexahedra_3d_8 with GI_GAUSS_2

    GeometryType& rGeom = this->GetGeometry();
    const double& Area = rGeom.Area(); // In 3D this is Volume
    array_1d<Vector,8> NodalStressVector; //List with stresses at each node
    array_1d<Matrix,8> NodalStressTensor;

    for(unsigned int iNode = 0; iNode < 8; iNode ++)
    {
        NodalStressVector[iNode].resize(VoigtSize);
        NodalStressTensor[iNode].resize(3,3);
    }

    BoundedMatrix<double,8,8> ExtrapolationMatrix;
    PoroElementUtilities::Calculate3DExtrapolationMatrix(ExtrapolationMatrix);

    BoundedMatrix<double,8,6> AuxNodalStress;
    noalias(AuxNodalStress) = prod(ExtrapolationMatrix,StressContainer);

    for(unsigned int i = 0; i < 8; i++) //TNumNodes
    {
        noalias(NodalStressVector[i]) = row(AuxNodalStress,i)*Area;
        noalias(NodalStressTensor[i]) = MathUtils<double>::StressVectorToTensor(NodalStressVector[i]);

        rGeom[i].SetLock();
        noalias(rGeom[i].FastGetSolutionStepValue(NODAL_EFFECTIVE_STRESS_TENSOR)) += NodalStressTensor[i];
        rGeom[i].FastGetSolutionStepValue(NODAL_AREA) += Area;
        rGeom[i].UnSetLock();
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::InitializeElementVariables(ElementVariables& rVariables,ConstitutiveLaw::Parameters& rConstitutiveParameters,
                                                                            SaturationLaw::Parameters& rSaturationParameters,
                                                                            const GeometryType& Geom, const PropertiesType& Prop, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    //Properties variables
    rVariables.Porosity                   = Prop[POROSITY];
    rVariables.LiquidDynamicViscosity     = Prop[DYNAMIC_VISCOSITY_LIQUID];
    rVariables.GasDynamicViscosity        = Prop[DYNAMIC_VISCOSITY_GAS];
    rVariables.SolidDensity               = Prop[DENSITY_SOLID];
    rVariables.LiquidDensity              = Prop[DENSITY_LIQUID];
    rVariables.GasDensity                 = Prop[DENSITY_GAS];
    rVariables.GasDiffusionCoefficient    = Prop[GAS_DIFFUSION_COEFF];
    rVariables.BiotCoefficient            = Prop[BIOT_COEFFICIENT];
    rVariables.SolidCompressibilityCoeff  = (rVariables.BiotCoefficient-rVariables.Porosity)/Prop[BULK_MODULUS_SOLID];
    rVariables.LiquidCompressibilityCoeff = rVariables.Porosity/Prop[BULK_MODULUS_LIQUID];
    rVariables.GasCompressibilityCoeff    = rVariables.Porosity/Prop[BULK_MODULUS_GAS];
    rVariables.BiotModulusInverse         = rVariables.SolidCompressibilityCoeff + rVariables.LiquidCompressibilityCoeff;

    //ProcessInfo variables
    rVariables.VelocityCoefficient         = rCurrentProcessInfo[VELOCITY_COEFFICIENT];
    rVariables.DtLiquidPressureCoefficient = rCurrentProcessInfo[DT_LIQUID_PRESSURE_COEFFICIENT];
    rVariables.DtGasPressureCoefficient    = rCurrentProcessInfo[DT_GAS_PRESSURE_COEFFICIENT];

    //Nodal Variables
    for(unsigned int i=0; i<TNumNodes; i++)
    {
        rVariables.LiquidPressureVector[i]   = Geom[i].FastGetSolutionStepValue(LIQUID_PRESSURE);
        rVariables.GasPressureVector[i]      = Geom[i].FastGetSolutionStepValue(GAS_PRESSURE);
        rVariables.DtLiquidPressureVector[i] = Geom[i].FastGetSolutionStepValue(DT_LIQUID_PRESSURE);
        rVariables.DtGasPressureVector[i]    = Geom[i].FastGetSolutionStepValue(DT_GAS_PRESSURE);
    }
    PoroElementUtilities::GetNodalVariableVector(rVariables.DisplacementVector,Geom,DISPLACEMENT);
    PoroElementUtilities::GetNodalVariableVector(rVariables.VelocityVector,Geom,VELOCITY);
    PoroElementUtilities::GetNodalVariableVector(rVariables.VolumeAcceleration,Geom,VOLUME_ACCELERATION);

    //General Variables
    const unsigned int strain_size = Prop.GetValue( CONSTITUTIVE_LAW )->GetStrainSize();
    const unsigned int cl_dimension = Prop.GetValue( CONSTITUTIVE_LAW )->WorkingSpaceDimension();

    rVariables.VoigtVector.resize(strain_size);
    noalias(rVariables.VoigtVector) = ZeroVector(strain_size);
    if(cl_dimension == 3) {
        rVariables.VoigtVector[0] = 1.0;
        rVariables.VoigtVector[1] = 1.0;
        rVariables.VoigtVector[2] = 1.0;
    } else {
        rVariables.VoigtVector[0] = 1.0;
        rVariables.VoigtVector[1] = 1.0;
    }

    //Variables computed at each GP
    rVariables.B.resize(strain_size,TNumNodes*TDim,false);
    noalias(rVariables.B) = ZeroMatrix(strain_size,TNumNodes*TDim);
    noalias(rVariables.Nu) = ZeroMatrix(TDim, TNumNodes*TDim);
    //Constitutive Law parameters
    rVariables.StrainVector.resize(strain_size,false);
    rVariables.StressVector.resize(strain_size,false);
    rVariables.ConstitutiveMatrix.resize(strain_size,strain_size,false);
    rVariables.Np.resize(TNumNodes,false);
    rVariables.GradNpT.resize(TNumNodes,TDim,false);
    rVariables.F.resize(TDim,TDim,false);
    rVariables.detF = 1.0;
    rConstitutiveParameters.SetStrainVector(rVariables.StrainVector);
    rConstitutiveParameters.SetStressVector(rVariables.StressVector);
    rConstitutiveParameters.SetConstitutiveMatrix(rVariables.ConstitutiveMatrix);
    rConstitutiveParameters.SetShapeFunctionsValues(rVariables.Np);
    rConstitutiveParameters.SetShapeFunctionsDerivatives(rVariables.GradNpT);
    rConstitutiveParameters.SetDeformationGradientF(rVariables.F);
    rConstitutiveParameters.SetDeterminantF(rVariables.detF);
    //Saturation Law parameters
    rSaturationParameters.SetSl(rVariables.Sl);
    rSaturationParameters.SetdSldPc(rVariables.dSldPc);
    rSaturationParameters.Setkrl(rVariables.krl);
    rSaturationParameters.Setkrg(rVariables.krg);
    rSaturationParameters.SetShapeFunctionsValues(rVariables.Np);
    rSaturationParameters.SetShapeFunctionsDerivatives(rVariables.GradNpT);
    //Auxiliary variables
    rVariables.UVoigtMatrix.resize(TNumNodes*TDim,strain_size,false);

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::CalculateKinematics(Matrix& rGradNpT,
                                        Matrix& rB,
                                        Vector& rStrainVector,
                                        const GeometryType::ShapeFunctionsGradientsType& DN_DXContainer,
                                        const array_1d<double,TNumNodes*TDim>& DisplacementVector,
                                        const unsigned int& GPoint)
{
    KRATOS_TRY

    noalias(rGradNpT) = DN_DXContainer[GPoint];
    this->CalculateBMatrix(rB, rGradNpT);
    noalias(rStrainVector) = prod(rB,DisplacementVector);

    // 2.5D element (2D Geometry with 3D ConstitutiveLaw)
    const unsigned int cl_dimension = this->GetProperties().GetValue( CONSTITUTIVE_LAW )->WorkingSpaceDimension();
    if (cl_dimension > TDim) {

        // StrainVector must have the shape of a 3D element
        rStrainVector[3] = rStrainVector[2];
        rStrainVector[2] = mImposedZStrainVector[GPoint];

        unsigned int index;
        // B matrix must have the shape of a 3D element
        for ( unsigned int i = 0; i < TNumNodes; i++ )
        {
            index = 2 * i;

            rB( 3, index + 0 ) = rB( 2, index + 0 );
            rB( 3, index + 1 ) = rB( 2, index + 1 );
            rB( 2, index + 0 ) = 0.0;
            rB( 2, index + 1 ) = 0.0;
        }
    }
    
    KRATOS_CATCH( "" )

}
//----------------------------------------------------------------------------------------

template< >
void UPlPgSmallStrainElement<2,3>::CalculateBMatrix(Matrix& rB, const Matrix& GradNpT)
{
    KRATOS_TRY

    unsigned int index;

    for ( unsigned int i = 0; i < 3; i++ )
    {
        index = 2 * i;

        rB( 0, index + 0 ) = GradNpT( i, 0 );
        rB( 1, index + 1 ) = GradNpT( i, 1 );
        rB( 2, index + 0 ) = GradNpT( i, 1 );
        rB( 2, index + 1 ) = GradNpT( i, 0 );
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< >
void UPlPgSmallStrainElement<2,4>::CalculateBMatrix(Matrix& rB, const Matrix& GradNpT)
{
    KRATOS_TRY

    unsigned int index;

    for ( unsigned int i = 0; i < 4; i++ )
    {
        index = 2 * i;

        rB( 0, index + 0 ) = GradNpT( i, 0 );
        rB( 1, index + 1 ) = GradNpT( i, 1 );
        rB( 2, index + 0 ) = GradNpT( i, 1 );
        rB( 2, index + 1 ) = GradNpT( i, 0 );
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< >
void UPlPgSmallStrainElement<3,4>::CalculateBMatrix(Matrix& rB, const Matrix& GradNpT)
{
    KRATOS_TRY

    unsigned int index;

    for ( unsigned int i = 0; i < 4; i++ )
    {
        index = 3 * i;

        rB( 0, index + 0 ) = GradNpT( i, 0 );
        rB( 1, index + 1 ) = GradNpT( i, 1 );
        rB( 2, index + 2 ) = GradNpT( i, 2 );
        rB( 3, index + 0 ) = GradNpT( i, 1 );
        rB( 3, index + 1 ) = GradNpT( i, 0 );
        rB( 4, index + 1 ) = GradNpT( i, 2 );
        rB( 4, index + 2 ) = GradNpT( i, 1 );
        rB( 5, index + 0 ) = GradNpT( i, 2 );
        rB( 5, index + 2 ) = GradNpT( i, 0 );
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< >
void UPlPgSmallStrainElement<3,8>::CalculateBMatrix(Matrix& rB, const Matrix& GradNpT)
{
    KRATOS_TRY

    unsigned int index;

    for ( unsigned int i = 0; i < 8; i++ )
    {
        index = 3 * i;

        rB( 0, index + 0 ) = GradNpT( i, 0 );
        rB( 1, index + 1 ) = GradNpT( i, 1 );
        rB( 2, index + 2 ) = GradNpT( i, 2 );
        rB( 3, index + 0 ) = GradNpT( i, 1 );
        rB( 3, index + 1 ) = GradNpT( i, 0 );
        rB( 4, index + 1 ) = GradNpT( i, 2 );
        rB( 4, index + 2 ) = GradNpT( i, 1 );
        rB( 5, index + 0 ) = GradNpT( i, 2 );
        rB( 5, index + 2 ) = GradNpT( i, 0 );
    }

    KRATOS_CATCH( "" )
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::GetHydromechanicalCouplingCoefficients(double& Clu, double& Cgu, ElementVariables& rVariables)
{
    Clu = rVariables.BiotCoefficient*rVariables.Sl;
    Cgu = rVariables.BiotCoefficient*(1.0 - rVariables.Sl) + 
            rVariables.GasDiffusionCoefficient * rVariables.Sl * (2.0 * rVariables.Porosity - rVariables.BiotCoefficient);
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::GetCompressibilityCoefficients(double& Cll, double& Clg, double& Cgl, double& Cgg, const ElementVariables& Variables)
{

    // Get variables
    double Sl     = Variables.Sl;
    double dSldPc = Variables.dSldPc;
    double pc     = inner_prod(Variables.Np,(Variables.GasPressureVector - Variables.LiquidPressureVector)); // Capillary pore-pressure: pc = pg - pl
    double Ms     = Variables.SolidCompressibilityCoeff;
    double Ml     = Variables.LiquidCompressibilityCoeff;
    double Mg     = Variables.GasCompressibilityCoeff;
    double Phi    = Variables.Porosity;
    double Sg     = 1.0 - Sl;

    // Compute the compressibility coefficients
    Cll = Ms * Sl * (Sl + pc * dSldPc) - dSldPc * Phi + Sl * Ml;
    Clg = Ms * Sl * (Sg - pc * dSldPc) + dSldPc * Phi;
    Cgl = Ms * (Sg-Variables.GasDiffusionCoefficient*Sl) * (Sl + pc * dSldPc) + (1.0-Variables.GasDiffusionCoefficient) * dSldPc * Phi;
    Cgg = Ms * (Sg-Variables.GasDiffusionCoefficient*Sl) * (Sg - pc * dSldPc) + Mg * (Sg + Sl * Variables.GasDiffusionCoefficient)
            - (1.0-Variables.GasDiffusionCoefficient) * dSldPc * Phi;
    // TODO. Check whether Cgg should be like this
    // Cgg = Ms * (Sg-Variables.GasDiffusionCoefficient*Sl) * (Sg - pc * dSldPc) + Mg * (Sg + Sl * Variables.GasDiffusionCoefficient)
    //         - (1.0+Variables.GasDiffusionCoefficient) * dSldPc * Phi;
}

//----------------------------------------------------------------------------------------

template< unsigned int TDim, unsigned int TNumNodes >
void UPlPgSmallStrainElement<TDim,TNumNodes>::UpdateDensity(ElementVariables& rVariables)
{
    const PropertiesType& Prop = this->GetProperties();
    if (Prop.Has(GAS_MOLAR_WEIGHT) && (Prop[GAS_MOLAR_WEIGHT] > 0.0) &&
        Prop.Has(TEMPERATURE) && (Prop[TEMPERATURE] > 0.0))
    {
        const double R_gas = 8.3144621;
        const double M_gas = Prop[GAS_MOLAR_WEIGHT];
        const double T_gas = Prop[TEMPERATURE];
        const double current_gas_density = (inner_prod(rVariables.Np, rVariables.GasPressureVector)) * M_gas / (R_gas * T_gas);
        rVariables.GasDensity = current_gas_density;
    }

    // Update the density based on the new saturation degree
    rVariables.Density = rVariables.Porosity * (rVariables.Sl * rVariables.LiquidDensity + (1.0 - rVariables.Sl) * rVariables.GasDensity) + 
                            (1.0 - rVariables.Porosity) * rVariables.SolidDensity;
}

//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

template class UPlPgSmallStrainElement<2,3>;
template class UPlPgSmallStrainElement<2,4>;
template class UPlPgSmallStrainElement<3,4>;
template class UPlPgSmallStrainElement<3,8>;

} // Namespace Kratos
