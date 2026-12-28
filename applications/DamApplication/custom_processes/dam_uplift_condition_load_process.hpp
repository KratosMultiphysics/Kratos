//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:		 BSD License
//					 Kratos default license: kratos/license.txt
//
//  Main authors:    Lorenzo Gracia
//
//

#if !defined(KRATOS_DAM_UPLIFT_CONDITION_LOAD_PROCESS)
#define KRATOS_DAM_UPLIFT_CONDITION_LOAD_PROCESS

#include <algorithm>
#include <cmath>
#include <vector>

// Project includes
#include "includes/kratos_flags.h"
#include "includes/kratos_parameters.h"
#include "processes/process.h"

// Application include
#include "dam_application_variables.h"

namespace Kratos
{

class DamUpliftConditionLoadProcess : public Process
{

  public:
    KRATOS_CLASS_POINTER_DEFINITION(DamUpliftConditionLoadProcess);

    typedef Table<double, double> TableType;

    /// Structs for mapping model parts -------------------------------------------------------------------------------------------------------------------------------------------

    struct GaussPoint
    {
        array_1d<double,3> Coordinates;
        double JointWidth;
    };
    //----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

    /// Constructor
    DamUpliftConditionLoadProcess(ModelPart &rModelPart,
                                  ModelPart &rJointModelPart,
                                  Parameters &rParameters) : Process(Flags()), mrModelPart(rModelPart), mrJointModelPart(rJointModelPart)
    {
        KRATOS_TRY

        //only include validation with c++11 since raw_literals do not exist in c++03
        Parameters default_parameters(R"(
            {
                "model_part_name":"PLEASE_CHOOSE_MODEL_PART_NAME",
                "variable_name": "PLEASE_PRESCRIBE_VARIABLE_NAME",
                "Modify"                                           : true,
                "joint_group_name"                                 : "PLEASE_CHOOSE_JOINT_GROUP_NAME",
                "Gravity_Direction"                                : "Y",
                "Reservoir_Bottom_Coordinate_in_Gravity_Direction" : 0.0,
                "Upstream_Coordinate"                              : [0.0,0.0,0.0],
                "Downstream_Coordinate"                            : [0.0,0.0,0.0],
                "Upstream_Longitudinal_Coordinate"                 : [0.0,0.0,0.0],
                "Spe_weight"                                       : 0.0,
                "Water_level"                                      : 10.0,
                "Water_Table"                                      : 0,
                "Drains"                                           : false,
                "Height_drain"                                     : 0.0,
                "Distance"                                         : 0.0,
                "Effectiveness"                                    : 0.0,
                "interval":[
                0.0,
                0.0
                ]
            }  )");

        // Some values need to be mandatorily prescribed since no meaningful default value exist. For this reason try accessing to them
        // So that an error is thrown if they don't exist
        rParameters["Reservoir_Bottom_Coordinate_in_Gravity_Direction"];
        rParameters["Upstream_Coordinate"];
        rParameters["variable_name"];
        rParameters["model_part_name"];

        // Now validate against defaults -- this also ensures no type mismatch
        rParameters.ValidateAndAssignDefaults(default_parameters);

        mVariableName = rParameters["variable_name"].GetString();
        mGravityDirection = rParameters["Gravity_Direction"].GetString();
        mReferenceCoordinate = rParameters["Reservoir_Bottom_Coordinate_in_Gravity_Direction"].GetDouble();
        mSpecific = rParameters["Spe_weight"].GetDouble();

        // Getting the values of the coordinates (reference value)
        mX0.resize(3, false);
        mX0[0] = rParameters["Upstream_Coordinate"][0].GetDouble();
        mX0[1] = rParameters["Upstream_Coordinate"][1].GetDouble();
        mX0[2] = rParameters["Upstream_Coordinate"][2].GetDouble();

        mX1.resize(3, false);
        mX1[0] = rParameters["Downstream_Coordinate"][0].GetDouble();
        mX1[1] = rParameters["Downstream_Coordinate"][1].GetDouble();
        mX1[2] = rParameters["Downstream_Coordinate"][2].GetDouble();

        mX2.resize(3, false);
        mX2[0] = rParameters["Upstream_Longitudinal_Coordinate"][0].GetDouble();
        mX2[1] = rParameters["Upstream_Longitudinal_Coordinate"][1].GetDouble();
        mX2[2] = rParameters["Upstream_Longitudinal_Coordinate"][2].GetDouble();

        // Drains
        mDrain = rParameters["Drains"].GetBool();
        mHeightDrain = rParameters["Height_drain"].GetDouble();
        mDistanceDrain = rParameters["Distance"].GetDouble();
        mEffectivenessDrain = rParameters["Effectiveness"].GetDouble();
        mWaterLevel = rParameters["Water_level"].GetDouble();

        mTimeUnitConverter = mrModelPart.GetProcessInfo()[TIME_UNIT_CONVERTER];
        mTableId = rParameters["Water_Table"].GetInt();

        if (mTableId != 0)
            mpTable = mrModelPart.pGetTable(mTableId);

        KRATOS_CATCH("");
    }

    ///------------------------------------------------------------------------------------

    /// Destructor
    virtual ~DamUpliftConditionLoadProcess() {}

    //----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
    void Execute() override
    {
    }

    //----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

    void ExecuteBeforeSolutionLoop() override
    {
        KRATOS_TRY;

        this->CalculateUpliftPressure();

        KRATOS_CATCH("");
    }

    //----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

    void ExecuteInitializeSolutionStep() override
    {
        KRATOS_TRY;

        this->CalculateUpliftPressure();

        KRATOS_CATCH("");
    }

    /// Current crack-front position (last calculated).
    double GetJointPosition() const
    {
        return mJointPosition;
    }

    /// Maximum change of the mechanical joint aperture between the last two
    /// calls to ExecuteInitializeSolutionStep (hydro-mechanical convergence).
    double GetMaxJointWidthChange() const
    {
        return mMaxJointWidthChange;
    }

    //----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

    void CalculateRotationMatrix(BoundedMatrix<double, 3, 3> &rRotationMatrix)
    {
        KRATOS_TRY;

        //Unitary vector in uplift direction
        array_1d<double, 3> V_uplift;
        V_uplift = (mX1 - mX0);
        mBaseDam = norm_2(V_uplift);
        double inv_norm_uplift = 1.0 / norm_2(V_uplift);
        V_uplift[0] *= inv_norm_uplift;
        V_uplift[1] *= inv_norm_uplift;
        V_uplift[2] *= inv_norm_uplift;

        //Unitary vector in longitudinal direction
        array_1d<double, 3> V_longitudinal;
        V_longitudinal = (mX2 - mX0);
        double inv_norm_longitudinal = 1.0 / norm_2(V_longitudinal);
        V_longitudinal[0] *= inv_norm_longitudinal;
        V_longitudinal[1] *= inv_norm_longitudinal;
        V_longitudinal[2] *= inv_norm_longitudinal;

        //Unitary vector in local z direction
        array_1d<double, 3> V_normal;
        MathUtils<double>::CrossProduct(V_normal, V_uplift, V_longitudinal);

        //Rotation Matrix
        rRotationMatrix(0, 0) = V_uplift[0];
        rRotationMatrix(0, 1) = V_uplift[1];
        rRotationMatrix(0, 2) = V_uplift[2];

        rRotationMatrix(1, 0) = V_longitudinal[0];
        rRotationMatrix(1, 1) = V_longitudinal[1];
        rRotationMatrix(1, 2) = V_longitudinal[2];

        rRotationMatrix(2, 0) = V_normal[0];
        rRotationMatrix(2, 1) = V_normal[1];
        rRotationMatrix(2, 2) = V_normal[2];

        KRATOS_CATCH("")
    }

    /// Turn back information as a string.
    std::string Info() const override
    {
        return "DamUpliftConditionLoadProcess";
    }

    /// Print information about this object.
    void PrintInfo(std::ostream &rOStream) const override
    {
        rOStream << "DamUpliftConditionLoadProcess";
    }

    /// Print object's data.
    void PrintData(std::ostream &rOStream) const override
    {
    }

    ///----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

  protected:
    /// Member Variables

    ModelPart &mrModelPart;
    ModelPart &mrJointModelPart;
    std::string mVariableName;
    std::string mGravityDirection;
    double mReferenceCoordinate;
    double mSpecific;
    double mBaseDam;
    double mWaterLevel;
    bool mDrain;
    double mHeightDrain;
    double mDistanceDrain;
    double mEffectivenessDrain;
    Vector mX0;
    Vector mX1;
    Vector mX2;
    double mTimeUnitConverter;
    TableType::Pointer mpTable;
    int mTableId;

    // Hydro-mechanical coupling diagnostics
    double mJointPosition = 0.0;
    double mMaxJointWidthChange = 0.0;
    std::vector<double> mJointWidths;

    //----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

  private:
    /// Assignment operator.
    DamUpliftConditionLoadProcess &operator=(DamUpliftConditionLoadProcess const &rOther);

    //----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

    void CalculateUpliftPressure()
    {
        KRATOS_TRY;

        //Defining necessary variables
        const Variable<double>& var = KratosComponents<Variable<double>>::Get(mVariableName);
        const int nelems = mrJointModelPart.GetMesh(0).Elements().size();
        const int nnodes = mrModelPart.GetMesh(0).Nodes().size();
        BoundedMatrix<double, 3, 3> RotationMatrix;

        // Getting the values of table in case that it exist
        if (mTableId != 0)
        {
            double time = mrModelPart.GetProcessInfo()[TIME];
            time = time / mTimeUnitConverter;
            mWaterLevel = mpTable->GetValue(time);
        }

        // Computing the rotation matrix accoding with the introduced points by the user
        this->CalculateRotationMatrix(RotationMatrix);
        array_1d<double, 3> reference_vector;

        // Gravity direction for computing the hydrostatic pressure
        int direction;

        if (mGravityDirection == "X")
            direction = 0;
        else if (mGravityDirection == "Y")
            direction = 1;
        else
            direction = 2;

        // Computing the reference vector (coordinates)
        reference_vector = prod(RotationMatrix, mX0);

        // Locate Gauss points in the reference geometry.
        GaussPoint MyGaussPoint;
        GeometryData::IntegrationMethod MyIntegrationMethod;
        const ProcessInfo& CurrentProcessInfo = mrModelPart.GetProcessInfo();

        double JointPosition = 0.0;
        bool IsFullyOpen = false;
        unsigned int TotalJointGPs = 0;
        unsigned int OpenJointGPs = 0;
        double ref_water_level = mReferenceCoordinate + mWaterLevel;
        std::vector<double> current_joint_widths;

        if (nelems != 0)
        {
            ModelPart::ElementsContainerType::iterator el_begin = mrJointModelPart.ElementsBegin();

            for(int j = 0; j < nelems; j++)
            {
                ModelPart::ElementsContainerType::iterator it_elem = el_begin + j;

                Element::GeometryType& rGeom = it_elem->GetGeometry();
                MyIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_1;
                const Element::GeometryType::IntegrationPointsArrayType& IntegrationPoints = rGeom.IntegrationPoints(MyIntegrationMethod);
                unsigned int NumGPoints = IntegrationPoints.size();
                const Matrix& r_shape_function_values = rGeom.ShapeFunctionsValues(MyIntegrationMethod);
                Vector detJContainer(NumGPoints);
                rGeom.DeterminantOfJacobian(detJContainer,MyIntegrationMethod);

                // Mechanical state of the joint: its current aperture. Water
                // can flow through a joint only where the faces are separated,
                // so a point is open when its aperture exceeds the reference
                // (initial) joint width. This is the same criterion used by the
                // interface element to decide contact, it is reversible, and it
                // does not depend on constitutive damage variables that are not
                // provided by every interface law.
                const Properties& r_properties = it_elem->GetProperties();
                const bool has_initial_joint_width = r_properties.Has(INITIAL_JOINT_WIDTH);
                const double InitialJointWidth = has_initial_joint_width ? r_properties[INITIAL_JOINT_WIDTH] : 0.0;
                std::vector<double> JointWidthVector(NumGPoints);
                it_elem->CalculateOnIntegrationPoints(JOINT_WIDTH,JointWidthVector,CurrentProcessInfo);

                // Loop through GaussPoints
                for ( unsigned int GPoint = 0; GPoint < NumGPoints; GPoint++ )
                {
                    // Use the reference geometry for the hydraulic crack-front
                    // position. Upstream/Downstream coordinates define mBaseDam
                    // in that same reference configuration; current/deformed
                    // coordinates may cross the downstream endpoint when the
                    // joint opens and must not toggle a fully open joint state.
                    array_1d<double, 3> reference_gauss_coordinates = ZeroVector(3);
                    for (unsigned int i_node = 0; i_node < rGeom.size(); ++i_node)
                    {
                        noalias(reference_gauss_coordinates) +=
                            r_shape_function_values(GPoint, i_node) *
                            rGeom[i_node].GetInitialPosition().Coordinates();
                    }
                    MyGaussPoint.Coordinates = reference_gauss_coordinates;

                    // GaussPoint mechanical state
                    MyGaussPoint.JointWidth = 0.0;
                    if (has_initial_joint_width && GPoint < JointWidthVector.size())
                        MyGaussPoint.JointWidth = JointWidthVector[GPoint];

                    current_joint_widths.push_back(MyGaussPoint.JointWidth);
                    ++TotalJointGPs;

                    if (has_initial_joint_width && MyGaussPoint.JointWidth > InitialJointWidth) // Open point (aperture > initial width)
                    {
                        ++OpenJointGPs;
                        array_1d<double, 3> rotated_gauss_coordinates;
                        noalias(rotated_gauss_coordinates) = prod(RotationMatrix, MyGaussPoint.Coordinates);
                        const double projected_coordinate = rotated_gauss_coordinates[0] - reference_vector[0];
                        if (projected_coordinate > JointPosition)
                        {
                            JointPosition = projected_coordinate;
                        }
                    }
                }
            }
        }

        // Explicit fully open state from the relevant integration-point
        // apertures. It takes precedence over the discrete front position:
        // the crack front is at the downstream endpoint and no remaining
        // ligament exists even if coordinates are perturbed around the toe.
        IsFullyOpen = (TotalJointGPs > 0 && OpenJointGPs == TotalJointGPs);
        if (IsFullyOpen)
        {
            JointPosition = mBaseDam;
        }

        // Track the evolution of the mechanical aperture between two calls so
        // that the hydro-mechanical coupling controller can judge convergence.
        mMaxJointWidthChange = 0.0;
        if (mJointWidths.size() == current_joint_widths.size())
        {
            for (std::size_t i = 0; i < current_joint_widths.size(); ++i)
            {
                mMaxJointWidthChange = std::max(
                    mMaxJointWidthChange,
                    std::abs(current_joint_widths[i] - mJointWidths[i]));
            }
        }
        mJointWidths = std::move(current_joint_widths);
        mJointPosition = JointPosition;

        if (nnodes != 0)
        {
            // Remaining ligament in front of the joint. It vanishes when the
            // joint reaches the downstream end.
            const double ligament_length = std::max(mBaseDam - JointPosition, 0.0);

            block_for_each(mrModelPart.GetMesh(0).Nodes(), [&](auto& rNode){

                // Crack-front comparisons use the reference configuration,
                // consistently with mBaseDam and Upstream/Downstream. Keep the
                // temporary buffers local to each node: this lambda runs in
                // parallel and must not share mutable scratch storage.
                array_1d<double, 3> auxiliar_vector;
                noalias(auxiliar_vector) = rNode.GetInitialPosition().Coordinates();
                array_1d<double, 3> newCoordinate;
                noalias(newCoordinate) = prod(RotationMatrix, auxiliar_vector);
                const double projected_coordinate = newCoordinate[0] - reference_vector[0];
                const double hydrostatic_pressure = mSpecific * (ref_water_level - (rNode.Coordinates()[direction]));

                double uplift_pressure = 0.0;

                if (IsFullyOpen || projected_coordinate < JointPosition) // Open part (upstream of the open front)
                {
                    uplift_pressure = hydrostatic_pressure;
                }
                else // Closed ligament downstream of the open front
                {
                    if (mDrain == true && JointPosition < mDistanceDrain) // Drain downstream of the open front (front has not reached the drain)
                    {
                        if (projected_coordinate < mDistanceDrain) // Upstream of the drain
                        {
                            uplift_pressure = hydrostatic_pressure * (1.0 - 0.8 * ((1.0 / (mDistanceDrain - JointPosition)) * (fabs(projected_coordinate - JointPosition))));
                        }
                        else // Downstream of the drain
                        {
                            uplift_pressure = 0.2 * hydrostatic_pressure * (1.0 - ((1.0 / (mBaseDam - mDistanceDrain)) * (fabs(projected_coordinate - mDistanceDrain))));
                        }
                    }
                    else if (ligament_length > 0.0) // No drain, or the open front is beyond the drain
                    {
                        uplift_pressure = hydrostatic_pressure * (1.0 - ((1.0 / ligament_length) * (fabs(projected_coordinate - JointPosition))));
                    }
                    else
                    {
                        // A partially open joint without positive ligament (for
                        // example non-monotonic apertures) must not be promoted
                        // to the fully open branch. Keep the closed side unloaded.
                        uplift_pressure = 0.0;
                    }
                }

                if (uplift_pressure < 0.0)
                {
                    rNode.FastGetSolutionStepValue(var) = 0.0;
                }
                else
                {
                    rNode.FastGetSolutionStepValue(var) = uplift_pressure;
                }
            });
        }

        KRATOS_CATCH("");
    }

}; //Class

/// input stream function
inline std::istream &operator>>(std::istream &rIStream,
                                DamUpliftConditionLoadProcess &rThis);

/// output stream function
inline std::ostream &operator<<(std::ostream &rOStream,
                                const DamUpliftConditionLoadProcess &rThis)
{
    rThis.PrintInfo(rOStream);
    rOStream << std::endl;
    rThis.PrintData(rOStream);

    return rOStream;
}

} /* namespace Kratos.*/

#endif /* KRATOS_DAM_UPLIFT_CONDITION_LOAD_PROCESS defined */
