// ==============================================================================
//  KratosShapeOptimizationApplication
//
//  License:         BSD License
//                   license: ShapeOptimizationApplication/license.txt
//
//  Main authors:    Bastian Devresse
//
// ==============================================================================

#ifndef MORPHOLOGICAL_OPEN_CLOSE_H
#define MORPHOLOGICAL_OPEN_CLOSE_H

// ------------------------------------------------------------------------------
// System includes
// ------------------------------------------------------------------------------


// ------------------------------------------------------------------------------
// Project includes
// ------------------------------------------------------------------------------
#include "includes/model_part.h"
#include "spatial_containers/spatial_containers.h"
#include "mapper_base.h"


// ==============================================================================

namespace Kratos
{


///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name  Enum's
///@{

///@}
///@name  Functions
///@{

///@}
///@name Kratos Classes
///@{

/// Short class definition.
/** Detail class definition.
*/

class KRATOS_API(SHAPE_OPTIMIZATION_APPLICATION) MorphologicalOpenClose : public Mapper
{
public:
    ///@name Type Definitions
    ///@{

    // Type definitions for better reading later
    typedef Node NodeType;
    typedef Node ::Pointer NodeTypePointer;
    typedef std::vector<NodeType::Pointer> NodeVector;
    typedef std::vector<NodeType::Pointer>::iterator NodeIterator;
    typedef std::vector<double>::iterator DoubleVectorIterator;
    typedef ModelPart::ConditionsContainerType ConditionsArrayType;

    // Type definitions for tree-search
    typedef Bucket< 3, NodeType, NodeVector, NodeTypePointer, NodeIterator, DoubleVectorIterator > BucketType;
    typedef Tree< KDTreePartition<BucketType> > KDTree;

    /// Pointer definition of MorphologicalOpenClose
    KRATOS_CLASS_POINTER_DEFINITION(MorphologicalOpenClose);

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor.
    MorphologicalOpenClose( ModelPart& rOriginModelPart, ModelPart& rDestinationModelPart, Parameters MapperSettings )
        : mrOriginModelPart(rOriginModelPart),
          mrDestinationModelPart(rDestinationModelPart),
          mMapperSettings(MapperSettings),
          mStructuringElementRadius(MapperSettings["structuring_element_radius"].GetDouble())
    {
    }

    /// Destructor.
    virtual ~MorphologicalOpenClose() 
    {
    }

    ///@}
    ///@name Operators
    ///@{


    ///@}
    ///@name Operations
    ///@{

    // --------------------------------------------------------------------------
    void Initialize() override;

    // --------------------------------------------------------------------------
    void Map( const Variable<double> &rOriginVariable, const Variable<double> &rDestinationVariable) override;

    // --------------------------------------------------------------------------
    // does nothing
    void Map( const Variable<array_3d> &rOriginVariable, const Variable<array_3d> &rDestinationVariable) override
    {
        KRATOS_ERROR << "MorphologicalOpenClose :: Map() does not yet handle data of higher dimension, only scalar type allowed.";
    }
    // --------------------------------------------------------------------------
    void InverseMap(const Variable<double> &rDestinationVariable, const Variable<double> &rOriginVariable) override;

    // --------------------------------------------------------------------------
    // does nothing
    void InverseMap(const Variable<array_3d> &rDestinationVariable, const Variable<array_3d> &rOriginVariable) override
    {
        KRATOS_ERROR << "MorphologicalOpenClose :: InverseMap() does not yet handle data of higher dimension, only scalar type allowed.";
    }

    // --------------------------------------------------------------------------
    void AggregateField(const Variable<double> &rDestinationVariable, const Variable<double> &rOriginVariable);

    // --------------------------------------------------------------------------
    // does nothing
    void Update() override
    {
    }

    /// Turn back information as a string.
    virtual std::string Info() const override
    {
        return "MorphologicalOpenClose";
    }

    /// Print information about this object.
    virtual void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << "MorphologicalOpenClose";
    }

    /// Print object's data.
    virtual void PrintData(std::ostream& rOStream) const override
    {
    }

protected:
    ///@name Protected static Member Variables
    ///@{


    ///@}
    ///@name Protected member Variables
    ///@{

    // Initialized by class constructor
    ModelPart& mrOriginModelPart;
    ModelPart& mrDestinationModelPart;
    Parameters mMapperSettings;
    bool mIsMappingInitialized = false;

    ///@}
    ///@name Protected Operators
    ///@{

    virtual double GetVertexMorphingRadius(const NodeType& rNode) const override
    {
        // returuns structuring element radius instead of vertex morphing radius
        return mStructuringElementRadius;
    }

    double GetStructuringElementRadius()
    {
        return mStructuringElementRadius;
    }

    ///@}

private:
    ///@name Static Member Variables
    ///@{


    ///@}
    ///@name Member Variables
    ///@{

    // Variables for spatial search
    unsigned int mBucketSize = 100;
    NodeVector mListOfNodesInOriginModelPart;
    KDTree::Pointer mpSearchTree;

    // Variables for mapping
    std::vector<Vector> mValuesOrigin;
    std::vector<Vector> mValuesDestination;
    double mStructuringElementRadius;

    ///@}
    ///@name Private Operators
    ///@{


    ///@}
    ///@name Private Operations
    ///@{

    // --------------------------------------------------------------------------
    void CreateListOfNodesInOriginModelPart();

    // --------------------------------------------------------------------------
    void CreateSearchTreeWithAllNodesInOriginModelPart();

}; // Class MorphologicalOpenClose


} // namespace Kratos

#endif // MORPHOLOGICAL_OPEN_CLOSE_H

