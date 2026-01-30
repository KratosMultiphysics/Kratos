// ==============================================================================
//  KratosShapeOptimizationApplication
//
//  License:         BSD License
//                   license: ShapeOptimizationApplication/license.txt
//
//  Main authors:    Bastian Devresse
//
// ==============================================================================
//  
//  Open-Close is composed of Opening followed by Closing.
//  Opening is split up in the morphological primitive operations Erosion followed 
//  by Dilation.
//  Closing is Dilation followed by Erosion.
//  The full forward mapping workflow is Erosion -> Dilation -> Dilation -> Erosion.
//
//  The backward mapping is performed by computing the morphological gradient g.
//  It is computed by Dilation subtracted by Erosion of the same data field.
//
// ==============================================================================

// ------------------------------------------------------------------------------
// System includes
// ------------------------------------------------------------------------------


// ------------------------------------------------------------------------------
// Project includes
// ------------------------------------------------------------------------------
#include "morphological_open_close.h"
#include "utilities/builtin_timer.h"

#include "shape_optimization_application.h"

// ==============================================================================

namespace Kratos
{

void MorphologicalOpenClose::Initialize()
{
    BuiltinTimer timer;
    KRATOS_INFO("ShapeOpt") << "Starting initialization of mapper..." << std::endl;

    CreateListOfNodesInOriginModelPart();
    mIsMappingInitialized = true;

    KRATOS_INFO("ShapeOpt") << "Finished initialization of mapper in " << timer.ElapsedSeconds() << " s." << std::endl;
}

void MorphologicalOpenClose::Map( const Variable<double> &rOriginVariable, const Variable<double> &rDestinationVariable)
{
    // Full workflow: Erosion -> Dilation -> Dilation -> Erosion
    if (mIsMappingInitialized == false)
        Initialize();
    
    BuiltinTimer timer;
    KRATOS_INFO("") << std::endl;
    KRATOS_INFO("ShapeOpt") << "Starting mapping of " << rOriginVariable.Name() << "..." << std::endl;

    CreateSearchTreeWithAllNodesInOriginModelPart();

    unsigned int max_number_of_neighbors = mMapperSettings["max_nodes_in_filter_radius"].GetInt();
    double nodal_value;

    // Erosion  / Opening
    std::map<int, double> temp_erosion_variable_data_open;
    for(auto& node_i : mrOriginModelPart.Nodes())
    {
        double temp_min_value = std::numeric_limits<double>::max();

        NodeVector neighbor_nodes( max_number_of_neighbors );

        unsigned int number_of_neighbors = mpSearchTree->SearchInRadius( node_i,
                                                                            mStructuringElementRadius,
                                                                            neighbor_nodes.begin(),
                                                                            max_number_of_neighbors );
        if(number_of_neighbors >= max_number_of_neighbors)
            KRATOS_WARNING("ShapeOpt::MorphologicalOpenClose") << "For node " << node_i.Id() << " and specified filter radius, maximum number of neighbor nodes (=" << max_number_of_neighbors << " nodes) reached!" << std::endl;
        
        for(unsigned int neighbor_itr = 0 ; neighbor_itr<number_of_neighbors ; neighbor_itr++)
        {
            ModelPart::NodeType& neighbor_node = *neighbor_nodes[neighbor_itr];
            nodal_value = neighbor_node.FastGetSolutionStepValue(rOriginVariable);
            temp_min_value = std::min(temp_min_value, nodal_value);
        }
        // save minimum value in neighbourhood of node_i
        temp_erosion_variable_data_open[node_i.GetId()] = temp_min_value;
        node_i.FastGetSolutionStepValue(OPEN_EROSION) = temp_min_value;
    }

    // Dilation / Opening
    std::map<int, double> temp_dilation_variable_data_open;
    for(auto& node_i : mrOriginModelPart.Nodes())
    {
        double temp_max_value = - std::numeric_limits<double>::max();
        
        NodeVector neighbor_nodes( max_number_of_neighbors );

        unsigned int number_of_neighbors = mpSearchTree->SearchInRadius( node_i,
                                                                            mStructuringElementRadius,
                                                                            neighbor_nodes.begin(),
                                                                            max_number_of_neighbors );

        for(unsigned int neighbor_itr = 0 ; neighbor_itr<number_of_neighbors ; neighbor_itr++)
        {
            ModelPart::NodeType& neighbor_node = *neighbor_nodes[neighbor_itr];
            nodal_value = temp_erosion_variable_data_open[neighbor_node.GetId()]; // get value of neighbor_node in temp_erosion_variable_data
            temp_max_value = std::max(temp_max_value, nodal_value);
        }
        // save minimum value in neighbourhood of node_i
        temp_dilation_variable_data_open[node_i.GetId()] = temp_max_value;
        node_i.FastGetSolutionStepValue(OPEN_DILATION) = temp_max_value;
    }

    // Dilation / Closing
    std::map<int, double> temp_dilation_variable_data_close;
    for(auto& node_i : mrOriginModelPart.Nodes())
    {
        double temp_max_value = - std::numeric_limits<double>::max();
        
        NodeVector neighbor_nodes( max_number_of_neighbors );

        unsigned int number_of_neighbors = mpSearchTree->SearchInRadius( node_i,
                                                                            mStructuringElementRadius,
                                                                            neighbor_nodes.begin(),
                                                                            max_number_of_neighbors );

        for(unsigned int neighbor_itr = 0 ; neighbor_itr<number_of_neighbors ; neighbor_itr++)
        {
            ModelPart::NodeType& neighbor_node = *neighbor_nodes[neighbor_itr];
            nodal_value = temp_dilation_variable_data_open[neighbor_node.GetId()]; // get value of neighb_node_i in temp_erosion_variable_data
            temp_max_value = std::max(temp_max_value, nodal_value);
        }
        // save minimum value in neighbourhood of node_i
        temp_dilation_variable_data_close[node_i.GetId()] = temp_max_value;
        node_i.FastGetSolutionStepValue(CLOSE_DILATION) = temp_max_value;
    }

    // Erosion  / Closing
    std::map<int, double> temp_erosion_variable_data_close;
    for(auto& node_i : mrOriginModelPart.Nodes())
    {
        double temp_min_value = std::numeric_limits<double>::max();
        
        NodeVector neighbor_nodes( max_number_of_neighbors );

        unsigned int number_of_neighbors = mpSearchTree->SearchInRadius( node_i,
                                                                            mStructuringElementRadius,
                                                                            neighbor_nodes.begin(),
                                                                            max_number_of_neighbors );
        if(number_of_neighbors >= max_number_of_neighbors)
            KRATOS_WARNING("ShapeOpt::MorphologicalOpenClose") << "For node " << node_i.Id() << " and specified filter radius, maximum number of neighbor nodes (=" << max_number_of_neighbors << " nodes) reached!" << std::endl;
        
        for(unsigned int neighbor_itr = 0 ; neighbor_itr<number_of_neighbors ; neighbor_itr++)
        {
            ModelPart::NodeType& neighbor_node = *neighbor_nodes[neighbor_itr];
            nodal_value = temp_dilation_variable_data_close[neighbor_node.GetId()];
            temp_min_value = std::min(temp_min_value, nodal_value);
        }
        // save minimum value in neighbourhood of node_i
        temp_erosion_variable_data_close[node_i.GetId()] = temp_min_value;
        node_i.FastGetSolutionStepValue(CLOSE_EROSION) = temp_min_value;

        // node_i.FastGetSolutionStepValue(rOriginVariable) = temp_min_value;
        node_i.FastGetSolutionStepValue(rDestinationVariable) = temp_min_value;

    }

    // Assign results to nodal variable
    for(auto& node_i : mrDestinationModelPart.Nodes())
    {
        node_i.FastGetSolutionStepValue(rDestinationVariable) = temp_erosion_variable_data_close[node_i.GetId()];
    }

    KRATOS_INFO("ShapeOpt") << "Finished mapping in " << timer.ElapsedSeconds() << " s." << std::endl;
}

void MorphologicalOpenClose::InverseMap( const Variable<double> &rDestinationVariable, const Variable<double> &rOriginVariable )
{
    if (mIsMappingInitialized == false)
        Initialize();

    // Compute morphological gradient g = Dilation - Erosion
    // MOC - Morphological open close

    BuiltinTimer timer;
    KRATOS_INFO("") << std::endl;
    KRATOS_INFO("ShapeOpt") << "MOC :: Starting inverse mapping of " << rDestinationVariable.Name() << "..." << std::endl;

    CreateSearchTreeWithAllNodesInOriginModelPart();

    double epsilon = 1e-8;
    unsigned int max_number_of_neighbors = mMapperSettings["max_nodes_in_filter_radius"].GetInt();
    double nodal_value;

    // parallelizable
// #pragma omp parallel for
    for(auto& node_i : mrOriginModelPart.Nodes())
    {
        double temp_min_value = std::numeric_limits<double>::max();
        double temp_max_value = - std::numeric_limits<double>::max();

        NodeVector neighbor_nodes( max_number_of_neighbors );

        unsigned int number_of_neighbors = mpSearchTree->SearchInRadius( node_i,
                                                                            mStructuringElementRadius,
                                                                            neighbor_nodes.begin(),
                                                                            max_number_of_neighbors );
        // KRATOS_INFO("ShapeOpt") << "SearchInRadius finished with number_of_neighbors " << number_of_neighbors << std::endl;
        // KRATOS_INFO("ShapeOpt") << "neighbor_nodes.size" << neighbor_nodes.size() << std::endl;

        if(number_of_neighbors >= max_number_of_neighbors)
            KRATOS_WARNING("ShapeOpt::MorphologicalOpenClose") << "For node " << node_i.Id() << " and specified filter radius, maximum number of neighbor nodes (=" << max_number_of_neighbors << " nodes) reached!" << std::endl;
        
        for(unsigned int neighbor_itr = 0 ; neighbor_itr<number_of_neighbors ; neighbor_itr++)
        {
            ModelPart::NodeType& neighbor_node = *neighbor_nodes[neighbor_itr];
            // KRATOS_INFO("ShapeOpt") << "inner loop call rOriginVariable for neighbor_node.Id()" << neighbor_node.Id() << std::endl;
            nodal_value = neighbor_node.FastGetSolutionStepValue(rDestinationVariable);
            // Dilation
            temp_max_value = std::max(temp_max_value, nodal_value);
            // Erosion
            temp_min_value = std::min(temp_min_value, nodal_value);

            // KRATOS_INFO("ShapeOpt") << "temp_max_value " << temp_max_value << std::endl;
            // KRATOS_INFO("ShapeOpt") << "temp_min_value " << temp_min_value << std::endl;
        }
        // KRATOS_INFO("ShapeOpt") << "outer loop call rOriginVariable for node_i.Id()" << node_i.Id() << std::endl;
        node_i.FastGetSolutionStepValue(rOriginVariable) = temp_max_value - temp_min_value + epsilon;
    }

    KRATOS_INFO("ShapeOpt") << "Finished mapping in " << timer.ElapsedSeconds() << " s." << std::endl;
}

void MorphologicalOpenClose::AggregateField(const Variable<double> &rOriginVariable, const Variable<double> &rDestinationVariable)
{
    BuiltinTimer timer;
    KRATOS_INFO("") << std::endl;
    KRATOS_INFO("ShapeOpt") << "Starting aggregation of " << rOriginVariable.Name() << "..." << std::endl;

    CreateSearchTreeWithAllNodesInOriginModelPart();

    unsigned int max_number_of_neighbors = mMapperSettings["max_nodes_in_filter_radius"].GetInt();

    for(auto& node_i : mrOriginModelPart.Nodes())
    {
        NodeVector neighbor_nodes( max_number_of_neighbors );
        double average_nodal_value = 0.0;

        unsigned int number_of_neighbors = mpSearchTree->SearchInRadius( node_i,
                                                                            mStructuringElementRadius,
                                                                            neighbor_nodes.begin(),
                                                                            max_number_of_neighbors );

        if(number_of_neighbors >= max_number_of_neighbors)
            KRATOS_WARNING("ShapeOpt::MorphologicalOpenClose") << "For node " << node_i.Id() << " and specified filter radius, maximum number of neighbor nodes (=" << max_number_of_neighbors << " nodes) reached!" << std::endl;
        
        for(unsigned int neighbor_itr = 0 ; neighbor_itr<number_of_neighbors ; neighbor_itr++)
        {
            ModelPart::NodeType& neighbor_node = *neighbor_nodes[neighbor_itr];
            average_nodal_value += neighbor_node.FastGetSolutionStepValue(rOriginVariable);
        }
        // KRATOS_INFO("ShapeOpt") << "outer loop call rOriginVariable for node_i.Id()" << node_i.Id() << std::endl;
        node_i.FastGetSolutionStepValue(rDestinationVariable) = average_nodal_value / number_of_neighbors;
    
    }
        
    KRATOS_INFO("ShapeOpt") << "Finished aggregating in " << timer.ElapsedSeconds() << " s." << std::endl;
}

void MorphologicalOpenClose::CreateListOfNodesInOriginModelPart()
{
    mListOfNodesInOriginModelPart.resize(mrOriginModelPart.Nodes().size());
    int counter = 0;
    for (ModelPart::NodesContainerType::iterator node_it = mrOriginModelPart.NodesBegin(); node_it != mrOriginModelPart.NodesEnd(); ++node_it)
    {
        NodeTypePointer pnode = *(node_it.base());
        mListOfNodesInOriginModelPart[counter++] = pnode;
    }
}

void MorphologicalOpenClose::CreateSearchTreeWithAllNodesInOriginModelPart()
{
    mpSearchTree.reset();
    mpSearchTree = Kratos::shared_ptr<KDTree>(new KDTree(mListOfNodesInOriginModelPart.begin(), mListOfNodesInOriginModelPart.end(), mBucketSize));
}

}   // end namespace Kratos
