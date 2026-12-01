#include "simGrowth.h"

void Tissue::initializeGeometry()
{
    p.initialize(constant_PARAMETERS_File, outputDir);
    // vertices
    Vertices.clear();
    vector<vector<double>> vertexData = {{0.0,0.0},{0.707,0.0},{0.0,0.707},{0.707,0.707}};
    for(const auto& v : vertexData)
    Vertices.push_back(tissueNodes(v[0],v[1]));
    // center-of-reference-frame
    double x_center = 0.0;
    double y_center = 0.0;
    for(const auto& node : Vertices)
    {
        x_center += node.C_x;
        y_center += node.C_y;
    }
    x_center /= Vertices.size();
    y_center /= Vertices.size();
    for(auto& node : Vertices)
    {
        node.C_x -= x_center;
        node.C_y -= y_center;
    }
    // default-bounding-box
    double x_min = numeric_limits<double>::max();
    double x_max = numeric_limits<double>::lowest();
    double y_min = numeric_limits<double>::max();
    double y_max = numeric_limits<double>::lowest();
    for(const auto& node : Vertices)
    {
        if (node.C_x < x_min) x_min = node.C_x;
        if (node.C_x > x_max) x_max = node.C_x;
        if (node.C_y < y_min) y_min = node.C_y;
        if (node.C_y > y_max) y_max = node.C_y;
    }
    boundingBox.push_back(x_min);
    boundingBox.push_back(x_max);
    boundingBox.push_back(y_min);
    boundingBox.push_back(y_max);
    // extend-bounding-box
    if(p.boundaryDistance >= 0.0)
    {
        double x_range = x_max - x_min;
        double y_range = y_max - y_min;
        double margin_x = p.boundaryDistance * x_range;
        double margin_y = p.boundaryDistance * y_range;
        boundingBox[0] -= margin_x;
        boundingBox[1] += margin_x;
        boundingBox[2] -= margin_y;
        boundingBox[3] += margin_y;
    }
    // edges
    geometry->edges.clear();
    vector<vector<int>> nodeAdjacencyEdges = {{0,1},{1,3},{3,2},{2,0}};
    vector<vector<int>> faceAdjacencyEdges = {{0,-1},{0,-1},{0,-1},{0,-1}};
    for(size_t i = 0; i < nodeAdjacencyEdges.size(); ++i)
    {
        vector<int> tmpStore1 = nodeAdjacencyEdges[i];
        vector<int> tmpStore2 = faceAdjacencyEdges[i];
        sort(tmpStore2.begin(), tmpStore2.end());
        if(!tmpStore1.empty() && !tmpStore2.empty())
        geometry->edges.push_back(Edge(geometry,tmpStore1,tmpStore2,p.epsilonRef,sqrt(0.5 * p.cellRefArea)));
    }
    // cells
    geometry->cells.clear();
    vector<vector<int>> faceData = {{0,1,3,2}};
    for(const auto& face : faceData)
    geometry->cells.push_back(tissueCell(geometry,face,0,Vertices,p.epsilonRef,p.cellRefArea));
    // connected-edge-ids
    vector<vector<int>> edgeAdjacencyVertices = {{0,3},{0,1},{2,3},{1,2}};
    for(size_t i = 0; i < edgeAdjacencyVertices.size(); ++i)
    {
        if(i< Vertices.size())
        Vertices[i].eIDs = edgeAdjacencyVertices[i];
    }
    // connected-cell-ids
    vector<vector<int>> faceAdjacencyVertices ={{0},{0},{0},{0}};
    for(size_t i = 0; i < faceAdjacencyVertices.size(); ++i)
    {
        if(i < Vertices.size())
        Vertices[i].cIDs = faceAdjacencyVertices[i];
    }
    buildCellEdgeConnectivity();

    return;
}
