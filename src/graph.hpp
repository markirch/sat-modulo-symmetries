/**
 * Contains the information how the graph is represented and how to convert between the graph and the SAT problem.
 */

#ifndef GRAPH_HPP
#define GRAPH_HPP

#include "useful.h"

typedef std::vector<std::vector<truth_value_t>> adjacency_matrix_t;

// Print the adjacency matrix of a graph. If printFullMatrix is true, print the full matrix, otherwise only the edges as a python list.
void printAdjacencyMatrix(const adjacency_matrix_t &matrix, const bool directed, const bool printFullMatrix);
std::string to_graph6(const std::vector<std::vector<truth_value_t>> &adj);

typedef enum
{
    PYTHON_EDGE_LIST = 0,
    FULL_MATRIX = 1,
    GRAPH6_FORMAT = 2
} graph_format_t;

// TODO maybe find better name
class GraphHandler
{
private:
    int vertices;
    int numVariables; // the number of variables to encode the combinatorial object (assuming that the first variables are used for encoding)
    bool directed;
    int overlayingGraphs = 1; // number of overlaying graphs
    graph_format_t graphFormat = PYTHON_EDGE_LIST;

    vector<vector<lit_t>> vertexPair2Lit; // for each edge (i,j) the corresponding variable

public:
    GraphHandler(int vertices, bool directed, graph_format_t graphFormat = PYTHON_EDGE_LIST);

    vector<lit_t> graph2assignment(const adjacency_matrix_t &matrix);             // Given a (partially defined) graph, return the corresponding literals of the defined edges
    adjacency_matrix_t assignment2graph(const vector<truth_value_t> &assignment); // Given an assignment, return the corresponding partially defined graph
    clause_t theClauseThatBlocks(const forbidden_graph_t &fg);                    // Given a forbidden graph, return the clause that blocks it
    clause_t solutionBlockingClause(const vector<truth_value_t> &assignment);     // Given an assignment, return the clause that blocks the corresponding (partially defined) graph

    void print(const adjacency_matrix_t &matrix)
    {
        switch (graphFormat)
        {
        case PYTHON_EDGE_LIST:
            printAdjacencyMatrix(matrix, directed, false);
            break;
        case FULL_MATRIX:
            printAdjacencyMatrix(matrix, directed, true);
            break;
        case GRAPH6_FORMAT:
            printf("%s\n", to_graph6(matrix).c_str());
            break;
        default:
            EXIT_UNWANTED_STATE
        }
    }

    int getNumVariables() { return numVariables; }
    vector<vector<lit_t>> getEdgeVariables() { return vertexPair2Lit; }
    int numAssigned(const vector<truth_value_t> &assignment); // number of assigned edge variables
    void printCube(const vector<truth_value_t> &assignment);
};

#endif