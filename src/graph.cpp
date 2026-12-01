#include "graph.hpp"

std::string to_graph6(const std::vector<std::vector<bool>> &adj)
{
    size_t n = adj.size();

    // Validate matrix is square
    for (const auto &row : adj)
        if (row.size() != n)
            throw std::invalid_argument("Adjacency matrix must be square.");

    // Start with the header for n vertices
    std::string g6;
    if (n <= 62)
    {
        g6 += static_cast<char>(n + 63);
    }
    else
    {
        throw std::invalid_argument("Graphs with more than 62 vertices not supported in this simple version.");
    }

    // Build bitstream from upper triangle of adjacency matrix in the correct order
    std::vector<bool> bits;
    for (size_t j = 1; j < n; ++j)
    {
        for (size_t i = 0; i < j; ++i)
        {
            bits.push_back(adj[i][j]);
        }
    }

    // Pack bits into 6-bit chunks and convert to ASCII (add 63)
    for (size_t i = 0; i < bits.size(); i += 6)
    {
        unsigned char val = 0;
        for (size_t j = 0; j < 6 && i + j < bits.size(); ++j)
        {
            if (bits[i + j])
            {
                val |= (1 << (5 - j));
            }
        }
        g6 += static_cast<char>(val + 63);
    }

    return g6;
}

std::string to_graph6(const std::vector<std::vector<truth_value_t>> &adj)
{
    vector<std::vector<bool>> bool_adj(adj.size(), std::vector<bool>(adj.size()));
    for (size_t i = 0; i < adj.size(); ++i)
        for (size_t j = 0; j < adj.size(); ++j)
            bool_adj[i][j] = (adj[i][j] == truth_value_true);

    return to_graph6(bool_adj);
}

void printAdjacencyMatrix(const adjacency_matrix_t &matrix, const bool directed, const bool printFullMatrix)
{
    if (printFullMatrix)
    {
        for (auto row : matrix)
        {
            for (auto value : row)
                printf("%d ", value);
            printf("\n");
        }
    }
    else
    {
        printf("[");
        bool first = true;

        for (int i = 0; i < (int)matrix.size(); i++)
        {
            for (int j = directed ? 0 : i + 1; j < (int)matrix.size(); j++)
            {
                if (directed && i == j)
                    continue;
                if (matrix[i][j] == truth_value_true)
                {
                    if (!first)
                        printf(",");
                    printf("(%d,%d)", i, j);
                    first = false;
                }
            }
        }
        printf("]\n");
    }
}

GraphHandler::GraphHandler(int vertices, bool directed, graph_format_t graphFormat) : vertices(vertices), directed(directed), graphFormat(graphFormat)
{
    if (directed && graphFormat == GRAPH6_FORMAT)
    {
        throw std::invalid_argument("Graph6 format for directed graphs is not supported yet here.");
    }

    if (directed)
        numVariables = vertices * vertices - vertices;
    else
        numVariables = vertices * (vertices - 1) / 2;

    if (overlayingGraphs > 1)
    {
        numVariables *= overlayingGraphs;
        EXIT_UNWANTED_STATE // not supported yet
    }

    vertexPair2Lit = vector<vector<lit_t>>(vertices, vector<lit_t>(vertices, 0));
    int counter = 1;
    for (int i = 0; i < vertices; i++)
    {
        for (int j = directed ? 0 : i + 1; j < vertices; j++)
        {
            if (directed && i == j)
                continue;
            vertexPair2Lit[i][j] = counter++;

            if (!directed)
                vertexPair2Lit[j][i] = vertexPair2Lit[i][j];
        }
    }
}

vector<lit_t> GraphHandler::graph2assignment(const adjacency_matrix_t &matrix)
{
    vector<lit_t> assignment;
    for (int i = 0; i < vertices; i++)
    {
        for (int j = directed ? 0 : i + 1; j < vertices; j++)
        {
            if (matrix[i][j] == truth_value_true)
                assignment.push_back(vertexPair2Lit[i][j]);
            else if (matrix[i][j] == truth_value_false)
                assignment.push_back(-vertexPair2Lit[i][j]);
        }
    }
    return assignment;
}

adjacency_matrix_t GraphHandler::assignment2graph(const vector<truth_value_t> &assignment)
{
    adjacency_matrix_t matrix(vertices, vector<truth_value_t>(vertices, truth_value_unknown));
    for (int i = 0; i < vertices; i++)
    {
        for (int j = directed ? 0 : i + 1; j < vertices; j++)
        {
            if (assignment[vertexPair2Lit[i][j]] == truth_value_true)
                matrix[i][j] = truth_value_true;
            else if (assignment[vertexPair2Lit[i][j]] == truth_value_false)
                matrix[i][j] = truth_value_false;

            if (!directed)
            {
                // make symmetric
                matrix[j][i] = matrix[i][j];
            }
        }
    }
    return matrix;
}

clause_t GraphHandler::theClauseThatBlocks(const forbidden_graph_t &fg)
{
    clause_t clause;
    for (auto signedEdge : fg)
    {
        auto edge = signedEdge.second;
        if (signedEdge.first == truth_value_true)
            clause.push_back(-vertexPair2Lit[edge.first][edge.second]);
        else // assum that not truth_value_unknown
            clause.push_back(vertexPair2Lit[edge.first][edge.second]);
    }
    return clause;
}

clause_t GraphHandler::solutionBlockingClause(const vector<truth_value_t> &assignment)
{
    clause_t clause;
    for (int i = 1; i <= numVariables; i++)
    {
        if (assignment[i] == truth_value_true)
            clause.push_back(-i);
        else if (assignment[i] == truth_value_false)
            clause.push_back(i);
    }

    return clause;
}

int GraphHandler::numAssigned(const vector<truth_value_t> &assignment)
{
    int num = 0;
    for (int i = 1; i <= numVariables; i++)
    {
        if (assignment[i] != truth_value_unknown)
            num++;
    }
    return num;
}

void GraphHandler::printCube(const vector<truth_value_t> &assignment)
{
    printf("a");
    for (int i = 1; i <= numVariables; i++)
    {
        if (assignment[i] == truth_value_true)
            printf(" %d", i);
        else if (assignment[i] == truth_value_false)
            printf(" %d", -i);
    }
    printf(" 0\n");
}