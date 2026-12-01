/**
 * Use fast and memory-efficient C++ implementations for subgraph isomorphism checking instead of glasgow with lots of overhead.
 */

#ifndef SUBGRAPH_ISOMORPHISM_CPP_SUBGRAPH_ISO_CPP_HPP
#define SUBGRAPH_ISOMORPHISM_CPP_SUBGRAPH_ISO_CPP_HPP

#include "../graphChecker.hpp"
#include "preprocess.hh"
#include "solver.hh"
#include "input.hh"

using namespace std;

class SubgraphIsomorphismChecker : public PartiallyDefinedGraphChecker
{
    vector<vector<vector<bool>>> pattern_list; // list of adjacency matrices of forbidden patterns
    vector<vector<int>> pattern_degrees;       // list of degree sequences of forbidden patterns
    vector<vector<vector<int>>> pattern_nds;

    bool induced = false; // TODO

public:
    SubgraphIsomorphismChecker(int frequency, string patternFile, bool induced = false)
        : PartiallyDefinedGraphChecker(frequency), induced(induced)
    {
        name = "Subgraph Isomorphism Checker CPP version";
        checkFinal = false; // might be better to avoid checking final graphs for KS TODO maybe priority list to first check coloring an then this.

        pattern_list = read_all_patterns(patternFile);

        for (int i = 0; i < (int) pattern_list.size(); i++)
            pattern_degrees.push_back(degree_sequence(pattern_list[i]));
        for (int i = 0; i < (int) pattern_list.size(); i++)
            pattern_nds.push_back(neighbourhood_degree_sequence(pattern_list[i], pattern_degrees[i]));
        initialise(pattern_degrees);

        if (induced)
        {
            EXIT_UNWANTED_STATE  // not supported yet
        }
    }

    void checkProperty(const adjacency_matrix_t &matrix) override
    {
        // convert to boolean adjacency matrix
        size_t n = matrix.size();
        vector<vector<bool>> target(n, vector<bool>(n, false));
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                if (matrix[i][j] == truth_value_true)
                    target[i][j] = true;

        vector<int> target_degree = degree_sequence(target);
        // vector<vector<int>> target_nds = neighbourhood_degree_sequence(target, target_degree);

        initialise_target_degrees(target_degree);
        for (int p = 0; p < (int) pattern_list.size(); p++)
        {

            clock_t start = clock();

            // cout << "Checking pattern " << p + 1 << " / " << pattern_list.size() << "\n";
            // cout << "Number of calls so far: " << calls << "\n";

            // shallow copy target
            vector<vector<bool>> t_copy(target.size());
            for (int i = 0; i < (int)t_copy.size(); i++)
            {
                t_copy[i].resize(target[i].size());
                for (int j = 0; j < (int) t_copy[i].size(); j++)
                {
                    t_copy[i][j] = target[i][j];
                }
            }
            // filter
            if (!compare_degree_sequences(pattern_degrees[p], target_degree, t_copy))
                continue;
            // if (!compare_nds(pattern_nds[p], target_nds, t_copy)) continue;
            // solve with backtrack
            try
            {
                backtrack_search(pattern_list[p], p, t_copy);

                // clock_t end = clock();
                // cout << "\tPattern " << p + 1 << " / " << pattern_list.size() << " not found in " << ((double)(end - start)) / CLOCKS_PER_SEC << " seconds.\n";
            }
            catch(const vector<int> assignment)
            {
                clock_t end = clock();
                cout << "\tFound forbidden pattern " << p + 1 << " / " << pattern_list.size() << " in " << ((double)(end - start)) / CLOCKS_PER_SEC << " seconds.\n";
                forbidden_graph_t forbiddenGraph;
                for (int i = 0; i < (int) pattern_list[p].size(); i++)
                {
                    for (int j = i + 1; j < (int) pattern_list[p].size(); j++)
                    {
                        if (pattern_list[p][i][j])
                        {
                            forbiddenGraph.push_back(make_pair(truth_value_true, make_pair(assignment[i], assignment[j])));
                        }
                        else if (induced)
                        {
                            forbiddenGraph.push_back(make_pair(truth_value_false, make_pair(assignment[i], assignment[j])));
                        }
                    }
                }
                throw forbiddenGraph;
            }

        }
    }
};

#endif // SUBGRAPH_ISOMORPHISM_CPP_SUBGRAPH_ISO_CPP_HPP