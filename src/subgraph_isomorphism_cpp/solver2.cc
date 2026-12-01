#include "solver.hh"
#include "preprocess.hh"

#include <vector>
#include <numeric>
#include <algorithm>
#include <iterator>
#include <iostream>
#include <stdio.h>

using namespace std;

typedef struct {
    vector<vector<bool>> graph;
    vector<int> degree;
    // maybe triangle counts etc
} invariants;

class SubgraphIsomorphismSolver {

private:
    vector<vector<bool>> pattern;
    vector<int> pattern_degrees;

    vector<int> target_degrees;

public:
    SubgraphIsomorphismSolver(const vector<vector<bool>> &pattern_input, const vector<int> &pattern_degrees_input)
        : pattern(pattern_input), pattern_degrees(pattern_degrees_input) {
        // Constructor implementation (if needed)
    }

    bool is_subgraph(const vector<vector<bool>> &target) {
        // TODO

        return false;
    }


};

vector<vector<int>> PATTERN_GRAPH_DEGREES;

int rec_calls = 0;

auto initialise(vector<vector<int>> &pattern_degrees) -> void
{
    PATTERN_GRAPH_DEGREES = pattern_degrees;
}

auto backtrack_search(vector<vector<bool>> pattern, int p_num, vector<vector<bool>> target) -> bool
{
    rec_calls = 0;
    vector<int> assignment(pattern.size(), -1);
    vector<vector<bool>> domains(pattern.size());
    for (auto &row : domains)
    {
        row.resize(target.size(), 1);
    }

    vector<int> target_degree = degree_sequence(target);
    for (int i = 0; i < domains.size(); i++)
    {
        for (int j = 0; j < domains[i].size(); j++)
        {
            if (PATTERN_GRAPH_DEGREES[p_num][i] > target_degree[j])
            {
                domains[i][j] = 0;
            }
        }
    }

    clock_t start = clock();

    auto result = recursive_search(pattern, target, domains, assignment);
    if (rec_calls > 300)
    {
        cout << "\tNumber of recursive calls: " << rec_calls << "\n";
        clock_t end = clock();
        cout << "\tTime " << ((double)(end - start)) / CLOCKS_PER_SEC << " seconds.\n";
    }
    return result;
}

auto recursive_search(vector<vector<bool>> &pattern, vector<vector<bool>> &target,
                      vector<vector<bool>> &domains, vector<int> assignment) -> bool
{

    rec_calls++;

    // select a variable
    int p = find_unit_domain(domains, assignment);
    if (p == -2)
        return false;
    if (p == -1)
    {
        for (int i = 0; i < assignment.size(); i++)
        {
            if (assignment[i] == -1)
            {
                p = i;
                break;
            }
        }
    }

    for (int t = 0; t < domains[p].size(); t++)
    {
        // check t is in the domain
        if (!domains[p][t])
            continue;
        // assign p -> t
        assignment[p] = t;
        vector<vector<bool>> new_domains(domains.size());
        for (int row = 0; row < domains.size(); row++)
        {
            new_domains[row].resize(domains[row].size(), 0);
            if (row == p)
            {
                new_domains[row][t] = 1;
            }
            else
            {
                for (int col = 0; col < domains[row].size(); col++)
                {
                    if (col == t)
                    {
                        new_domains[row][col] = 0; // injectivity
                    }
                    else
                    {
                        new_domains[row][col] = domains[row][col];
                    }
                }
            }
        }
        // propagate adjacency
        if (!propagate_adjacency(pattern, target, new_domains, assignment))
            continue;
        // if (!fix_unit_domains(new_domains, assignment)) continue; // there was a domain wipeout
        // if complete assignment, return if correct, else increase depth
        if (find(assignment.begin(), assignment.end(), -1) == assignment.end())
        {
            if (verify_solution(pattern, target, assignment))
            {

                cout << "\tNumber of recursive calls: " << rec_calls << "\n";
                throw assignment;
                // return true;
            }
            else
            {
                continue;
            }
        }
        else
        {
            if (recursive_search(pattern, target, new_domains, assignment))
            {
                return true;
            }
            else
            {
                continue;
            }
        }
    }

    return false;
}

// return false
auto fix_unit_domains(vector<vector<bool>> &domains, vector<int> &assignment) -> bool
{
    for (int p = 0; p < assignment.size(); p++)
    {
        if (assignment[p] != -1)
            continue;
        bool found_one = false;
        for (int first_t = 0; first_t < domains[p].size(); first_t++)
        {
            if (domains[p][first_t])
            {
                bool found_another = false;
                for (int second_t = first_t + 1; second_t < domains[p].size(); second_t++)
                {
                    if (domains[p][second_t])
                    {
                        found_another = true;
                        break;
                    }
                }
                if (!found_another)
                {
                    assignment[p] = first_t;
                    for (int row = 0; row < domains.size(); row++)
                    {
                        if (row != p)
                        {
                            domains[row][first_t] = 0;
                        }
                    }
                }
                found_one = true;
                break;
            }
        }
        if (!found_one)
            return false; // domain wipeout
    }
    return true;
}

auto find_unit_domain(vector<vector<bool>> &domains, vector<int> &assignment) -> int
{
    for (int p = 0; p < assignment.size(); p++)
    {
        if (assignment[p] != -1)
            continue;
        bool found_one = false;
        for (int first_t = 0; first_t < domains[p].size(); first_t++)
        {
            if (domains[p][first_t])
            {
                bool found_another = false;
                for (int second_t = first_t + 1; second_t < domains[p].size(); second_t++)
                {
                    if (domains[p][second_t])
                    {
                        found_another = true;
                        break;
                    }
                }
                if (!found_another)
                {
                    return p;
                }
                found_one = true;
                break;
            }
        }
        if (!found_one)
            return -2; // domain wipeout
    }

    return -1;
}

auto propagate_adjacency(vector<vector<bool>> &pattern, vector<vector<bool>> &target,
                         vector<vector<bool>> &new_domains, vector<int> &assignment) -> bool
{
    for (int p = 0; p < (int)assignment.size(); p++)
    {
        int t = assignment[p];
        if (t == -1)
            continue;

        for (int p2 = 0; p2 < pattern.size(); p2++)
        {
            if (!pattern[p][p2])
            { // TODO induced
                continue;
            }
            // sanity check
            if (assignment[p2] != -1 && !target[assignment[p]][assignment[p2]])
            {
                return false;
            }
            // domain filtering
            if (assignment[p2] == -1)
            {
                bool found_valid_value = false;
                for (int t2 = 0; t2 < target.size(); t2++)
                {
                    if (new_domains[p2][t2])
                    {
                        if (!target[t][t2])
                        {
                            new_domains[p2][t2] = 0;
                        }
                        else
                        {
                            found_valid_value = true;
                        }
                    }
                }
                if (!found_valid_value)
                    return false;
            }
        }
    }

    return true;
}

auto verify_solution(vector<vector<bool>> &pattern, vector<vector<bool>> &target, vector<int> &assignment) -> bool
{
    /** if PRINT_ALL_SOLUTIONS */
    // for (int i = 0; i < assignment.size(); i++) {
    //     cout << i << "->" << assignment[i] << " ";
    // }
    // std::cout << "\n";
    // return false;
    /** */
    for (int p = 0; p < (int)assignment.size(); p++)
    {
        for (int p2 = 0; p2 < (int)pattern.size(); p2++)
        {
            if (!pattern[p][p2])
            { // TODO induced
                continue;
            }
            // sanity check
            if (assignment[p2] != -1 && !target[assignment[p]][assignment[p2]])
            {
                return false;
            }
        }
    }
    return true;
}