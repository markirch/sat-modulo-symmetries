#include "preprocess.hh"

#include <vector>
#include <numeric>
#include <algorithm>
#include <stdio.h>
#include <iostream>

using namespace std;

/**
 * @returns an unsorted list of degrees where deg(v) = list[v]
 */
auto degree_sequence(const vector<vector<bool>> &graph) -> vector<int> {
    vector<int> seq;

    for (const vector<bool> &row: graph) {
        seq.push_back(accumulate(row.begin(), row.end(), 0));
    }

    return seq;
}

auto compare_degree_sequences(vector<int> pattern, vector<int> target, vector<vector<bool>> &target_graph) -> bool {
    // remove any target vertex with deg(t) < min(deg(p))
    vector<int>::iterator min_p = min_element(pattern.begin(), pattern.end());

    for (int i = target_graph.size() - 1; i >= 0; i--) {
        if (target[i] < *min_p) {
            remove_vertex(target_graph, i);
            target.erase(target.begin() + i);
        }
    }

    sort(pattern.begin(), pattern.end());
    sort(target.begin(), target.end());

    if (target.size() < pattern.size()) return false;

    // check a mapping exists
    for (int i = 0; i < pattern.size(); i++) {
        if (pattern[pattern.size() - 1 - i] > target[target.size() - 1 - i]) return false;
    }
    return true;
}

auto remove_vertex(vector<vector<bool>> &target, int vertex) -> void {
    target.erase(target.begin() + vertex);
    for (int i = 0; i < target.size(); i++) {
        target[i].erase(target[i].begin() + vertex);
    }
}

auto neighbourhood_degree_sequence(vector<vector<bool>> &graph, vector<int> &degrees) -> vector<vector<int>> {
    vector<vector<int>> nds;
    for (int i = 0; i < graph.size(); i++) {
        vector<int> seq;
        for (int j = 0; j < graph[i].size(); j++) {
            if (graph[i][j]) {
                seq.push_back(degrees[j]);
            }
        }
        sort(seq.begin(), seq.end());
        nds.push_back(seq);
    }
    return nds;
}

auto compare_nds(vector<vector<int>> &pattern, vector<vector<int>> &target, std::vector<std::vector<bool>> &target_graph) -> bool {
    // check there exists at least one per pattern vertex
    for (vector<int> degs : pattern) {
        bool found = false;
        for (vector<int> t_degs : target) {
            if (degs.size() > t_degs.size()) continue;
            bool happy = true;
            for (int i = 0; i < degs.size(); i++) {
                if (degs[degs.size() - 1 - i] > t_degs[t_degs.size() - 1 - i]) {
                    happy = false;
                    break;
                }
            }
            if (happy) {
                found = true;
                break;
            }
        }
        if (!found) return false;
    }
    // remove any target vertices with no possible assignments
    for (int t = 0; t < target.size(); t++) {
        cout << t << "\n";
        bool found = false;
        for (auto p_deg : pattern) {
            if (p_deg.size() > target[t].size()) continue;
            bool happy = true;
            for (int i = 0; i < p_deg.size(); i++) {
                if (p_deg[p_deg.size() - 1- i] > target[t][target[t].size() - 1 - i]) {
                    happy = false;
                    break;
                }
            }
            if (happy) {
                found = true;
                break;
            }
        }
        if (!found) {
            remove_vertex(target_graph,t);
            target.erase(target.begin() + t);
            t--;
            cout << target.size() << "\n";
        }
    }

    if (pattern.size() < target.size()) return false;

    return true;
}

auto count_triangles(vector<vector<bool>> &graph) -> vector<int> {
    vector<int> tris;

    return tris;
}

auto compare_triangles(vector<int> &pattern, vector<int> &target, vector<vector<bool>> &target_graph) -> bool {
    return true;
}