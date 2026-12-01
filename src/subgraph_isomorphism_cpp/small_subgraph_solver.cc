#include "preprocess.hh"
#include "solver.hh"
#include "input.hh"

#include <stdio.h>
#include <iostream>
#include <vector>
#include <string>
#include <chrono>

using namespace std;

int main(int argc, char* argv[]) {
    //Read patterns
    vector<vector<vector<bool>>> patterns = read_all_patterns(argv[1]);
    vector<string> pattern_codes = graph_encodings(argv[1]);

    //Read target
    vector<vector<vector<bool>>> targets = read_all_patterns(argv[2]);
    vector<string> target_codes = graph_encodings(argv[2]);

    vector<vector<int>> pattern_degrees;
    for (int i = 0; i < patterns.size(); i++) {
        pattern_degrees.push_back(degree_sequence(patterns[i]));
    }
    vector<vector<vector<int>>> pattern_nds;
    for (int i = 0; i < patterns.size(); i++) {
        pattern_nds.push_back(neighbourhood_degree_sequence(patterns[i], pattern_degrees[i]));
    }
    initialise(pattern_degrees);

    for (int t = 0; t < targets.size(); t++) {
        std::cout << "Searching " << target_codes[t] << "\n";
        bool found = false;
        auto start = chrono::steady_clock::now();
        vector<int> target_degree = degree_sequence(targets[t]);
        vector<vector<int>> target_nds = neighbourhood_degree_sequence(targets[t], target_degree);
        for (int p = 0; p < patterns.size(); p++) {
            // shallow copy target
            vector<vector<bool>> t_copy(targets[t].size());
            for (int i = 0; i < t_copy.size(); i++) {
                t_copy[i].resize(targets[t][i].size());
                for (int j = 0; j < t_copy[i].size(); j++) {
                    t_copy[i][j] = targets[t][i][j];
                }
            }
            // filter
            if (!compare_degree_sequences(pattern_degrees[p], target_degree, t_copy)) continue;
            // if (!compare_nds(pattern_nds[p], target_nds, t_copy)) continue;
            // solve with backtrack
            if (backtrack_search(patterns[p], p, t_copy)) {
                std::cout << "found pattern " << pattern_codes[p] << " in " << (chrono::duration_cast<chrono::milliseconds>(chrono::steady_clock::now() - start)).count() << "ms\n";
                found = true;
                break;
            }
        }
        if (!found) {
            std::cout << "did not find any pattern in " << (chrono::duration_cast<chrono::milliseconds>(chrono::steady_clock::now() - start)).count() << "ms\n";
        }
        std::cout << "\n";
    }
}
