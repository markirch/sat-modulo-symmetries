#include "input.hh"

#include <stdio.h>
#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <bitset>

/**
 * Assuming small (n<63) undirected graph6 format
 */

 /**
  * Returns a list of adjacency matrices for pattern graphs
  * @param filename The g6 file containing all pattern graphs
  * @returns the list of adjacency matrices
  */
auto read_all_patterns(std::string filename) -> std::vector<std::vector<std::vector<bool>>> {
    std::vector<std::vector<std::vector<bool>>> matrices;

    std::ifstream file(filename);
    std::string line;

    while (std::getline(file, line)) {
        matrices.push_back(read_graph(line));
    }

    return matrices;
}

auto graph_encodings(std::string filename) -> std::vector<std::string> {
    std::vector<std::string> codes;

    std::ifstream file(filename);
    std::string line;

    while (std::getline(file, line)) {
        codes.push_back(line);
    }

    return codes;
}

/**
 * Read a single graph from a g6 encoding
 * @param line the encoded string
 * @returns the adjacency matrix of the graph
 */
auto read_graph(std::string &line) -> std::vector<std::vector<bool>> {
    std::vector<std::vector<bool>> adjacency_matrix;

    //Read file
    int sz = line[0] - '?';
    if (sz == 0) return adjacency_matrix;

    adjacency_matrix.resize(sz);
    for (int i = 0; i < sz; i++) {
        adjacency_matrix[i].resize(sz, 0);
    }

    line = line.substr(1, line.size()-1);
    std::string binary = "";
    for (int i = 0; i < line.size(); i++) {
        char c = line[i] - '?';
        binary += std::bitset<6>(c).to_string();
    }

    int counter=0;
    for (int i = 0; i < binary.size() - counter; i += counter) {
        counter++;

        std::string row = binary.substr(i, counter);
        for (int j = 0; j < counter; j++) {
            if (row[j] == '1') {
                adjacency_matrix[j][counter] = 1;
                adjacency_matrix[counter][j] = 1;
            }
        }
    }

    return adjacency_matrix;
}