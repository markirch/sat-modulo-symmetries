#include <vector>
#include <string>

auto read_all_patterns(std::string filename) -> std::vector<std::vector<std::vector<bool>>>;

auto graph_encodings(std::string filename) -> std::vector<std::string>;

auto read_graph(std::string &line) -> std::vector<std::vector<bool>>;