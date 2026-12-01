#include <vector>

auto degree_sequence(const std::vector<std::vector<bool>> &graph) -> std::vector<int>;

auto compare_degree_sequences(std::vector<int> pattern, std::vector<int> target, std::vector<std::vector<bool>> &target_graph) -> bool;

auto remove_vertex(std::vector<std::vector<bool>> &graph, int vertex) -> void;

auto neighbourhood_degree_sequence(std::vector<std::vector<bool>> &graph, std::vector<int> &degrees) -> std::vector<std::vector<int>>;

auto compare_nds(std::vector<std::vector<int>> &pattern, std::vector<std::vector<int>> &target, std::vector<std::vector<bool>> &target_graph) -> bool;

auto count_triangles(std::vector<std::vector<bool>> &graph) -> std::vector<int>;

auto compare_triangles(std::vector<int> &pattern, std::vector<int> &target, std::vector<std::vector<bool>> &target_graph) -> bool;