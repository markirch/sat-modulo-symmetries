#include <vector>

auto initialise(std::vector<std::vector<int>> &pattern_degrees) -> void;

auto initialise_target_degrees(std::vector<int> &target_degrees) -> void;

auto backtrack_search(std::vector<std::vector<bool>> pattern, int p_num, std::vector<std::vector<bool>> target) -> bool;

auto recursive_search(std::vector<std::vector<bool>> &pattern, std::vector<std::vector<bool>> &target, std::vector<std::vector<bool>> &domains, std::vector<int> assignment) -> bool;

auto fix_unit_domains(std::vector<std::vector<bool>> &domains, std::vector<int> &assignment) -> bool;

auto find_unit_domain(std::vector<std::vector<bool>> &domains, std::vector<int> &assignment) -> int;

auto propagate_adjacency(std::vector<std::vector<bool>> &pattern, std::vector<std::vector<bool>> &target, std::vector<std::vector<bool>> &domains, std::vector<int> &assignment) -> bool;

auto verify_solution(std::vector<std::vector<bool>> &pattern, std::vector<std::vector<bool>> &target, std::vector<int> &assignment) -> bool;