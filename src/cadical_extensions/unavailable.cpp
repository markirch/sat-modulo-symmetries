#include "../sms.hpp"

namespace {
[[noreturn]] void requireFork()
{
    throw std::logic_error("This operation requires SMS built with --cadical=sms.");
}
}

void GraphSolver::generateCubes(int) { requireFork(); }
void GraphSolver::createGame(float, vector<int>, int) { requireFork(); }
void GraphSolver::writeSimplified(const string) { requireFork(); }
void GraphSolver::writeLearnedClauses(const string) { requireFork(); }
