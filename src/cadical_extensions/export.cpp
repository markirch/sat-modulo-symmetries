#include "../sms.hpp"

class LearnedClauseWriter : public CaDiCaL::ClauseIterator
{
public:
  FILE *file;
  int maxRedundantClausesize;

  LearnedClauseWriter(FILE *file, int maxSize) : file(file), maxRedundantClausesize(maxSize) {}

  bool redundant_clause(const std::vector<int> &c) override
  {
    if ((int)c.size() > maxRedundantClausesize)
      return true; // skip too large learned clauses

    for (auto l : c)
      fprintf(file, "%d ", l);
    fprintf(file, "0\n");
    return true;
  };

  bool clause(const std::vector<int> &) override
  {
    return true; // nothing to do
  };
};

void GraphSolver::writeSimplified(const string filename)
{
  ExtendedClauseCounter counter(config.maxPrintedLearnedClauseSize);
  traverse_clauses(counter, true, true);

  FILE *file = fopen(filename.c_str(), "w");
  if (!file)
    EXIT_UNWANTED_STATE
  // print p cnf number_of_variables number_of_clauses
  fprintf(file, "p cnf %d %d\n", counter.maxVar, counter.count);
  ExtendedClauseWriter writer(file, config.maxPrintedLearnedClauseSize);
  traverse_clauses(writer, true, true);
  fclose(file);
}

void GraphSolver::writeLearnedClauses(const string filename)
{
  FILE *file = fopen(filename.c_str(), "w");
  if (!file)
    EXIT_UNWANTED_STATE
  // print p cnf number_of_variables number_of_clauses
  LearnedClauseWriter writer(file, config.maxPrintedLearnedClauseSize);
  traverse_clauses(writer, true, true);
  fclose(file);
}
