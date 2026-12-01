/**
 * Implementation of common parts amongst all solvers
 */
#include <cmath>
#include "sms.hpp"
#include "minimalityCheck.hpp"

GraphSolver::GraphSolver(SolverConfig config, struct minimality_config_t minimality_config, const string &dimacsFile) : config(config)
{

#if !SMS_CADICAL_EXTENSIONS
  if (config.assignmentCutoff || config.createGame || !config.simplifiedFormulaFile.empty() ||
      !config.learnedClausesFile.empty() || !config.proofixSimplified.empty())
    throw std::invalid_argument("Lookahead cubing, game generation and clause export require --cadical=sms at build time.");
#endif
  if (config.assignmentCutoff || config.createGame)
  {
    this->set("ilb", 1);
    this->set("ilbassumptions", 1);
  }

  for (auto option : config.cadicalConfig)
  {
    std::cout << "Setting Cadical options '" << option << "'" << std::endl;
    if (option.substr(0, 2) != "--")
      option = "--" + option;
    if (!this->set_long_option(option.c_str()))
      throw std::invalid_argument("Invalid CaDiCaL option: " + option);
  }

  set("quiet", 1);
  const string &proofFile = config.dratFile.empty() ? config.lratFile : config.dratFile;
  if (!proofFile.empty())
  {
    if (!config.dratFile.empty())
    {
      // CaDiCaL also reads format options from the environment. DRAT is its
      // fallback tracer when the other formats are switched off.
      for (const char *option : {"binary", "veripb", "frat", "lrat", "idrup", "lidrup"})
        set(option, 0);
    }
    else if (!set("lrat", 1))
      throw std::runtime_error("Failed to enable LRAT format");
    if (!trace_proof(proofFile.c_str()))
      throw std::runtime_error("Failed to open proof file: " + proofFile);
  }

  current_trail.emplace_back();
  this->vertices = config.vertices;
  graphHandler = std::make_unique<GraphHandler>(vertices, config.directed, config.graphFormat);

  // TODO dependent on variables in combinatorial structure AND the observed variables
  int numVariables = graphHandler->getNumVariables();
  this->numVars = numVariables;
  currentAssignment = vector<truth_value_t>(numVariables + 1, truth_value_unknown);
  isFixed = vector<bool>(numVariables + 1, false);

  connect_fixed_listener(this);
  if (!dimacsFile.empty())
  {
    int maxVar = 0;
    if (const char *error = read_dimacs(dimacsFile.c_str(), maxVar))
      throw std::runtime_error(error);
    numVars = std::max(numVars, maxVar);
  }

  connect_external_propagator(this);
  if (!minimality_config.turnoffSMS)
    addPartiallyDefinedGraphChecker(new MinimalityChecker(minimality_config, vertices, config.directed));

  for (int i = 1; i <= numVariables; i++)
    add_observed_var(i);
}

// TODO be careful with fully defined graph checkers to adapt observed and increase arrays if necessary

bool GraphSolver::checkPartiallyDefined(bool isFullyDefined)
{
  if (inLookaheadState)
    return true;

  adjacency_matrix_t matrix = graphHandler->assignment2graph(currentAssignment);
  try
  {
    PRINT_CURRENT_LINE
    for (auto checker : this->partiallyDefinedGraphCheckers)
      checker->check(matrix, isFullyDefined);

    for (auto checker : this->complexPartiallyDefinedGraphCheckers)
    {
      checker->check(matrix, currentAssignment, isFullyDefined);
    }
  }
  catch (const forbidden_graph_t &forbiddenGraph)
  {
    addClause(graphHandler->theClauseThatBlocks(forbiddenGraph), config.redundantPropClauses);
    return false;
  }
  catch (const vector<clause_t> &clauses)
  {
    for (const auto &clause : clauses)
      addClause(clause, config.redundantPropClauses); // add all clauses to the solver
    return false;
  }
  catch (const clause_t &clause)
  {
    addClause(clause, config.redundantPropClauses);
    return false;
  }

  if (!inPrerunState && config.simpleAssignmentCutoff && graphHandler->numAssigned(currentAssignment) >= config.simpleAssignmentCutoff) // TODO also check that not in prerun state
  {
    stats.numCubes++;
    addClause(graphHandler->solutionBlockingClause(currentAssignment), false);
    graphHandler->printCube(currentAssignment);

    if (config.maxNumCubes && this->stats.numCubes > config.maxNumCubes)
    {
      printf("Error: Maximum number of cubes reached\n");
      exit(25);
    }
    return false;
  }

  return true;
}

// TODO maybe only declare all the class here and give the implementation at the end, because not that important.

class TimeoutTerminator : public CaDiCaL::Terminator
{
private:
  int timeout;
  clock_t start_time;

public:
  TimeoutTerminator(int timeout) : timeout(timeout)
  {
    start_time = clock();
  }

  bool terminate() override
  {
    return ((double)clock() - start_time) / CLOCKS_PER_SEC > timeout;
  }
};

// Allows parsing a cube file and returns the next cube (in the given range)
class CubeReader
{
private:
  std::ifstream cubeFile;
  std::pair<int, int> cubeRange;
  int currentLine = 1;

public:
  vector<int> fixedLiterals;

  CubeReader(const std::string &filename, const vector<int> range, int cubeLine)
  {
    cubeFile.open(filename);
    if (!cubeFile.is_open())
    {
      throw std::runtime_error("Could not open cube file");
    }

    if (cubeLine != 0)
    {
      if (!range.empty())
        EXIT_UNWANTED_STATE
      cubeRange = {cubeLine, cubeLine};
    }
    else if (range.size() == 2)
      cubeRange = {range[0], range[1]};
    else
    {
      throw std::runtime_error("Invalid range for cubes");
    }

    // ignore all lines until the first cube
    std::string line;
    while (currentLine != cubeRange.first)
    {
      // check if it is line with fixed literals, i.e., starting with 'c Fixed literals:'
      if (line.substr(0, 17) == "c Fixed literals:")
      {
        printf("Check fixed literals\n");
        line = line.substr(17);
        std::istringstream iss(line);
        std::string lit;
        while (iss >> lit)
          fixedLiterals.push_back(std::stoi(lit));
      }
      currentLine++;
      std::getline(cubeFile, line);
    }
  }

  ~CubeReader()
  {
    if (cubeFile.is_open())
    {
      cubeFile.close();
    }
  }

  bool hasNextCube()
  {
    return currentLine <= cubeRange.second && !cubeFile.eof();
  }

  std::vector<int> nextCube(int &cubeNr)
  {
    cubeNr = currentLine;
    std::string line;
    std::vector<int> cube;
    std::getline(cubeFile, line);
    currentLine++;
    std::istringstream iss(line);
    std::string lit;
    while (iss >> lit)
    {
      if (lit == "a" || lit == "0")
      {
        continue;
      }
      cube.push_back(std::stoi(lit));
    }

    return cube;
  }
};

int GraphSolver::sms_solve()
{
  PRINT_CURRENT_LINE
  stats.start = clock();

  if (config.prerunTime)
  {
    inPrerunState = true;
    vector<int> assumptions;
    int res = sms_main_loop(assumptions, config.prerunTime);
    inPrerunState = false;

    if (res != 0) // return value 0 means unknown
    {
      LOG(LOG_LEVEL_INFO, "Instance already solved during prerun");
      return res;
    }
  }

  if (!config.simplifiedFormulaFile.empty() || !config.learnedClausesFile.empty())
    this->simplify(); // do some preprocessing

  if (!config.simplifiedFormulaFile.empty())
  {
    writeSimplified(config.simplifiedFormulaFile);

    if (config.learnedClausesFile.empty())
      return 0;
  }

  if (config.proofixMaxDepth)
  {
    this->generateProofixCubes();
    return 0;
  }

  if (config.proofixNumCubesAssignmentCutoff)
  {
    this->generateProofixCubes2();
    return 0;
  }

  if (!config.learnedClausesFile.empty())
  {
    writeLearnedClauses(config.learnedClausesFile);
    return 0;
  }

  if (config.assignmentCutoff)
  {
    generateCubes(config.assignmentCutoff);
    return 0;
  }

  if (config.createGame)
  {
    vector<int> assumptions;
    if (!config.cubeFile.empty())
    {
      CubeReader r(config.cubeFile, config.cubesRange, config.cubeLine);

      while (r.hasNextCube())
      {
        int cubeNr;
        vector<int> assumptions = r.nextCube(cubeNr);
        createGame(config.createGameProp, assumptions, config.createGameRecLvl);
      }
    }
    else
    {
      createGame(config.createGameProp, vector<int>(), config.createGameRecLvl);
    }
    return 0;
  }

  if (!config.cubeFile.empty()) // check whether it should be solved with cubes as assumptions
  {
    CubeReader r(config.cubeFile, config.cubesRange, config.cubeLine);
    printf("Number of fixed literals: %d\n", (int)r.fixedLiterals.size());
    for (int lit : r.fixedLiterals)
    {
      this->add(lit);
      this->add(0);
    }

    while (r.hasNextCube())
    {

      int cubeNr;
      vector<int> assumptions = r.nextCube(cubeNr);
      printf("Solve cube %d\n", cubeNr);
      // printf("Cube:");
      // for (int lit : assumptions)
      //   printf(" %d", lit);
      // printf("\n");

      clock_t start = clock();
      if (sms_main_loop(assumptions, config.cubeTimeout) == 0)
      {
        printf("Timeout reached for solving cube\n");
      }
      else
      {
        printf("Time for cube %f\n", ((double)clock() - start) / CLOCKS_PER_SEC);
      }
      printStats();
    }

    printf("All cubes processed\n");
    return 0;
  }

  vector<int> assumptions;
  int res = sms_main_loop(assumptions, config.timeout);
  if (res == 0)
  {
    LOG(LOG_LEVEL_INFO, "Instance is unknown");
  }
  printStats();

  if (!config.dratFile.empty())
  {
    close_proof_trace();
    if (res != 20)
      std::cerr << "DRAT trace closed without an UNSAT result (status " << res << ").\n";
  }
  LOG(LOG_LEVEL_INFO, "Result: " << res);
  return res;
}

int GraphSolver::sms_main_loop(vector<int> assumptions, int timeout)
{
  PRINT_CURRENT_LINE
  TimeoutTerminator *terminator;
  if (timeout)
  {
    terminator = new TimeoutTerminator(timeout);
    this->connect_terminator(terminator);
  }

  int res;
  do
  {
    // assumptions have to be added before each call of solve
    for (int lit : assumptions)
      CaDiCaL::Solver::assume(lit);
    res = CaDiCaL::Solver::solve();
    if (res == 10)
    {
      // check complex fully defined graph checkers
      if (!checkIncremental())
        continue;

      if (!config.hideGraphs)
      {
        adjacency_matrix_t matrix = graphHandler->assignment2graph(currentAssignment); // TODO check whether crrentAssignment can really be used outside IPASIR-UP
        graphHandler->print(matrix);
      }

      if (config.allModels)
        blockSolution();
      else
        break;
    }
  } while (res == 10);

  if (timeout)
  {
    this->disconnect_terminator();
    delete terminator;
  }
  return res;
}

bool GraphSolver::checkIncremental()
{
  vector<int> model = {0};
  for (int i = 1; i <= this->vars(); i++)
    model.push_back(this->val(i) > 0 ? i : -i);

  if (this->vars() != this->numVars)
  {
    LOG(LOG_LEVEL_INFO, "Number of variables in cadical doesn't coinside with the number of variables of the graph solver. All remaining variables are assumed to be true");
    LOG(LOG_LEVEL_INFO, "Number of variables in cadical: " + std::to_string(this->vars()));
    LOG(LOG_LEVEL_INFO, "Number of variables in graph solver: " + std::to_string(this->numVars));
    for (int i = this->vars() + 1; i <= this->numVars; i++)
    {
      model.push_back(i);
    }
  }

  bool res = true;

  int nextFreeVariable = this->numVars + 1;
  adjacency_matrix_t matrix = graphHandler->assignment2graph(currentAssignment);
  try
  {
    for (auto checker : this->complexFullyDefinedGraphCheckers)
      checker->check(matrix, model, nextFreeVariable);
  }
  catch (const vector<clause_t> clauses)
  {
    for (clause_t c : clauses)
      addClause(c, false);

    res = false;
  }

  this->numVars = std::max(this->numVars, nextFreeVariable - 1);

  return res;
}

void GraphSolver::blockSolution()
{
  stats.nModels++;

  vector<lit_t> clause = graphHandler->solutionBlockingClause(currentAssignment);
  addClause(clause, false);
}

void GraphSolver::addClause(const vector<lit_t> &clause, bool redundant)
{
  PRINT_CURRENT_LINE

  CaDiCaL::State s = state();
  int isReady = s & CaDiCaL::State::READY; // means that it is not currently solving and clauses can be added normally. TODO check again
  if (!isReady)
  {
    clauses.push_back(make_pair(clause, redundant));
  }
  else
  {
    PRINT_CURRENT_LINE
    // use incremental interface
    for (auto l : clause)
      this->add(l);
    this->add(0);
  }
}

//  ------------ implementation of IPASIR-UP interface ------------

void GraphSolver::notify_assignment(const std::vector<int> &lits)
{
  for (auto lit : lits)
  {
    changeInTrail = true;
    int absLit = abs(lit);
    currentAssignment[absLit] = lit > 0 ? truth_value_true : truth_value_false;
    // this->isFixed[absLit] = is_fixed;
    current_trail.back().push_back(lit);
  }
}

void GraphSolver::notify_new_decision_level()
{
  current_trail.push_back(vector<int>());

  stats.maxDepth = std::max(stats.maxDepth, (int)current_trail.size());
  stats.summedDepth += current_trail.size();
  stats.depthCalls++;
}

void GraphSolver::notify_backtrack(size_t new_level)
{
  while (current_trail.size() > new_level + 1)
  {
    const auto &last = current_trail.back();
    for (int l : last)
    {
      if (!isFixed[abs(l)])
        currentAssignment[abs(l)] = truth_value_unknown;
    }
    current_trail.pop_back();
  }
}

// currently not checked in propagator but with the normal incremental interface to allow adding other literals or even new once.
bool GraphSolver::cb_check_found_model(const std::vector<int> &)
{
  PRINT_CURRENT_LINE
  if (!clauses.empty())
    return false;

  if (!checkPartiallyDefined(true))
    return false;

  // if (stats.nModels % 1000 == 0)
  //   printStats();

  if (config.allModels && complexFullyDefinedGraphCheckers.empty())
  {
    PRINT_CURRENT_LINE
    if (!config.hideGraphs)
    {
      adjacency_matrix_t matrix = graphHandler->assignment2graph(currentAssignment);
      graphHandler->print(matrix);
    }

    blockSolution();
    return false;
  }

  return true;
}

bool GraphSolver::cb_has_external_clause(bool &redundant)
{
  // printf("ASDF\n");
  // printf("Trail %ld:", current_trail.size());
  // for (auto lits : current_trail)
  // {
  //   for (auto lit : lits)
  //     printf(" %d", lit);
  //   printf(" ; ");
  // }
  // printf("\n");

  if (clauses.empty() && changeInTrail)
  {
    changeInTrail = false;
    checkPartiallyDefined(false);
  }

  if (!clauses.empty())
  {
    redundant = clauses.back().second;
    return true;
  }
  return false;
}

int GraphSolver::cb_add_external_clause_lit()
{
  vector<int> &lastClause = clauses.back().first;
  if (lastClause.empty())
  {
    clauses.pop_back(); // delete last clause
    return 0;
  }
  else
  {
    int lit = lastClause.back();
    lastClause.pop_back();
    return lit;
  }
}

// --------------- statistics ---------------

void GraphSolver::printStats()
{
  if (config.allModels)
    printf("Number of graphs: %d\n", stats.nModels);

  // printf("Maximal depth: %d\n", stats.maxDepth);
  // printf("Average depth: %f\n", (double)stats.summedDepth / stats.depthCalls);

  for (auto checker : this->partiallyDefinedGraphCheckers)
    checker->printStats();

  for (auto checker : this->complexPartiallyDefinedGraphCheckers)
    checker->printStats();

  for (auto checker : this->complexFullyDefinedGraphCheckers)
    checker->printStats();
}
