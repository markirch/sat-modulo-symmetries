#include "sms.hpp"
#include <queue>

// Read the implications while the propagation result is still valid.
static int propagateCube(CaDiCaL::Solver &solver, const vector<int> &cube, vector<int> &implied)
{
    for (int lit : cube)
        solver.assume(lit);
    int result = solver.propagate();
    if (result == 0)
    {
#if SMS_CADICAL_EXTENSIONS
        solver.get_entrailed_literals(implied);
#else
        solver.implied(implied);
#endif
    }
    solver.reset_assumptions();
    return result;
}

class LearnedClausesTerminator : public CaDiCaL::Terminator, public CaDiCaL::Learner
{
private:
    int num_learned_clauses = 0;
    int max_learned_clauses;

public:
    vector<int> posVarOccurences; // number of occurences as positive literal
    vector<int> negVarOccurences; // number of occurences as negative literal

    LearnedClausesTerminator(int max_learned_clauses) : max_learned_clauses(max_learned_clauses) {}

    virtual bool learning(int size) override
    {
        num_learned_clauses++;
        return true; // always learn
    };
    void learn(int lit) override
    {
        // if (num_learned_clauses < 90000)
        //     return;
        if (abs(lit) >= (int)posVarOccurences.size())
        {
            posVarOccurences.resize(abs(lit) + 1, 0);
            negVarOccurences.resize(abs(lit) + 1, 0);
        }

        if (lit > 0)
            posVarOccurences[lit]++;
        else
            negVarOccurences[-lit]++;
    };
    bool terminate() override
    {
        // if (num_learned_clauses % 100 == 0)
        //     printf("Learned clauses: %d / %d\n", num_learned_clauses, max_learned_clauses);
        return num_learned_clauses >= max_learned_clauses;
    }
};

void GraphSolver::proofixPreprocess(vector<int> &pos_counts, vector<int> &neg_counts)
{
    this->simplify();
    // run some conflicts

    LearnedClausesTerminator terminator(config.proofixLearnedClausesPrerun);
    this->connect_terminator(&terminator);
    this->connect_learner(&terminator);

    vector<int> assumptions;
    int res = sms_main_loop(assumptions, 0); // no timeout but terminator // TODO check return code

    if (res == 20)
    {
        printf("Formula is UNSAT; no cubing necessary\n");
        EXIT_UNWANTED_STATE
    }

    if (res == 10)
    {
        EXIT_UNWANTED_STATE
    }

    this->disconnect_learner();
    this->disconnect_terminator();

    pos_counts = terminator.posVarOccurences;
    neg_counts = terminator.negVarOccurences;
}

bool proofix_preprocess = true;

void GraphSolver::generateProofixCubesRec(vector<int> &decisions, vector<vector<int>> &counts, int maxDepth)
{
    if (proofix_preprocess)
    {
        vector<int> pos_counts, neg_counts;
        this->proofixPreprocess(pos_counts, neg_counts);

        proofix_preprocess = false;
    }

    printf("Rec depth %d\n", (int)decisions.size());
    if ((int)decisions.size() == maxDepth)
    {
        printf("a");
        for (auto lit : decisions)
            printf(" %d", lit);
        printf(" 0\n");
        return;
    }

    // let the solver run quickly with current decisions as assumptions
    LearnedClausesTerminator terminator(config.proofixLearnedClauses);
    this->connect_terminator(&terminator);
    this->connect_learner(&terminator);

    int res = sms_main_loop(decisions, 0); // no timeout but terminator // TODO check return code

    this->disconnect_learner();
    this->disconnect_terminator();

    if (res == 20)
    {
        printf(" Refuted cube:");
        for (auto lit : decisions)
            printf(" %d", lit);
        printf(" 0\n");
        return; // UNSAT
    }

    if (res == 10)
    {
        EXIT_UNWANTED_STATE
    }

    // pick next variable to branch on
    int branchingVar = 0;
    int bestScore = -1;
    for (int i = 1; i < (int)terminator.posVarOccurences.size(); i++)
    {
        // skip if already assigned
        if (std::find_if(decisions.begin(), decisions.end(), [i](int lit)
                         { return abs(lit) == i; }) != decisions.end())
            continue;

        // skip if either positive or negative count is 0 to avoid implied literals
        if (terminator.posVarOccurences[i] == 0 || terminator.negVarOccurences[i] == 0)
            continue;

        int score = terminator.posVarOccurences[i] + terminator.negVarOccurences[i]; // TODO check other scoring functions
        if (score > bestScore)
        {
            bestScore = score;
            branchingVar = i;
        }
    }

    // branch on the selected variable
    decisions.push_back(branchingVar);
    this->generateProofixCubesRec(decisions, counts, maxDepth);
    decisions.pop_back();

    decisions.push_back(-branchingVar);
    this->generateProofixCubesRec(decisions, counts, maxDepth);
    decisions.pop_back();
}

void GraphSolver::generateProofixCubes()
{
    if (proofix_preprocess)
    {
        vector<int> pos_counts, neg_counts;
        this->proofixPreprocess(pos_counts, neg_counts);
    }

    vector<vector<int>> current_cubes;
    current_cubes.push_back(vector<int>()); // start with empty cube

    while (current_cubes.size() != 0)
    {
        printf("Cubes at current level:\n");
        for (auto &cube : current_cubes)
        {
            printf("cube: ");
            for (auto lit : cube)
                printf(" %d", lit);
            printf(" 0\n");
        }
        vector<vector<int>> next_cubes;
        for (auto &cube : current_cubes)
        {
            // either output if criterion is met or branch further

            int numAssigned = 0;
            vector<int> impliedLiterals;
            if (this->config.proofixMaxAssigned)
            {
                // only compute if necessary
                int r = propagateCube(*this, cube, impliedLiterals);
                if (r == 20)
                    continue;
                if (r == 10)
                {
                    EXIT_UNWANTED_STATE
                }

                int inactive = this->vars() - this->active();

                numAssigned = (int)impliedLiterals.size() + inactive;
            }

            if ((this->config.proofixMaxDepth && cube.size() >= (size_t)this->config.proofixMaxDepth) ||
                (this->config.proofixMaxAssigned && numAssigned >= this->config.proofixMaxAssigned))
            {
                printf("a");
                for (auto lit : cube)
                    printf(" %d", lit);
                printf(" 0\n");
                continue;
            }

            // ----------------run for next branching variable------------
            LearnedClausesTerminator terminator(config.proofixLearnedClauses);
            this->connect_terminator(&terminator);
            this->connect_learner(&terminator);

            int res = sms_main_loop(cube, 0); // no timeout but terminator // TODO check return code

            this->disconnect_learner();
            this->disconnect_terminator();

            if (res == 20)
            {
                printf(" Refuted cube:");
                for (auto lit : cube)
                    printf(" %d", lit);
                printf(" 0\n");
                continue;
            }

            if (res == 10)
            {
                EXIT_UNWANTED_STATE
            }

            // pick next variable to branch on
            int branchingVar = 0;
            int bestScore = -1;
            for (int i = 1; i < (int)terminator.posVarOccurences.size(); i++)
            {
                // skip if already assigned
                if (std::find_if(cube.begin(), cube.end(), [i](int lit)
                                 { return abs(lit) == i; }) != cube.end())
                    continue;

                // skip if either positive or negative count is 0 to avoid implied literals
                if (terminator.posVarOccurences[i] == 0 || terminator.negVarOccurences[i] == 0)
                    continue;

                int score = terminator.posVarOccurences[i] + terminator.negVarOccurences[i]; // TODO check other scoring functions
                if (score > bestScore)
                {
                    bestScore = score;
                    branchingVar = i;
                }
            }

            if (branchingVar == 0)
            {
                EXIT_UNWANTED_STATE
            }

            // branch on the selected variable
            vector<int> cubePos = cube;
            cubePos.push_back(branchingVar);
            next_cubes.push_back(cubePos);

            vector<int> cubeNeg = cube;
            cubeNeg.push_back(-branchingVar);
            next_cubes.push_back(cubeNeg);
        }

        current_cubes = next_cubes;
    }
}

bool GraphSolver::get_num_assigned_literals(const vector<int> &cube, int &numAssigned)
{
    numAssigned = 0;
    vector<int> impliedLiterals;

    int r = propagateCube(*this, cube, impliedLiterals);
    if (r != 0) // not an open case anymore, either 10 or 20
        return false;

    int inactive = this->vars() - this->active();

    numAssigned = (int)impliedLiterals.size() + inactive;
    return true;
}

#include <set>
#include <queue>
#include <vector>
#include <functional>

typedef std::pair<int, std::vector<int>> cubePlusNumAssigned_t; // (numAssigned, cube)

// Comparator for min-heap based on the first element of the pair
struct ComparePair
{
    bool operator()(const cubePlusNumAssigned_t &a,
                    const cubePlusNumAssigned_t &b) const
    {
        return a.first > b.first; // min-heap: smallest first
    }
};

void GraphSolver::generateProofixCubes2()
{
    // preprocess
    vector<int> pos_counts, neg_counts;
    this->proofixPreprocess(pos_counts, neg_counts);

    std::priority_queue<cubePlusNumAssigned_t, vector<cubePlusNumAssigned_t>, ComparePair> cubes; // (value, id) or (priority, data)
    int num_assigned = 0;
    vector<int> empty_cube;
    if (!get_num_assigned_literals(empty_cube, num_assigned))
    {
        EXIT_UNWANTED_STATE
    }
    cubes.push({num_assigned, empty_cube});

    while ((int)cubes.size() < config.proofixNumCubesAssignmentCutoff)
    {
        printf("Number of cubes in queue: %d\n", (int)cubes.size());

        if (cubes.empty())
        {
            printf("UNSAT\n");
            printf("While creating the cubes the formula was shown to be UNSAT\n");
            return;
        }
        // get smallest element
        cubePlusNumAssigned_t current = cubes.top();

        auto cube = current.second; // create a copy of the cube
        cubes.pop();

        // ----------------run for next branching variable------------
        LearnedClausesTerminator terminator(config.proofixLearnedClauses);
        this->connect_terminator(&terminator);
        this->connect_learner(&terminator);

        int res = sms_main_loop(cube, 0); // no timeout but terminator // TODO check return code

        this->disconnect_learner();
        this->disconnect_terminator();

        fflush(stdout);
        if (res == 20)
        {
            printf(" Refuted cube:");
            for (auto lit : cube)
                printf(" %d", lit);
            printf(" 0\n");
            continue;
        }

        if (res == 10)
        {
            EXIT_UNWANTED_STATE
        }

        // pick next variable to branch on
        int branchingVar = 0;
        int bestScore = -1;
        for (int i = 1; i < (int)terminator.posVarOccurences.size(); i++)
        {
            // skip if already assigned
            if (std::find_if(cube.begin(), cube.end(), [i](int lit)
                             { return abs(lit) == i; }) != cube.end())
                continue;

            // skip if either positive or negative count is 0 to avoid implied literals
            if (terminator.posVarOccurences[i] == 0 || terminator.negVarOccurences[i] == 0)
                continue;

            int score = terminator.posVarOccurences[i] + terminator.negVarOccurences[i]; // TODO check other scoring functions
            if (score > bestScore)
            {
                bestScore = score;
                branchingVar = i;
            }
        }

        if (branchingVar == 0)
        {
            EXIT_UNWANTED_STATE
        }

        // branch on the selected variable
        vector<int> cubePos = cube;
        cubePos.push_back(branchingVar);

        vector<int> cubeNeg = cube;
        cubeNeg.push_back(-branchingVar);

        for (auto newCube : {cubePos, cubeNeg})
        {
            // propagate and get number of assigned literals
            int num_assigned = 0;
            if (get_num_assigned_literals(newCube, num_assigned))
            {
                cubes.push({num_assigned, newCube});
                // printf(" Added cube with %d assigned literals}\n", num_assigned);
            }
            else
            {
                printf(" Dummy branching variable selected\n");
            }
        }
    }

    // print cubes
    printf("Final cubes:\n");
    while (!cubes.empty())
    {
        cubePlusNumAssigned_t current = cubes.top();
        auto &cube = current.second;

        vector<int> impliedLiterals;
        if (propagateCube(*this, cube, impliedLiterals) != 0)
        {
            cubes.pop();
            continue;
        }
        printf("a");
        for (auto lit : cube)
            printf(" %d", lit);
        for (auto lit : impliedLiterals)
            printf(" %d", lit);

        printf(" 0\n");
        // printf("c Num assigned literals: %d\n", current.first);
        cubes.pop();
    }

    if (config.proofixSimplified != "")
    {
        this->writeSimplified(config.proofixSimplified);
    }
}
