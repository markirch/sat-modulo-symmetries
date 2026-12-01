# Solver Internals

## What This Project Does

SMS generates graphs subject to constraints encoded in SAT, while avoiding isomorphic duplicates through symmetry breaking during search.

This repository has two main layers:

1. a C++ solver core in `src/` that performs symmetry-aware search with CaDiCaL
2. a Python encoding layer in `pysms/` that builds SAT or QCIR instances for graph problems and can invoke the solver

At a high level, the workflow is:

1. Encode the graph on `n` vertices as Boolean edge variables.
2. Load additional CNF constraints from DIMACS or other modules.
3. Run CaDiCaL as the SAT engine.
4. Intercept the search with SMS-specific graph checkers.
5. Add clauses when a partial or complete graph should be ruled out.

The central idea is that SMS does not wait until a full graph is found. It already examines partially assigned graphs and blocks branches that cannot lead to a canonical or valid solution.

## Basic Architecture

### 1. Entry point

The executable starts in `src/main.cpp`. It parses command line options, builds a `GraphSolver`, and calls `sms_solve()`.

In many workflows, this executable is not called by hand. Instead, Python code in `pysms/` generates an encoding and then launches `smsg` with the appropriate arguments.

For `--proof`, option parsing requires a single DIMACS decision with `--no-SMS` and rejects options that could change the formula or proof format. The solver starts text DRAT tracing before loading the DIMACS clauses. Exit codes 10 and 0 mean SAT and UNKNOWN respectively. Only exit code 20 identifies an UNSAT result for the checker. LeanSMS uses the separate `--lrat-output` path to certify the DIMACS formula extended with verified symmetry clauses.

### 2. Solver core

The main class is `GraphSolver` in `src/sms.hpp` and `src/sms.cpp`.

`GraphSolver` combines three roles:

- It is a CaDiCaL solver.
- It acts as an external propagator via the IPASIR-UP style callbacks.
- It owns the graph-specific checkers and the graph encoding.

Its main responsibilities are:

- maintain the current partial assignment of graph variables
- translate assignments into partially defined graphs
- call graph checkers during search
- add blocking clauses when a branch or model must be excluded
- enumerate all models, create cubes, or run preprocessing modes depending on options

### 3. Graph encoding layer

`GraphHandler` in `src/graph.hpp` and `src/graph.cpp` is the translation layer between SAT assignments and graphs.

It handles:

- mapping vertex pairs to SAT variables
- reconstructing a partial adjacency matrix from the current assignment
- printing graphs in different output formats
- constructing clauses that block a forbidden partial graph or a complete solution

### 4. Checkers and propagators

The abstraction for graph-side reasoning is defined in `src/graphChecker.hpp`.

There are three main checker types:

- `PartiallyDefinedGraphChecker`
  Used during search on partially assigned graphs. These usually throw a forbidden partial graph, which is turned into a clause over edge literals.
- `ComplexFullyDefinedGraphChecker`
  Used after CaDiCaL finds a full model. These may add more complex clauses and can introduce fresh variables.
- `ComplexPartiallyDefinedGraphChecker`
  Used during search when a propagator needs more than plain edge literals and must observe extra variables.

In practice, SMS relies on exceptions as a control mechanism: a checker signals a violation by throwing a forbidden structure or a clause, and `GraphSolver` converts that into learned constraints.

### 5. Minimality / symmetry breaking

The minimality checker in `src/minimalityCheck*.cpp` is the core SMS-specific symmetry breaking component.

Its job is to detect when the current partial graph cannot be extended to the canonical representative of its isomorphism class. If that happens, SMS adds a clause that blocks that partial assignment and all of its extensions.

This is what makes SMS different from a plain SAT encoding of graph generation: symmetry is handled incrementally during search instead of only filtering complete solutions afterwards.

### 6. Optional property modules

Additional graph properties are attached in `src/options.cpp` through `addPropagators(...)`.

Examples include:

- connectivity
- planarity
- forbidden subgraph checks
- chromatic number checks
- 2QBF-based checks
- printing/debug propagators

These modules are independent of the core SMS loop. Most project work amounts to either:

- changing the core solver behavior, or
- adding a new checker/propagator and wiring it into option parsing

### 7. Python encoding layer (`pysms`)

The Python side is the front-end for building graph encodings. It is responsible for creating SAT or QCIR formulas before the C++ solver starts.

The main file is `pysms/graph_builder.py`.

Its `GraphEncodingBuilder` class:

- allocates propositional variables for edges and auxiliary objects
- stores clauses while the encoding is being built
- provides helper methods for common graph constraints
- writes the resulting DIMACS encoding
- optionally runs SMS on the generated instance

This means the project architecture is not only "C++ solver plus propagators". A large part of the modeling work happens in Python first, and the generated encoding is then handed to SMS.

There is also a QCIR-oriented builder in `pysms/qcir_graph_builder.py` for quantified encodings. That module plays the same role as the DIMACS builder, but for QBF-style workflows.

Other useful Python-side modules include:

- `pysms/solver.py`
  Iterates over edge lists from the same `smsg` executable used by the CNF and QCIR builders.
- `pysms/decoder.py`
  Decodes solver output back into graph edges.
- small task-specific scripts such as `bipartite_check.py`, `spanning_tree_check.py`, and `isomorph_check.py`
  These are examples or utilities built on top of the builder layer.

## Solving Flow

The main solving flow is:

1. A Python builder in `pysms/` or a manual DIMACS/QCIR input defines the graph problem.
2. If `pysms` is used, it allocates graph variables, creates clauses or gates, and writes the encoding.
3. `parseOptions(...)` reads CLI arguments and builds the C++ solver.
4. `GraphSolver` creates the graph variable mapping and registers itself with CaDiCaL.
5. Optional DIMACS/QCIR inputs and propagators are added.
6. During SAT search, assignment callbacks update the current partial graph.
7. SMS checkers inspect the partial graph and may add blocking clauses.
8. When a full model is found, fully-defined checkers run.
9. Valid solutions are printed or blocked, depending on whether enumeration is enabled.

## Important Directories

### Core directories

- `src/`
  Main C++ implementation of SMS. This is the most important directory.
- `pysms/`
  Python front-end for building graph encodings, writing DIMACS or QCIR instances, decoding solutions, and invoking the solver. This is a central part of the project, not just an auxiliary script folder.
- `src/graphPropagators/`
  Property-specific propagators and graph checkers used by the main solver.
- `src/qbf/`
  QBF-related components, mainly for QCIR-based checks.
- `src/subgraph_isomorphism_cpp/`
  C++ implementation used for one of the subgraph-isomorphism based checks.
- `src/other/`
  Additional C++ helpers that are not part of the central solver loop but still support specific checks.

### Build and dependency directories

- `cadical/`
  Pinned upstream CaDiCaL used by default.
- `cadical_sms/`
  Optional backend for lookahead cubing, game generation and clause database export.
- `build/`
  Generated build output.
- `glasgow-subgraph-solver/`
  Optional dependency for forbidden-subgraph checks.

## Where To Start When Working On The Code

For most changes, the useful entry points are:

- `pysms/graph_builder.py`
- `pysms/qcir_graph_builder.py`
- `pysms/solver.py`
- `src/main.cpp`
- `src/options.cpp`
- `src/sms.hpp`
- `src/sms.cpp`
- `src/graph.hpp`
- `src/graph.cpp`
- `src/graphChecker.hpp`
- `src/minimalityCheck.hpp`
- files in `src/graphPropagators/`

If the goal is to understand the whole project, start with `pysms/graph_builder.py` on the encoding side and `GraphSolver`, `GraphHandler`, and the minimality checker on the C++ side. Those pieces define the main end-to-end architecture.
