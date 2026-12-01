# CPP Small Subgraph Solver

A small subgraph isomorphism solver. Designed to efficiently* check for a list of avoided patterns in a small target graph, or list of small target graphs.

(*Work in progress)

## Usage

Compile with

```sh
g++ ./solver.cc ./small_subgraph_solver.cc ./input.cc ./preprocess.cc -o small_subgraph_solver
```

Run with

```sh
./small_subgraph_solver [optional-arguments] pattern-file.g6 target-file.g6
```


## Formats

Currently only the [graph6 format](https://users.cecs.anu.edu.au/~bdm/data/formats.html) is accepted.

## Optional Arguments

**These are not yet implemented**

To run only the preprocessing sanity checks -- degree sequence, neighbourhood degree sequence, triangles, etc. -- run with `-sanity-only`.

To count all solutions, run with `-count-solutions`.

To enumerate all solutions, run with `-print-all-solutions`.