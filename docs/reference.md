# PySMS Reference

This is a full reference of the Python library PySMS that provides an interface for building encodings of graph problems for `smsg`, which also handles directed graphs with `--directed`.
The `GraphEncodingBuilder` class provides the interface to build SMS-ready encodings of graph problems, most importantly through `var_edge(u, v)`, which maps graph edges to their propositional variables.
In addition to this, `GraphEncodingBuilder` contains a ready-made library of common constraints, including cardinality constraints.
The module can also be executed from the command line in order to generate or directly solve a formula built from the predefined constraints, which can be passed via command-line parameters.

## Reading solutions in Python

Use `Solver.fromBuilder` when you need each graph as a Python list of edge pairs.

```python
from pysms.graph_builder import GraphEncodingBuilder
from pysms.solver import Solver

builder = GraphEncodingBuilder(4)
with Solver.fromBuilder(builder) as graphs:
    assert sum(1 for _ in graphs) == 11
```

The iterator starts one `smsg` process and reads its edge lists. The context manager closes it if you stop early. You can call `graphs.addClause(literals)` between solutions. This restarts the search with the new clause and blocks the graphs already returned. Adding all known clauses before iteration avoids that restart.

When you only need the count, `builder.solve(allGraphs=True, hideGraphs=True)` lets `smsg` count directly and skips decoding graphs in Python.

::: pysms.graph_builder
