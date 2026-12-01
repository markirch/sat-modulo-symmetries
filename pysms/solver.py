"""Iterate over graphs produced by the same smsg executable used by the builders."""

import json
from itertools import chain, combinations, permutations
import subprocess
from tempfile import SpooledTemporaryFile

from pysms._runner import sms_command


def _parse_edges(line):
    # smsg prints a Python list of integer pairs. The JSON decoder can read
    # these efficiently once the tuple delimiters have been converted.
    pairs = json.loads(line.replace("(", "[").replace(")", "]"))
    return [tuple(pair) for pair in pairs]


def _graph_lines(command_context):
    with command_context as command:
        with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as process:
            try:
                for line in process.stdout:
                    if line.startswith("["):
                        yield line
                status = process.wait()
                if status != 20:  # Exhaustive enumeration finishes with UNSAT.
                    raise RuntimeError(f"smsg enumeration ended with status {status}")
            finally:
                if process.poll() is None:
                    process.terminate()


class Solver:
    """A graph iterator. Use a with block or close() when stopping early."""

    def __init__(self, vertices=2, clauses=()):
        self.vertices = max(vertices, 2)
        self._params = {"vertices": self.vertices, "all-graphs": "", "cutoff": 0}
        self._directed = False
        self._clauses = []
        self._num_vars = 0
        self._stream = None
        self._closed = False
        # Allow addClause() between solutions without keeping all graphs in RAM.
        self._history = SpooledTemporaryFile(max_size=1024 * 1024, mode="w+t", encoding="ascii")
        self._returned = 0
        for clause in clauses:
            self.addClause(clause)

    @classmethod
    def fromBuilder(cls, builder):
        solver = cls(builder.n, builder)
        solver._directed = builder.directed
        solver._params.update(builder.paramsSMS)
        solver._params.pop("hide-graphs", None)
        solver._params["all-graphs"] = ""
        solver._params["graph-format"] = 0  # The iterator consumes edge lists.
        solver._num_vars = max(solver._num_vars, builder.nextId - 1)
        if builder.varStaticInitialPartition:
            solver._params["combine-static-dynamic"] = ""
        return solver

    def addClause(self, clause):
        clause = tuple(clause)
        if any(type(lit) is not int or lit == 0 for lit in clause):
            raise ValueError("a DIMACS clause requires nonzero integer literals")
        if clause:
            self._num_vars = max(self._num_vars, max(map(abs, clause)))
        self._clauses.append(clause)
        if self._stream is not None:
            self._stream.close()
            self._stream = None

    def _blocking_clauses(self):
        if self._returned:
            pairs = permutations if self._directed else combinations
            edges = list(pairs(range(self.vertices), 2))
            self._history.seek(0)
            for line in self._history:
                graph = set(_parse_edges(line))
                yield [-var if edge in graph else var for var, edge in enumerate(edges, 1)]

    def _write_cnf(self, output):
        n = self.vertices
        edge_count = n * (n - 1) if self._directed else n * (n - 1) // 2
        print("p cnf", max(edge_count, self._num_vars), len(self._clauses) + self._returned, file=output)
        for clause in chain(self._clauses, self._blocking_clauses()):
            print(*clause, 0, file=output)

    def __iter__(self):
        return self

    def __next__(self):
        if self._closed:
            raise StopIteration
        if self._stream is None:
            command = sms_command(self._write_cnf, "--dimacs", None, self._params, self._directed)
            self._stream = _graph_lines(command)
        try:
            line = next(self._stream)
            graph = _parse_edges(line)
            self._history.write(line)
            self._returned += 1
            return graph
        except BaseException:
            self.close()
            raise

    def close(self):
        self._closed = True
        if self._stream is not None:
            self._stream.close()
        self._history.close()

    def __del__(self):
        if hasattr(self, "_history"):
            self.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()


if __name__ == "__main__":
    import sys

    n = int(sys.argv[1])
    with Solver(n) as solver:
        count = 0
        for graph in solver:
            print(graph)
            count += 1
        print(f"there are {count} non-isomorphic graphs on {n} vertices")
