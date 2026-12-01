"""Small end-to-end checks for the solver binary selected by CMake."""

import json
from itertools import combinations, permutations, product
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from pysms import _runner, graph_builder, qcir_graph_builder
from pysms.solver import Solver
from pysms.sym_clause_checker import verify

BINARY = Path(sys.argv.pop(1)).resolve()


def canonical(edges, n):
    """Classify a small undirected graph independently of the SMS checker."""
    return min(tuple(sorted(tuple(sorted((perm[u], perm[v]))) for u, v in edges))
               for perm in permutations(range(n)))


class Interfaces(unittest.TestCase):
    def setUp(self):
        # Exercise the actual executable from this build, including custom build directories.
        resolver = patch.object(_runner, "get_local_sms_binary", return_value=str(BINARY))
        resolver.start()
        self.addCleanup(resolver.stop)

    def test_graph_classes(self):
        edges = list(combinations(range(4), 2))
        expected = {canonical([e for i, e in enumerate(edges) if mask & (1 << i)], 4)
                    for mask in range(1 << len(edges))}
        with Solver(4) as solver:
            graphs = [canonical(graph, 4) for graph in solver]
        self.assertEqual(len(expected), 11)
        self.assertCountEqual(graphs, expected)

    def test_triangle_free_encoder(self):
        args = graph_builder.getDefaultParser().parse_args(["-v", "4", "--girth", "4"])
        builder = graph_builder.GraphEncodingBuilder(args.vertices)
        builder.add_constraints_by_arguments(args)
        with Solver.fromBuilder(builder) as solver:
            graphs = [set(graph) for graph in solver]
        self.assertEqual(len(graphs), 7)
        for graph in graphs:
            for triangle in combinations(range(4), 3):
                self.assertFalse(set(combinations(triangle, 2)) <= graph)

    def test_add_clause_between_solutions(self):
        builder = graph_builder.GraphEncodingBuilder(4)
        aux = builder.id()
        edge = builder.var_edge(2, 3)
        builder.append([-aux, edge])
        with Solver.fromBuilder(builder) as solver:
            first = next(solver)
            solver.addClause([aux])
            remaining = list(solver)
        with Solver.fromBuilder(builder) as reference:
            reference.addClause([aux])
            expected = [g for g in reference if g != first]
        self.assertCountEqual(remaining, expected)
        self.assertGreater(len(remaining), 1)
        self.assertTrue(all((2, 3) in g for g in remaining))

    def test_empty_clause_and_empty_graph(self):
        with Solver(3, [[]]) as solver:
            self.assertEqual(list(solver), [])
        with Solver(3, [[-1], [-2], [-3]]) as solver:
            self.assertEqual(list(solver), [[]])

    def test_builders(self):
        self.assertIs(graph_builder.IDPool, qcir_graph_builder.IDPool)
        for builder in (graph_builder, qcir_graph_builder):
            self.assertEqual(builder.getDefaultParser().parse_args(["-v", "3"]).vertices, 3)
        with Solver.fromBuilder(graph_builder.GraphEncodingBuilder(3, directed=True)) as solver:
            self.assertEqual(len(list(solver)), 16)
        with tempfile.TemporaryDirectory() as tmp:
            qcir = Path(tmp) / "input.qcir"
            builder = qcir_graph_builder.GraphEncodingBuilder(3)
            builder.outputGate.appendToInput(builder.var_edge(0, 1))
            result = _runner.run_sms(builder.print_qcir, "--qcir", qcir, {"vertices": 3},
                                     False, False, "", [], capture=True)
            self.assertEqual(result.returncode, 10)
            self.assertTrue(qcir.is_file())

    def test_witness_semantics(self):
        edges = list(combinations(range(3), 2))
        graphs = list(product((0, 1), repeat=len(edges)))
        for perm in permutations(range(3)):
            mapped = [edges.index(tuple(sorted((perm[u], perm[v])))) for u, v in edges]
            for signs in product((-1, 0, 1), repeat=len(edges)):
                clause = [[s, u, v] for s, (u, v) in zip(signs, edges) if s]
                if not clause:
                    continue
                falsifying = [g for g in graphs if all(s == 0 or bit == (s < 0)
                                                       for s, bit in zip(signs, g))]
                valid = all(g > tuple(g[i] for i in mapped) for g in falsifying)
                document = {"sym_clauses": [[clause, list(perm)]]}
                with self.subTest(clause=clause, permutation=perm):
                    if valid:
                        self.assertEqual(verify(document, 3), 1)
                    else:
                        with self.assertRaises(ValueError):
                            verify(document, 3)

    def test_json_checker(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "witnesses.json"
            checker = [sys.executable, "-m", "pysms.sym_clause_checker", "--vertices", "5", "--filename", path]
            for flags in ([], ["--colex-ordering"], ["--directed"]):
                with self.subTest(flags=flags):
                    run = subprocess.run([BINARY, "-v", "5", "-a", "--hide-graphs", "--cutoff", "0",
                                          "--sym-break-clauses", path, *flags], capture_output=True)
                    self.assertEqual(run.returncode, 20, run.stderr)
                    document = json.loads(path.read_text())
                    self.assertTrue(document["sym_clauses"])
                    subprocess.run([*checker, *flags], capture_output=True, check=True)
                    document["sym_clauses"][0][1] = list(range(5))  # Valid permutation, invalid witness.
                    path.write_text(json.dumps(document))
                    failed = subprocess.run([*checker, *flags], text=True, capture_output=True)
                    self.assertNotEqual(failed.returncode, 0)
                    self.assertIn("sym_clauses[0]", failed.stderr)
            for invalid in ("-(0,1) (0,2); 0 2 1 3 4", '{"sym_clauses": [[[], null]]}'):
                path.write_text(invalid)
                self.assertNotEqual(subprocess.run(checker, capture_output=True).returncode, 0)


if __name__ == "__main__":
    unittest.main()
