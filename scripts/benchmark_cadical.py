"""Compare Release smsg executables on the same graph generation workloads."""

import argparse
from itertools import combinations
from pathlib import Path
import re
from statistics import median
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter


def forbid_cliques(path, vertices, clique_size, forbid_complement=False):
    edges = {edge: i for i, edge in enumerate(combinations(range(vertices), 2), 1)}
    clauses = []
    for clique in combinations(range(vertices), clique_size):
        literals = [edges[edge] for edge in combinations(clique, 2)]
        clauses.append([-lit for lit in literals])
        if forbid_complement:
            clauses.append(literals)
    with path.open("w") as out:
        print("p cnf", len(edges), len(clauses), file=out)
        for clause in clauses:
            print(*clause, 0, file=out)


def measure(binary, options, count):
    command = [binary, "--cutoff", "0", "--hide-graphs", *options]
    if count is not None:
        command.append("--all-graphs")
    start = perf_counter()
    result = subprocess.run(command, capture_output=True, text=True)
    elapsed = perf_counter() - start
    if result.returncode not in (0, 20):
        result.check_returncode()
    if not re.search(r"^Result: 20$", result.stdout, re.MULTILINE):
        raise ValueError(f"{command} did not finish the search")
    if count is not None and f"Number of graphs: {count}" not in result.stdout.splitlines():
        raise ValueError(f"{command} did not enumerate {count} graphs")
    return elapsed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--fork", type=Path, help="also time the candidate code with the SMS fork")
    parser.add_argument("--runs", type=int, default=5, help="timed runs after one warmup")
    args = parser.parse_args()
    if args.runs < 1:
        parser.error("--runs must be positive")
    binaries = [args.baseline.resolve(), args.candidate.resolve()]
    if args.fork:
        binaries.insert(1, args.fork.resolve())
    with TemporaryDirectory() as tmp:
        triangle = Path(tmp) / "triangle.cnf"
        ramsey = Path(tmp) / "ramsey.cnf"
        forbid_cliques(triangle, 10, 3)
        forbid_cliques(ramsey, 18, 4, forbid_complement=True)
        cases = [
            ("All undirected, n=8", ["-v", "8"], 12346),
            ("Connected, n=8", ["-v", "8", "--connected"], 11117),
            ("Triangle-free, n=10", ["-v", "10", "--dimacs", triangle], 12172),
            ("Directed, n=5", ["-v", "5", "--directed"], 9608),
            ("Ramsey(4,4), n=18", ["-v", "18", "--dimacs", ramsey], None),
        ]
        labels = ["Baseline (s)", "Candidate (s)"]
        if args.fork:
            labels.insert(1, "Candidate with fork (s)")
        print(" | ".join(["Workload", *labels, "Speedup vs baseline"]), flush=True)
        for name, options, count in cases:
            times = [[] for binary in binaries]
            for run in range(args.runs + 1):
                for offset in range(len(binaries)):
                    index = (run + offset) % len(binaries)
                    elapsed = measure(binaries[index], options, count)
                    if run:
                        times[index].append(elapsed)
            medians = [median(samples) for samples in times]
            seconds = [f"{value:.4f}" for value in medians]
            print(" | ".join([name, *seconds, f"{medians[0] / medians[-1]:.2f}x"]), flush=True)


if __name__ == "__main__":
    main()
