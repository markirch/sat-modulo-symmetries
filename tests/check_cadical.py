"""Exercise CaDiCaL state transitions and backend-specific SMS operations."""

import argparse
import json
from itertools import combinations
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def pigeonhole(path):
    # Keep variables 1..3 available for the three-vertex SMS graph.
    def place(pigeon, hole):
        return 4 + 9 * pigeon + hole

    rows = [[place(p, h) for h in range(9)] for p in range(10)]
    rows.extend([-place(p, h), -place(q, h)] for h in range(9) for p, q in combinations(range(10), 2))
    with path.open("w") as output:
        print("p cnf", place(9, 8), len(rows), file=output)
        for row in rows:
            print(*row, 0, file=output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("backend", choices=("upstream", "sms"))
    args = parser.parse_args()
    binary = args.binary.resolve()
    with TemporaryDirectory() as tmp:
        cnf = Path(tmp) / "input.cnf"
        cnf.write_text("p cnf 3 1\n1 0\n")
        options = [binary, "-v", "3", "--no-SMS", "--dimacs", cnf]
        run = subprocess.run([*options, "-a", "--hide-graphs", "--cadical-config", "seed=42"],
                             text=True, capture_output=True)
        assert run.returncode == 20, run
        assert "Number of graphs: 4" in run.stdout.splitlines(), run.stdout

        # The auxiliary variable is fixed, while both graphs on two vertices remain possible.
        aux = Path(tmp) / "aux.cnf"
        aux.write_text("p cnf 2 1\n2 0\n")
        run = subprocess.run([binary, "-v", "2", "--no-SMS", "-a", "--hide-graphs", "--dimacs", aux],
                             capture_output=True, text=True)
        assert run.returncode == 20 and "Number of graphs: 2" in run.stdout.splitlines(), run

        output = Path(tmp) / "simplified.cnf"
        run = subprocess.run([*options, "--simplify", output], capture_output=True, text=True)
        if args.backend == "sms":
            assert run.returncode == 0, run
            assert output.read_text().startswith("p cnf ")
        else:
            assert run.returncode == 1 and "--cadical=sms" in run.stderr and not output.exists(), run

        # Master emits an LRAT refutation and JSON symmetry witnesses.
        cnf.write_text("p cnf 3 4\n1 2 0\n1 -2 0\n-1 2 0\n-1 -2 0\n")
        proof = Path(tmp) / "proof.lrat"
        run = subprocess.run([*options, "--cadical-config", "binary=0", "--lrat-output", proof],
                             capture_output=True, text=True)
        assert run.returncode == 20, run
        assert any(line.split()[1:2] == ["0"] for line in proof.read_text().splitlines())

        witnesses = Path(tmp) / "symmetry.json"
        run = subprocess.run([binary, "-v", "5", "-a", "--hide-graphs", "--cutoff", "0",
                              "--colex-ordering", "--sym-break-clauses", witnesses],
                             capture_output=True, text=True)
        assert run.returncode == 20 and "Number of graphs: 34" in run.stdout.splitlines(), run
        clauses = json.loads(witnesses.read_text())["sym_clauses"]
        assert clauses and all(sorted(perm) == list(range(5)) for _, perm in clauses)

        # Force a nontrivial propagation under assumptions. Upstream loses the
        # implication trail as soon as reset_assumptions() is called.
        pigeonhole(cnf)
        run = subprocess.run([*options, "--proofix-num-cubes-assignment-cutoff", "2",
                              "--proofix-learned-clauses-prerun", "50", "--proofix-learned-clauses", "50"],
                             text=True, capture_output=True, check=True, timeout=30)
        cubes = [list(map(int, line.split()[1:])) for line in run.stdout.splitlines() if line.startswith("a ")]
        assert len(cubes) == 2 and all(cube[-1] == 0 for cube in cubes), run.stdout
        assert cubes[0][0] == -cubes[1][0] and cubes[0][0] != 0, cubes
    print(f"{args.backend} backend checks passed")


if __name__ == "__main__":
    main()
