"""Check ordinary, induced and partial subgraph exclusion through the Glasgow backend."""

from pathlib import Path
import subprocess
import sys
import tempfile

binary = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as tmp:
    pattern = Path(tmp) / "path.txt"
    # Forbid a three-vertex path. The ordinary case leaves only matchings.
    # The induced case also permits disjoint unions of cliques. Forbidding
    # a triple with an edge and a nonedge leaves the empty and complete graphs.
    for flag, encoding, count in (
        ("--forbidden-subgraph-file", "3 0 1 1 2", 3),
        ("--forbidden-induced-subgraph-file", "3 0 1 1 2", 5),
        ("--forbidden-partial-subgraph-file", "3 1 0 2", 2),
    ):
        pattern.write_text(encoding + "\n")
        run = subprocess.run([binary, "-v", "4", "-a", "--cutoff", "0", "--hide-graphs", flag, pattern],
                             capture_output=True, text=True, timeout=30)
        assert run.returncode == 20, run
        assert f"Number of graphs: {count}" in run.stdout.splitlines(), run.stdout
