"""Check the standalone DIMACS proof contract for smsg."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

binary = Path(sys.argv[1]).resolve()

with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    cnf, proof = root / "input.cnf", root / "proof.drat"
    args = [binary, "--dimacs", cnf, "--no-SMS", "--proof", proof]

    def expect(command, status, env=None):
        run = subprocess.run(command, capture_output=True, text=True, timeout=30, env=env)
        if run.returncode != status:
            raise AssertionError((command, run.returncode, run.stdout, run.stderr))
        return run

    # No unit propagation can refute the input by itself.
    cnf.write_text("p cnf 2 4\n1 2 0\n1 -2 0\n-1 2 0\n-1 -2 0\n")
    expect(args, 20, env={**os.environ, "CADICAL_LRAT": "1", "CADICAL_BINARY": "1"})
    assert "0" in (line.strip() for line in proof.read_text().splitlines())
    checker = shutil.which("drat-trim")
    if checker:
        assert "s VERIFIED" in expect([checker, cnf, proof], 0).stdout

    cnf.write_text("p cnf 2 1\n1 2 0\n")
    expect(args, 10)
    proof.unlink()
    for flag in (["--all-graphs"], ["--connected"], ["--prerun", "1"], ["--dimacs2", cnf],
                 ["--lrat-output", root / "other.lrat"], ["--cadical-config", "lrat"]):
        expect([*args, *flag], 1)
        assert not proof.exists()
    expect([binary, "--dimacs", cnf, "--proof", proof], 1)

    proof.symlink_to(cnf)
    expect(args, 1)
    assert cnf.read_text() == "p cnf 2 1\n1 2 0\n"
