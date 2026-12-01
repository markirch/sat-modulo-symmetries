"""Launch the smsg binary built alongside this checkout's Python encoders."""

from contextlib import contextmanager
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from time import perf_counter


def get_local_sms_binary(directed=False):
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    local_binary = os.path.join(base_dir, "build", "src", "smsg")
    if os.path.isfile(local_binary) and os.access(local_binary, os.X_OK):
        return local_binary
    if os.path.isfile(os.path.join(base_dir, "CMakeLists.txt")):
        raise FileNotFoundError(f"Missing checkout-local smsg binary at {local_binary}")
    installed_binary = shutil.which("smsg")
    if installed_binary:
        return installed_binary
    raise FileNotFoundError("Cannot find the installed smsg executable on PATH")


@contextmanager
def sms_command(write_encoding, flag, filename, params, directed, extra_args="", forwarded=()):
    command = [get_local_sms_binary(directed)]
    if directed:
        command.append("--directed")
    for param, value in params.items():
        if value is False:
            continue
        command.append(f"--{param}")
        if value is not True:
            command.extend(shlex.split(str(value)))
    command.extend(shlex.split(extra_args))

    temporary = filename is None
    if temporary:
        handle = tempfile.NamedTemporaryFile(mode="w", delete=False)
        filename = handle.name
    else:
        handle = open(filename, "w")
    try:
        with handle:
            write_encoding(handle)
        del write_encoding  # A bound writer must not keep an abandoned graph iterator alive.
        command.extend([flag, os.fspath(filename), *forwarded])
        yield command
    finally:
        if temporary:
            os.unlink(filename)


def run_sms(write_encoding, flag, filename, params, directed, debug, extra_args, forwarded, capture=False):
    with sms_command(write_encoding, flag, filename, params, directed, extra_args, forwarded) as command:
        if debug:
            print("running the command:", shlex.join(command), flush=True)
            start = perf_counter()
        result = subprocess.run(command, text=True, stdout=subprocess.PIPE if capture else None)
        if debug:
            print(f"Solver elapsed time: {perf_counter() - start:.3f} s", file=sys.stderr)
        if result.returncode not in (0, 10, 20):
            result.check_returncode()
        return result
