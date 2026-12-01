# SAT Modulo Symmetries

SMS generates graphs satisfying SAT constraints and enumerates one representative per isomorphism class. The C++ graph generator lives in `src/`, the Python builders in `pysms/`, and the application encodings and worked examples in `encodings/`. The `scripts/` directory contains reusable command-line utilities.

## Install on Linux

Install the native solver and Python builders in one environment. The script fetches and builds the pinned upstream CaDiCaL automatically.

```bash
git clone https://github.com/markirch/sat-modulo-symmetries.git
cd sat-modulo-symmetries
./build-and-install.sh --venv
source .venv/bin/activate
python -m pysms.graph_builder -v 4 -a --hide-graphs
```

The example prints `Number of graphs: 11`. For a checkout-only build, run `./build-and-install.sh --build-only` and use `./build/src/smsg`. The [installation guide](docs/index.md#install) lists prerequisites and optional backends.

After a checkout build, run `(cd build && ctest --output-on-failure)` to check the selected CaDiCaL backend, graph enumeration, Python builders, and JSON symmetry witnesses.

Use `--cadical=sms` for lookahead cubing, game generation or clause database export. The default installation fetches only upstream CaDiCaL.

See the [project overview](PROJECT_SUMMARY.md), the [solver internals](docs/solver-internals.md), and the [online documentation](https://sat-modulo-symmetries.readthedocs.io/).
