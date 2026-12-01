#!/usr/bin/env bash
set -e
cd "$(dirname "$0")"

usage() {
    cat <<HELP
Usage: ./build-and-install.sh [options]
  --cadical=upstream|sms   Build with upstream CaDiCaL (default) or the SMS fork
  --build-only            Build without installing SMS or PySMS
  --venv                  Install smsg and PySMS together in .venv (no sudo)
  -g, --debug             Build with debugging and assertions
  -s, --glasgow           Enable the Glasgow Subgraph Solver
  -l, --local             Install into ~/.local
  -c, --cmake COMMAND     CMake executable
  -p, --pip COMMAND       pip executable
  -h, --help              Show this help
HELP
}

backend=upstream
build_type=Release
glasgow=OFF
install_mode=system
build_only=0
cmake=cmake
pip=
while (( $# )); do
    case "$1" in
        --cadical=upstream|--cadical=sms) backend=${1#*=} ;;
        --build-only) build_only=1 ;;
        -g|--debug) build_type=Debug ;;
        -s|--glasgow) glasgow=ON ;;
        -l|--local) install_mode=local ;;
        --venv) install_mode=venv ;;
        -c|--cmake|-p|--pip)
            if (( $# < 2 )); then usage >&2; exit 2; fi
            case "$1" in -c|--cmake) cmake=$2 ;; *) pip=$2 ;; esac
            shift ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
    esac
    shift
done

case "$install_mode" in
    system) prefix=/usr/local ;;
    local) prefix="$HOME/.local" ;;
    venv)
        prefix="$PWD/.venv"
        if (( ! build_only )); then
            if [[ -n $pip ]]; then
                echo "--venv uses its own pip. Use --pip with a local or system installation." >&2
                exit 2
            fi
            if [[ ! -f $prefix/pyvenv.cfg ]]; then python3 -m venv "$prefix"; fi
        fi ;;
esac

export CMAKE_BUILD_PARALLEL_LEVEL=${CMAKE_BUILD_PARALLEL_LEVEL:-$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN)}
cadical_dir=cadical
if [[ $backend == sms ]]; then cadical_dir=cadical_sms; fi
init_dependency() {
    local directory=$1 required_file=$2
    if [[ ! -f $directory/$required_file ]] ||
       { git rev-parse --is-inside-work-tree >/dev/null 2>&1 &&
         ! git diff --quiet --ignore-submodules=dirty -- "$directory"; }; then
        git submodule update --init -- "$directory"
    fi
}
init_dependency "$cadical_dir" configure

# CaDiCaL's configure supports builds in immediate children of its source tree.
cadical_build=build
configure_flags=(-fPIC)
if [[ $build_type == Debug ]]; then
    cadical_build=build-debug
    configure_flags+=(-g)
fi
(
    cd "$cadical_dir"
    mkdir -p "$cadical_build"
    cd "$cadical_build"
    if [[ ! -f makefile || ../configure -nt makefile ]]; then
        ../configure "${configure_flags[@]}"
    fi
    make -j"$CMAKE_BUILD_PARALLEL_LEVEL" libcadical.a
)

if [[ $glasgow == ON ]]; then
    init_dependency glasgow-subgraph-solver CMakeLists.txt
    "$cmake" -S glasgow-subgraph-solver -B glasgow-subgraph-solver/build -DCMAKE_BUILD_TYPE="$build_type"
    "$cmake" --build glasgow-subgraph-solver/build --target glasgow_subgraphs
fi

"$cmake" -S . -B build -DCMAKE_BUILD_TYPE="$build_type" -DSMS_CADICAL="$backend" \
    -DGLASGOW="$glasgow" -DCMAKE_INSTALL_PREFIX="$prefix"
"$cmake" --build build
if (( build_only )); then exit 0; fi
# CMake writes this file even for a sudo install. Older system installs can
# leave it root-owned in an otherwise user-owned build directory.
manifest=build/install_manifest.txt
if [[ -f $manifest && ! -w $manifest ]]; then
    replacement=$(mktemp build/install_manifest.XXXXXX)
    cat "$manifest" > "$replacement"
    mv "$replacement" "$manifest"
fi
touch "$manifest"
if [[ $install_mode == system ]]; then
    sudo "$cmake" --install build
else
    "$cmake" --install build
fi
if [[ $install_mode == venv ]]; then
    "$prefix/bin/python" -m pip install .
    echo "Activate SMS in this shell with: source .venv/bin/activate"
else
    "${pip:-pip}" install .
fi
