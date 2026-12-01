# Bash completion for smsg (SAT Modulo Symmetries graph generator)

_smsg()
{
    local cur prev
    _init_completion || return

    # Options that take a file argument
    case "$prev" in
        --dimacs|--dimacs2|--proof|--lrat-output|--simplify|--learned-clauses|--cube-file| \
        --cube-file-test|--proofix-simplified|--qcir|--sym-break-clauses| \
        --learned-clauses-file-test|--forbidden-subgraph-file| \
        --forbidden-induced-subgraph-file|--forbidden-partial-subgraph-file| \
        --subgraph-iso-file)
            _filedir
            return
            ;;
        --certificates)
            _filedir -d
            return
            ;;
        # Options that take an integer
        --vertices|-v|--graph-format|--frequency|--cutoff| \
        --planarity-frequency|--frequency-forbidden-subgraphs| \
        --min-chromatic-number|--chi|--coloring-algo|--triangle-vars| \
        --geng-min-deg|--geng-max-deg|--max-learned-clause-size| \
        --prerun|--assignment-cutoff|--simple-assignment-cutoff| \
        --max-num-cubes|--create-game-recursion-lvl|--cube-line| \
        --cube-timeout|--proofix-max-depth|--proofix-learned-clauses-prerun| \
        --proofix-learned-clauses|--proofix-num-cubes-assignment-cutoff| \
        --timeout|--print-partial)
            return
            ;;
        --create-randomized-game)
            return
            ;;
        --initial-partition|--cubes-range|--cadical-config|--polarity-hints)
            return
            ;;
    esac

    if [[ "$cur" == -* ]]; then
        local opts="
            --help
            --all-graphs -a
            --vertices -v
            --directed -d
            --nauty-mode
            --no-SMS
            --dimacs
            --graph-format
            --hide-graphs
            --frequency
            --cutoff
            --initial-partition
            --colex-ordering
            --sym-break-clauses
            --certificates
            --connected -c
            --planar -p
            --planarity-frequency
            --forbidden-subgraph-file
            --forbidden-induced-subgraph-file
            --forbidden-partial-subgraph-file
            --subgraph-iso-file
            --frequency-forbidden-subgraphs
            --min-chromatic-number --chi
            --coloring-algo
            --non-010-colorable
            --triangle-vars
            --three-decomposition
            --triangle-free -t
            --geng-min-deg
            --geng-max-deg
            --proof
            --lrat-output
            --simplify
            --learned-clauses
            --max-learned-clause-size
            --prerun
            --assignment-cutoff
            --simple-assignment-cutoff
            --max-num-cubes
            --create-game
            --create-randomized-game
            --create-game-recursion-lvl
            --cube-file
            --cube-file-test
            --cube-line
            --cubes-range
            --cube-timeout
            --proofix-max-depth
            --proofix-learned-clauses-prerun
            --proofix-learned-clauses
            --proofix-num-cubes-assignment-cutoff
            --proofix-simplified
            --dimacs2
            --timeout
            --cube-only-decisions
            --lookahead-only-edge-vars
            --cadical-config
            --qcir
            --polarity-hasing
            --sample-propagator
            --learned-clauses-file-test
            --print-partial
            --polarity-hints
        "
        COMPREPLY=($(compgen -W "$opts" -- "$cur"))
        return
    fi
} &&
complete -F _smsg smsg
