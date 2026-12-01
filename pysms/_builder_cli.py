"""Command-line options for the CNF and QCIR graph builders."""

import argparse


def _common_parser():
    parser = argparse.ArgumentParser()

    main_args = parser.add_argument_group(title="Main arguments", description="The number of vertices is mandatory, everything else is optional")
    solve_args = parser.add_argument_group(title="Solver options")
    constraint_args = parser.add_argument_group(
        title="Graph constraints", description="A set of pre-defined constraints for common applications, including applications from SMS papers"
    )

    main_args.add_argument("--vertices", "-v", type=int, required=True, help="number of vertices")
    main_args.add_argument("--directed", "->", action="store_true", help="search for directed graphs")
    solve_args.add_argument(
        "--all-graphs", "-a", action="store_true", help="generate all graphs (without this, the solver will exit after the first solution)"
    )
    solve_args.add_argument(
        "--hide-graphs",
        "-hg",
        action="store_true",
        help="do not display graphs (meant as a counting functionality, though the graphs still need to be enumerated)",
    )
    solve_args.add_argument(
        "--args-SMS", type=str, default="", help="command line to be appended to the call to smsg"
    )
    return parser, main_args, solve_args, constraint_args


def cnf_parser():
    parser, main_args, solve_args, constraint_args = _common_parser()
    main_args.add_argument("--cnf-file", type=str, help="store the generated encoding here")
    main_args.add_argument("--multigraph", "-m", type=int, help="search for a multigraph")
    main_args.add_argument("--underlying-graph", action="store_true", help="consider the underlying undirected graph for directed graphs")
    main_args.add_argument("--static-partition", action="store_true", help="specify a statically enforced partial vertex ordering (respected by SMS)")
    main_args.add_argument(
        "--counter", choices=["sequential", "totalizer"], default="sequential", help="the CNF encoding for cardinality constraints"
    )
    main_args.add_argument("--DEBUG", type=int, default=1, help="debug level")

    # solve options
    solve_args.add_argument(
        "--no-solve",
        action="store_true",
        help="don't run SMS, only generate the constraints and output either to stdout, or to a file specified by --cnf-file",
    )
    # number of edges
    constraint_args.add_argument("--num-edges-upp", "-E", type=int, help="upper bound on the maximum number of edges")
    constraint_args.add_argument("--num-edges-low", "-e", type=int, help="lower bound on the minimum number of edges")

    # degree restrictions
    constraint_args.add_argument("--Delta-upp", "-D", type=int, help="upper bound on the maximum degree")
    constraint_args.add_argument("--delta-low", "-d", type=int, help="lower bound on the minimum degree")
    constraint_args.add_argument("--even-degrees", action="store_true", help="all degrees should be even")
    constraint_args.add_argument("--no-subsuming-neighborhoods", action="store_true", help="ensure that N(v) ⊈ N(u) for any vertex pair u,v")
    constraint_args.add_argument(
        "--degree-partition", action="store_true", help="sort vertices by degree and only apply SMS on vertices with same degree"
    )

    # chromatic number
    constraint_args.add_argument("--chi-upp", type=int, help="upper bound on the chromatic number")
    constraint_args.add_argument("--chi-low", type=int, help="lower bound on the chromatic number (not encoded to CNF, needs SMS)")

    # cycles
    constraint_args.add_argument("--Ck-free", type=int, help="forbid the k-cycle C_k as (non-induced) subgraph")
    constraint_args.add_argument(
        "--mtf", action="store_true", help="search for maximal triangle-free graphs (where adding any edge creates a triangle)"
    )
    constraint_args.add_argument("--girth", type=int, help="lower bound on girth")
    constraint_args.add_argument("--girth-compact", type=int, help="lower bound on girth, more compact encoding")

    # ramsey theory
    constraint_args.add_argument("--alpha-upp", type=int, help="maximum size of an independent set")
    constraint_args.add_argument("--omega-upp", type=int, help="maximum size of a clique")
    constraint_args.add_argument("--ramsey", nargs=2, type=int, help="(a, w) means no independent set of size a and no clique of size w")

    # other
    constraint_args.add_argument(
        "--planar-kuratowski", "--planar", "-p", action="store_true", help="generate only planar graphs (not encoded to CNF, needs SMS)"
    )
    constraint_args.add_argument("--triangulation", action="store_true", help="ensure that the graph is a triangulation")
    constraint_args.add_argument(
        "--connectivity-low", "-c", "--kappa-low", default=0, type=int, help="lower bound on vertex connectivity"
    )  # TODO handle in SMS
    constraint_args.add_argument("--diam2-critical", action="store_true", help="assert a diameter-2-critical graph")
    constraint_args.add_argument("--color-critical", type=int, help="assert that deletion of any vertex makes the graph colorable with k-1 colors")

    constraint_args.add_argument("--fix-k-clique", type=int, help="the first k vertices are a clique (further it refines the initial partition)")

    constraint_args.add_argument("--circulant", action="store_true", help="ensure that graph is circulant and turnoff SMS")
    constraint_args.add_argument(
        "--block-circulant", type=int, help="ensure that graph is block circulant with the given number of blocks and turnoff SMS"
    )
    constraint_args.add_argument(
        "--contains-cliques", type=int, nargs=2, help="ensures that the graph contains k cliques of size l and each edge is part of such a clique"
    )
    constraint_args.add_argument("--partial-sym-break", action="store_true", help="break symmetry by considering swapping all pairs of vertices")
    constraint_args.add_argument("--bcp", action="store_true", help="apply bcp at the end of the encoding; not implemented very performant")
    constraint_args.add_argument(
        "--exclude-balanced-bipartite-graph",
        action="store_true",
        help="exclude balanced bipartite graphs (only the once passing the static symmetry breaking)",
    )

    constraint_args.add_argument("--fixed-induced-subgraph", type=str, help="file containing the fixed induced subgraph")
    constraint_args.add_argument("--fixed-induced-subgraph-line", type=int, help="choose line which is selected as induced subgraph")
    return parser


def qcir_parser():
    parser, main_args, solve_args, constraint_args = _common_parser()
    main_args.add_argument("--print-dimacs", action="store_true", help="Print output in DIMACS format assuming no quantifiers")

    # solve options
    solve_args.add_argument(
        "--print-cnf",
        type=str,
        help="don't run SMS, only generate a CNF encoding of the gate omitting the quantifiers and print it to the given file",
    )
    solve_args.add_argument("--print-qcir", type=str, help="don't run SMS, only generate a QCIR encoding of the gate and print it to the given file")
    solve_args.add_argument("--qcir-file", type=str, help="file to store the temporary qcir encoding later used by SMS")
    solve_args.add_argument("--graph6-format", action="store_true", help="output graphs in graph6 format (Warning: Relatively slow)")

    constraint_args.add_argument("--negate-output-gate", action="store_true", help="negate the output gate (but doesn't swap quantifiers)")

    # number of edges
    constraint_args.add_argument("--num-edges-upp", type=int, help="upper bound on the maximum number of edges")
    constraint_args.add_argument("--num-edges-low", type=int, help="lower bound on the minimum number of edges")

    # degree restrictions
    constraint_args.add_argument("--Delta-upp", type=int, help="upper bound on the maximum degree")
    constraint_args.add_argument("--delta-low", type=int, help="lower bound on the minimum degree")
    constraint_args.add_argument("--cubic", action="store_true", help="ensure that the graph is cubic, i.e., 3-regular")

    # cycles
    constraint_args.add_argument("--Ck-free", type=int, help="forbid the k-cycle C_k as (non-induced) subgraph")

    # treewidth
    constraint_args.add_argument(
        "--tree-width-upp-version1",
        type=int,
        help="ensure that the treewidth is at most a certain value using a compact encoding but using more variables",
    )
    constraint_args.add_argument("--tree-width-upp-version2", "--tw", type=int, help="ensure that the treewidth is at most a certain value")
    constraint_args.add_argument(
        "--tree-width-low-version1",
        type=int,
        help="ensure that the treewidth is at least a certain value using a compact encoding but using more variables",
    )
    constraint_args.add_argument("--tree-width-low-version2", type=int, help="ensure that the treewidth is at least a certain value")

    constraint_args.add_argument(
        "--tree-width-vertex-critical", "--twvc", type=int, help="ensure that deleting any vertex results in treewidth the given value - 1"
    )
    constraint_args.add_argument("--tree-width-critical", "--twc", type=int, help="ensure that every minor has treewidth given value - 1")

    # coloring
    constraint_args.add_argument("--chi-low", type=int, help="Minimum chromatic number")
    constraint_args.add_argument("--chi-upp", type=int, help="Maximum chromatic number")

    constraint_args.add_argument("--non-010", action="store_true", help="ensure that non 010 colorable")
    constraint_args.add_argument("--kochen-specker", action="store_true", help="ensure that candidate for kochen specker graph")

    constraint_args.add_argument("--non-3-edge-colorable", action="store_true", help="ensure that non 3 edge colorable")

    # side constraints
    constraint_args.add_argument("--no-subsuming-neighborhoods", action="store_true", help="ensure that no subsuming neighborhoods are present")
    constraint_args.add_argument("--mtf", action="store_true", help="ensure that maximal triangle free")
    constraint_args.add_argument("--connected-static", action="store_true", help="Static encoding for being connected")
    constraint_args.add_argument("--two-connected", action="store_true", help="deleting any vertex doesn't make the graph disconnected")

    constraint_args.add_argument(
        "--folkmann",
        type=int,
        help="ensures that each 2 coloring has a monochromatic edge and that there is no clique of size given value (some additional constraints are added)",
    )

    constraint_args.add_argument("--maximal-4-clique-free", action="store_true", help="no 4-clique and inserting any edge results in a 4-clique")

    constraint_args.add_argument("--max-independent-set", type=int, help="maximum independent set of given size")

    constraint_args.add_argument("--min-domination-number", type=int, help="lower bound on the domation number")
    constraint_args.add_argument(
        "--three-decomposition-conjecture", action="store_true", help="search for counter example to 3-decomposition conjecture"
    )
    constraint_args.add_argument("--bipartite", action="store_true", help="ensure that graph is bipartite")
    constraint_args.add_argument(
        "--domination-conjecture", action="store_true", help="ensure that resulting graph is cubic and has domination number > ceil(n/3) "
    )
    constraint_args.add_argument(
        "--min-girth-compact", type=int, help="compact encoding to ensure that the girth is at least k, i.e., no cycle with length < k"
    )

    constraint_args.add_argument("--canonical-qbf", action="store_true", help="use universal variables to ennsure that the graph is lex-minimal")
    constraint_args.add_argument("--canonical-qbf-colex", action="store_true", help="same as canonical-qbf but using colex ordering")
    return parser
