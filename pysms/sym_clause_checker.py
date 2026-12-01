"""Verify SMS JSON symmetry clauses against their permutation witnesses."""

import argparse
import json
from itertools import combinations
from pathlib import Path


def edge_order(vertices, directed, colex):
    if colex:
        return [(u, v) for v in range(vertices) for u in range(v)]
    if directed:
        order = []
        for u in range(vertices):
            order.extend((u, v) for v in range(u + 1, vertices))
            order.extend((v, u) for v in range(u + 1, vertices))
        return order
    return list(combinations(range(vertices), 2))


def check_witness(entry, vertices, order, directed):
    if not isinstance(entry, list) or len(entry) != 2:
        raise ValueError("expected [clause, permutation]")
    clause, perm = entry
    if (not isinstance(perm, list) or any(type(v) is not int for v in perm)
            or sorted(perm) != list(range(vertices))):
        raise ValueError("invalid permutation")
    if not isinstance(clause, list) or not clause:
        raise ValueError("expected a nonempty clause")

    def edge(u, v):
        return (u, v) if directed or u < v else (v, u)

    # Every graph falsifying the clause has these fixed edge values.
    values = {}
    for literal in clause:
        if (not isinstance(literal, list) or len(literal) != 3
                or any(type(x) is not int for x in literal)):
            raise ValueError("expected an integer triple [sign, u, v]")
        sign, u, v = literal
        if sign not in (-1, 1) or not (0 <= u < vertices and 0 <= v < vertices) or u == v:
            raise ValueError(f"invalid edge literal {literal}")
        key = edge(u, v)
        if values.setdefault(key, sign == -1) != (sign == -1):
            raise ValueError("clause contains opposite literals for the same edge")

    # A witness must make the permuted graph strictly smaller for every
    # completion. Once a comparison is strictly greater it is proved; only
    # completions with an equal prefix need to be considered further.
    for original in order:
        u, v = original
        mapped = edge(perm[u], perm[v])
        if mapped == original:
            continue
        left, right = values.get(original), values.get(mapped)
        if left is not True and right is not False:
            raise ValueError("a completion can be smaller than its permutation")
        if left is True and right is False:
            return
        if left is True:
            values[mapped] = True
        else:
            values[original] = False
    raise ValueError("a completion can equal its permutation")


def verify(document, vertices, directed=False, colex=False):
    if vertices < 0 or (directed and colex):
        raise ValueError("choose a nonnegative vertex count and a supported edge ordering")
    if not isinstance(document, dict) or not isinstance(document.get("sym_clauses"), list):
        raise ValueError("expected a JSON object with a sym_clauses array")
    order = edge_order(vertices, directed, colex)
    for index, entry in enumerate(document["sym_clauses"]):
        try:
            check_witness(entry, vertices, order, directed)
        except ValueError as exc:
            raise ValueError(f"sym_clauses[{index}]: {exc}") from exc
    return len(document["sym_clauses"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vertices", required=True, type=int)
    parser.add_argument("--filename", required=True, type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--directed", action="store_true")
    modes.add_argument("--colex-ordering", action="store_true")
    args = parser.parse_args()
    try:
        with args.filename.open(encoding="utf-8") as source:
            count = verify(json.load(source), args.vertices, args.directed, args.colex_ordering)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{args.filename}: {exc}\n")
    print(f"Verified {count} symmetry clauses.")


if __name__ == "__main__":
    main()
