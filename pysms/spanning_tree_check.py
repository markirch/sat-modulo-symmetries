import sys
import ast
def spanning_tree_degree_sets(n, edges):
    """
    n: number of vertices (0..n-1)
    edges: iterable of (u, v) pairs

    Returns:
        (degree1_set, degree2_set) if edges form a spanning tree,
        otherwise None.
    """
    # Normalize edges
    edges = {tuple(sorted((u, v))) for u, v in edges}

    # Condition 1: must have exactly n-1 edges
    if len(edges) != n - 1:
        return None

    # Build adjacency list
    adj = [[] for _ in range(n)]
    for u, v in edges:
        if u == v:  # no loops allowed
            return None
        adj[u].append(v)
        adj[v].append(u)

    # Condition 2 & 3: check connectivity (acyclic follows from edge count)
    visited = set()
    stack = [0]

    while stack:
        u = stack.pop()
        if u in visited:
            continue
        visited.add(u)
        for v in adj[u]:
            if v not in visited:
                stack.append(v)

    if len(visited) != n:
        sys.exit(1)

    # Compute degree sets
    degree1 = {v for v in range(n) if len(adj[v]) == 1}
    degree2 = {v for v in range(n) if len(adj[v]) == 2}

    return degree1, degree2

n = int(sys.argv[1])
for line in open(sys.argv[2]).readlines():
    branch = []
    one_two_pairs = set()
    for x in line.split(' '):
        if x == '' or x == '\n':
            continue
        if x[0] == '-':
            branch.append(ast.literal_eval(x[1:]))
        else:
            a, b = ast.literal_eval(x)
            smaller = min(a, b)
            bigger = max(a, b)
            one_two_pairs.add((smaller, bigger))
    degree_1, degree_2 = spanning_tree_degree_sets(n, branch)
    counter = 0
    for x in degree_1:
        for y in degree_2:
            if (y, x) in one_two_pairs or (x, y) in one_two_pairs:
                continue
            if (x, y) in branch or (y, x) in branch:
                counter += 1
                continue
            sys.exit(1)

    if len(degree_1) * len(degree_2) != len(one_two_pairs) + counter:
        sys.exit(1)