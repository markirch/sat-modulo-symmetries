import sys
import ast

def is_complete_bipartite(n, edges):
    """
    n: natural number (vertices are 0..n-1)
    edges: iterable of (u, v) tuples
    """
    edges = {tuple(sorted((u, v))) for u, v in edges}  # normalize

    # Build adjacency list
    adj = [set() for _ in range(n)]
    for u, v in edges:
        if u == v:  # no loops allowed
            return False
        adj[u].add(v)
        adj[v].add(u)

    # Find a partition: start with vertex 0
    if n == 0:
        return True

    A, B = set([0]), set()
    # Put neighbors of 0 in B, and all others in A tentatively
    for v in range(1, n):
        if v in adj[0]:
            B.add(v)
        else:
            A.add(v)

    # Now verify: no edges inside A or inside B
    for u, v in edges:
        if (u in A and v in A) or (u in B and v in B):
            return False

    # Expected edges = A × B
    expected_edge_count = len(A) * len(B)
    if expected_edge_count != len(edges):
        return False

    # Check all required edges exist
    for u in A:
        if adj[u] != B:
            return False
    for v in B:
        if adj[v] != A:
            return False

    return True

n = int(sys.argv[1])
for line in open(sys.argv[2]).readlines():
    edges = [ast.literal_eval(x) for x in line.split(' ') if x != '' and x != '\n']
    if edges != []:
        if not is_complete_bipartite(n, edges):
            sys.exit(1)