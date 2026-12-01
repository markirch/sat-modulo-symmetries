import networkx as nx
import sys
import ast
reducibles = []
for line in open(sys.argv[1]).readlines():
    g = nx.Graph()
    nums = [int(x) for x in line.split(' ') if x != '' and x != '\n']
    g.add_nodes_from(range(nums[0]))
    counter = 1
    while counter + 1 < len(nums):
        g.add_edge(nums[counter], nums[counter + 1])
        counter += 2
    reducibles.append(g)

for line in open(sys.argv[2]).readlines():
    g = nx.Graph()
    h = reducibles[int(line.split(':')[0])]
    for t in line.split(' ')[1:]:
        if t == '' or t == '\n':
            continue
        (x, y) = ast.literal_eval(t[1:])
        g.add_edge(x, y)
    if not nx.is_isomorphic(g, h):
        sys.exit(1)