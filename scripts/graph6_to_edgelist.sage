#!/usr/bin/env sage

import argparse
import sys
from ast import literal_eval
from sage.graphs.independent_sets import IndependentSets

parser = argparse.ArgumentParser(description="Read graph6 or edge lists from standard input.")
parser.add_argument("--edges-only", action="store_true", help="omit maximal independent sets")
args = parser.parse_args()
for line in sys.stdin:
    if line.startswith("["):
        G = Graph(literal_eval(line))
    else:
        G = Graph(line)
    edgelist = "[" + ",".join(f"({u},{v})" for (u,v,_) in G.edges()) + "]"
    if args.edges_only:
        print(edgelist)
        continue
    I = IndependentSets(G, maximal=true)
    indep_list = "[" +  ",".join(("[" + ",".join(map(str, S)) + "]") for S in I) + "]"
    print(f"{edgelist};{indep_list}")
