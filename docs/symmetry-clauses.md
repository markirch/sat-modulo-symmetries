# Explanation of Symmetry Breaking Clauses in JSON Format

The `sym_clauses` field contains a list of symmetry breaking clauses with additional metadata for verification purposes.

Each entry in the list is a tuple consisting of two elements:
1. **Clause**: A list of literals, where each literal is represented as a 3-tuple `[sign, u, v]`
   - `sign`: Integer indicating the polarity of the literal (1 for positive, -1 for negative)
   - `u`, `v`: Vertex indices defining the edge variable (not converted to a single integer, but kept explicit)
2. **Permutation**: A list of integers representing the vertex permutation that generated this clause

### Example

```json
{
  "sym_clauses": [
    [ [ [-1,0,1], [1,0,2] ], [0,2,1,3,4] ],
    [ [ [-1,0,2], [1,0,3] ], [0,1,3,2,4] ]
  ]
}
```

In the first entry:
- Clause: Two literals—edge (0,1) negated and edge (0,2) positive
- Permutation: [0,2,1,3,4] (vertex 1 and 2 are swapped)

## Verifying a witness file

Generate JSON witnesses and check them using the same vertex count and ordering as the solver run.

```bash
smsg -v 5 -a --hide-graphs --cutoff 0 --sym-break-clauses witnesses.json
python -m pysms.sym_clause_checker --vertices 5 --filename witnesses.json
```

For directed graphs, pass `--directed` to both commands. For column-wise ordering on undirected graphs, pass `--colex-ordering` to both. The checker accepts JSON only. For each clause, it verifies that the supplied permutation makes every graph falsifying the clause strictly smaller in the selected order. A failure reports the index of the witness and exits with status 1.
