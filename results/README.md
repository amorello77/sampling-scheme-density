# The table

`record_table.csv` has one row per cell (w, k, σ): the 105 forward-scheme cells in the published Gurobi logs, plus six with no published run. All counts are charged (w+k)-mers out of `contexts` = σ^(w+k). An empty field means there is no value.

| Column | Meaning |
|---|---|
| `published_status` | How the published run ended |
| `published_best` | Best scheme in the published log |
| `solver_bound` | Gurobi's lower bound in that log, rounded up |
| `kille_bound` | The published formula |
| `chain_bound` | Bound 1, or the published formula if that is higher |
| `cycle_splitting_bound` | Bound 2, for the cells with a certificate |
| `exact_search_bound` | Lower bound from the exact search for k = 3 |
| `this_work_scheme` | Best scheme found in this work. It can be worse than the published one |
| `best_known` | Lowest scheme count in the published logs or found here. **Not a survey of the literature**, see below |
| `best_lower` | Highest lower bound |
| `status_now` | `optimal` if the last two agree, otherwise `open` |

The [schemes](../schemes) folder has a file for every scheme that beats or settles a published result, and for the cells with no published scheme. Five other cells have a `this_work_scheme` value but no file, because it only matches or falls short of a published optimum.

Bound 3 has no column, because bound 2 is higher in every cell of this table where bound 3 is above the published formula.

`best_known` does not survey constructions from other papers, which may be better in open cells. The one outside construction compared so far is an anchor in the style of the [anti-lexicographic SUS-anchor](https://arxiv.org/abs/2606.01190), and no cell has a `best_known` value above it. Cells marked `optimal` are not affected, because no scheme can go below the lower bound.
