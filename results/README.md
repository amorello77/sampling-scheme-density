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

Files for the settled cells and for w = 6, k = 3 are in [schemes](../schemes). Six other cells have a `this_work_scheme` value but no scheme file. Five of them only match or fall short of a published optimum. The sixth, w = 5, k = 4, σ = 2 at 145, has no published run, so that value can't be checked from this repository yet.

Bound 3 has no column, because bound 2 is higher in every cell of this table where bound 3 is above the published formula.

`best_known` does not include constructions from other papers, and in some open cells those are better. At w = 9, k = 1, σ = 3, our own version of an anchor scheme in the style of the [anti-lexicographic SUS-anchor](https://arxiv.org/abs/2606.01190) charges 11,933, against 15,513 in the published log and a lower bound of 11,814. Cells marked `optimal` are not affected, because no scheme can go below the lower bound.
