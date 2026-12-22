# Code

`python verify.py` in the main folder runs the checking programs for you.

## Checking programs

| Program | What it checks | Needs |
|---|---|---|
| `recheck.cpp` | One scheme: that it is forward, its charged count, and its density on a random text | C++ compiler |
| `check_table.py` | The table against the schemes, the walk certificates and the formulas | numpy |
| `check_baseline.py` | The "published" columns against the authors' logs | A copy of their repository |
| `lpcheck.py` | Walk certificates for bound 2, in exact arithmetic | numpy |
| `verify_chain.py` | Bound 1, exhaustively for 109 pairs (w, k) | |
| `twist_big.py`, `verify_factor.py` | Bound 3, for given parameters | |
| `verify_confl.py` | The conflict groups behind the k = 3 results | ortools, scipy |

## Search programs

These need everything in `requirements.txt` and write to `.cache/` in the main folder. Each file starts with its usage line.

| Program | What it does |
|---|---|
| `bounds.py` | The published bound and bound 1 |
| `eqsat.py`, `tight.py` | Find schemes with every cycle at its minimum, with one exception or none. These found the k = 2 and k ≡ 1 (mod w) schemes |
| `anchors.py` | Starting schemes in the style of the anti-lexicographic SUS-anchor, with two adaptations to larger k |
| `anneal.py` | Improve a scheme by simulated annealing. The source of most 3- and 4-letter schemes |
| `cpmin.py`, `lpmaster.py` | The same task by CP-SAT, and an exact search that adds the walks of bound 2. Weaker so far |
| `ihs.py` | Exact search by conflict groups, used for k = 3 |
| `reprove.py` | Pick a smaller set of groups that still forces the bound, and prove it again |
| `cyclp2.py` | Bound 2 by linear program, using symmetry |
| `cyclp.py`, `lpcert.py` | Slower versions without symmetry, used as cross-checks |
| `famlp.py` | Bound 2 restricted to a family of cycles |
| `fwdcp.py`, `defect.py` | Direct minimisation. Much weaker, kept for comparison and shared helper functions |

## File formats

- `schemes/w{w}-k{k}-s{σ}-{charged}.json`: the offset (0 to w − 1) for each window of length w + k − 1, in base-σ order with the leftmost letter most significant. A name ending in `.gz` is the same file compressed with gzip.
- `certificates/walks-*.json`: closed walks as lists of (w+k)-mers, each with an integer weight in units of 10⁻⁹.
- `certificates/conflicts-*.json`: groups of [cycle, extra charges allowed] that cannot all hold at once.
