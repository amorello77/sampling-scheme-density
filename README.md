# Sampling scheme density

**Adam Morello** · Computational biology · Work in progress, December 2026

Exact optima and lower bounds for the density of forward sampling schemes, the family that includes minimizers. The starting point is the table of integer-programming runs published with [Kille et al. 2024](https://doi.org/10.1093/bioinformatics/btae736).

> **Status.** The schemes and certificates here can be rechecked by anyone with the programs in this repository. The proofs have not been read by an outside expert, and we have not confirmed with the authors of the original table that the bounds are new to the field.

## The problem

A sampling scheme looks at every window of w consecutive k-mers and picks one of them. Its density is the fraction of k-mers it picks over a long random text, and lower is better. In a forward scheme the picked position never moves backwards as the window slides.

For small w, k and alphabet size σ, density can be computed exactly. Two neighbouring windows form one (w+k)-mer. Call it *charged* if the two windows pick different positions. Then density is the number of charged (w+k)-mers divided by σ^(w+k). All counts below are charged (w+k)-mers.

## Results so far

The published runs left 45 cells (w, k, σ) unfinished. **Ten are now settled exactly and 35 remain open.**

| w | k | σ | Published best | Published bound | Exact optimum | What is added here |
|---:|---:|---:|---:|---:|---:|---|
| 7 | 2 | 2 | 117 | 116 | **117** | Proof of optimality |
| 8 | 2 | 2 | 208 | 207 | **208** | Proof of optimality |
| 9 | 2 | 2 | 375 | 374 | **375** | Proof of optimality |
| 10 | 2 | 2 | 690 | 687 | **688** | Better scheme and proof |
| 11 | 2 | 2 | 1,267 | 1,262 | **1,263** | Better scheme and proof |
| 12 | 2 | 2 | 4,991 | 2,343 | **2,344** | Better scheme and proof |
| 5 | 3 | 2 | 75 | 70 | **75** | Proof of optimality (by computer) |
| 4 | 5 | 3 | 6,957 | 6,563 | **6,563** | Better scheme, meets the published bound |
| 3 | 4 | 4 | 7,026 | 7,024 | **7,024** | Better scheme, meets the published bound |
| 2 | 13 | 2 | 17,490 | 17,480 | **17,480** | Better scheme, meets the published bound |

"Published best" is the best scheme in the authors' solver logs. It is not a survey of every known construction. Those ten runs stopped before finishing, so a large gap such as 4,991 to 2,344 mostly reflects an early stop. One cell with no published run, w = 6, k = 7, σ = 2, is also settled, at 1,892.

Three lower bounds are described in [docs/bounds.md](docs/bounds.md):

| Bound | Applies to | Standing |
|---|---|---|
| 1. Neighbouring cycles conflict | every k that is not 1 mod w | Written proof, plus an exhaustive check of 109 pairs (w, k) |
| 2. Splitting cycles | any w, k, σ, through a linear program | Written argument, plus an exact certificate for each of 14 cells |
| 3. A formula for k = 3 | σ = 2 and odd w | **Checked by computer for odd w from 5 to 37. No written proof yet** |

The full table, with every bound for all 111 cells, is [results/record_table.csv](results/record_table.csv). Its columns are explained in [results/README.md](results/README.md).

### What this does not show

- These are small cases, and most of the gains in density are tiny. Nothing here shows that a read mapper or other real tool would run faster.
- The results cover forward schemes only. Local schemes, a wider family, can go lower.

## Check it yourself

You need Python 3 and a C++ compiler. The quick run takes well under a minute.

```sh
pip install -r requirements.txt
python verify.py          # schemes, table, walk certificates, bounds 1 and 3
python verify.py --full   # also re-proves the k = 3 results, a few minutes in total
```

To compare the "published" columns with the authors' own logs:

```sh
git clone https://github.com/treangenlab/sampling-scheme-analysis
python code/check_baseline.py sampling-scheme-analysis
```

## What is in here

| Path | Contents |
|---|---|
| [results/](results) | The table of all cells |
| [schemes/](schemes) | The 12 schemes found here, as explicit lists |
| [certificates/](certificates) | Data that proves the lower bounds without rerunning the search |
| [docs/bounds.md](docs/bounds.md) | Statements and proofs of the bounds |
| [code/](code) | Checking programs and search programs |

## Still open

- **w = 6, k = 3, σ = 2** lies between 126 and 128, and **w = 4, k = 6, σ = 2** is 320 or 321.
- **k = 2, σ = 2.** The optimum is exactly one more than the published bound for every w from 3 to 12. One more is proved as a lower limit for every w ≥ 3. That it is always reached is only a pattern so far.
- **σ = 3 or 4 with k = 2** has the widest gaps, such as 1,654 to 2,245 at w = 6, σ = 3. Better schemes are the likeliest progress there.
- **Bound 3** needs a written proof.

## Methods and credit

Adam Morello directed this work. Claude assisted with the mathematics, programming, search, verification and writing. The published values come from the [code and solver logs](https://github.com/treangenlab/sampling-scheme-analysis) of Kille et al. See [SOURCES.md](SOURCES.md).

No license has been chosen for this repository yet.
