# Sources

The papers below were read through automatic summaries of their text, not in full. Check the exact wording before quoting them.

- [Kille et al. 2024](https://doi.org/10.1093/bioinformatics/btae736), "A near-tight lower bound on the density of forward sampling schemes": the published bound, the conjecture that it is met whenever k ≡ 1 (mod w), and the integer program.
- [treangenlab/sampling-scheme-analysis](https://github.com/treangenlab/sampling-scheme-analysis): the authors' code and Gurobi logs. Every "published" number here comes from `fwd/logs`, compared at commit `0552731d615e9d8349cbf7ce6df1467646a847b0`. The logs are not copied into this repository.
- [Shur 2026](https://doi.org/10.64898/2026.01.25.701585): optimal minimizers, a narrower class of scheme, for small k. It lists tighter lower bounds as an open problem.
- [Shur 2025](https://arxiv.org/abs/2506.05277): theory of minimum-density minimizers.
- [The anti-lexicographic SUS-anchor, 2026](https://arxiv.org/abs/2606.01190): a near-optimal k = 1 scheme. Our own version of it, adapted to larger k, is the starting point for most of the 3- and 4-letter schemes here.
- [Mykkeltveit 1972](https://doi.org/10.1016/0095-8956%2872%2990006-8): a set with one (w+k)-mer per rotation class can hit every cycle.
