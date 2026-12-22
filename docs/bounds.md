# Three lower bounds

Bounds 1 and 2 have written arguments below. **Bound 3 has only been checked by computer.** None of this has been reviewed by an outside expert, and we have not confirmed that any of it is new.

## Setup

A forward scheme gives each window of w + k − 1 letters an offset f from 0 to w − 1. As the text moves on by one letter, the sampled position is the window's start plus f, and it never decreases. Each step from one window to the next is a (w+k)-mer. The step is *charged* if the sampled position changes. If it is not charged, f falls by exactly one. If it is charged, the position advances by at most w.

Write n = w + k = qw + r with 1 ≤ r ≤ w. All bounds count charged (w+k)-mers. Divide by σ^n for density.

A circular word that is not a repetition of a shorter one, with length d dividing n, gives a closed cycle of d distinct (w+k)-mers. At least ⌈d/w⌉ of them are charged. Adding this over all such cycles gives the published cycle count, written G(w, k) here. The published bound is this count, or the count for the next larger k ≡ 1 (mod w) scaled to the same denominator, whichever is higher.

## Bound 1: neighbouring cycles conflict

**Claim.** If r ≥ 2, that is, if k is not 1 mod w, every forward scheme charges at least

$$G(w,k) + \binom{\sigma}{2}\left\lfloor \frac{n-1}{w-r+2} \right\rfloor .$$

**Proof.** Call a cycle of length n *tight* if it has exactly q + 1 charged steps, the fewest possible. For a = 1, …, n − 1, let C(a) be the cycle of the circular word 0^a 1^(n−a). We show that no w − r + 2 consecutive C(a) are all tight.

1. Define the slack of a charged step as w minus its advance, which is never negative. Going once around C(a), the sampled position advances by n in total, so a tight cycle has total slack (q + 1)w − n = w − r.
2. Let U(a) = 0^a 1^(n−1−a) and V(a) = 1^(n−1−a) 0^a. Both windows lie on C(a) and on C(a+1).
3. Let A(a) be the slack on the path from U(a) to V(a), which has a steps and lies on C(a+1). Let B(a) be the slack on the path from V(a) to U(a), which has n − 1 − a steps and lies on C(a).
4. Joined together, these two paths form a closed walk of n − 1 = qw + r − 1 steps, so A(a) + B(a) ≡ w − r + 1 (mod w). If C(a) and C(a+1) are both tight, then A(a) and B(a) are each between 0 and w − r. Since r ≥ 2, their sum must be exactly w − r + 1.
5. The path for A(a−1) and the path for B(a) are disjoint parts of C(a). If C(a) is tight, A(a−1) + B(a) ≤ w − r. With step 4, A(a) ≥ A(a−1) + 1 whenever C(a) and C(a+1) are both tight.
6. Suppose C(b), …, C(b + w − r + 1) are all tight. Start from A(b−1) ≥ 0 and apply step 5 for a = b, …, b + w − r. This gives A(b + w − r) ≥ w − r + 1. That path lies on the tight cycle C(b + w − r + 1), whose total slack is only w − r. This is a contradiction.

So each disjoint block of w − r + 2 of these cycles contains at least one that is not tight, which adds one charge. The n − 1 cycles contain ⌊(n−1)/(w−r+2)⌋ such blocks. The same holds for every pair of letters, and different pairs use different cycles. ∎

**Check.** `code/verify_chain.py` tests the block claim exhaustively for the 109 pairs with 2 ≤ w ≤ 9, 2 ≤ k ≤ 18 and k not 1 mod w. It also finds that blocks one cycle shorter can all be tight, so this block length cannot be improved.

For σ = 2 and k = 2 the extra term is 1 for every w ≥ 3.

## Bound 2: splitting cycles

**Claim.** Choose closed walks c in the graph whose steps are (w+k)-mers, with weights λ(c) ≥ 0, so that the total weighted use of each (w+k)-mer is at most 1. Then every forward scheme charges at least

$$\sum_{c} \lambda_c \left\lceil \frac{|c|}{w} \right\rceil .$$

**Proof.** Along a run of uncharged steps, f falls by one each time, so at most w − 1 uncharged steps can come in a row. A closed walk returns to its starting f, so it also has at least one charged step. A closed walk of length L therefore has at least ⌈L/w⌉ charged steps, counted with repetition. Multiply by λ(c) and add over all walks. Each charged (w+k)-mer is counted with total weight at most 1. ∎

The published count uses only the rotation cycles, each with weight 1. Walks one step longer than a multiple of w gain the most from rounding up. A linear program finds good weights (`code/cyclp2.py`).

**Certificates.** `certificates/walks-*.json` lists the walks and integer weights for 14 cells. `code/lpcheck.py` checks them in exact arithmetic without a solver. Each walk stands for its average over all letter permutations and reversal.

**Ceiling.** By [Mykkeltveit 1972](https://doi.org/10.1016/0095-8956%2872%2990006-8), a set with one (w+k)-mer per rotation class can hit every cycle. The weights then add up to at most the number of rotation classes. For k ≤ w, this keeps any bound of this kind below about 1 + (k − 1)/(2w) times the published one.

## Bound 3: k = 3 and odd w (no written proof)

**Observation.** For σ = 2, k = 3 and every odd w from 5 to 37, every forward scheme charges at least

$$G(w,3) + \frac{w+5}{2} .$$

For each of those w this follows from bound 2, because a program builds the walks and counts their charges. What is missing is a proof that the same count holds for every odd w.

**Construction.** Take words of length n = w + 3 whose letters in even positions, and separately in odd positions, form at most one block of 0s and one block of 1s around the circle. Rotation splits this family into the usual cycles. A second map splits the same family into other closed walks: it continues a word with period n − 2 instead of n, and swaps the two letters of a class whenever the ends of that class disagree. The second split has walk lengths that round up better.

**Check.** `code/twist_big.py` confirms for each w that both maps permute the family, and that the gain is (w + 5)/2.

From w = 7 on, G(w, 3) is the published bound itself. The gain is small, and where the linear program of bound 2 can run it gives more, such as 215 against 213 at w = 7.

**More general form.** The same construction can be tried for any σ and any divisor d of n with d < k. In every tested case with k < w, the gain was

$$\frac{\sigma^{d}(\sigma-1)}{2}\left(1 + \frac{(d-1)(\sigma-1)}{2}\left(\frac{n}{d}-1\right)\right).$$

`code/verify_factor.py` runs these tests.

## Exact search for k = 3

For σ = 2 the optimum is 75 at w = 5, and between 126 and 128 at w = 6. These come from `code/ihs.py`:

1. Count a scheme's charges as the published minimum on each cycle plus extra charges, called exceptions.
2. A SAT solver tests whether a given set of exceptions is possible. Each refusal is cut down to a small group of cycles that cannot all have so few charges.
3. A second solver finds the fewest exceptions that satisfy every group found so far. That total is a valid lower bound at every stage.

At w = 5, 343 groups force at least 75 charges. At w = 6, 687 groups force at least 126. They are saved in `certificates/conflicts-*.json` as [cycle, exceptions allowed]. `code/verify_confl.py` re-proves every group with a different solver and a different encoding, then solves the final counting step again with a third solver, in floating-point arithmetic. This is a computer proof that depends on those solvers being correct.
