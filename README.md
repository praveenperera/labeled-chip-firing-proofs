# Labeled Chip-Firing on Stars and the Odd Line

Proofs, independent Go verification code, CUDA search sources, and terminal permutation tables for random labeled chip-firing on star graphs ([Gonzalez-Zugasti, Lynch, and Snustad, arXiv:2510.27082](https://arxiv.org/abs/2510.27082)) and on the odd integer line ([Hopkins, McConville, and Propp, arXiv:1612.06816](https://arxiv.org/abs/1612.06816)).

Read the full preprint in [paper.pdf](paper.pdf) (source: [paper.typ](paper.typ)).

## Results

- **Star Conjecture 6.1 disproof ($m = 3$):** For three chips per branch on the $k$-star, the probability of ending at a standard Young tableau tends to $0$ as $k \to \infty$, with linearly many middle-column descents in probability. Pairwise, a nonstandard tableau beats a standard tableau for every $k \ge 3$ — starting at 9 chips ($k = 3$), where `(1,4,5),(2,3,7),(6,8,9)` beats `(1,4,7),(2,5,8),(3,6,9)` under all three natural randomization conventions (uniform vertex and subset, uniform legal move, and uniform stabilization sequence). The average-per-configuration reading remains open.
- **Figure 5 erratum (`arXiv:2510.27082`):** For $(k, m) = (2, 3)$, `[1,3,4],[2,5,6]` has `24,696` stabilization sequences and the total across all five tableaux is `181,440 = 90 × 2,016` (not `22,680` / `179,424`, which is not divisible by 90).
- **Two-column star law ($m = 2$):** Every reachable $k \times 2$ tableau with rows $(a_i, b_i)$ has exact probability $2^c / \binom{2k}{k}$, where $c = 1 + \#\{i < k : b_i < a_{i+1}\}$, making the totally sorted tableau the unique mode for every $k$. Holds identically under all three randomization protocols.
- **Odd-line unique mode ($n = 2m + 1 \ge 5$):** Under all three random firing protocols of Hopkins, McConville, and Propp, $P(\pi) - P(s_a \pi)$ equals the probability of ending at $\pi$ after a joint last separation of $\{a, a+1\}$, so the sorted permutation is the unique mode for every odd $n \ge 5$.
- **OEIS A282901 counts (`15` and `17` chips):** Exact CUDA layer search and reverse-recurrence projection closure give `a(7) = 6,941` for 15 chips (max 7 inversions) and `a(8) = 17,009` for 17 chips (max 8 inversions). Both tables are archived in `data/` with SHA-256 checksums. These two counts come from one audited CUDA implementation rather than two independent GPU solvers.

## Reproduce the CPU checks

Requires Go (stdlib only; runs in a few seconds on CPU):

```bash
chmod +x reproduce.sh
./reproduce.sh
```

This checks the SHA-256 sums of `data/`, recomputes the $m = 2$ ($k = 2..4$) and $m = 3$ ($k = 2, 3, 4$) star probabilities from first principles across all three protocols, verifies the odd-line identity for $n = 3, 5, 7$ and the central-pair construction for $m = 2..10$, tests the reverse recurrence on $n = 7, 9$, and audits all 6,941 and 17,009 terminal permutations.

GPU reproduction instructions for the CUDA layer and projection solvers are in [cuda/GPU.md](cuda/GPU.md). OEIS A282901 b-file and notes are in [oeis/](oeis/).

## License

Code is MIT; preprint text and data tables are CC-BY-4.0.
