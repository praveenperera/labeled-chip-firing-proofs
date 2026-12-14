# GPU counts for 15 and 17 chips

All search steps run on an NVIDIA GPU (tested on an RTX 5090, 32 GB VRAM). The Rust driver requires `--gpu`. The CUDA device generates successors, tests full keys, computes reflection orbits, extracts terminal words and counts inversions. The host launches kernels, checks error flags and moves data to files. There is no CPU search fallback.

## Reproduction

Use an empty working directory. Set `P` to the `cuda/` directory containing this file. Build each target with `CUDA_ARCH=sm_120 "$P/build-gpu.sh" <target>` (adjust `CUDA_ARCH` for your GPU; requires `nvcc` and `rustc`). Then run the corresponding command below in that working directory.

| Target | Queued command | Output |
|---|---|---|
| layers | `./layers-gpu --gpu` | All 15 terminal permutations in cuda15-permutations.tsv |
| extend | `./extend-gpu --gpu` | All extensions by two labels after stabilization in cuda17-permutations.tsv |
| seed13 | `./seed13-gpu --gpu` | Input cuda13-permutations.tsv for four |
| four | `./four-gpu --gpu` | Four late labels plus the two-label extensions in four17-permutations.tsv |
| cut15 | `./cut15-gpu --gpu` | Intermediate 15-chip frontiers for early, in seed15-K.bin |
| early | `env CUT=108 OUTPUT_PATH=cut108.tsv ./early-gpu --gpu` | Lower bound after releasing two labels at layer 108, including four17 |
| early | `env CUT=102 PREVIOUS=cut108.tsv OUTPUT_PATH=cut102.tsv ./early-gpu --gpu` | Earlier release plus cut108 |
| color | `env ORDER=1 LIST=single.list ./color-gpu --gpu` | Binary projections, one file per cut set |
| color | `env ORDER=2 LIST=pairs.list ./color-gpu --gpu` | Ternary projections |
| color | `env ORDER=3 LIST=triples.list ./color-gpu --gpu` | Four-color projections |
| bounds | `env LOWER=cut102.tsv MANIFEST=round3.manifest MISSING=round3.list ./bounds-gpu --gpu` | Candidate counts and the remaining cut sets |

The manifest contains one file name per line from `printf '%s\n' color-*.bin`. The pilot also ran one pair and one triple before the batches. The color runner skips already written projections, so use only completed files on a restart. To run only selected cut sets, omit ORDER and give LIST as a file of hexadecimal masks. Bit zero denotes the cut after label 1. For the 17-chip direct WarpSpec experiment, Late.tla and LateBase.tla use m8.cfg. Labels 1 and 17 join after the inner 15 stabilize by pairs. Both models use two words. Their count difference is a search observation only.

## Key representation and completeness

In the TSV files the first column gives the inversion count. The second column lists labels in spatial order, using a through h for labels 10 through 17. File order is unspecified. A state is a word of positions in label order. All positions start at the middle of the interval. A firing increases the sum of squared displacements by two, so a state cannot recur at a different depth. Only two layers need device memory. A zero slot is empty. The origin state has a nonzero key. The slot lookup compares all bits even when the hash matches. Excess probes, frontier overflow, premature stability and invalid terminal positions stop the calculation.

For 15 chips a nibble per label suffices. Reversing both the labels and the line sends a legal move to a legal move and preserves inversions. Store the lesser of the two words. An orbit contributes two states unless it is fixed by reflection. The terminal kernel explicitly emits both words of each nonfixed orbit. The sum of squares 1² through 7² gives 140 firings. These facts give the full labeled count from the layer search in layers.cu.

For 17 chips the sum of shifted coordinates is 136. Store the 16 nibbles for all labels except 9 and recover the omitted coordinate by subtraction. Positions 1 through 15 encode directly. At endpoint 0 only labels 1 and 2 can occur, and at 16 only 16 and 17, by HMP Lemma 12. Thus a zero nibble represents the left endpoint in the low half and the right endpoint in the high half. A full key cannot be zero. Only the inner 15 sites can fire. The sum of squares 1² through 8² gives 204 firings.

## Safe reductions

At any reachable state where two consecutive values occur in reverse spatial order, one can exchange the values. From their last meeting through this state no firing used them both. The exchange preserves comparisons against all other labels. At a terminal this gives a downward closure under adjacent-value inversions.

If two current words differ by one such exchange, retain the more inverted one. Follow any continuation of the less inverted one with their roles exchanged until the pair meets. The configurations then coincide. If they never meet, the two endpoints differ by a single inversion which can be removed at the end. A chain of deletions terminates because each retained replacement strictly increases inversions. The full downward closure at the end therefore recovers all terminals of the unpruned search. This argument applies to the unrestricted search and produces valid lower bounds from restricted sets of starts. The reduced run logs count retained states, not the full graph.

A dormant chip stays at the center while other labels fire. Inserting two such chips in a 15-label position word gives valid 17-label states. It is enough for a lower bound to insert them only in gaps where moving them past a neighbor does not immediately add an inversion. The early runs also take the union with previously reached terminals and then close downward. Only the final union is counted.

## Projection bounds

A partition into consecutive blocks of labels gives ordered colors. A firing of two equal colors sends one of that color each way. Every colored path lifts to a labeled one by choosing matching labels at each step. Within each color the terminal labels can be sorted by consecutive-value inversion removal. Therefore each sorted expansion of a reachable color word is itself reachable. Conversely each labeled path projects to any such coloring.

The color kernel stores sorted coordinates within each color. For a firing, the left-moving chip is the first at its site in that color and the right-moving chip is the last. The resulting coordinates stay sorted. All color pairs are covered, including two occurrences in one color. This searches the full quotient, without using the dormant-chip restriction or dominance pruning.

The bound kernel grows chains of sets of positions for the first k labels, adding one position at each step. Every reachable permutation must pass every computed projection of that chain. Checking a cut set means testing the tuple of its prefix sets for membership in the corresponding colored terminal list. Reflection supplies the reversed cut sets. The surviving full chains are an upper bound. The explicitly reached lower list and sorted expansions give a lower bound. A permutation is determined for membership by the cuts between consecutive values that occur in reverse order. These are its inverse descents. The remaining minimal missing permutations identify cut sets for more exact tests.

## Refining the bounds

The first focused round uses the minimal missing cut sets from round3.list. Use the following commands inside high-priority queued jobs, each with its own timeout. The color job stops between masks. The completed projections in the evidence directory are inputs to later commands. Preserve the manifests since which masks finish before timeout depends on the device.

```sh
timeout -k 5s 1450s env PRIORITIZE=round3.list WIDTH=4 LIST=selected4.list BUDGET=1320 ./color-gpu --gpu
printf '%s\n' color-*.bin >ready4.manifest
timeout -k 5s 90s env PENDING=ready4.bin EXPORT=ready4.tsv MANIFEST=ready4.manifest LOWER=cut102.tsv MISSING=ready4.list ./bounds-gpu --gpu
timeout -k 5s 210s env ORDER=2 STOP=142 INPUT=ready4.bin OUTPUT=back2b.bin ./back-gpu --gpu
timeout -k 3s 45s env LOWER=ready4.tsv INPUT=ready4.bin STATUS=back2b.bin EXPORT=combined2b.tsv PENDING=combined2b.bin ./combine-gpu --gpu
```

The current bounds target closes the lower set downward and optionally outputs both that set and the remaining candidates, one word per reflection orbit in the latter. The original round3 was before the export and closure additions.

### Reverse search

This works at any intermediate layer. Given a position vector in increasing label order, cut at every strict decrease. Within each block the positions are sorted. Reachability of the vector is equivalent to reachability with these blocks as colors. A possible last firing produced one chip at x−1 and another at x+1 in nondecreasing color order. Recover its predecessor by moving the last chip at x−1 in the first block and the first chip at x+1 in the second block to x. The two blocks may coincide. The result is sorted in each original block. Every colored predecessor has such a sorted expansion and it is reachable if the colored predecessor is. Conversely a firing from this expansion gives the desired labeled word. Thus testing these predecessors is sufficient. Recomputing the cuts can only delete some of the old cuts.

The reverse runner first builds a table for all colorings with ORDER cuts at layers STOP through 203. It stores full position vectors after sorting each block and taking reflection orbits. The vectors need no cut tags since they are reachable as labeled vectors. The table is complete for words with at most ORDER strict decreases. Any smaller set of cuts may be extended to exactly ORDER without changing the sorted vector. Any other word must pass all ORDER-cut projections taken from its decreases. A failed test rules the word out. The runner descends from the pending terminals one layer at a time, retaining only undecided words. A capacity stop discards the entire unfinished layer and marks every still-open state in the preceding layer unknown.

The upward pass assigns each parent one of three values. A known reachable predecessor proves the parent reachable. If all predecessors are impossible, the parent is impossible. Otherwise the parent stays open. The status file has a 32-bit integer per input orbit in the same order, zero for impossible, one for open, two for reachable. Keep both files from the same run. The combine target adds paths down the weak order from positives and rules out any candidate above a negative. It outputs an updated TSV lower set and a binary pending set. A nonempty pending set means the resulting interval is a bound.

### Full 17-chip result

Use deep after back and combine. A preliminary attempt to keep layers 112 through 203 in a single table exceeded the probe limit. The successful first pass used layers 142 through 203. The deep target applies the same recurrence down to layer one with smaller windows of two-cut projections. For each parent it saves a bit if it finds an immediate predecessor in the exact table before that window is discarded. This avoids keeping all the color tables live. The last pass reached zero undecided words at layer one. Of the 1,357 unsettled permutations after the first pass, 43 were reachable and 1,314 impossible. The final bounds are both 17,009.

```sh
timeout -k 5s 300s env ORDER=2 STOP=1 INPUT=combined2b.bin OUTPUT=deep.bin ./deep-gpu --gpu
timeout -k 5s 30s env LOWER=combined2b.tsv INPUT=combined2b.bin STATUS=deep.bin EXPORT=final17.tsv PENDING=final17.bin ./combine-gpu --gpu
```

A final pending file of zero bytes and flags=0 with equal lower and upper totals indicates a complete result. Do not identify an interrupted pass with a negative result. The original job specs and the complete mask list used by the run are in the evidence directory. To reconstruct just those masks in an empty directory, use the saved ready4.manifest with the color target. Strip the prefix color- and suffix .bin for LIST. Set BUDGET for each queued run and resume the list with a new job if needed. These exact projections determine the bound inputs regardless of the order in which they are computed.

### Star with three chips per branch

Build the star target. Submit these invocations separately through the same GPU queue.

```sh
timeout -k 5s 90s env FIVE=1 ./star-gpu --gpu
timeout -k 5s 350s env SIX=1 ./star-gpu --gpu
```

The first command gives k=3,4,5. The second gives the elementary count breakdown at k=3 and the law at k=6. The output for k≤5 uses hexadecimal labels in row order. For k=6 the key stores the first column as an 18-bit set and the six middle labels in five bits each. The first and last columns are increasing, so the remaining labels determine the last column uniquely. The program prints the corresponding rows of each extremal k=6 tableau. All hash matches compare complete keys.

The code enumerates the first two ordered k-subsets, the set S of branches that return early, the third center k-subset and the omitted chip in each remaining triple. For s early branches let Wₛ be binomial(k,s) times binomial(k+s,k) times 3^(k−s). Each outcome contributes lcm(W₀,…,Wₖ)/Wₛ units. The common denominator is the multinomial (3k)!/(k!)³ times k+1 times the same lcm. Later moves are deterministic for the final labels. The first run enumerated the first two lists directly. The current target also uses the two-column folding identity to sum equivalent orientations of the first two lists. Keep the smaller of each pair in the first list and multiply by two for the initial choice and for every boundary where the larger entry is smaller than the next smaller entry. The k=6 run used this reduction. It preserves the full sum since later operations depend only on the unordered pair at each branch.
