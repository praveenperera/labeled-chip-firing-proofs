# OEIS A282901 Submission Notes

**Important OEIS policy note:** OEIS forbids AI-authored and automated submissions. Review the code, output tables, and verification results yourself before submitting under your own OEIS account.

## Sequence details

- **A-number:** A282901 ("Number of permutations of {1, ..., 2n+1} reachable by labeled chip-firing starting from all chips at the origin")
- **Current OEIS data:** `1, 3, 12, 54, 232` (`n = 0..4`)
- **Proposed extension:** `819, 2555, 6941, 17009` (`n = 5..8`, corresponding to 11, 13, 15, and 17 chips)

## Suggested DATA line

```
1, 3, 12, 54, 232, 819, 2555, 6941, 17009
```

## Suggested COMMENTS addition

```
a(5) = 819 and a(6) = 2555 were independently verified via WarpSpec and exact Rust/CUDA enumeration (previously staged in Zenodo record 21943838).
a(7) = 6941 (15 chips, max 7 inversions; inversion histogram 1, 14, 102, 501, 1601, 2284, 1712, 726) and a(8) = 17009 (17 chips, max 8 inversions; inversion histogram 1, 16, 133, 749, 2814, 4810, 4471, 2886, 1129) were computed by exact collision-free CUDA layer search and reverse-recurrence projection closure.
```

## Suggested LINKS addition (replace with Zenodo DOI after release)

```
Praveen Perera, <a href="https://github.com/praveenperera/labeled-chip-firing-proofs">Code, proofs, and complete terminal permutation lists for n = 7, 8</a>, 2026.
```

## Pre-submission checklist

1. Publish the GitHub release and connect Zenodo to obtain the permanent DOI.
2. Run `./reproduce.sh` to verify all 6,941 (`n=7`) and 17,009 (`n=8`) permutations pass integrity, Lemma 12, HMP add-a-chip, reflection, and left-weak-order closure checks.
3. Optional belt-and-suspenders check: `a(7)` and `a(8)` currently come from one audited custom CUDA implementation (zero bugs found in independent line-by-line audit, zero false positives/negatives on `n=3, 4` brute-force tests); if you want two independent implementations for `a(7)`, run a CPU Rust check on 15 chips before submitting.
