package main

import (
	"fmt"
	"math/big"
	"sort"
	"strings"
)

// Literal first-principles simulation of labeled chip-firing on instar(k) starting from km chips at center.
// No folding or phase-reduction assumptions: explores the full labeled configuration DAG from the state after
// the first 2 forced center moves (or from the very start for small cases) using exact big.Rat arithmetic.

type Config struct {
	// For k <= 4, m <= 3: km <= 12 chips, labeled 1..km.
	// Store position of each chip: 0 = center, (b*4 + d) where b in 0..k-1, d in 1..m.
	pos [12]uint8
}

func simulateStar(k, m int) {
	n := k * m
	// All legal moves from a state:
	// - center (pos == 0): if count >= k, any k-subset of chips at center sends sorted chips to (b,1) for b=0..k-1
	// - branch vertex (b,d) for b in 0..k-1, d in 1..m-1: if count >= 2, any 2-subset sends min to (b,d-1) [or 0 if d==1] and max to (b,d+1)

	type Move struct {
		vertex int // 0 = center, else 1 + b*m + (d-1)
		next   Config
	}

	getMoves := func(c Config) (moves []Move, numReadyVertices int, vertexMoveCounts map[int]int) {
		// Group chips by vertex
		var atCenter []int
		atBranch := make([][][]int, k)
		for b := 0; b < k; b++ {
			atBranch[b] = make([][]int, m+1)
		}
		for chip := 0; chip < n; chip++ {
			p := int(c.pos[chip])
			if p == 0 {
				atCenter = append(atCenter, chip)
			} else {
				b := (p - 1) / m
				d := (p-1)%m + 1
				atBranch[b][d] = append(atBranch[b][d], chip)
			}
		}

		vertexMoveCounts = make(map[int]int)

		// Center moves
		if len(atCenter) >= k {
			numReadyVertices++
			// Generate all k-subsets of atCenter (already sorted since chip iterates 0..n-1)
			var comb func(start int, chosen []int)
			comb = func(start int, chosen []int) {
				if len(chosen) == k {
					nc := c
					for b, ch := range chosen {
						nc.pos[ch] = uint8(1 + b*m + 0) // (b, d=1)
					}
					moves = append(moves, Move{vertex: 0, next: nc})
					vertexMoveCounts[0]++
					return
				}
				rem := k - len(chosen)
				for i := start; i <= len(atCenter)-rem; i++ {
					comb(i+1, append(chosen, atCenter[i]))
				}
			}
			comb(0, make([]int, 0, k))
		}

		// Branch moves
		for b := 0; b < k; b++ {
			for d := 1; d <= m; d++ {
				chips := atBranch[b][d]
				if len(chips) >= 2 {
					vid := 1 + b*m + (d - 1)
					numReadyVertices++
					for i := 0; i < len(chips); i++ {
						for j := i + 1; j < len(chips); j++ {
							lo, hi := chips[i], chips[j] // lo < hi
							nc := c
							if d == 1 {
								nc.pos[lo] = 0
							} else {
								nc.pos[lo] = uint8(1 + b*m + (d - 2))
							}
							nc.pos[hi] = uint8(1 + b*m + d) // (b, d+1)
							moves = append(moves, Move{vertex: vid, next: nc})
							vertexMoveCounts[vid]++
						}
					}
				}
			}
		}
		return
	}

	// Protocol A: uniform ready vertex, then uniform subset at that vertex
	// Protocol B: uniform over all legal moves
	// Protocol C: count of complete stabilization sequences (uniform over sequences)
	type Dist struct {
		probA map[Config]*big.Rat
		probB map[Config]*big.Rat
		seqC  map[Config]*big.Int
	}

	// For (3,3), full DAG from initial state has many states if kept all in memory at once,
	// so split by the first 2 forced center firings!
	// Wait: at step 0, only center is ready (all n chips). After step 0, center has n-k chips, each (b,1) has 1 chip -> ONLY center is ready (for m >= 2)!
	// Let's verify that directly for step 0 and step 1!
	var initCfg Config
	moves0, rv0, _ := getMoves(initCfg)
	if rv0 != 1 {
		panic("expected only center ready at step 0")
	}
	// Check step 1 from first move0
	_, rv1, _ := getMoves(moves0[0].next)
	if m >= 2 && rv1 != 1 {
		panic("expected only center ready at step 1")
	}

	// Layer-by-layer BFS from each state after step 1 (if (3,3)) or from initCfg (for smaller)
	totalA := make(map[Config]*big.Rat)
	totalB := make(map[Config]*big.Rat)
	totalC := make(map[Config]*big.Int)

	addRat := func(mp map[Config]*big.Rat, key Config, val *big.Rat) {
		if cur, ok := mp[key]; ok {
			cur.Add(cur, val)
		} else {
			mp[key] = new(big.Rat).Set(val)
		}
	}
	addInt := func(mp map[Config]*big.Int, key Config, val *big.Int) {
		if cur, ok := mp[key]; ok {
			cur.Add(cur, val)
		} else {
			mp[key] = new(big.Int).Set(val)
		}
	}

	runFromStart := func(startCfg Config, initProb *big.Rat) {
		// Layer-by-layer DP since every firing sequence has the exact same length (Theorem 3.3)
		curA := map[Config]*big.Rat{startCfg: new(big.Rat).Set(initProb)}
		curB := map[Config]*big.Rat{startCfg: new(big.Rat).Set(initProb)}
		curC := map[Config]*big.Int{startCfg: big.NewInt(1)}

		for len(curA) > 0 {
			nextA := make(map[Config]*big.Rat)
			nextB := make(map[Config]*big.Rat)
			nextC := make(map[Config]*big.Int)

			for cfg, pA := range curA {
				pB := curB[cfg]
				cC := curC[cfg]
				moves, numRV, vCounts := getMoves(cfg)
				if len(moves) == 0 {
					addRat(totalA, cfg, pA)
					addRat(totalB, cfg, pB)
					addInt(totalC, cfg, cC)
					continue
				}
				invTotalMoves := big.NewRat(1, int64(len(moves)))
				stepB := new(big.Rat).Mul(pB, invTotalMoves)

				for _, mv := range moves {
					// Protocol A weight: 1 / (numRV * vCounts[mv.vertex])
					wA := big.NewRat(1, int64(numRV*vCounts[mv.vertex]))
					stepA := new(big.Rat).Mul(pA, wA)
					addRat(nextA, mv.next, stepA)
					addRat(nextB, mv.next, stepB)
					addInt(nextC, mv.next, cC)
				}
			}
			curA, curB, curC = nextA, nextB, nextC
		}
	}

	if k == 3 && m == 3 {
		// Step 0: C(9,3) = 84 choices; Step 1: C(6,3) = 20 choices -> 1680 states, all equiprobable under A, B, C!
		// Wait: let's verify step 1 always has rv1 == 1 and len(moves1) == 20.
		initWeight := big.NewRat(1, int64(len(moves0)*20))
		countStarts := 0
		for _, mv0 := range moves0 {
			moves1, rv1, _ := getMoves(mv0.next)
			if rv1 != 1 || len(moves1) != 20 {
				panic("unexpected step 1")
			}
			for _, mv1 := range moves1 {
				countStarts++
				runFromStart(mv1.next, initWeight)
			}
		}
		fmt.Printf("Star (%d,%d): ran %d post-move-2 starts\n", k, m, countStarts)
	} else {
		runFromStart(initCfg, big.NewRat(1, 1))
	}

	// Format terminal config as tableau string and check SYT
	formatTableau := func(c Config) (string, bool, [][]int) {
		tab := make([][]int, k)
		for b := 0; b < k; b++ {
			tab[b] = make([]int, m)
		}
		for chip := 0; chip < n; chip++ {
			p := int(c.pos[chip])
			b := (p - 1) / m
			d := (p-1)%m + 1
			tab[b][d-1] = chip + 1
		}
		isSYT := true
		for b := 0; b < k; b++ {
			for d := 0; d < m-1; d++ {
				if tab[b][d] >= tab[b][d+1] {
					isSYT = false
				}
			}
		}
		for d := 0; d < m; d++ {
			for b := 0; b < k-1; b++ {
				if tab[b][d] >= tab[b+1][d] {
					isSYT = false
				}
			}
		}
		var parts []string
		for b := 0; b < k; b++ {
			var row []string
			for d := 0; d < m; d++ {
				row = append(row, fmt.Sprintf("%d", tab[b][d]))
			}
			parts = append(parts, "("+strings.Join(row, ",")+")")
		}
		return strings.Join(parts, " "), isSYT, tab
	}

	type Row struct {
		name  string
		isSYT bool
		tab   [][]int
		pA    *big.Rat
		pB    *big.Rat
		cC    *big.Int
	}

	var rows []Row
	sumA := new(big.Rat)
	sumB := new(big.Rat)
	sumC := new(big.Int)
	sytA := new(big.Rat)
	sytB := new(big.Rat)
	sytC := new(big.Int)
	nonSYTCount := 0

	for cfg, pA := range totalA {
		name, isSYT, tab := formatTableau(cfg)
		pB := totalB[cfg]
		cC := totalC[cfg]
		rows = append(rows, Row{name, isSYT, tab, pA, pB, cC})
		sumA.Add(sumA, pA)
		sumB.Add(sumB, pB)
		sumC.Add(sumC, cC)
		if isSYT {
			sytA.Add(sytA, pA)
			sytB.Add(sytB, pB)
			sytC.Add(sytC, cC)
		} else {
			nonSYTCount++
		}
	}

	fmt.Printf("=== Star k=%d, m=%d ===\n", k, m)
	fmt.Printf("Reachable: %d (SYT: %d, non-SYT: %d)\n", len(rows), len(rows)-nonSYTCount, nonSYTCount)
	fmt.Printf("Sum A = %s, Sum B = %s, Total Seq C = %s\n", sumA.RatString(), sumB.RatString(), sumC.String())
	pSYTC := new(big.Rat).SetFrac(sytC, sumC)
	fA, _ := sytA.Float64()
	fB, _ := sytB.Float64()
	fC, _ := pSYTC.Float64()
	fmt.Printf("P(SYT): A=%s (%.6f), B=%s (%.6f), C=%s (%.6f)\n",
		sytA.RatString(), fA, sytB.RatString(), fB, pSYTC.RatString(), fC)

	// Check m=2 formula 2^c / C(2k,k)
	if m == 2 {
		// Compute C(2k,k)
		binom := new(big.Int).Binomial(int64(2*k), int64(k))
		allMatch := true
		for _, r := range rows {
			c := 1
			for i := 0; i < k-1; i++ {
				if r.tab[i][1] < r.tab[i+1][0] {
					c++
				}
			}
			expected := new(big.Rat).SetFrac(new(big.Int).Lsh(big.NewInt(1), uint(c)), binom)
			pC := new(big.Rat).SetFrac(r.cC, sumC)
			if r.pA.Cmp(expected) != 0 || r.pB.Cmp(expected) != 0 || pC.Cmp(expected) != 0 {
				fmt.Printf("  MISMATCH for %s: expected=%s A=%s B=%s C=%s\n", r.name, expected.RatString(), r.pA.RatString(), r.pB.RatString(), pC.RatString())
				allMatch = false
			}
		}
		fmt.Printf("m=2 formula 2^c/C(2k,k) matches ALL three protocols A,B,C? %v\n", allMatch)
	}

	// Print details for (2,3) and extremal analysis for (3,3)
	if k == 2 && m == 3 {
		sort.Slice(rows, func(i, j int) bool { return rows[i].cC.Cmp(rows[j].cC) < 0 })
		for _, r := range rows {
			pC := new(big.Rat).SetFrac(r.cC, sumC)
			fmt.Printf("  %s SYT=%v | C=%s (%s) | A=%s | B=%s\n", r.name, r.isSYT, r.cC.String(), pC.RatString(), r.pA.RatString(), r.pB.RatString())
		}
	}

	if k == 3 && m == 3 {
		checkExtremes := func(label string, getVal func(Row) *big.Rat) {
			var minSYT, maxNonSYT, mode Row
			firstSYT, firstNon := true, true
			for i, r := range rows {
				v := getVal(r)
				if i == 0 || v.Cmp(getVal(mode)) > 0 {
					mode = r
				}
				if r.isSYT {
					if firstSYT || v.Cmp(getVal(minSYT)) < 0 {
						minSYT = r
						firstSYT = false
					}
				} else {
					if firstNon || v.Cmp(getVal(maxNonSYT)) > 0 {
						maxNonSYT = r
						firstNon = false
					}
				}
			}
			// Check pairwise violations count
			violations := 0
			for _, r1 := range rows {
				if r1.isSYT {
					continue
				}
				for _, r2 := range rows {
					if !r2.isSYT {
						continue
					}
					if getVal(r1).Cmp(getVal(r2)) > 0 {
						violations++
					}
				}
			}
			// Also check if mode is unique
			modeCount := 0
			for _, r := range rows {
				if getVal(r).Cmp(getVal(mode)) == 0 {
					modeCount++
				}
			}
			fmt.Printf("  [%s] Mode (unique=%v): %s = %s\n", label, modeCount == 1, mode.name, getVal(mode).RatString())
			fmt.Printf("  [%s] Min SYT:    %s = %s\n", label, minSYT.name, getVal(minSYT).RatString())
			fmt.Printf("  [%s] Max nonSYT: %s = %s\n", label, maxNonSYT.name, getVal(maxNonSYT).RatString())
			fmt.Printf("  [%s] MaxNonSYT > MinSYT? %v (pairwise violations: %d)\n", label, getVal(maxNonSYT).Cmp(getVal(minSYT)) > 0, violations)
		}

		checkExtremes("Protocol A (uniform vertex, uniform subset)", func(r Row) *big.Rat { return r.pA })
		checkExtremes("Protocol B (uniform legal move)", func(r Row) *big.Rat { return r.pB })
		checkExtremes("Protocol C (uniform stabilization sequence)", func(r Row) *big.Rat { return new(big.Rat).SetFrac(r.cC, sumC) })

		// Specifically print exact masses with denominator 3,628,800 for Protocol A on the 2 witness tableaux + mode
		den := big.NewRat(3628800, 1)
		fmt.Println("  Exact Protocol A masses × 3,628,800 for key (3,3) tableaux:")
		targets := map[string]bool{
			"(1,4,5) (2,3,7) (6,8,9)": true,
			"(1,4,7) (2,5,8) (3,6,9)": true,
			"(1,2,3) (4,5,6) (7,8,9)": true,
		}
		for _, r := range rows {
			if targets[r.name] || !r.isSYT {
				scaledA := new(big.Rat).Mul(r.pA, den)
				fmt.Printf("    %s SYT=%v | A×3628800=%s | B=%s | C=%s/%s\n",
					r.name, r.isSYT, scaledA.RatString(), r.pB.RatString(), r.cC.String(), sumC.String())
			}
		}
	}
	fmt.Println()
}

func main() {
	simulateStar(2, 2)
	simulateStar(3, 2)
	simulateStar(4, 2)
	simulateStar(2, 3)
	simulateStar(3, 3)
}
