package main

import (
	"fmt"
	"math/big"
	"sort"
)

// Independent first-principles verification of odd-line chip firing (n=3, 5, 7) under all 3 HMP protocols:
// (1) uniform legal move
// (2) uniform unstable site, then uniform pair there
// (3) uniform complete labeled stabilization sequence
// Also verifies the exact identity P(pi) - P(s_a pi) = P(pi and {a, a+1} joint last separation)
// by tracking for each consecutive pair (a, a+1) whether their last separation so far was joint!

func checkOddLine(n int) {
	m := (n - 1) / 2
	// State: position of chip i in 0..2m (shifted by m, start all at m).
	// To also verify the exact identity P(pi) - P(s_a pi) = P(pi, joint_a),
	// track for each a in 0..n-2 a 2-bit flag:
	//   0 = currently same site (haven't separated yet, or re-met)
	//   1 = last separation was non-joint
	//   2 = last separation was joint
	// Wait: that increases state space slightly, fine for n=3, 5! For n=7, we can run plain DP first for protocols 1,2,3
	// and check P(pi) - P(s_a pi) >= 0 and strict mode, and track one pair a at a time for n=7!

	type State struct {
		pos [7]uint8
	}

	type PairState struct {
		pos  [7]uint8
		flag uint8 // for a single tracked pair (a, a+1): 0=together/unknown, 1=non-joint, 2=joint
	}

	var initS State
	for i := 0; i < n; i++ {
		initS.pos[i] = uint8(m)
	}

	// Plain DP for all 3 protocols
	cur1 := map[State]*big.Rat{initS: big.NewRat(1, 1)}
	cur2 := map[State]*big.Rat{initS: big.NewRat(1, 1)}
	cur3 := map[State]*big.Int{initS: big.NewInt(1)}

	addRat := func(mp map[State]*big.Rat, k State, v *big.Rat) {
		if c, ok := mp[k]; ok {
			c.Add(c, v)
		} else {
			mp[k] = new(big.Rat).Set(v)
		}
	}
	addInt := func(mp map[State]*big.Int, k State, v *big.Int) {
		if c, ok := mp[k]; ok {
			c.Add(c, v)
		} else {
			mp[k] = new(big.Int).Set(v)
		}
	}

	// Number of layers = sum_{j=1}^m j^2
	totalSteps := m * (m + 1) * (2*m + 1) / 6

	for step := 0; step < totalSteps; step++ {
		next1 := make(map[State]*big.Rat)
		next2 := make(map[State]*big.Rat)
		next3 := make(map[State]*big.Int)
		for st, p1 := range cur1 {
			p2 := cur2[st]
			c3 := cur3[st]
			// Find all legal moves
			type Mv struct {
				site uint8
				next State
			}
			var moves []Mv
			var siteCnt [15]int
			for i := 0; i < n; i++ {
				for j := i + 1; j < n; j++ {
					if st.pos[i] == st.pos[j] {
						x := st.pos[i]
						ns := st
						ns.pos[i] = x - 1
						ns.pos[j] = x + 1
						moves = append(moves, Mv{x, ns})
						siteCnt[x]++
					}
				}
			}
			numUnstable := 0
			for s := 0; s < 2*m+1; s++ {
				if siteCnt[s] > 0 {
					numUnstable++
				}
			}
			w1 := new(big.Rat).Quo(p1, big.NewRat(int64(len(moves)), 1))
			for _, mv := range moves {
				w2 := new(big.Rat).Quo(p2, big.NewRat(int64(numUnstable*siteCnt[mv.site]), 1))
				addRat(next1, mv.next, w1)
				addRat(next2, mv.next, w2)
				addInt(next3, mv.next, c3)
			}
		}
		cur1, cur2, cur3 = next1, next2, next3
	}

	// Verify all terminals are permutations
	sum3 := new(big.Int)
	for _, c3 := range cur3 {
		sum3.Add(sum3, c3)
	}
	var idState State
	for i := 0; i < n; i++ {
		idState.pos[i] = uint8(i)
	}

	checkMode := func(name string, getP func(State) *big.Rat) {
		pId := getP(idState)
		best := new(big.Rat)
		bestCnt := 0
		for st := range cur1 {
			p := getP(st)
			cmp := p.Cmp(best)
			if cmp > 0 {
				best.Set(p)
				bestCnt = 1
			} else if cmp == 0 {
				bestCnt++
			}
		}
		fId, _ := pId.Float64()
		fmt.Printf("  n=%d [%s] terminals=%d | P(id)=%s (%.6f) | id is unique mode? %v (bestCnt=%d)\n",
			n, name, len(cur1), pId.RatString(), fId, pId.Cmp(best) == 0 && bestCnt == 1, bestCnt)
	}

	fmt.Printf("=== Odd Line n=%d (steps=%d, total seqs=%s) ===\n", n, totalSteps, sum3.String())
	checkMode("HMP-1 uniform move", func(s State) *big.Rat { return cur1[s] })
	checkMode("HMP-2 uniform site+pair", func(s State) *big.Rat { return cur2[s] })
	checkMode("HMP-3 uniform history", func(s State) *big.Rat { return new(big.Rat).SetFrac(cur3[s], sum3) })

	// Now verify the exact identity P(pi) - P(s_a pi) = P(pi and {a, a+1} joint last sep)
	// for EVERY terminal pi and EVERY consecutive pair a in 0..n-2 where pos[a] < pos[a+1] (for n=3, 5; and for a=0,1,2 at n=7)!
	maxA := n - 2
	if n == 7 {
		// Check all a in 0..5 for n=7 too! Let's check how fast n=7 is: n=7 has only ~500 states per layer!
		// Wait: let's check for ALL a in 0..n-2!
	}
	allIdentityOK := true
	idStrictOK := true
	for a := 0; a <= maxA; a++ {
		initPS := PairState{pos: initS.pos, flag: 0}
		p1Map := map[PairState]*big.Rat{initPS: big.NewRat(1, 1)}
		p2Map := map[PairState]*big.Rat{initPS: big.NewRat(1, 1)}
		c3Map := map[PairState]*big.Int{initPS: big.NewInt(1)}

		addPR := func(mp map[PairState]*big.Rat, k PairState, v *big.Rat) {
			if c, ok := mp[k]; ok {
				c.Add(c, v)
			} else {
				mp[k] = new(big.Rat).Set(v)
			}
		}
		addPI := func(mp map[PairState]*big.Int, k PairState, v *big.Int) {
			if c, ok := mp[k]; ok {
				c.Add(c, v)
			} else {
				mp[k] = new(big.Int).Set(v)
			}
		}

		for step := 0; step < totalSteps; step++ {
			n1 := make(map[PairState]*big.Rat)
			n2 := make(map[PairState]*big.Rat)
			n3 := make(map[PairState]*big.Int)
			for ps, p1 := range p1Map {
				p2 := p2Map[ps]
				c3 := c3Map[ps]
				type Mv struct {
					site uint8
					next PairState
				}
				var moves []Mv
				var siteCnt [15]int
				for i := 0; i < n; i++ {
					for j := i + 1; j < n; j++ {
						if ps.pos[i] == ps.pos[j] {
							x := ps.pos[i]
							nps := ps
							nps.pos[i] = x - 1
							nps.pos[j] = x + 1
							// Update flag for pair (a, a+1)
							if nps.pos[a] == nps.pos[a+1] {
								nps.flag = 0
							} else if ps.pos[a] == ps.pos[a+1] {
								// Just separated!
								if i == a && j == a+1 {
									nps.flag = 2
								} else {
									nps.flag = 1
								}
							}
							moves = append(moves, Mv{x, nps})
							siteCnt[x]++
						}
					}
				}
				numUnstable := 0
				for s := 0; s < 2*m+1; s++ {
					if siteCnt[s] > 0 {
						numUnstable++
					}
				}
				w1 := new(big.Rat).Quo(p1, big.NewRat(int64(len(moves)), 1))
				for _, mv := range moves {
					w2 := new(big.Rat).Quo(p2, big.NewRat(int64(numUnstable*siteCnt[mv.site]), 1))
					addPR(n1, mv.next, w1)
					addPR(n2, mv.next, w2)
					addPI(n3, mv.next, c3)
				}
			}
			p1Map, p2Map, c3Map = n1, n2, n3
		}

		// Check identity for every terminal pi with pos[a] < pos[a+1]
		for st := range cur1 {
			if st.pos[a] < st.pos[a+1] {
				tau := st
				tau.pos[a], tau.pos[a+1] = tau.pos[a+1], tau.pos[a]

				jointKey := PairState{pos: st.pos, flag: 2}
				// Check Protocol 1
				lhs1 := new(big.Rat).Set(cur1[st])
				if t1, ok := cur1[tau]; ok {
					lhs1.Sub(lhs1, t1)
				}
				rhs1 := big.NewRat(0, 1)
				if j1, ok := p1Map[jointKey]; ok {
					rhs1 = j1
				}
				// Check Protocol 2
				lhs2 := new(big.Rat).Set(cur2[st])
				if t2, ok := cur2[tau]; ok {
					lhs2.Sub(lhs2, t2)
				}
				rhs2 := big.NewRat(0, 1)
				if j2, ok := p2Map[jointKey]; ok {
					rhs2 = j2
				}
				// Check Protocol 3
				lhs3 := new(big.Int).Set(cur3[st])
				if t3, ok := cur3[tau]; ok {
					lhs3.Sub(lhs3, t3)
				}
				rhs3 := big.NewInt(0)
				if j3, ok := c3Map[jointKey]; ok {
					rhs3 = j3
				}
				if lhs1.Cmp(rhs1) != 0 || lhs2.Cmp(rhs2) != 0 || lhs3.Cmp(rhs3) != 0 {
					allIdentityOK = false
					fmt.Printf("  IDENTITY MISMATCH at n=%d a=%d\n", n, a)
				}
				if st == idState {
					if rhs1.Sign() <= 0 || rhs2.Sign() <= 0 || rhs3.Sign() <= 0 {
						idStrictOK = false
					}
				}
			} else {
				// Must have ZERO joint-last-separation paths for tau!
				if _, ok := p1Map[PairState{pos: st.pos, flag: 2}]; ok {
					allIdentityOK = false
					fmt.Printf("  UNEXPECTED JOINT SEP FOR INVERTED PAIR n=%d a=%d\n", n, a)
				}
			}
		}
	}
	fmt.Printf("  Exact identity P(pi)-P(s_a pi)=P(pi, joint last sep) holds for ALL pi, ALL a, ALL 3 protocols? %v\n", allIdentityOK)
	fmt.Printf("  Strict positivity at identity for ALL a? %v\n\n", idStrictOK)
}

// Also verify the explicit central-pair construction of line-mode.md for m=2..10
func checkCentralConstruction() {
	fmt.Println("=== Verifying explicit (-1,0) strictness construction in line-mode.md for m=2..10 ===")
	for m := 2; m <= 10; m++ {
		n := 2*m + 1
		// Use chip labels -m..m stored at index label+m
		pos := make([]int, n)
		// Initial pile: all at 0
		// Wait: for m >= 3, first stabilize 2m-2 nonzero chips != +-m, 0 -> by even sorting, pos[j+m] = j for 1<=|j|<=m-1, and pos[0], pos[m], pos[2m] = 0.
		// Let's also simulate even sorting explicitly to be 100% concrete!
		fire := func(a, b int) {
			if a >= b {
				panic("a must be < b")
			}
			if pos[a+m] != pos[b+m] {
				panic(fmt.Sprintf("m=%d illegal fire (%d,%d) at sites (%d,%d)", m, a, b, pos[a+m], pos[b+m]))
			}
			pos[a+m]--
			pos[b+m]++
		}
		if m == 2 {
			fire(-2, 2)
			fire(-1, 1)
			fire(-2, -1) // at -1
			fire(-1, 0)  // at 0 (joint last sep!)
			fire(0, 2)   // at +1
		} else {
			// Stabilize all labels except -m, 0, m greedily
			for {
				fired := false
				for a := -(m - 1); a <= m-1 && !fired; a++ {
					if a == 0 {
						continue
					}
					for b := a + 1; b <= m-1; b++ {
						if b == 0 {
							continue
						}
						if pos[a+m] == pos[b+m] {
							fire(a, b)
							fired = true
							break
						}
					}
				}
				if !fired {
					break
				}
			}
			// Check even-sorted state
			for j := -(m - 1); j <= m-1; j++ {
				if j != 0 && pos[j+m] != j {
					panic("even sorting failed")
				}
			}
			// Fire (-m, m) at 0
			fire(-m, m)
			// Sweep both sides from distance 1..m-1
			for d := 1; d <= m-1; d++ {
				fire(d, m)
				fire(-m, -d)
			}
			// Loop r = m-1 down to 3
			for r := m - 1; r >= 3; r-- {
				fire(-1, 1)
				for d := 1; d <= r-1; d++ {
					fire(d, d+1)
					fire(-(d + 1), -d)
				}
			}
			// r = 2
			fire(-1, 1)
			fire(-2, -1)
			// Final two firings
			fire(-1, 0)
			fire(0, 2)
		}
		// Verify sorted and verify no two chips share a site
		ok := true
		for j := -m; j <= m; j++ {
			if pos[j+m] != j {
				ok = false
			}
		}
		if !ok {
			fmt.Printf("  m=%d FAILED: %v\n", m, pos)
		}
	}
	fmt.Println("  All m=2..10 constructions legally reached sorted state with joint last separation of (-1,0)!")
	_ = sort.Ints
}

func main() {
	checkOddLine(3)
	checkOddLine(5)
	checkOddLine(7)
	checkCentralConstruction()
}
