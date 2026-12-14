package main

import (
	"fmt"
	"math/bits"
)

// 1. Independent verification of star k=3 (s breakdown) and k=4 full distribution (NO folding!)
func binom(n, k int) uint64 {
	if k < 0 || k > n {
		return 0
	}
	if k > n-k {
		k = n - k
	}
	var a uint64 = 1
	for j := 1; j <= k; j++ {
		a = a * uint64(n-j+1) / uint64(j)
	}
	return a
}

func gcd(a, b uint64) uint64 {
	for b != 0 {
		a, b = b, a%b
	}
	return a
}

func pow3(n int) uint64 {
	var a uint64 = 1
	for i := 0; i < n; i++ {
		a *= 3
	}
	return a
}

func nextComb(mask uint32) uint32 {
	c := mask & -mask
	r := mask + c
	return (((r ^ mask) >> 2) / c) | r
}

func verifyStarK(K int) {
	// Compute denom = lcm_{s=0..K} [C(K,s)*C(K+s,K)*3^(K-s)]
	var den uint64 = 1
	var widths [10]uint64
	for s := 0; s <= K; s++ {
		w := binom(K, s) * binom(K+s, K) * pow3(K-s)
		widths[s] = w
		den = den * (w / gcd(den, w))
	}
	fullDen := binom(3*K, K) * binom(2*K, K) * uint64(K+1) * den

	// Use folding OR no folding? For K=3 do NO folding at all; for K=4 also do NO folding (34650 partitions is super fast? Wait: 34650 * ~1000 = 34M, ~0.3s in Go!)
	// Let's do NO FOLDING AT ALL for both K=3 and K=4 to independently verify star.cu's folded results!
	masses := make(map[uint64]uint64)
	var cells [2][4]uint64 // for K=3 witness breakdown

	allMask := (uint32(1) << (3 * K)) - 1
	xMask := (uint32(1) << K) - 1
	for xMask <= allMask {
		rem := allMask ^ xMask
		// Extract sorted labels of rem (size 2K)
		var remList [12]uint8
		ri := 0
		for tmp := rem; tmp != 0; tmp &= tmp - 1 {
			remList[ri] = uint8(bits.TrailingZeros32(tmp) + 1)
			ri++
		}
		// Extract x sorted
		var x [4]uint8
		xi := 0
		for tmp := xMask; tmp != 0; tmp &= tmp - 1 {
			x[xi] = uint8(bits.TrailingZeros32(tmp) + 1)
			xi++
		}

		// Iterate K-subsets of 0..2K-1 for Y
		ySubLimit := (uint32(1) << (2 * K)) - 1
		ySub := (uint32(1) << K) - 1
		for ySub <= ySubLimit {
			var y [4]uint8
			yi := 0
			var zMask uint32
			for idx := 0; idx < 2*K; idx++ {
				if (ySub & (1 << idx)) != 0 {
					y[yi] = remList[idx]
					yi++
				} else {
					zMask |= 1 << (remList[idx] - 1)
				}
			}

			// Iterate all subsets S of 0..K-1
			for sMask := uint32(0); sMask < (1 << K); sMask++ {
				s := bits.OnesCount32(sMask)
				wt := den / widths[s]
				centerMask := zMask
				for i := 0; i < K; i++ {
					if (sMask & (1 << i)) != 0 {
						mn := x[i]
						if y[i] < mn {
							mn = y[i]
						}
						centerMask |= 1 << (mn - 1)
					}
				}
				// Extract eligible center chips (size K+s)
				var cList [8]uint8
				ci := 0
				for tmp := centerMask; tmp != 0; tmp &= tmp - 1 {
					cList[ci] = uint8(bits.TrailingZeros32(tmp) + 1)
					ci++
				}
				// Iterate K-subsets T of cList
				tLimit := (uint32(1) << (K + s)) - 1
				tSub := (uint32(1) << K) - 1
				nTriples := int(pow3(K - s))
				for tSub <= tLimit {
					var tArr [4]uint8
					ti := 0
					remCenter := centerMask
					for idx := 0; idx < K+s; idx++ {
						if (tSub & (1 << idx)) != 0 {
							tArr[ti] = cList[idx]
							remCenter ^= 1 << (cList[idx] - 1)
							ti++
						}
					}
					// Iterate pair choices for branches not in S
					for code := 0; code < nTriples; code++ {
						cc := code
						c4Mask := remCenter
						var one, two, three [4]uint8
						for i := 0; i < K; i++ {
							a, b, c := x[i], y[i], tArr[i]
							if (sMask & (1 << i)) != 0 {
								one[i] = c
								if a > b {
									two[i] = a
								} else {
									two[i] = b
								}
							} else {
								omit := cc % 3
								cc /= 3
								var lo, hi uint8
								if omit == 0 {
									one[i] = a
									lo, hi = b, c
								} else if omit == 1 {
									one[i] = b
									lo, hi = a, c
								} else {
									one[i] = c
									lo, hi = a, b
								}
								if lo > hi {
									lo, hi = hi, lo
								}
								c4Mask |= 1 << (lo - 1)
								two[i] = hi
							}
						}
						// Center firing 4 -> D_i
						var fifthMask uint32
						tmp := c4Mask
						for i := 0; i < K; i++ {
							d := uint8(bits.TrailingZeros32(tmp) + 1)
							tmp &= tmp - 1
							v := d
							mn := one[i]
							if one[i] > d {
								v = one[i]
								mn = d
							}
							fifthMask |= 1 << (mn - 1)
							if v > two[i] {
								three[i] = v
								// two[i] stays two[i]
							} else {
								three[i] = two[i]
								two[i] = v
							}
						}
						// Center firing 5 -> E_i
						var sixthMask uint32
						tmp = fifthMask
						for i := 0; i < K; i++ {
							e := uint8(bits.TrailingZeros32(tmp) + 1)
							tmp &= tmp - 1
							if e < two[i] {
								sixthMask |= 1 << (e - 1)
							} else {
								sixthMask |= 1 << (two[i] - 1)
								two[i] = e
							}
						}
						// Pack key (same hex format as star.cu)
						var key uint64
						tmp = sixthMask
						for i := 0; i < K; i++ {
							c1 := uint64(bits.TrailingZeros32(tmp) + 1)
							tmp &= tmp - 1
							key = (key << 12) | (c1 << 8) | (uint64(two[i]) << 4) | uint64(three[i])
						}
						masses[key] += wt
						if K == 3 {
							if key == 0x145237689 {
								cells[0][s]++
							}
							if key == 0x147258369 {
								cells[1][s]++
							}
						}
					}
					tSub = nextComb(tSub)
				}
			}
			ySub = nextComb(ySub)
		}
		xMask = nextComb(xMask)
	}

	var total, stdMass, mode, minStd, maxNon uint64
	minStd = ^uint64(0)
	var modeKey, minStdKey, maxNonKey uint64
	nonCount := 0
	for key, m := range masses {
		total += m
		if m > mode {
			mode = m
			modeKey = key
		}
		// check standard (middle column increasing)
		std := true
		tk := key
		for i := 1; i < K; i++ {
			if ((tk >> 4) & 15) < ((tk >> 16) & 15) {
				std = false
				break
			}
			tk >>= 12
		}
		if std {
			stdMass += m
			if m < minStd {
				minStd = m
				minStdKey = key
			}
		} else {
			nonCount++
			if m > maxNon {
				maxNon = m
				maxNonKey = key
			}
		}
	}
	fmt.Printf("=== Independent Unfolded Star K=%d ===\n", K)
	fmt.Printf("total=%d expected=%d match=%v\n", total, fullDen, total == fullDen)
	fmt.Printf("reachable=%d nonstandard=%d standardMass=%d\n", len(masses), nonCount, stdMass)
	fmt.Printf("mode=%x (%d) | maxNon=%x (%d) | minStd=%x (%d)\n", modeKey, mode, maxNonKey, maxNon, minStdKey, minStd)
	if K == 3 {
		fmt.Println("K=3 s-breakdown (nonstandard 145237689 vs standard 147258369):")
		for s := 0; s <= 3; s++ {
			fmt.Printf("  s=%d: non=%d std=%d wt=%d\n", s, cells[0][s], cells[1][s], den/widths[s])
		}
	}
}

// 2. Verify exact reverse-recurrence algorithm (as in back.cu/deep.cu) on n=9 (232) and n=11 (819)
// against brute-force reachable terminal set!
func verifyReverseRecurrence(n int) {
	m := (n - 1) / 2
	totalSteps := m * (m + 1) * (2*m + 1) / 6
	type Vec [11]uint8

	// Helper: build 2-cut book (all layers 1..totalSteps) using exact color projection
	book := make(map[Vec]bool)
	// Generate all 2-cut masks over 0..n-2
	for c1 := 0; c1 < n-1; c1++ {
		for c2 := c1 + 1; c2 < n-1; c2++ {
			cuts := (uint32(1) << c1) | (uint32(1) << c2)
			var initV Vec
			for i := 0; i < n; i++ {
				initV[i] = uint8(m)
			}
			cur := map[Vec]bool{initV: true}
			for step := 1; step <= totalSteps; step++ {
				nxt := make(map[Vec]bool)
				for v := range cur {
					type Occ struct {
						idx int
						val uint8
					}
					var firsts []Occ
					for i := 0; i < n; i++ {
						if i == 0 || ((cuts>>(i-1))&1) != 0 || v[i] != v[i-1] {
							firsts = append(firsts, Occ{i, v[i]})
						}
					}
					for j := 0; j < n; j++ {
						if j == n-1 || ((cuts>>j)&1) != 0 || v[j] != v[j+1] {
							for _, f := range firsts {
								if f.idx < j && f.val == v[j] {
									nv := v
									nv[f.idx]--
									nv[j]++
									nxt[nv] = true
								}
							}
						}
					}
				}
				for v := range nxt {
					book[v] = true
				}
				cur = nxt
			}
		}
	}

	breaks := func(v Vec) uint32 {
		var b uint32
		for i := 0; i < n-1; i++ {
			if v[i] > v[i+1] {
				b |= 1 << i
			}
		}
		return b
	}

	sortedIn := func(v Vec, mask uint32) Vec {
		var out Vec
		first := 0
		for j := 0; j < n; j++ {
			val := v[j]
			k := j
			for k > first && out[k-1] > val {
				out[k] = out[k-1]
				k--
			}
			out[k] = val
			if (mask & (1 << j)) != 0 {
				first = j + 1
			}
		}
		return out
	}

	// Memoized recursive reverse recurrence matching back.cu/deep.cu
	memo := make(map[Vec]bool)
	var isReachable func(v Vec) bool
	isReachable = func(v Vec) bool {
		if res, ok := memo[v]; ok {
			return res
		}
		cuts := breaks(v)
		if bits.OnesCount32(cuts) <= 2 {
			res := book[v]
			memo[v] = res
			return res
		}
		// Check all 2-cut subsets
		for s := cuts; s != 0; s = (s - 1) & cuts {
			if bits.OnesCount32(s) == 2 {
				if !book[sortedIn(v, s)] {
					memo[v] = false
					return false
				}
			}
		}
		// Generate parents using exact back.cu/deep.cu rule
		for i := 0; i < n-1; i++ {
			x := v[i]
			if int(x) >= 2*m-1 || x == v[i+1] {
				continue
			}
			prev := x
			for j := i + 1; j < n; j++ {
				y := v[j]
				match := (y == x+2) && (prev != y)
				prev = y
				if !match {
					continue
				}
				nv := v
				nv[i]++
				nv[j]--
				if isReachable(nv) {
					memo[v] = true
					return true
				}
			}
		}
		memo[v] = false
		return false
	}

	// Generate all permutations passing HMP Lemma 12 for n=9!
	// Wait: for n=9, enumerate all perms passing Lemma 12 and compare reverse-recurrence vs brute-force BFS!
	var lemma12Perms []Vec
	var gen func(lbl int, used uint32, cur Vec)
	gen = func(lbl int, used uint32, cur Vec) {
		if lbl == n {
			lemma12Perms = append(lemma12Perms, cur)
			return
		}
		k1 := lbl + 1
		lo := m - (n+1-k1)/2
		hi := m + k1/2
		for site := lo; site <= hi; site++ {
			if (used & (1 << site)) == 0 {
				cur[lbl] = uint8(site)
				gen(lbl+1, used|(1<<site), cur)
			}
		}
	}
	gen(0, 0, Vec{})

	// Ground truth BFS for n=9
	var initV Vec
	for i := 0; i < n; i++ {
		initV[i] = uint8(m)
	}
	cur := map[Vec]bool{initV: true}
	for step := 0; step < totalSteps; step++ {
		nxt := make(map[Vec]bool)
		for v := range cur {
			for i := 0; i < n; i++ {
				for j := i + 1; j < n; j++ {
					if v[i] == v[j] {
						nv := v
						nv[i]--
						nv[j]++
						nxt[nv] = true
					}
				}
			}
		}
		cur = nxt
	}

	fp, fn, recTrue, trueCnt := 0, 0, 0, 0
	for _, p := range lemma12Perms {
		truth := cur[p]
		pred := isReachable(p)
		if truth {
			trueCnt++
		}
		if pred {
			recTrue++
		}
		if pred && !truth {
			fp++
		}
		if !pred && truth {
			fn++
		}
	}
	fmt.Printf("=== Reverse Recurrence Verification on n=%d ===\n", n)
	fmt.Printf("Lemma-12 perms tested=%d | ground truth=%d | recurrence=%d | FP=%d FN=%d\n",
		len(lemma12Perms), trueCnt, recTrue, fp, fn)
}

func main() {
	verifyStarK(3)
	verifyStarK(4)
	verifyReverseRecurrence(7)
	verifyReverseRecurrence(9)
}
