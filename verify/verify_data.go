package main

import (
	"bufio"
	"fmt"
	"os"
	"strings"
)

func parsePermFile(path string, n int) ([][]int, []int) {
	f, err := os.Open(path)
	if err != nil {
		panic(err)
	}
	defer f.Close()
	var perms [][]int
	var invs []int
	sc := bufio.NewScanner(f)
	for sc.Scan() {
		line := strings.TrimSpace(sc.Text())
		if line == "" {
			continue
		}
		parts := strings.Split(line, "\t")
		if len(parts) != 2 {
			panic("bad line: " + line)
		}
		var inv int
		fmt.Sscanf(parts[0], "%d", &inv)
		s := parts[1]
		if len(s) != n {
			panic(fmt.Sprintf("bad perm len %d != %d: %s", len(s), n, s))
		}
		p := make([]int, n)
		for i := 0; i < n; i++ {
			c := s[i]
			if c >= '1' && c <= '9' {
				p[i] = int(c - '1')
			} else if c >= 'a' && c <= 'z' {
				p[i] = int(c-'a') + 9
			} else {
				panic("bad char: " + string(c))
			}
		}
		perms = append(perms, p)
		invs = append(invs, inv)
	}
	return perms, invs
}

func countInv(p []int) int {
	c := 0
	for i := 0; i < len(p); i++ {
		for j := i + 1; j < len(p); j++ {
			if p[i] > p[j] {
				c++
			}
		}
	}
	return c
}

func permKey(p []int) string {
	b := make([]byte, len(p))
	for i, v := range p {
		b[i] = byte(v)
	}
	return string(b)
}

// HMP necessary condition: insert a new chip with value j (0..n) at site 0 (middle = m),
// relabeling existing chips >= j up by 1, and stabilize the n+1 (even!) chips.
// Since n+1 is even, by HMP Theorem 13 it MUST sort (every chip ends at its rank)!
func passesAddChipTest(p []int, n int) bool {
	m := (n - 1) / 2
	// positions of labels 0..n-1 in shifted coords 0..2m
	pos := make([]int, n)
	for site, lbl := range p {
		pos[lbl] = site
	}
	// Test inserting chip at rank ins in 0..n at site m (origin in shifted coords, actually in even n+1=2(m+1)
	// wait: in HMP even n+1=2(m+1), origin is at 0, stable sites are -(m+1)..-1 and 1..(m+1).
	// Wait: let's use unshifted integer coords in [-m-1, m+1] shifted by m+1 -> [0, 2m+2]!)
	// Unshifted site of chip lbl is pos[lbl] - m, so shifted by (m+1) is pos[lbl] + 1 (in 1..2m+1).
	// Origin is at shifted coord m+1.
	// Final sorted positions for even 2(m+1) chips: sites -(m+1)..-1 and 1..(m+1) -> shifted: 0..m and m+2..2m+2!
	for ins := 0; ins <= n; ins++ {
		// Build site stacks (each site holds sorted list of chips, or just array of chip positions)
		var cpos [20]int
		for lbl := 0; lbl < n; lbl++ {
			nlbl := lbl
			if nlbl >= ins {
				nlbl++
			}
			cpos[nlbl] = pos[lbl] + 1
		}
		cpos[ins] = m + 1 // origin
		// Stabilize greedily (even chip-firing is confluent by HMP Theorem 13, wait - only if starting from reachable state!
		// Wait: ANY legal stabilization from a reachable state + 1 chip at 0 MUST sort! If it doesn't sort, p was UNREACHABLE!)
		// Let's track occupancy per site for fast greedy firing
		var siteChips [20][4]int
		var siteLen [20]int
		for lbl := 0; lbl <= n; lbl++ {
			s := cpos[lbl]
			siteChips[s][siteLen[s]] = lbl
			siteLen[s]++
		}
		// Queue of unstable sites (at start only site m+1 has 2 chips!)
		queue := []int{m + 1}
		for len(queue) > 0 {
			s := queue[len(queue)-1]
			queue = queue[:len(queue)-1]
			if siteLen[s] < 2 {
				continue
			}
			a := siteChips[s][siteLen[s]-1]
			b := siteChips[s][siteLen[s]-2]
			siteLen[s] -= 2
			if a > b {
				a, b = b, a
			}
			// a moves left to s-1, b moves right to s+1
			cpos[a] = s - 1
			cpos[b] = s + 1
			siteChips[s-1][siteLen[s-1]] = a
			siteLen[s-1]++
			if siteLen[s-1] == 2 {
				queue = append(queue, s-1)
			}
			siteChips[s+1][siteLen[s+1]] = b
			siteLen[s+1]++
			if siteLen[s+1] == 2 {
				queue = append(queue, s+1)
			}
			if siteLen[s] >= 2 {
				queue = append(queue, s)
			}
		}
		// Verify sorted: lbl 0..m at 0..m, lbl m+1..2m+1 at m+2..2m+2
		for lbl := 0; lbl <= m; lbl++ {
			if cpos[lbl] != lbl {
				return false
			}
		}
		for lbl := m + 1; lbl <= n; lbl++ {
			if cpos[lbl] != lbl+1 {
				return false
			}
		}
	}
	return true
}

func auditPermFile(path string, n int) {
	perms, fileInvs := parsePermFile(path, n)
	m := (n - 1) / 2
	seen := make(map[string]bool, len(perms))
	hist := make(map[int]int)
	dupCount := 0
	badInv := 0
	badPerm := 0
	badLemma12 := 0
	badAddChip := 0

	for idx, p := range perms {
		// Check valid permutation
		var used [20]bool
		ok := true
		for _, v := range p {
			if v < 0 || v >= n || used[v] {
				ok = false
				break
			}
			used[v] = true
		}
		if !ok {
			badPerm++
			continue
		}
		k := permKey(p)
		if seen[k] {
			dupCount++
		}
		seen[k] = true

		inv := countInv(p)
		if inv != fileInvs[idx] {
			badInv++
		}
		hist[inv]++

		// Check HMP Lemma 12: -floor((n+1-k)/2) <= C(k) <= floor(k/2) for 1-indexed k
		for site, v := range p {
			k1 := v + 1
			c := site - m
			lo := -(n + 1 - k1) / 2
			hi := k1 / 2
			if c < lo || c > hi {
				badLemma12++
				break
			}
		}

		if !passesAddChipTest(p, n) {
			badAddChip++
		}
	}

	// Check reflection symmetry and downward closure in left weak order
	badRefl := 0
	badWeak := 0
	for _, p := range perms {
		refl := make([]int, n)
		for i := 0; i < n; i++ {
			refl[i] = (n - 1) - p[n-1-i]
		}
		if !seen[permKey(refl)] {
			badRefl++
		}
		// positions of values
		pos := make([]int, n)
		for site, v := range p {
			pos[v] = site
		}
		for a := 0; a < n-1; a++ {
			if pos[a] > pos[a+1] {
				q := make([]int, n)
				copy(q, p)
				q[pos[a]], q[pos[a+1]] = a+1, a
				if !seen[permKey(q)] {
					badWeak++
				}
			}
		}
	}

	fmt.Printf("=== Audit %s (n=%d) ===\n", path, n)
	fmt.Printf("Total=%d | dups=%d badPerm=%d badInv=%d badLemma12=%d badAddChip=%d badRefl=%d badWeakClosure=%d\n",
		len(perms), dupCount, badPerm, badInv, badLemma12, badAddChip, badRefl, badWeak)
	fmt.Print("Inversion histogram:")
	for i := 0; i <= m+2; i++ {
		if hist[i] > 0 {
			fmt.Printf(" [%d:%d]", i, hist[i])
		}
	}
	fmt.Println("\n")
}

// Verify strong Bruhat closure for n=3,5,7,9 and verify 11-chip failure (1,2,3,4,5,8,6,7,11,9,10)
func checkStrongBruhat() {
	fmt.Println("=== Strong Bruhat closure check (n=3,5,7,9) and n=11 obstruction ===")
	for _, n := range []int{3, 5, 7, 9} {
		m := (n - 1) / 2
		type S struct{ pos [9]uint8 }
		var initS S
		for i := 0; i < n; i++ {
			initS.pos[i] = uint8(m)
		}
		cur := map[S]bool{initS: true}
		steps := m * (m + 1) * (2*m + 1) / 6
		for step := 0; step < steps; step++ {
			nxt := make(map[S]bool)
			for st := range cur {
				for i := 0; i < n; i++ {
					for j := i + 1; j < n; j++ {
						if st.pos[i] == st.pos[j] {
							ns := st
							ns.pos[i]--
							ns.pos[j]++
							nxt[ns] = true
						}
					}
				}
			}
			cur = nxt
		}
		// Convert to permutations
		permSet := make(map[string][]int)
		for st := range cur {
			p := make([]int, n)
			for lbl := 0; lbl < n; lbl++ {
				p[st.pos[lbl]] = lbl
			}
			permSet[permKey(p)] = p
		}
		// Check EVERY strong Bruhat downward cover: swap i<j with p[i]>p[j] such that inv drops by 1
		failures := 0
		for _, p := range permSet {
			invP := countInv(p)
			for i := 0; i < n; i++ {
				for j := i + 1; j < n; j++ {
					if p[i] > p[j] {
						q := make([]int, n)
						copy(q, p)
						q[i], q[j] = q[j], q[i]
						if countInv(q) == invP-1 {
							if _, ok := permSet[permKey(q)]; !ok {
								failures++
							}
						}
					}
				}
			}
		}
		fmt.Printf("  n=%d: reachable=%d, strong-Bruhat downward cover failures=%d\n", n, len(permSet), failures)
	}

	// Now check n=11 target (1,2,3,4,5,8,6,7,11,9,10) (0-indexed: 0,1,2,3,4,7,5,6,10,8,9)
	// Its inverse descents are: 7 left of 6 (cut after 6, i.e., block {0..6}), 10 left of 9 (cut after 9, block {7,8,9}, block {10}).
	// So 3-color projection with blocks {0..6} (size 7), {7,8,9} (size 3), {10} (size 1) is EXACT!
	// Let's BFS the 3-color projection for n=11 (m=5, 55 steps)!
	target := []int{0, 1, 2, 3, 4, 7, 5, 6, 10, 8, 9}
	fmt.Printf("  n=11 target (1,2,3,4,5,8,6,7,11,9,10) passes add-a-chip test? %v\n", passesAddChipTest(target, 11))

	// Exact 3-color BFS: store sorted positions of block0 (7), block1 (3), block2 (1)
	type C11 struct{ p [11]uint8 }
	var initC C11
	for i := 0; i < 11; i++ {
		initC.p[i] = 5
	}
	cur := map[C11]bool{initC: true}
	cuts := [11]bool{false, false, false, false, false, false, true, false, false, true, true} // cut after 6, 9, 10
	for step := 0; step < 55; step++ {
		nxt := make(map[C11]bool)
		for st := range cur {
			// Find first of each value in each block, and last of each value in each block
			type Occ struct {
				idx int
				val uint8
			}
			var firsts []Occ
			for i := 0; i < 11; i++ {
				if i == 0 || cuts[i-1] || st.p[i] != st.p[i-1] {
					firsts = append(firsts, Occ{i, st.p[i]})
				}
			}
			for j := 0; j < 11; j++ {
				if cuts[j] || st.p[j] != st.p[j+1] {
					// j is last occurrence of st.p[j] in its block
					for _, f := range firsts {
						if f.idx < j && f.val == st.p[j] {
							ns := st
							ns.p[f.idx]--
							ns.p[j]++
							nxt[ns] = true
						}
					}
				}
			}
		}
		cur = nxt
	}
	// Target position vector for (0,1,2,3,4,7,5,6,10,8,9):
	var tpos C11
	for site, lbl := range target {
		tpos.p[lbl] = uint8(site)
	}
	fmt.Printf("  n=11 3-color exact BFS (blocks 7,3,1): terminals=%d, target reachable? %v\n", len(cur), cur[tpos])
	// Also check original (0,1,2,3,4,10,5,6,7,8,9) in same 3-color projection:
	// Wait: original is (0,1,2,3,4,10,5,6,7,8,9) -> block {0..6} at {0,1,2,3,4,6,7}, block {7,8,9} at {8,9,10}, block {10} at {5}
	orig := []int{0, 1, 2, 3, 4, 10, 5, 6, 7, 8, 9}
	var opos C11
	for site, lbl := range orig {
		opos.p[lbl] = uint8(site)
	}
	fmt.Printf("  n=11 original (1,2,3,4,5,11,6,7,8,9,10) reachable in same 3-color BFS? %v\n", cur[opos])
}

func main() {
	auditPermFile("data/cuda15-permutations.tsv", 15)
	auditPermFile("data/final17.tsv", 17)
	checkStrongBruhat()
}
