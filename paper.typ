#set page(paper: "us-letter", margin: (x: 0.95in, y: 0.9in), numbering: "1")
#set text(font: "New Computer Modern", size: 10pt)
#set par(justify: true, leading: 0.6em)
#set heading(numbering: "1.1")

#show heading.where(level: 1): it => block(above: 1.35em, below: 0.55em, text(size: 12.5pt, weight: "bold", it))
#show heading.where(level: 2): it => block(above: 1.05em, below: 0.4em, text(size: 10.8pt, weight: "bold", it))

#let thm(kind, title: none, body) = block(
  above: 0.75em,
  below: 0.75em,
  inset: (left: 0.8em, y: 0.3em),
  stroke: (left: 1.5pt + luma(140)),
  [
    #text(weight: "bold")[#kind#if title != none [ (#title)].] #body
  ],
)

#let proof(body) = block(
  above: 0.25em,
  below: 0.85em,
  [
    #emph[Proof.] #body #h(1fr) $square.stroked$
  ],
)

#align(center)[
  #text(size: 15pt, weight: "bold")[Random Labeled Chip-Firing on Stars and the Odd Line:\ Counterexamples to Star Conjecture 6.1, Exact Laws, and New Counts]
  #v(0.45em)
  #text(size: 10.5pt)[Praveen Perera]
  #v(0.15em)
  #text(size: 9pt, fill: luma(90))[December 14, 2026]
]

#v(0.6em)
#block(inset: (x: 1.4em), text(size: 9.4pt)[
  *Abstract.* We establish four results on random labeled chip-firing on infinite star graphs (Gonzalez-Zugasti, Lynch, and Snustad, arXiv:2510.27082) and on the odd integer line (Hopkins, McConville, and Propp, arXiv:1612.06816), and report exact reachable permutation counts for 15 and 17 chips.
  First, on the $k$-star with $m = 3$ chips per branch, the number of middle-column descents grows linearly in probability, so the total probability of reaching a standard Young tableau (SYT) tends to $0$ as $k -> oo$. Pairwise, a specific nonstandard tableau strictly beats a specific SYT for every $k >= 3$, starting at 9 chips ($k = 3$); both the 9-chip counterexample and $P("SYT") -> 0$ hold under all three natural randomization conventions (uniform vertex and subset, uniform legal move, and uniform stabilization sequence). We also record a counting erratum in Figure 5 of arXiv:2510.27082 for $(k, m) = (2, 3)$.
  Second, for $m = 2$ on any $k$-star, every reachable $k times 2$ tableau with rows $(a_i, b_i)$ has exact probability $2^c \/ binom(2k, k)$, where $c = 1 + \#\{i < k : b_i < a_(i+1)\}$, proving the totally sorted tableau is the unique mode under all three protocols.
  Third, on the odd line with $n = 2m + 1 >= 5$ chips, a last-meeting involution gives $P(pi) - P(s_a pi) = P(pi "and" \{a, a+1\} "last separated jointly")$, proving the identity permutation is the unique mode under all three HMP random protocols.
  Fourth, exact collision-free CUDA layer search and a reverse-recurrence projection closure yield $a(7) = 6,941$ (15 chips) and $a(8) = 17,009$ (17 chips) for OEIS A282901, with maximum inversion counts $7$ and $8$.
])
#v(0.6em)

= Introduction

In labeled chip-firing, distinct chips $1, dots, N$ begin at one origin vertex and fire in sorted subsets until every vertex is stable. Unlike unlabeled chip-firing, the final arrangement of labels depends on the firing history. We resolve several probabilistic and enumerative questions from two papers:

+ *Star graphs (`arXiv:2510.27082`).* Gonzalez-Zugasti, Lynch, and Snustad study $k m$ chips on the infinite $k$-star (a center of degree $k$ attached to $k$ infinite rays). Their Conjecture 6.1 conjectures that under random firing, (a) the totally sorted tableau is the most likely stable configuration, and (b) _"SYT configurations are more likely to occur than non-SYT configurations."_ For $m = 3$, we disprove both the aggregate reading ($P("SYT") > P("non-SYT")$) for large $k$ and the pairwise reading (every SYT beats every non-SYT) for every $k >= 3$. The average-per-configuration reading ($P("SYT")\/|"SYT"| > P("non-SYT")\/|"non-SYT"|$) and the mode for $m >= 3$ remain open. For $m = 2$, we prove the exact probability formula for every reachable tableau, settling clause (a).
+ *Odd integer line (`arXiv:1612.06816`).* Hopkins, McConville, and Propp (HMP) study $n = 2m + 1$ chips on $ZZ$. We prove that the identity permutation is the unique mode for all odd $n >= 5$ under all three random protocols in HMP §3.2 (HMP Conjecture 27 on the limiting probability $1\/3$ remains open), and compute the exact reachable permutation counts for $15$ and $17$ chips (OEIS A282901).

All analytical proofs below are self-contained. Independent stdlib-only Go verification programs, complete terminal tables for $n = 15$ and $n = 17$, and the CUDA sources accompany this preprint.

= Disproving the Final Clause of Star Conjecture 6.1 ($m = 3$)

Start with $3k$ labeled chips at the center of the infinite $k$-star. Under _Protocol A_ (the verbal rule of Conjecture 6.1), each move chooses a ready vertex uniformly at random and then chooses a uniform subset of the required size without replacement: a center firing sends $k$ chosen chips in increasing order to branches $1, dots, k$ at distance $1$, and a branch firing sends the smaller of $2$ chosen chips inward and the larger outward. The stable outcome places $3$ chips on each branch, read as a $k times 3$ tableau with rows sorted from the center outward.

== Pairwise Counterexamples for All $k >= 3$ and Protocol Robustness

#thm("Proposition", title: [Pairwise failure for all $k >= 3$])[
  With $m = 3$ under Protocol A, for every $k >= 3$ there exist a nonstandard reachable tableau and a standard Young tableau such that the nonstandard tableau has strictly higher probability.
]

*Small cases ($k = 3, 4, 5, 6$).* After the first two forced center firings, the labels form a uniform ordered partition $(X, Y, Z)$ of $\{1, dots, 3k\}$ into three $k$-sets ($M = (3k)!\/(k!)^3$ possibilities). Let $S subset.eq \{1, dots, k\}$ be the branches that fire before the third center firing; conditional on $|S| = s$, $S$ is uniform over $s$-subsets, $s$ is uniform on $\{0, dots, k\}$, the third center firing selects a uniform $k$-subset $T$ of the $k + s$ chips at the center, and each branch $i in.not S$ makes an independent uniform pair choice from its triple $\{X_i, Y_i, T_i\}$. Each elementary outcome at $|S| = s$ therefore has exact probability
$ 1 / (M (k + 1) binom(k, s) binom(k + s, k) 3^(k - s)). $
At $k = 3$ ($9$ chips), there are $47$ reachable tableaux ($42$ SYTs, $5$ non-SYTs). The nonstandard tableau $N_3$ with rows $(1,4,5), (2,3,7), (6,8,9)$ has exact probability $6,720 \/ 3,628,800 = 1\/540$, strictly exceeding the standard tableau $S_3$ with rows $(1,4,7), (2,5,8), (3,6,9)$ at $6,426 \/ 3,628,800 = 17\/9,600$ (breakdown across $s = 0, 1, 2, 3$: elementary outcome counts $(96, 624, 280, 0)$ vs. $(90, 210, 218, 84)$ with weights $(20, 5, 6, 27)$ over $3,628,800$).

Because Figure 5 of `arXiv:2510.27082` counts complete stabilization sequences while HMP also studies uniform legal moves, we independently computed $(k, m) = (3, 3)$ from first principles under all three natural randomization conventions: *Protocol A* (uniform ready vertex, then uniform subset), *Protocol B* (uniform over all legal `(vertex, subset)` moves), and *Protocol C* (uniform over all complete stabilization sequences, the Figure 5 model).

#figure(
  table(
    columns: 6,
    align: (left, right, right, right, right, right),
    stroke: 0.5pt + luma(180),
    inset: 4pt,
    [*Protocol*], [*Mode*], [*Min SYT ($S_3$)*], [*Max non-SYT ($N_3$)*], [*Violations*], [$P("SYT")$],
    [A (vertex + subset)], [$59\/420$], [$6,426 \/ 3,628,800$], [$6,720 \/ 3,628,800$], [1], [$2509\/2520$],
    [B (legal move)], [$13117\/92400$], [$809 \/ 554,400$], [$1,480 \/ 554,400$], [4], [$2066\/2079$],
    [C (sequence, Fig. 5)], [$558\/3955$], [$95 \/ 56,952$], [$149 \/ 71,190$], [3], [$1012\/1017$],
  ),
  caption: [Exact probabilities at $(k, m) = (3, 3)$ across all three natural protocols (Protocol C total sequences: $3,690,489,600$). Pairwise violations occur under every protocol and are larger under B ($1.83 times$) and C ($1.25 times$).],
)

Exact weighted enumeration under Protocol A gives the same pairwise failure for $k = 4, 5, 6$:

#figure(
  table(
    columns: 6,
    align: (right, right, right, right, right, right),
    stroke: 0.5pt + luma(180),
    inset: 4pt,
    [$k$], [*Reachable*], [*Nonstandard*], [*Max non-SYT mass*], [*Min SYT mass*], [*Denominator*],
    [3], [47], [5], [6,720], [6,426], [3,628,800],
    [4], [655], [193], [974,144], [123,576], [1,964,655,000],
    [5], [12,019], [6,013], [81,077,040], [1,387,968], [617,876,138,880],
    [6], [270,023], [182,507], [99,050,816,736], [219,067,764], [2,695,999,552,646,400],
  ),
  caption: [Exact Protocol A extremal masses for $k = 3..6$ ($k = 3, 4$ independently reproduced without algebraic folding on CPU; $k = 5, 6$ computed by audited CUDA enumeration).],
)

*Erratum in Figure 5 of `arXiv:2510.27082`.* For $(k, m) = (2, 3)$, Figure 5 reports stabilization-sequence counts $8,568$, $22,680$, $22,680$ (for $[1,3,4],[2,5,6]$), $51,408$, $74,088$, summing to $179,424$. Since the first two forced center moves have $binom(6,2) binom(4,2) = 90$ symmetric branches to the same unlabeled state, the total must be divisible by $90$ (whereas $179,424 equiv 54 mod 90$). First-principles enumeration gives *$24,696$* for $[1,3,4],[2,5,6]$ and total *$181,440 = 90 times 2,016$*, matching the other four entries verbatim.

#proof[
  (Computer-free proof for all $k >= 7$.) Require the first three moves to fire the center (probability $1\/(k+1)$, so $T = Z$). Arrange that branches $1, 2, 3$ receive triples $(1,4,5)$, $(2,6,7)$, $(3,8,9)$: choose which of $(X, Y, Z)$ starts with $(1,2,3)$ ($3$ ways) and split each pair $(4,5)$, $(6,7)$, $(8,9)$ across the remaining two lists ($2^3 = 8$ ways), giving $24$ prefix choices. For each rank $i >= 4$, assign $\{3i - 2, 3i - 1, 3i\}$ one per list ($6^(k-3)$ independent choices), yielding $24 dot 6^(k-3)$ distinct ordered partitions.

  At branch $1$ fire $1$ with either $4$ or $5$ ($2$ choices); at branch $2$ fire $(6, 7)$ ($1$ choice); at branch $3$ fire $3$ with either $8$ or $9$ ($2$ choices); probability $4\/27$. Branches $i >= 4$ may choose any pair and remain separated in blocks $\{3i-2, 3i-1, 3i\}$, finishing in sorted order. On branches $1, 2, 3$, the returns are $1, 6, 3$, so center firing 4 sends back $1, 3, 6$. The next returns are $1, 2, 6$, sent back by center firing 5. At distance $2$, the pairs are $\{4,5\}$, $\{3,7\}$, $\{8,9\}$. The final returns and center firing 6 both give $1, 2, 6$, yielding the nonstandard tableau with first three rows $(1,4,5), (2,3,7), (6,8,9)$ and probability at least
  $ (96 dot 6^(k-3)) / (27 (k + 1) M). $
  By the hook-length formula, there are $2 M \/ ((k + 1)^2 (k + 2))$ SYTs of shape $k times 3$, all reachable by Theorem 5.3 of `arXiv:2510.27082`. At least one SYT has probability at most the reciprocal of this count. The ratio of the nonstandard lower bound to that reciprocal is
  $ (192 dot 6^(k-3)) / (27 (k + 1)^3 (k + 2)), $
  which equals $248,832 \/ 124,416 = 2$ at $k = 7$ and increases by factor $6(k+1)^3 \/ ((k+2)^2(k+3)) > 3.79$ thereafter.
]

== Asymptotic Failure ($P("SYT") -> 0$) and Linear Middle-Column Descents

#thm("Theorem", title: [Linear descents on the $k$-star with $m = 3$])[
  Under Protocol A with $m = 3$, let $D_k$ be the number of descents in the middle column of the final $k times 3$ tableau. Then
  $ lim_(c arrow.b 0) liminf_(k -> oo) P(D_k >= c k) = 1. $
  In particular, $P("SYT") <= P(D_k = 0) -> 0$ as $k -> oo$.
]

#proof[
  *Step 1 (Priority coupling and deterministic descent condition).* Give the center and the $k$ branches independent $"Unif"(0,1)$ priorities; conditional on the center's priority $p$, the early-firing set $S$ has i.i.d. $"Bern"(p)$ indicators independent of $(X, Y, Z)$. Write $D_1 < dots < D_k$ for the chips sent by center firing 4 and $E_1 < dots < E_k$ for center firing 5.

  Fix $L >= 1$ with $L + floor(sqrt(L)) <= k$ and call labels $<= 3L$ *small*. Let $x, y, z, t$ be the numbers of small labels in $X, Y, Z, T$. Suppose
  $ x > L + sqrt(L), quad z > L + sqrt(L), quad t < L - sqrt(L). $
  Then $y = 3L - x - z < L - 2 sqrt(L)$, so on every branch $i in [L, L + floor(sqrt(L))]$, $X_i$ is small while $Y_i, T_i$ are large. The center retains $z + |S inter [1, x]| - t$ small chips after firing 3, and every branch $i in [1, t] backslash S$ has both $X_i$ and $T_i$ small and therefore returns a small chip, contributing $t - |S inter [1, t]|$ small returns. Since $t < x$, center firing 4 sends at least $z + |S inter (t, x]| >= z > L + sqrt(L)$ small chips, so $D_i$ (and hence $E_i <= D_i$, as all returns from branches $1..i$ are $<= D_i$) is small throughout $[L, L + floor(sqrt(L))]$.

  Let $R_i$ be the chip left at distance $1$ just before firing 4 and $O_i$ the chip at distance $2$, and set $V_i = max(R_i, D_i)$. Independent of firing order between distance $2$ and center firing 5, the final middle entry of branch $i$ is $max(E_i, min(O_i, V_i))$. For $i in [L, L + floor(sqrt(L))] backslash S$, the triple $\{X_i, Y_i, T_i\}$ has one small chip $X_i$ and two large chips: if the pair choice includes $X_i$, both remaining chips are large and the middle entry is large; if it omits $X_i$, then $R_i = X_i$ is small and the middle entry is small. Thus any consecutive pair $(i, i+1)$ in $[L, L + floor(sqrt(L))]$ with $i, i+1 in.not S$, branch $i$ including $X_i$, and branch $i+1$ omitting $X_(i+1)$ forces a middle-column descent (a *witness*, occurring with probability $rho = (1 - p)^2 (2\/3)(1\/3) > 0$, independent across disjoint pairs).

  *Step 2 (Functional CLT and Blumenthal 0-1 law).* Fix $p in (0, 1)$, $H > 0$, and $q = 1\/(1 + p)$, and set $q_k = q + H\/sqrt(k) < 1$ for large $k$. Assign independent $"Unif"(0,1)$ marks to the $k$ labels of $Z$ in rank order and to the $k$ possible branch returns, with indicators $A_i, B_i$ of being $< q_k$. The total number of eligible marks $< q_k$ is $sum_(i=1)^k (A_i + S_i B_i)$, with mean $k + (1 + p) H sqrt(k)$ and variance $<= 2k$; by Chebyshev's inequality, at least $k$ such marks exist with probability $>= 1 - 2\/H^2$. On this event, whenever $x, z in (L + 3 sqrt(L), L + 4 sqrt(L))$, we have $max(x, y) = x <= floor(L + 4 sqrt(L))$, so $t <= U_L := sum_(i=1)^(floor(L + 4 sqrt(L))) (A_i + S_i B_i)$.

  Restrict to $1 <= L <= k\/4$. Replacing the exact multinomial counts $(k, k, k)$ of $(X, Y, Z)$ by i.i.d. uniform source symbols changes the probability of any event depending on the first $3 ceil(k\/4)$ symbols (plus independent marks and branch choices) by at most a universal constant factor via Stirling's approximation to the multinomial density ratio. In the independent model with $u = L\/k in [0, 1\/4]$, the linearly interpolated processes $(x - L, z - L, U_L - L)\/sqrt(k)$ converge jointly to $(X(u), Z(u), W(u) + 4 sqrt(u) + (1 + p) H u)$, where $(X, Z)$ is planar Brownian motion with nonsingular covariance matrix $mat(2\/3, -1\/3; -1\/3, 2\/3)$ per unit time and $W$ is an independent Brownian motion with positive variance $"Var"(A_1 + S_1 B_1)$ at $q$ (using Kolmogorov's maximal inequality to couple $q_k$ to $q$ with error $o_p(sqrt(k))$ and uniform convergence $floor(L + 4 sqrt(L))\/k -> u$).

  At small $u > 0$, the strict inequalities $3 sqrt(u) < X(u), Z(u) < 4 sqrt(u)$ and $W(u) + (1 + p) H u < -6 sqrt(u)$ have a positive limiting probability by Brownian scaling, so by Blumenthal's zero-one law they hold at arbitrarily small $u > 0$ almost surely. Continuity yields a closed subinterval of $(0, 1\/4)$ of length $> 2 delta$ with probability arbitrarily close to $1$ for small $delta > 0$. Because strict inequalities on a compact subinterval form an open set in the uniform norm, the finite star attains a stretch of at least $delta k$ consecutive eligible $L$ with probability arbitrarily close to $1$. On every window of length $delta k$, disjoint consecutive pairs $(L, L+1)$ yield at least $rho delta k \/ 4$ distinct witnesses with probability $-> 1$ by a binomial tail and union bound. Choosing $H$ large, then $delta$ small, and integrating over $p tilde "Unif"(0,1)$ via Fatou's lemma and bounded convergence completes the proof.
]

*Remark (Protocols B and C).* Under Protocol C, every continuation after center firing 4 enters the same unlabeled endgame, so $P_C(|S| = s) prop binom(k + s, k) 3^(k - s)}$, which concentrates sharply at $s\/k -> p = 1\/2 in (0, 1)$; therefore $P("SYT") -> 0$ and linear descents hold under Protocol C directly. Under Protocol B, $|S| in \{1, 2\}$ w.h.p. ($p = 0$), and the same descent mechanism with $x approx L + 4 sqrt(L)$ and $y, z approx L - 2 sqrt(L)$ still forces $P("SYT") -> 0$.

= Exact Two-Column Star Law ($m = 2$)

#thm("Theorem", title: [Exact law for $k times 2$ star tableaux])[
  For $m = 2$ and every $k >= 1$, write row $i$ of a reachable $k times 2$ tableau as $(a_i, b_i)$ from the center outward, and set $c = 1 + \#\{1 <= i < k : b_i < a_(i+1)\}$. Under each of Protocols A, B, and C, the exact probability of this tableau is
  $ 2^c / binom(2k, k). $
  In particular, the totally sorted tableau ($c = k$, rows $(2i-1, 2i)$) is the unique mode with probability $2^k \/ binom(2k, k)$, proving the first clause of Conjecture 6.1 for $m = 2$.
]

#proof[
  The first two moves must fire the center, partitioning $\{1, dots, 2k\}$ uniformly into two sorted $k$-subsets $x_1 < dots < x_k$ and $y_1 < dots < y_k$. Each branch then has exactly $2$ chips (one legal move) and must fire once before the final center firing, returning $min(x_i, y_i)$ and leaving $max(x_i, y_i)$ at distance $2$. Since both lists are increasing, the final center firing returns each minimum to its own branch regardless of branch firing order, so the law is identical across Protocols A, B, and C.

  For a fixed reachable (standard) tableau with rows $(a_i, b_i)$, assigning which element of each row came from $x$ yields valid increasing lists $(x, y)$ if and only if consecutive rows with $b_i > a_(i+1)$ share the same orientation (otherwise one list places $b_i$ before $a_(i+1)$), while boundaries with $b_i < a_(i+1)$ are independent. Thus the $c$ orientation blocks yield exactly $2^c$ of the $binom(2k, k)$ equiprobable first subsets. Maximizing $c <= k$ forces $b_i < a_(i+1)$ for all $i$, uniquely giving $(a_i, b_i) = (2i-1, 2i)$.
]

= Unique Mode on the Odd Integer Line ($n = 2m + 1 >= 5$)

Start with $n = 2m + 1$ labeled chips at site $0$ on $ZZ$. A legal firing chooses two chips at the same site and moves the smaller one step left and the larger one step right. HMP §3.2 considers three random protocols: (1) uniform ready site, then uniform pair; (2) uniform over all legal `(site, pair)` moves; (3) uniform pair at the leftmost ready site (or any site-selection rule depending only on unlabeled occupancies).

#thm("Theorem", title: "Odd-line unique mode")[
  For every odd $n = 2m + 1 >= 5$ and each of the three HMP random protocols, the sorted identity permutation is the unique most probable terminal permutation. More strongly, whenever $a$ lies left of $a + 1$ in a terminal permutation $pi$,
  $ P(pi) - P(s_a pi) = P(pi "and the last separation of" \{a, a+1\} "was a joint firing"). $
]

#proof[
  Under any of the three protocols, unlabeled site occupancies depend only on the sequence of fired sites, so all labeled histories sharing the same fired-site sequence have equal probability. Let $tau = s_a pi$ swap values $a$ and $a + 1$ in $pi$. In any history ending at $tau$, the last separation of $\{a, a+1\}$ cannot be a joint firing (which separates them in increasing order, and separated chips cannot pass without meeting). Starting from their last common configuration, swapping the names $a <-> a + 1$ for the remainder of the history preserves legality, preserves every fired site (hence probability), and bijects histories ending at $tau$ onto histories ending at $pi$ whose last separation of $\{a, a+1\}$ was not joint. This establishes the identity and shows $P(pi) >= P(s_a pi)$ for every adjacent-value inversion.

  For strictness at the identity, label chips $-m, dots, m$ ($m >= 2$). For any consecutive pair not containing $0$, hold $0$ stationary at site $0$ and stabilize the other $2m$ chips: by HMP's even sorting theorem, the outcome is uniquely sorted, so every consecutive pair on the same side of $0$ must last separate jointly (otherwise the same suffix swap would produce a non-identity even outcome).

  For the pair $(-1, 0)$, hold $\{-m, 0, m\}$ at the origin and stabilize the remaining $2m - 2$ chips to place $plus.minus j$ at $plus.minus j$ ($1 <= j <= m-1$). Fire $(-m, m)$ at $0$ and sweep outward on both sides through distances $1, dots, m-1$, placing $plus.minus m$ at $plus.minus m$, $plus.minus 1$ at $0$, and $plus.minus j$ at $plus.minus (j-1)$ ($2 <= j <= m-1$). Inductively for $r = m-1$ down to $3$, fire $(-1, 1)$ at $0$ and sweep distances $1, dots, r-1$ to settle $plus.minus r$ at $plus.minus r$. At $r = 2$ ($m >= 3$), fire $(-1, 1)$ at $0$ and fire the pair at $-1$, settling $-2$ at $-2$, leaving $-1$ at $0$ and $\{1, 2\}$ at $1$ (for $m = 2$, reach the same state via $(-2, 2)$, $(-1, 1)$, then firing at $-1$). Finally, fire $(-1, 0)$ at $0$ and $(0, 2)$ at $1$ (leaving $1$ at $1$), ending sorted with $(-1, 0)$ last separated jointly. Reflection gives $(0, 1)$.
]

= Exact Reachable Counts at 15 and 17 Chips (OEIS A282901)

For $n = 2m + 1$ chips on $ZZ$, shifting site coordinates by $m$ yields $v_i in \{0, dots, 2m\}$ with constant coordinate sum $m(2m+1)$ and quadratic layer depth $1\/2 sum_i (v_i - m)^2$, so every run stabilizes in exactly $sum_(j=1)^m j^2$ moves ($140$ for $n = 15$; $204$ for $n = 17$).

#figure(
  table(
    columns: 11,
    align: right,
    stroke: 0.5pt + luma(180),
    inset: 3.5pt,
    [*Inversions*], [0], [1], [2], [3], [4], [5], [6], [7], [8], [*Total*],
    [15 chips ($a(7)$)], [1], [14], [102], [501], [1,601], [2,284], [1,712], [726], [0], [*6,941*],
    [17 chips ($a(8)$)], [1], [16], [133], [749], [2,814], [4,810], [4,471], [2,886], [1,129], [*17,009*],
  ),
  caption: [Exact inversion histograms and totals extending OEIS A282901 ($1, 3, 12, 54, 232, 819, 2555, 6941, 17009$).],
)

*Method.* For $n = 15$, an exact collision-free full-key CUDA layer search (using reflection symmetry, $4$-bit nibbles per label) expanded all $101,366,600,643$ reachable states ($963,313,491,957$ edges; peak half-orbit layer $1,351,673,416$ at depth $46$) in $103.6$ s on an RTX 5090, yielding $6,941$ terminals.

For $n = 17$, direct forward expansion exceeds GPU memory, so we combine two exact properties holding at every intermediate layer:
+ *Exchange & Projection.* Swapping any $v_i > v_(i+1)$ preserves reachability (by the same last-meeting suffix swap). Partitioning labels into contiguous color blocks, a word with sorted coordinates inside each block is reachable if and only if its colored projection is reachable.
+ *Exact Reverse Recurrence.* Given a query word $v$, cut after every strict decrease $v_i > v_(i+1)$. Then $v$ is reachable if and only if at least one predecessor obtained by moving the last occurrence of $x - 1$ in a block and the first occurrence of $x + 1$ in a weakly later block to $x$ (testing $i < j$ with $v_j = v_i + 2$, $v_i != v_(i+1)$, $v_j != v_(j-1)$) is reachable. Each step drops layer depth by $1$ and never adds a cut.

Delayed-chip insertions plus exchange closure gave a lower bound of $16,964$ terminals, while exact $1$-, $2$-, $3$-, and selected $4$-cut projections left $22,235$ candidates. Two reverse-recurrence passes using exact windowed $2$-cut projection tables resolved every remaining candidate with zero open states (proving $45$ more reachable and excluding all others; final pass $21.7$ s), closing both bounds at *$17,009$*.

*Verification and caveat.* All CUDA kernels passed line-by-line audit (confirming full-key checks, zero-nibble disambiguation via HMP Lemma 12, and non-aliasing on all viable reverse candidates). Independent Go scripts verified the reverse recurrence against brute force on $n = 7, 9$ ($0$ false positives, $0$ false negatives) and confirmed that all $6,941$ and $17,009$ output permutations satisfy Lemma 12, all $n + 1$ HMP add-a-chip insertions, reflection invariance, and left-weak-order closure (while strong Bruhat closure already fails at $n = 11$, where $(1,2,3,4,5,8,6,7,11,9,10)$ is excluded by the 3-color projection $\{1..7\}, \{8,9,10\}, \{11\}$). As these two counts come from one audited custom CUDA implementation rather than two independent GPU solvers, complete output tables and sources are archived with SHA-256 checksums for independent reproduction.
