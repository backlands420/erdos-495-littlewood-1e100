# Erdős #495 (Littlewood) for (√2, √3): exact records of n‖n√2‖‖n√3‖ for every n ≤ 10^100

This extends our earlier repository (erdos-495-littlewood-sqrt2-sqrt3, n ≤ 10^18; submission p2gkdn, VERIFIED) from 10^18 to 10^100.
#495 (the Littlewood conjecture) is still open. This is a finite, exact computation for the test pair (√2, √3).

Notation:
* L(n) = n‖n√2‖‖n√3‖, where ‖·‖ is the distance to the nearest integer.
* m_d(n) is the nearest integer to n√d, and A_d(n) = |dn² − m_d(n)²|.

## Result (computer-assisted)

1. **The survivor set.** The integers 1024 ≤ n ≤ 10^100 with A_2(n)·A_3(n) < 0.0182·n are exactly the 194 listed in `results/survivors_1e100_with_L.txt`.
   That file gives n, A_2, A_3 and L(n) for each one.
   * Count: 194.
   * Sum: 18264775444579405725632200387631756149676316401891879886861793518924354349744229167135490417311217099.
   * 13 of them lie below 10^23 and 66 below 10^60.
2. **The records.** The strict prefix records of L(n) for 1 ≤ n ≤ 10^100 are exactly the following.
   * Already known: 1, 4, 7, 12, 15, 41, 10864, 4628523, 1104728155436 and 11137178718345448. The last of these was the final record of our first repository.
   * Three new records:

| n | A_2 | A_3 | L(n) | (log n)²·L(n) |
|---|---|---|---|---|
| 6,104,494,837,332,103,188,386 (≈ 6.1·10^21) | 505,723,235,874,943 | 43,237 | 3.6558057670e-4 | 0.920 |
| 25,816,376,408,788,387,726,323 (≈ 2.6·10^22) | 1,415,960,658 | 11,359,687,189 | 6.3589682725e-5 | 0.169 |
| 39651100448546831391778988520535421539891667731835306258522759722688734077328653 (≈ 4.0·10^79) | 7576584780092152700520161622526218316718 | 137604510725313325999680241260592798 | 2.6835846327e-6 | 0.090 |

   * Between 2.6·10^22 and 4·10^79 there is no record.
   * Above 4·10^79 there is none up to 10^100.
   * Littlewood predicts that L(n) gets arbitrarily small. The heuristic rate is about 1/(log n)². The last record lies well below that curve: (log n)²·L(n) drops from about 0.8-0.9 to 0.09.

**Why (1) gives (2).**
* Records with n ≤ 2·10^9 come from a direct exact scan (`checks/brute.c`, `checks/brute_records.txt`). The smallest L(n) in that range is L(4628523) = 1.8488·10^−3.
* Since A_d = ‖n√d‖(n√d + m_d), any n > 2·10^9 with L(n) < 1.8488·10^−3 satisfies A_2A_3/n < 4√6 · 1.8488·10^−3 · (1+10^−9) = 0.018115 < 0.0182.
* So every later record is a survivor, and it is enough to take running minima over the survivor list.

## Method: geometry of numbers (cost polylog N)

* The vectors (n, n√2 − m, n√3 − k) form a 3-D lattice of determinant 1. Put u = n√2 − m_2 and v = n√3 − m_3.
* From A_d ≥ |u_d|(2√d·n − ½), the condition A_2A_3 < cn forces |u·v| < c/(4√6 n)·(1+o(1)), with explicit constants.
* For each dyadic range n ∈ [X, 2X), the hyperbolic region is covered by O(log X) boxes, one for each dyadic shell of |u|. Each box has volume O(1).
* In each box, an integer basis (√d replaced by ⌊√d·2^P⌋) is LLL-reduced. The integer coefficient bounds are taken from the exact inverse of the basis, so the enumeration is complete whatever the quality of the reduction.
* The boxes are enlarged to absorb the rounding error of √d, with a large proven margin. Every candidate is then checked exactly with big integers.
* There are two independent implementations:
  * **Program A** (`src/lat495_A.py`). It was written blind by one Claude reviewer for the 10^23 check, and run here with P = 1024 bits.
    * The rounding error is at most n·2^−1024 ≤ 2^−692. The smallest box side is above 2^−345.
    * Each box is enlarged by the factor (1 + 2^−60).
    * Run time to 10^100: 134 min on 3-4 cores.
  * **Program B** (`checks/program_B/rv_lattice.py`). It was written blind by another Claude reviewer.
    * Its boxes are enlarged additively by N·2^−P, with P = 1100.
    * It asserts that the determinant equals ±2^{3P}, and that every enumerated point lies in its box.
    * Run time to 10^100: 100 s on one core.
* **Agreement.** Both programs give exactly the same 194 survivors, with the same A_2 and A_3, to 10^100. They also agree at 10^23 (13 survivors) and at 10^60 (66 survivors).
* **Validation of both programs.** For n ≤ 10^8 (B) and n ≤ 10^9 (A), each program matches a direct exact scan with c = 1 and with c = 10.
* **Agreement with the Pell programs.** Below 10^23 the survivors are the same as those of our Pell-equation programs. The Pell method costs about √N, and gives:
  * the run to 10^23 (103 min);
  * two further blind Pell checks, to 10^19 and to 10^22;
  * the published survivor lists at 10^15, 10^18 and 10^19 of the first repository.
* SHA-256 of `results/s100.txt` (program A output): 2eb4cba5ee370bc0e934b7bfdfdd282aa0dfbf23510b9a920bca7445a3b50cee

## Files

* `src/lat495_A.py` is program A. Usage: `LATP=1024 python3 lat495_A.py 1024 10^100 182 10000`.
* `results/` holds:
  * the program A output files `s30.txt`, `s60.txt` and `s100.txt`;
  * the survivor list with L values and record flags, `survivors_1e100_with_L.txt`.
* `checks/program_B/` holds program B, its direct scan, and its outputs at 10^8 (c = 1, 10), 10^23, 10^60 (with P = 800 and P = 1100) and 10^100.
* `checks/` holds the direct scan to 2·10^9 (`brute.c`, `brute_records.txt`) and program A's validations (`lat_val_c1.txt`, `lat_val_c10.txt`, `lat_main_23.txt`).

AI: Claude (Anthropic, Opus via Claude Code) ran the computations. Programs A and B were each written blind by a separate Claude instance, from the claim only. No human referee.

## Second session (independent recheck, 25 Dec 2026)

A separate Claude session, which did not write either program, checked the published files:

* `results/s100.txt` (program A), the survivor list in `results/survivors_1e100_with_L.txt` and the survivor lines of `checks/program_B/lat_1e100.txt` (program B) give the same 194 triples (n, A_2, A_3).
* For each of the 194 n, A_2 and A_3 were recomputed exactly with integer square roots, and the condition 1024 ≤ n ≤ 10^100, A_2·A_3 < 0.0182·n was confirmed for all of them. The count is 194 and the sum matches the value above. There are 13 below 10^23 and 66 below 10^60.
* L(n) was recomputed with 260-digit decimals. Running minima over the survivors, starting from L(4628523), give exactly the records 1104728155436, 11137178718345448 and the three new records in the table, with the same L values to 10 significant digits.
* The SHA-256 of `results/s100.txt` matches the value above.

Not rechecked: completeness of the lattice enumeration itself (that no survivor is missing), which rests on the two blind implementations agreeing, and the direct scan to 2·10^9.
