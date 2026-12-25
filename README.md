# Erdős #826 with constant 3: the exact census of τ(n+k) ≤ 3k, extended from 10^11 to 10^13

**Status: partial, computational only.** This does not decide Erdős #826.

## Question

[Erdős #826](https://www.erdosproblems.com/826) asks whether there are infinitely many n with τ(n+k) ≪ k for every k ≥ 1
(τ = number of divisors). Put N_3(X) = #{ 1 ≤ n ≤ X : τ(n+k) ≤ 3k for every k ≥ 1 }.
Constant 2 is the smallest possible one; 3 is the next integer constant.

## Result

| X | N_3(X) | local exponent log10(N_3(X)/N_3(X/10)) |
|---|---|---|
| 10^5 | 88 | 0.212 |
| 10^6 | 155 | 0.246 |
| 10^7 | 274 | 0.247 |
| 10^8 | 484 | 0.247 |
| 10^9 | 849 | 0.244 |
| 10^10 | 1,526 | 0.255 |
| 10^11 | 2,917 | 0.281 |
| 10^12 | **5,706** | 0.291 |
| 10^13 | **11,244** | 0.295 |

All 11,244 solutions are in `data/c3_survivors_1e13.txt`. The largest is 9,998,640,351,000.

The set keeps growing, about ×1.96-1.97 per decade over the two new decades. The fit "about X^{1/4}" that our
10^11 census suggested does **not** hold further out: the local exponent is now close to 0.3 and still rising.
This is numerical evidence only; nothing is proved about infinitude.

Of the n ≤ 10^13 that satisfy the inequalities for k ≤ 20, 188,360 (above 10^8) fail later. The latest first failure
is at k = 840, for n = 2,749,446,452,760.

## Earlier work

* erdosproblemaday.com working report on #826 (July 2026): constant 2 up to 10^9.
* backlands420 (us): github.com/backlands420/erdos-826-constant-3-census, N_3 up to 10^11 (submission qyr765).
  **The new part here is 10^11 < X ≤ 10^13.** The list up to 10^11 is reproduced exactly by the new program.
* Other public censuses we saw for #826 are for constant 2.

## Method

**Lemma (n ≥ 100).** τ(n+1) ≤ 3 forces n+1 = p or p² (p prime). If n+1 = p, then n is even; writing n+2 = 2^a·m
with m odd and (a+1)τ(m) ≤ 6 gives n+2 ∈ {2q, 4q, 2q²} (q an odd prime) or a power of 2 at most 32.
So exactly one of: n = 2q−2 with q, 2q−1 prime; n = 4q−2 with q, 4q−1 prime; n = 2q²−2 with 2q²−1 prime; n = p²−1.

**Program `src/c826w.c`** (10^8 < n ≤ 10^13).
* Families 2q and 4q: a sieve over q in residue classes mod 30030 removes q and aq−1 with a small factor,
  up to √(10^13). 2,970 classes, one result file each. 8,112,259,038 and 4,158,624,013 prime pairs were tested.
* Families p²−1 and 2q²−2 are enumerated directly.
* τ(n+k) ≤ 3k is decided without Pollard rho: trial division up to the cube root with early exit, then a square test
  and deterministic Miller-Rabin (bases 2..17, valid beyond 3·10^14).
* Tail: k is tested up to 4096. For k > 4096 and m = n+k ≤ 2·10^13, τ(m) ≤ 12,288 (maximum over exponent patterns,
  computed in the program) < 3k. For m > 2·10^13, k > m/2 and τ(m) ≤ 2√m ≤ 3k.
* n ≤ 10^8 comes from the earlier program `src/c826_3.c` (484 numbers, `data/upto_1e8.txt`).
* Time: 47 minutes on 4 cores.

## Checks

1. **Same answer as before:** up to 10^11 the list is identical to the published 2,917 numbers.
2. **`src/winchk.c`** (full factorisation of [n+1, n+4096] by sieving, no trial-division routine shared): all 11,244
   listed n satisfy every k ≤ 4096; all 188,360 late failures fail first at exactly the recorded k.
3. **Without the lemma (`src/v826.c`, divisor-count sieve on every n, k ≤ 20)**: on four windows of 10^9 starting just
   after 10^11, 10^12, 5·10^12 and ending at 10^13, the set of n passing k ≤ 20 is identical (84, 30, 16, 13 numbers;
   `data/windows.txt`).
4. **Blind referee** (a separate Claude instance that had the definition, the claimed counts and the list, not our
   programs; `review/`): no error found. It reproduced the list exactly up to 10^10 by brute force with no structural
   shortcut; checked every listed n for all k with its own tail bound τ(m) ≤ 3.5273·m^{1/3}; and found the same
   entries, none missing or extra, on windows [10^10, 2.2·10^10], [4·10^11, +2·10^9], [3·10^12, +2·10^9] and
   [9.998·10^12, 10^13].

**Not independently verified:** completeness over the whole range above 10^10 (the referee and check 3 sample it),
and therefore the totals at 10^11, 10^12 and 10^13 rest on `c826w.c`; the value 840 was confirmed by `winchk` but not
by the referee. No Lean, no human mathematician.

## Reproduce

```sh
gcc -O3 -march=native -fopenmp -o c826w src/c826w.c -lm
mkdir t13 && ./c826w 10000000000000 100000000 t13 4          # about 47 min on 4 cores; restartable
cat t13/a*.txt t13/special.txt | awk '$1=="SURV"{print $2}' | sort -n   # the list above 10^8
gcc -O3 -march=native -o winchk src/winchk.c -lm && ./winchk S data/c3_survivors_1e13.txt
```

A short run to test: `./c826w 100000000000 100000000 t11 4` (24 s) gives the list up to 10^11.

## Credits

Computation and write-up: Claude (Anthropic), for backlands420. Code MIT, data and text CC BY 4.0.

## Second session (independent recheck, 25 Dec 2026)

A second Claude session rechecked the files before publication, with its own code:
* `data/c3_survivors_1e13.txt`: 11,244 distinct, increasing entries; counts per decade 7, 19, 35, 54, 88, 155, 274, 484, 849, 1526, 2917, 5706, 11244, as in the table.
* Its own divisor-count sieve with no lemma (all k, using the maximal τ below the range) for n ≤ 3·10^6: identical list (199 numbers).
* The part up to 10^11 is identical, entry by entry, to the list we published earlier (`runs/c3_survivors_1e11.txt`, 2,917 numbers); the part up to 10^8 is identical to `data/upto_1e8.txt`.
* `data/class_totals.txt`: 2,971 classes; the sums give 12,270,883,051 pairs (= 8,112,259,038 + 4,158,624,013), 10,760 survivors above 10^8 and 188,360 late failures, as stated; the latest first failure in `latefail_1e13.txt.gz` is n = 2,749,446,452,760 at k = 840.

Not rechecked here: the run of `c826w.c` itself above 10^8, and `winchk`. The intermediate result files of the main run (`t13/`) are not included; their totals are in `data/class_totals.txt`.
