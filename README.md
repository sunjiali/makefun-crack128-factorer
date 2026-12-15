# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/sunjiali/makefun-crack128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/sunjiali/makefun-crack128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A pure-Python entry for the make.fun bounty "Crack 128 Big Numbers: Fastest
Python Factorer": factor batches of up to 128 integers below 2^62 into
primes, least CPU time wins. Each hidden case must finish under 0.75 s
including interpreter start.

## Algorithm

Per number, cheapest test first:

1. **Batch-gcd trial division.** The primes below 1000 are grouped into
   chunks whose product fits in 62 bits (24 chunks; the first holds the
   primes up to 47). One `math.gcd` per chunk tests a whole group of
   primes at once — locally a 62-bit gcd costs ~0.27 µs against ~11 µs
   for a 62-bit modular exponentiation, so stripping small factors this
   way is far cheaper than dividing by each prime in Python. Multiplicity
   of 2 is taken from the low bit directly.
2. **Deterministic Miller-Rabin**, with the smallest proven base set for
   the residual's size: bases 2/7/61 below 4,759,123,141, the first five
   prime bases below 2,152,302,898,747, and Sinclair's seven bases
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022) below 2^64. This is
   exact, so strong pseudoprimes and Carmichael numbers are judged
   correctly. A prime residual skips the remaining trial chunks.
3. **Pollard-Brent rho** for what is left, gcd batched every 128 steps.
   The difference product is reduced mod n only every four steps and the
   inner loop is unrolled, which measured ~462 ns/iteration locally
   versus ~598 ns for reducing every step (−23%). The polynomial and
   start point are derived deterministically from n, so repeated runs
   write identical bytes; an unlucky polynomial retries with the next
   derived one. Perfect squares split via `isqrt` and perfect cubes via
   a verified float cube root before rho runs, so prime powers never pay
   rho's sqrt(p) steps.

Repeated inputs are answered from a cache. Tuning notes from local
benchmarks: gcd batch 128 beat 64 and 256; trial division to 1000 beat
500 and 2000; chunk products capped at 2^62 beat 2^90/2^120/2^180.

## Run

The grader mounts one case at `/input/<id>.in` and expects
`/output/<id>.out`; `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` override
those directories. Input: line 1 is N (1–128), then N integers
(2 ≤ X ≤ 2^62 − 1). Output: N lines, each listing X's prime factors in
non-decreasing order separated by single spaces.

```bash
python3 -P -s main.py            # reads /input/*.in, writes /output/*.out
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

(With no input file present, `main.py` falls back to stdin/stdout.)

## Local timing

Measured on the build VM (shared CPU, Python 3.12; the grader runs
Python 3.13 on one CPU and scores CPU time net of a do-nothing control,
so compare shapes, not absolutes). Wall time per run including ~26 ms
interpreter start, median of 5–7 runs:

| Case | Median wall |
| --- | --- |
| Public example ex1-brief (3 numbers) | 44 ms |
| Public example ex2-edges (15 numbers) | 101 ms |
| Public example p1-practice (89 numbers) | 131 ms |
| Public example p2-full (128 numbers) | 75 ms |
| Synthetic hard128: 5 semiprimes ~2^31×2^31, 11 with both factors >2^24, rest mixed (123 numbers) | 277 ms |
| Synthetic primes128: 128 primes near 2^62 | 53 ms |
| Synthetic smooth / prime powers / pseudoprimes / uniform / near-2^62 mixes (104–128 numbers) | 31–174 ms |

All four public examples match the reference outputs byte for byte.
Synthetic cases were verified independently (factors sorted, each prime,
product equal to the input), and `factor()` was checked against naive
trial division for every n in 2..4999.

## License

MIT
