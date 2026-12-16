# makefun-crack128-7c7273eb-v5

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Zikri167/makefun-crack128-7c7273eb-v5/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Zikri167/makefun-crack128-7c7273eb-v5/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fastest-Python entry for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
factor up to 128 integers below 2^62 into primes, least CPU time wins.

## Approach

- Factor each distinct value once; strip small prime factors up to
  10000 in batch with a primorial gcd, then divide the located primes
  out with multiplicity.
- Decide primality with deterministic Miller-Rabin bases tiered by
  size (exact below 2^64), so strong pseudoprimes and Carmichael
  numbers are judged correctly. Perfect squares and cubes are peeled
  with exact integer roots.
- Split composites with a staged packed Pollard p-1 probe (checkpoints
  at bounds 200/600/1000/1400), then Pollard-Brent rho packing several
  composites into one sequence modulo their product (CRT packing)
  with batched gcds and precise per-batch caps.
- Large balanced semiprimes go to a small single-polynomial quadratic
  sieve (bytearray sieve, factor base about 1700, bitset Gaussian
  elimination); rho with a larger cap remains the fallback whenever
  the sieve does not produce a factor.

## Run it

In grading, the program reads the single file in `/input` and writes the
matching file in `/output`. Locally it falls back to stdin/stdout:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=63s6rw9w&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
