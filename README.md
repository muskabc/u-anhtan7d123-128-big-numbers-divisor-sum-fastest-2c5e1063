# 128 Big Numbers: Divisor Sum, Fastest

[![make.fun](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/muskabc/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/muskabc/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Computes sigma(X), the sum of all positive divisors, for up to 128 integers
X with 2 <= X <= 2^62 - 1, one answer per line in input order.

## Approach

Factorization-based, exact integer arithmetic throughout (answers can pass
2^64):

- One gcd against the product of all primes below 1,000 reveals which small
  prime factors a number has, so prime-heavy inputs skip trial division;
  present small factors are then divided out with their exponents.
- Primality is decided exactly for 64-bit inputs by a deterministic
  Miller-Rabin base set, so strong pseudoprimes and Carmichael numbers are
  never taken for primes.
- Perfect squares split immediately through their integer square root
  (prime squares and fourth powers included).
- Remaining composites are split by Pollard's rho with Brent's cycle
  search and a gcd batched every 256 steps; if a cycle closes without a
  factor, it restarts with the next polynomial constant.
- sigma is the product over prime powers p^e of 1 + p + ... + p^e.
  Repeated inputs are answered from a cache.

## Run

The grader runs `python3 -P -s main.py`; the program reads the single
`.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes the
matching `.out` file to `$MAKEFUN_OUTPUT_DIR` (default `/output`).
Input format: line 1 is N, then N lines each holding one integer.
Standard library only, no network.

## License

MIT, see [LICENSE](LICENSE).
