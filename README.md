# Divisor Sum Sprint — Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Laurent1031/divisor-sum-01/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Laurent1031/divisor-sum-01/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty
[Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3):
given up to 128 integers X with 2 <= X <= 2^62 - 1, print sigma(X),
the exact sum of all positive divisors of each X, one per line.

## How it works

- Small prime factors (primes up to 1000) are stripped with a single
  gcd against their primorial, instead of trial-dividing by each
  prime in Python; the gcd's own prime factors give the exponents.
- Perfect squares and cubes are recognised directly (integer square
  root; float cube root behind a mod-9 filter, verified exactly), so
  prime powers and squares of large primes never reach rho.
- Primality is deterministic Miller-Rabin: Sinclair's seven bases,
  proven for all n < 2^64, with smaller proven base sets below their
  thresholds. Strong pseudoprimes to small prime bases are judged
  composite.
- Remaining composites get a few Fermat steps (products of two close
  primes) and then Pollard-Brent rho with batched gcds, unrolled
  inner loops, and a polynomial constant/start derived from n itself
  (with retry on a failed attempt), so numbers built to stall
  x^2 + 1 from 2 do not stall this.
- sigma is accumulated exactly from the factorisation in Python
  integers; duplicate inputs are cached.

## Run

Python 3.13, standard library only:

```sh
python3 -P -s main.py
```

The program reads the only file in `$MAKEFUN_INPUT_DIR` (fallback
`/input`), whose first line is N followed by N lines each holding
one X, and writes the answers to the same basename with a `.out`
suffix in `$MAKEFUN_OUTPUT_DIR` (fallback `/output`).
