# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/shincanx/crack128-factorer-x9k2p/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/shincanx/crack128-factorer-x9k2p/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the [make.fun bounty "Crack 128 Big Numbers: Fastest Python Factorer"](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

`main.py` factors up to 128 integers below 2^62. It reads the single
`<id>.in` file from `MAKEFUN_INPUT_DIR` (fallback `/input`) and writes
`<id>.out` to `MAKEFUN_OUTPUT_DIR` (fallback `/output`), one line of
space-separated prime factors per input, in non-decreasing order.

Algorithm: one batch gcd against the primorial of all primes up to
10000, shared across every input through a product/remainder tree,
reveals all small prime factors at once. Remaining cofactors are
settled with square/cube checks, a deterministic Miller-Rabin test
(proven base sets below 2^64), and Pollard-Brent rho with batched gcd.
Duplicate inputs are cached. Standard library only, deterministic.
