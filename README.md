# divisor-sum-sprint-py

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/duyplus2022/divisor-sum-sprint-py/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/duyplus2022/divisor-sum-sprint-py/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

High-speed pure Python 3.13 solver computing the exact sum of positive divisors $\sigma(X)$ for up to 128 integers $2 \le X \le 2^{62} - 1$.

## Algorithm

- **Fast small-prime stripping**: Bitwise power-of-2 extraction followed by two-level chunked primorial GCD stripping (`3..53` in 64-bit, `59..257` in sub-chunks).
- **Tiered deterministic primality testing**: Instant primality below $263^2 = 69{,}169$, a fast $n \equiv 3 \pmod 4$ path skipping inner squarings, 2-base `(2, 3)` below $1{,}373{,}653$, 3-base `(2, 7, 61)` below $4{,}759{,}123{,}141$, and Sinclair's 7-base deterministic Miller-Rabin `(2, 325, 9375, 28178, 450775, 9780504, 1795265022)` exact for all $n < 2^{64}$.
- **Structural shortcuts**: Exact integer `math.isqrt` square reduction, 8-step Fermat close-prime probe with mod-16 quadratic-residue filter, and exact integer-verified cube reduction.
- **Multi-stage batch factorization**:
  1. Packed-product Pollard-Brent pre-pass (`r <= 512`, batch size 6) quickly strips medium factors (`< 2^20`) from 3-prime and unbalanced composites.
  2. Stepped Pollard $p - 1$ Stage 1 (C-level `pow` with $2^{31}$-boosted smoothness exponents up to $B_1 = 2{,}000$) plus CRT-packed Chebyshev Wheel-210 Pairing Stage 2 ($B_2 = 60{,}000$).
  3. Packed Williams $p + 1$ across two independent discriminants ($P = 3, 5$; $B_1 = 1{,}000, B_2 = 40{,}000$) reusing the shared Chebyshev Wheel-210 Stage 2.
  4. Unrolled packed-product Pollard-Brent fallback (`m = 256`, batch size 5) with deterministic multi-constant retry for all remaining composites.
- **Exact arbitrary-precision divisor sum**: Multiplicative geometric series $\sigma(p^e) = (p^{e+1} - 1) / (p - 1)$ computed in exact Python integers (handles sums $> 2^{64}$ with zero float precision loss), with per-case deduplication and memoization.

## Run it

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3.13 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
