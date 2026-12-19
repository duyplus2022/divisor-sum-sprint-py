# divisor-sum-sprint-py

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/duyplus2022/divisor-sum-sprint-py/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/duyplus2022/divisor-sum-sprint-py/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

High-speed pure Python 3.13 solver computing the exact sum of positive divisors $\sigma(X)$ for up to 128 integers $2 \le X \le 2^{62} - 1$.

## Algorithm (V2 Speed-Optimized Pipeline)

- **Multi-level primorial GCD stripping**: Bitwise power-of-2 extraction, chunked primorial GCD stripping up to `257`, plus lazy composite-only sieve primorial stripping up to `8191` (skipped on tiny inputs) to clear small and medium factors in C-level `math.gcd`.
- **Deduplicated tiered deterministic Miller-Rabin**: Instant primality below $263^2 = 69{,}169$ (and $8192^2$ after medium-prime stripping), fast $n \equiv 3 \pmod 4$ branch, 2-base `(2, 3)` below $1{,}373{,}653$, 3-base `(2, 7, 61)` below $4{,}759{,}123{,}141$, 4-base `(2, 13, 23, 1662803)` below $1{,}122{,}004{,}669{,}633$, and Sinclair's exact 7-base set `(2, 325, 9375, 28178, 450775, 9780504, 1795265022)` for all $n < 2^{64}$, with memoized primality caching.
- **Structural shortcuts**: Exact `math.isqrt` square extraction, 8-step Fermat close-prime probe with mod-16 quadratic-residue filter (executed before medium primorials), and exact integer-verified cube extraction.
- **Short Packed Pollard-Brent Pre-Pass (`c = 3`)**: Packed batch probe (`r <= 64`, `batch = 8`, starting from `c = 3` to avoid `c = 1` cycle traps) clears medium factors and splits all composites `< 2^42` in packed batches.
- **Zero-CRT Packed Pure-C Pollard $p - 1$**: Runs Stage 1 directly modulo packed batch product $M = \prod n_i$ in C-level `pow(2, E, M)` (`pack = 6`, $B_1 = 1{,}000$) and flows directly into Chebyshev Wheel-210 Stage 2 ($B_2 = 28{,}000$) without CRT reconstruction.
- **Packed Montgomery ECM (Suyama Curves + Batch-Inverted Wheel-60 Stage 2)**: Globally refilling packed pool (`pack = 8`) of Suyama torsion-12 Montgomery curves, Stage 1 odd ladder + pure doublings (`B1 = 140, B2 = 5400` x6 curves, escalating to `B1 = 280, B2 = 14000` x12 curves), and Montgomery batch-inverted Wheel-60 Stage 2 — factoring balanced and safe-prime 62-bit semiprimes well below Pollard-Brent cost.
- **Exact arbitrary-precision divisor sum**: Computes $\sigma(p^e) = (p^{e+1} - 1) / (p - 1)$ in exact Python integers (handles sums $> 2^{64}$ cleanly), deterministic byte-identical output across runs.

## Run it

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3.13 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
