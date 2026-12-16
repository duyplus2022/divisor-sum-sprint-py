import math
import os

_gcd = math.gcd
_isqrt = math.isqrt
_prod = math.prod

# Chunked primorials for ultra-fast small-prime stripping up to 257
_P1 = 16294579238595022365  # prod(odd primes 3..53), 64-bit
_P1_SUB = (
    (15015, (3, 5, 7, 11, 13)),
    (6678671, (17, 19, 23, 29, 31)),
    (162490421, (37, 41, 43, 47, 53)),
)

_P2_SUB = (
    (59 * 61 * 67 * 71 * 73 * 79 * 83 * 89, (59, 61, 67, 71, 73, 79, 83, 89)),
    (97 * 101 * 103 * 107 * 109 * 113 * 127 * 131, (97, 101, 103, 107, 109, 113, 127, 131)),
    (137 * 139 * 149 * 151 * 157 * 163 * 167 * 173, (137, 139, 149, 151, 157, 163, 167, 173)),
    (179 * 181 * 191 * 193 * 197 * 199 * 211 * 223, (179, 181, 191, 193, 197, 199, 211, 223)),
    (227 * 229 * 233 * 239 * 241 * 251 * 257, (227, 229, 233, 239, 241, 251, 257)),
)
_P2 = _prod(x[0] for x in _P2_SUB)
_TRIAL_SQ = 263 * 263  # 69169

# Tiered deterministic Miller-Rabin bases (base 2 checked first; every base is < n in its tier)
_MR_20_REST = (3,)  # deterministic with base 2 for n < 1_373_653
_MR_32_REST = (7, 61)  # deterministic with base 2 for n < 4_759_123_141
_MR_64_REST = (325, 9375, 28178, 450775, 9780504, 1795265022)  # Sinclair 2011, exact < 2^64

# Lazily built smoothness exponents (zero cost on tests without hard composites)
_PRIMES_2000: list[int] | None = None
_PM1_E_CHUNKS: tuple[int, ...] | None = None
_PP1_E_ODD: int | None = None


def _get_primes_2000() -> list[int]:
    global _PRIMES_2000
    if _PRIMES_2000 is not None:
        return _PRIMES_2000
    # Odd-only sieve up to 2000 (index i represents 2*i + 1)
    half = 1000
    sieve = bytearray(b"\x01") * half
    sieve[0] = 0
    for i in range(1, 23):  # 2*22 + 1 = 45 > sqrt(2000)
        if sieve[i]:
            p = (i << 1) + 1
            start = (p * p) >> 1
            sieve[start::p] = b"\x00" * ((half - start - 1) // p + 1)
    _PRIMES_2000 = [(i << 1) + 1 for i, v in enumerate(sieve) if v]
    return _PRIMES_2000


def _get_pm1_exps() -> tuple[int, ...]:
    global _PM1_E_CHUNKS
    if _PM1_E_CHUNKS is not None:
        return _PM1_E_CHUNKS
    primes = _get_primes_2000()
    pows1 = [1 << 31]
    pows2 = []
    for p in primes:
        if p <= 600:
            pk = p
            while pk * p <= 600:
                pk *= p
            pows1.append(pk)
            pk2 = pk
            while pk2 * p <= 2000:
                pk2 *= p
            if pk2 > pk:
                pows2.append(pk2 // pk)
        else:
            pows2.append(p)
    _PM1_E_CHUNKS = (_prod(pows1), _prod(pows2))
    return _PM1_E_CHUNKS


def _get_pp1_exp_odd() -> int:
    global _PP1_E_ODD
    if _PP1_E_ODD is not None:
        return _PP1_E_ODD
    primes = _get_primes_2000()
    pows = []
    for p in primes:
        if p > 1000:
            break
        pk = p
        while pk * p <= 1000:
            pk *= p
        pows.append(pk)
    _PP1_E_ODD = _prod(pows)
    return _PP1_E_ODD


def is_prime(n: int) -> bool:
    """Exact deterministic primality for odd n < 2^64 with all prime factors <= 257 stripped."""
    if n < _TRIAL_SQ:
        return True
    n1 = n - 1
    if n & 3 == 3:
        # tz == 1 fast path (50% of primes): no inner squaring loop needed
        d = n >> 1
        x = pow(2, d, n)
        if x != 1 and x != n1:
            return False
        bases = _MR_20_REST if n < 1373653 else (_MR_32_REST if n < 4759123141 else _MR_64_REST)
        for a in bases:
            x = pow(a, d, n)
            if x != 1 and x != n1:
                return False
        return True
    tz = (n1 & -n1).bit_length() - 1
    d = n1 >> tz
    x = pow(2, d, n)
    if x != 1 and x != n1:
        for _ in range(tz - 1):
            x = (x * x) % n
            if x == n1:
                break
        else:
            return False
    bases = _MR_20_REST if n < 1373653 else (_MR_32_REST if n < 4759123141 else _MR_64_REST)
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n1:
            continue
        for _ in range(tz - 1):
            x = (x * x) % n
            if x == n1:
                break
        else:
            return False
    return True


def pollard_brent(n: int, max_r: int = 0) -> int:
    gcd = _gcd
    c = 1
    y0 = 2
    while True:
        y = y0
        r = 1
        q = 1
        g = 1
        while g == 1:
            if max_r and r > max_r:
                return 0
            x = y
            if r >= 16:
                for _ in range(r >> 4):
                    y = (y * y + c) % n; y = (y * y + c) % n; y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n; y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n; y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n; y = (y * y + c) % n; y = (y * y + c) % n
            else:
                for _ in range(r):
                    y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 256 if 256 < r - k else r - k
                if lim == 256:
                    for _ in range(32):
                        y = (y * y + c) % n; q = (q * (x - y)) % n
                        y = (y * y + c) % n; q = (q * (x - y)) % n
                        y = (y * y + c) % n; q = (q * (x - y)) % n
                        y = (y * y + c) % n; q = (q * (x - y)) % n
                        y = (y * y + c) % n; q = (q * (x - y)) % n
                        y = (y * y + c) % n; q = (q * (x - y)) % n
                        y = (y * y + c) % n; q = (q * (x - y)) % n
                        y = (y * y + c) % n; q = (q * (x - y)) % n
                else:
                    for _ in range(lim):
                        y = (y * y + c) % n
                        q = (q * (x - y)) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        if max_r:
            return 0
        c += 1
        y0 = (y0 + 1) % n or 2


def _chebyshev_v_pair(v1: int, k: int, mod: int) -> tuple[int, int]:
    """Return (V_k, V_{k+1}) mod `mod` where V_0 = 2, V_1 = v1."""
    if k == 0:
        return 2 % mod, v1 % mod
    u = v1 % mod
    v = (u * u - 2) % mod
    for ch in bin(k)[3:]:
        if ch == "0":
            v = (u * v - v1) % mod
            u = (u * u - 2) % mod
        else:
            u = (u * v - v1) % mod
            v = (v * v - 2) % mod
    return u, v


def _wheel210_stage2(
    active: list[int],
    v1: int,
    M: int,
    k_start: int,
    k_end: int,
    found: dict[int, int],
    survivors: list[int],
) -> None:
    """Shared Chebyshev Wheel-210 Pairing Stage 2 modulo M (works for both p-1 and p+1)."""
    gcd = _gcd
    v2 = (v1 * v1 - 2) % M
    v_odd = [0] * 105
    v_odd[1] = v1
    v_odd[3] = (v2 * v1 - v1) % M
    prev2 = v1
    prev1 = v_odd[3]
    for r in range(5, 105, 2):
        cur = (v2 * prev1 - prev2) % M
        v_odd[r] = cur
        prev2 = prev1
        prev1 = cur

    (R0, R1, R2, R3, R4, R5, R6, R7, R8, R9, R10, R11,
     R12, R13, R14, R15, R16, R17, R18, R19, R20, R21, R22, R23) = (
        v_odd[1], v_odd[11], v_odd[13], v_odd[17], v_odd[19], v_odd[23],
        v_odd[29], v_odd[31], v_odd[37], v_odd[41], v_odd[43], v_odd[47],
        v_odd[53], v_odd[59], v_odd[61], v_odd[67], v_odd[71], v_odd[73],
        v_odd[79], v_odd[83], v_odd[89], v_odd[97], v_odd[101], v_odd[103],
    )

    # Giant step base G1 = V_210(v1) = V_2(V_3(V_5(V_7(v1)))) in 6 mul-mods (reusing v_odd[7])
    a7 = v_odd[7]
    t2 = (a7 * a7 - 2) % M
    t3 = (a7 * t2 - a7) % M
    a35 = (t2 * t3 - a7) % M
    u2 = (a35 * a35 - 2) % M
    a105 = (a35 * u2 - a35) % M
    G1 = (a105 * a105 - 2) % M
    Gk_prev, Gk = _chebyshev_v_pair(G1, k_start - 1, M)

    prod = 1
    cnt = 0
    for _ in range(k_start, k_end + 1):
        p = prod
        p = (p * (Gk - R0)) % M; p = (p * (Gk - R1)) % M; p = (p * (Gk - R2)) % M; p = (p * (Gk - R3)) % M
        p = (p * (Gk - R4)) % M; p = (p * (Gk - R5)) % M; p = (p * (Gk - R6)) % M; p = (p * (Gk - R7)) % M
        p = (p * (Gk - R8)) % M; p = (p * (Gk - R9)) % M; p = (p * (Gk - R10)) % M; p = (p * (Gk - R11)) % M
        p = (p * (Gk - R12)) % M; p = (p * (Gk - R13)) % M; p = (p * (Gk - R14)) % M; p = (p * (Gk - R15)) % M
        p = (p * (Gk - R16)) % M; p = (p * (Gk - R17)) % M; p = (p * (Gk - R18)) % M; p = (p * (Gk - R19)) % M
        p = (p * (Gk - R20)) % M; p = (p * (Gk - R21)) % M; p = (p * (Gk - R22)) % M; p = (p * (Gk - R23)) % M
        prod = p
        Gk_prev, Gk = Gk, (G1 * Gk - Gk_prev) % M
        cnt += 1
        if cnt == 10:
            g = gcd(prod, M)
            cnt = 0
            prod = 1
            if g > 1:
                na = []
                for n in active:
                    d = gcd(g, n)
                    if d == 1:
                        na.append(n)
                    elif d < n:
                        found[n] = d
                    else:
                        survivors.append(n)
                if len(na) != len(active):
                    active = na
                    if not active:
                        return
                    M = active[0] if len(active) == 1 else _prod(active)
                    G1 %= M; Gk %= M; Gk_prev %= M
                    R0 %= M; R1 %= M; R2 %= M; R3 %= M; R4 %= M; R5 %= M
                    R6 %= M; R7 %= M; R8 %= M; R9 %= M; R10 %= M; R11 %= M
                    R12 %= M; R13 %= M; R14 %= M; R15 %= M; R16 %= M; R17 %= M
                    R18 %= M; R19 %= M; R20 %= M; R21 %= M; R22 %= M; R23 %= M
    if cnt and active:
        g = gcd(prod, M)
        if g > 1:
            na = []
            for n in active:
                d = gcd(g, n)
                if d == 1:
                    na.append(n)
                elif d < n:
                    found[n] = d
                else:
                    survivors.append(n)
            active = na
    survivors.extend(active)


def _packed_brent_batch(nums: list[int], found: dict[int, int]) -> None:
    gcd = _gcd
    for idx in range(0, len(nums), 5):
        active = list(nums[idx:idx + 5])
        if len(active) == 1:
            found[active[0]] = pollard_brent(active[0])
            continue
        M = _prod(active)
        c = 1
        y = 2
        r = 1
        q = 1
        while active:
            x = y
            if r >= 16:
                for _ in range(r >> 4):
                    y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M
                    y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M
                    y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M
                    y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M
            else:
                for _ in range(r):
                    y = (y * y + c) % M
            k = 0
            while k < r and active:
                ys = y
                lim = 256 if 256 < r - k else r - k
                if lim == 256:
                    for _ in range(32):
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                else:
                    for _ in range(lim):
                        y = (y * y + c) % M
                        q = (q * (x - y)) % M
                g = gcd(q, M)
                k += 256
                if g > 1:
                    na = []
                    for n in active:
                        d = gcd(g, n)
                        if d == 1:
                            na.append(n)
                        elif d < n:
                            found[n] = d
                        else:
                            yt = ys % n
                            xt = x % n
                            gt = 1
                            while gt == 1:
                                yt = (yt * yt + c) % n
                                gt = gcd(xt - yt, n)
                            found[n] = gt if gt < n else pollard_brent(n)
                    if len(na) != len(active):
                        active = na
                        if not active:
                            break
                        M = active[0] if len(active) == 1 else _prod(active)
                        y %= M
                        x %= M
                        q = 1
            r <<= 1


def _packed_brent_probe(nums: list[int], max_r: int, batch_size: int = 6) -> tuple[dict[int, int], list[int]]:
    """Run Packed-Product Pollard-Brent up to `max_r`; returns (found_splits, survivors)."""
    gcd = _gcd
    found: dict[int, int] = {}
    survivors: list[int] = []
    for idx in range(0, len(nums), batch_size):
        active = list(nums[idx:idx + batch_size])
        if len(active) == 1:
            n = active[0]
            d = pollard_brent(n, max_r)
            if d:
                found[n] = d
            else:
                survivors.append(n)
            continue
        M = _prod(active)
        c = 1
        y = 2
        r = 1
        q = 1
        while active and r <= max_r:
            x = y
            if r >= 16:
                for _ in range(r >> 4):
                    y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M
                    y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M
                    y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M
                    y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M; y = (y * y + c) % M
            else:
                for _ in range(r):
                    y = (y * y + c) % M
            k = 0
            while k < r and active:
                ys = y
                lim = 256 if 256 < r - k else r - k
                if lim == 256:
                    for _ in range(32):
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                        y = (y * y + c) % M; q = (q * (x - y)) % M
                else:
                    for _ in range(lim):
                        y = (y * y + c) % M
                        q = (q * (x - y)) % M
                g = gcd(q, M)
                k += 256
                if g > 1:
                    na = []
                    for n in active:
                        d = gcd(g, n)
                        if d == 1:
                            na.append(n)
                        elif d < n:
                            found[n] = d
                        else:
                            yt = ys % n
                            xt = x % n
                            gt = 1
                            while gt == 1:
                                yt = (yt * yt + c) % n
                                gt = gcd(xt - yt, n)
                            if gt < n:
                                found[n] = gt
                            else:
                                survivors.append(n)
                    if len(na) != len(active):
                        active = na
                        if not active:
                            break
                        M = active[0] if len(active) == 1 else _prod(active)
                        y %= M
                        x %= M
                        q = 1
            r <<= 1
        survivors.extend(active)
    return found, survivors


def _split_hard_batch(nums: list[int]) -> dict[int, int]:
    """Factor sorted distinct hard composites (>= 2^44) via p-1 -> p+1 -> Packed Brent."""
    gcd = _gcd
    E_chunks = _get_pm1_exps()
    found: dict[int, int] = {}

    # Stage 1 of Pollard p-1 (per-number C pow)
    ready: list[tuple[int, int]] = []
    survivors: list[int] = []
    for n in nums:
        a = 2
        hit = 0
        for E in E_chunks:
            a = pow(a, E, n)
            g = gcd(a - 1, n)
            if 1 < g < n:
                hit = g
                break
            if g == n:
                hit = -1
                break
        if hit > 0:
            found[n] = hit
        elif hit == 0:
            ready.append((n, a))
        else:
            survivors.append(n)

    # Stage 2 of Pollard p-1: CRT-packed Chebyshev Wheel-210 (B1=2000 -> B2=60000)
    k_start_pm1 = 9   # 2000 // 210
    k_end_pm1 = 286   # (60000 + 105) // 210
    for i in range(0, len(ready), 5):
        batch = ready[i:i + 5]
        M = 1
        A = 0
        active: list[int] = []
        for n, a in batch:
            g = gcd(M, n)
            if g > 1:
                if g < n:
                    found[n] = g
                else:
                    survivors.append(n)
                continue
            if M == 1:
                M = n
                A = a
            else:
                inv = pow(M, -1, n)
                A = A + M * (((a - A) * inv) % n)
                M *= n
            active.append(n)
        if active:
            try:
                Ainv = pow(A, -1, M)
            except ValueError:
                g = gcd(A, M)
                na = []
                for n in active:
                    d = gcd(g, n)
                    if d == 1:
                        na.append(n)
                    elif d < n:
                        found[n] = d
                    else:
                        survivors.append(n)
                if not na:
                    continue
                active = na
                M = active[0] if len(active) == 1 else _prod(active)
                A %= M
                Ainv = pow(A, -1, M)
            _wheel210_stage2(active, (A + Ainv) % M, M, k_start_pm1, k_end_pm1, found, survivors)

    # Williams p+1 (2 independent discriminants P=3 -> D=5, P=5 -> D=21; P1=1000, P2=40000)
    if survivors:
        E_pp1_odd = _get_pp1_exp_odd()
        k_start_pp1 = 4   # 1000 // 210
        k_end_pp1 = 190   # (40000 + 105) // 210
        for seed_P in (3, 5):
            if not survivors:
                break
            next_surv: list[int] = []
            for i in range(0, len(survivors), 5):
                active = list(survivors[i:i + 5])
                M = active[0] if len(active) == 1 else _prod(active)
                v, _ = _chebyshev_v_pair(seed_P, E_pp1_odd, M)
                # Apply 2^31 via 31 single-mul doublings V_{2m} = V_m^2 - 2 mod M
                for _ in range(31):
                    v = (v * v - 2) % M
                g = gcd(v - 2, M)
                if g > 1:
                    na = []
                    for n in active:
                        d = gcd(g, n)
                        if d == 1:
                            na.append(n)
                        elif d < n:
                            found[n] = d
                        else:
                            next_surv.append(n)
                    if not na:
                        continue
                    active = na
                    M = active[0] if len(active) == 1 else _prod(active)
                    v %= M
                _wheel210_stage2(active, v, M, k_start_pp1, k_end_pp1, found, next_surv)
            survivors = next_surv

    # Remaining ~25% survivors: Packed-Product Pollard-Brent
    if survivors:
        _packed_brent_batch(survivors, found)

    return found


def _reduce_composite(n: int, mult: int, factors: dict[int, int], pending: list[tuple[int, int]], comp_set: set[int]) -> None:
    """Apply fast structural shortcuts; factor < 2^36 directly and batch-probe >= 2^36."""
    isqrt = _isqrt
    stack = [(n, mult)]
    while stack:
        cur, m = stack.pop()
        if cur == 1:
            continue
        if is_prime(cur):
            factors[cur] = factors.get(cur, 0) + m
            continue
        r = isqrt(cur)
        if r * r == cur:
            stack.append((r, m << 1))
            continue
        # 8-step Fermat close-prime probe
        a = r + 1
        diff = a * a - cur
        found = 0
        for _ in range(8):
            if (0x213 >> (diff & 15)) & 1:
                b = isqrt(diff)
                if b * b == diff:
                    found = a - b
                    break
            diff += (a << 1) + 1
            a += 1
        if found:
            stack.append((found, m))
            stack.append((cur // found, m))
            continue
        # Exact cube check (verified by exact integer multiplication)
        if cur >= 18191447:  # 263^3
            cb = int(cur ** (1.0 / 3.0) + 0.5)
            cb3 = cb * cb * cb
            if cb3 < cur:
                cb += 1
                cb3 = cb * cb * cb
            elif cb3 > cur:
                cb -= 1
                cb3 = cb * cb * cb
            if cb3 == cur:
                stack.append((cb, m * 3))
                continue
        if cur < (1 << 36):
            d = pollard_brent(cur)
            stack.append((d, m))
            stack.append((cur // d, m))
            continue
        pending.append((cur, m))
        comp_set.add(cur)


def _strip_small(x: int) -> tuple[int, int]:
    """Strip prime factors <= 257; return (partial_sigma, remaining_x)."""
    gcd = _gcd
    ans = 1
    tz = (x & -x).bit_length() - 1
    if tz:
        x >>= tz
        ans = (1 << (tz + 1)) - 1
        if x == 1:
            return ans, 1
    g = gcd(x, _P1)
    if g > 1:
        for sub_p, primes in _P1_SUB:
            sg = gcd(g, sub_p)
            if sg > 1:
                for p in primes:
                    if sg % p == 0:
                        pk = p
                        x //= p
                        while x % p == 0:
                            x //= p
                            pk *= p
                        ans *= (pk * p - 1) // (p - 1)
                        sg //= p
                        if sg == 1:
                            break
                if x == 1:
                    return ans, 1
    if x < 3481:  # 59 * 59
        return ans * (x + 1), 1
    g = gcd(x, _P2)
    if g > 1:
        for sub_p, primes in _P2_SUB:
            sg = gcd(g, sub_p)
            if sg > 1:
                for p in primes:
                    if sg % p == 0:
                        pk = p
                        x //= p
                        while x % p == 0:
                            x //= p
                            pk *= p
                        ans *= (pk * p - 1) // (p - 1)
                        sg //= p
                        if sg == 1:
                            break
                if x == 1:
                    return ans, 1
    if x < _TRIAL_SQ or is_prime(x):
        return ans * (x + 1), 1
    return ans, x


def solve_batch(nums: list[int]) -> list[int]:
    """Compute exact sigma(x) for every x in `nums` using batch-accelerated factorization."""
    isqrt = _isqrt
    results: dict[int, int] = {}
    deferred: dict[int, tuple[int, dict[int, int], list[tuple[int, int]]]] = {}
    comp_set: set[int] = set()

    for x in nums:
        if x in results or x in deferred:
            continue
        ans, rem = _strip_small(x)
        if rem == 1:
            results[x] = ans
            continue
        factors: dict[int, int] = {}
        pending: list[tuple[int, int]] = []
        _reduce_composite(rem, 1, factors, pending, comp_set)
        if not pending:
            for p, e in factors.items():
                if e == 1:
                    ans *= p + 1
                elif e == 2:
                    ans *= 1 + p + p * p
                else:
                    ans *= (p ** (e + 1) - 1) // (p - 1)
            results[x] = ans
        else:
            deferred[x] = (ans, factors, pending)

    if comp_set:
        split_cache: dict[int, int] = {}
        hard_wave: set[int] = set()
        # Pass 1: Packed Brent Probe (r <= 512, B = 6) eliminates medium/3-prime factors cheaply
        probe_queue = sorted(comp_set)
        while probe_queue:
            p_found, p_surv = _packed_brent_probe(probe_queue, 512, 6)
            split_cache.update(p_found)
            next_probe: set[int] = set()
            for c, d in p_found.items():
                for part in (d, c // d):
                    if part > 1 and not is_prime(part) and part not in split_cache:
                        r = isqrt(part)
                        if r * r == part:
                            split_cache[part] = r
                            if not is_prime(r) and r not in split_cache:
                                next_probe.add(r)
                        elif part < (1 << 36):
                            sp = pollard_brent(part)
                            split_cache[part] = sp
                            for sub in (sp, part // sp):
                                if sub > 1 and not is_prime(sub) and sub not in split_cache:
                                    next_probe.add(sub)
                        else:
                            next_probe.add(part)
            for s in p_surv:
                if s < (1 << 44):
                    sp = pollard_brent(s)
                    split_cache[s] = sp
                    for sub in (sp, s // sp):
                        if sub > 1 and not is_prime(sub) and sub not in split_cache:
                            next_probe.add(sub)
                else:
                    hard_wave.add(s)
            probe_queue = sorted(next_probe)

        # Pass 2: True hard composites (>= 2^44, all factors > ~2^20) -> p-1 -> p+1 -> Packed Brent
        wave = sorted(hard_wave)
        while wave:
            batch_splits = _split_hard_batch(wave)
            split_cache.update(batch_splits)
            next_wave: set[int] = set()
            for c, d in batch_splits.items():
                for part in (d, c // d):
                    if part > 1 and not is_prime(part) and part not in split_cache:
                        r = isqrt(part)
                        if r * r == part:
                            split_cache[part] = r
                            if not is_prime(r) and r not in split_cache:
                                next_wave.add(r)
                        elif part < (1 << 44):
                            sp = pollard_brent(part)
                            split_cache[part] = sp
                            for sub in (sp, part // sp):
                                if sub > 1 and not is_prime(sub) and sub not in split_cache:
                                    next_wave.add(sub)
                        else:
                            next_wave.add(part)
            wave = sorted(next_wave)

        for x, (ans, factors, pending) in deferred.items():
            stack = list(pending)
            while stack:
                cur, m = stack.pop()
                if cur == 1:
                    continue
                if is_prime(cur):
                    factors[cur] = factors.get(cur, 0) + m
                else:
                    d = split_cache.get(cur)
                    if d is None:
                        d = pollard_brent(cur)
                        split_cache[cur] = d
                    stack.append((d, m))
                    stack.append((cur // d, m))
            for p, e in factors.items():
                if e == 1:
                    ans *= p + 1
                elif e == 2:
                    ans *= 1 + p + p * p
                else:
                    ans *= (p ** (e + 1) - 1) // (p - 1)
            results[x] = ans

    return [results[x] for x in nums]


def sigma(x: int) -> int:
    return solve_batch([x])[0]


def main() -> None:
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    for fname in sorted(os.listdir(in_dir)):
        if not fname.endswith(".in"):
            continue
        in_path = os.path.join(in_dir, fname)
        out_path = os.path.join(out_dir, fname[:-3] + ".out")
        with open(in_path, "rb") as f:
            vals = list(map(int, f.read().split()))
        n = vals[0]
        ans_list = solve_batch(vals[1:1 + n])
        with open(out_path, "wb") as f:
            f.write(("\n".join(map(str, ans_list)) + "\n").encode("ascii"))


if __name__ == "__main__":
    main()
