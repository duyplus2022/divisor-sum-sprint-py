import math
import os

_gcd = math.gcd
_isqrt = math.isqrt
_prod = math.prod
_pow = pow

_P1 = 16294579238595022365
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
_MR_32 = (7, 61)
_MR_40 = (13, 23, 1662803)
_MR_64 = (325, 9375, 28178, 450775, 9780504, 1795265022)
_W60 = (1, 7, 11, 13, 17, 19, 23, 29)

_PRIMES_8K = None
_MED_PRIM = None
_PM1_E = None
_ECM_EXPS = {}


def _get_primes():
    global _PRIMES_8K
    if _PRIMES_8K is None:
        half = 4096
        s = bytearray(b"\x01") * half
        s[0] = 0
        for i in range(1, 46):
            if s[i]:
                p = (i << 1) + 1
                st = (p * p) >> 1
                s[st::p] = b"\x00" * ((half - st - 1) // p + 1)
        _PRIMES_8K = [(i << 1) + 1 for i, v in enumerate(s) if v]
    return _PRIMES_8K


def _get_med_prim():
    global _MED_PRIM
    if _MED_PRIM is None:
        ps = [p for p in _get_primes() if p >= 263]
        chunks = [(_prod(ps[i:i + 32]), ps[i:i + 32]) for i in range(0, len(ps), 32)]
        _MED_PRIM = (_prod(c[0] for c in chunks), chunks)
    return _MED_PRIM


def _get_pm1_e(b1=1000):
    global _PM1_E
    if _PM1_E is None:
        pows = [1 << 31]
        for p in _get_primes():
            if p > b1:
                break
            pk = p
            while pk * p <= b1:
                pk *= p
            pows.append(pk)
        _PM1_E = _prod(pows)
    return _PM1_E


def _get_ecm_e(b1):
    res = _ECM_EXPS.get(b1)
    if res is None:
        pows = []
        for p in _get_primes():
            if p > b1:
                break
            pk = p
            while pk * p <= b1:
                pk *= p
            pows.append(pk)
        res = (_prod(pows), b1.bit_length() - 1)
        _ECM_EXPS[b1] = res
    return res


def is_prime(n):
    """Exact deterministic primality for odd n < 2^64 with prime factors <= 257 stripped."""
    if n < 69169:
        return True
    n1 = n - 1
    if n & 3 == 3:
        d = n >> 1
        x = _pow(2, d, n)
        if x != 1 and x != n1:
            return False
        if n < 1373653:
            x = _pow(3, d, n)
            return x == 1 or x == n1
        bases = _MR_32 if n < 4759123141 else (_MR_40 if n < 1122004669633 else _MR_64)
        for a in bases:
            x = _pow(a, d, n)
            if x != 1 and x != n1:
                return False
        return True
    tz = (n1 & -n1).bit_length() - 1
    d = n1 >> tz
    x = _pow(2, d, n)
    if x != 1 and x != n1:
        for _ in range(tz - 1):
            x = (x * x) % n
            if x == n1:
                break
        else:
            return False
    if n < 1373653:
        x = _pow(3, d, n)
        if x == 1 or x == n1:
            return True
        for _ in range(tz - 1):
            x = (x * x) % n
            if x == n1:
                return True
        return False
    bases = _MR_32 if n < 4759123141 else (_MR_40 if n < 1122004669633 else _MR_64)
    for a in bases:
        x = _pow(a, d, n)
        if x == 1 or x == n1:
            continue
        for _ in range(tz - 1):
            x = (x * x) % n
            if x == n1:
                break
        else:
            return False
    return True


def pollard_brent(n, max_r=0):
    gcd = _gcd
    c = 3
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
            if r >= 8:
                for _ in range(r >> 3):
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
                    for _ in range(64):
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
        c += 2
        y0 = (y0 + 1) % n or 2


def _packed_brent(nums, found, max_r=0, batch_size=8):
    """Unified packed Pollard-Brent (probe when max_r > 0, full fallback when max_r == 0)."""
    gcd = _gcd
    surv = []
    for idx in range(0, len(nums), batch_size):
        active = list(nums[idx:idx + batch_size])
        if len(active) == 1:
            n = active[0]
            d = pollard_brent(n, max_r)
            if d:
                found[n] = d
            else:
                surv.append(n)
            continue
        M = _prod(active)
        c = 3
        y = 2
        r = 1
        q = 1
        while active and (not max_r or r <= max_r):
            x = y
            if r >= 8:
                for _ in range(r >> 3):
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
                    for _ in range(64):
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
                            elif max_r:
                                surv.append(n)
                            else:
                                found[n] = pollard_brent(n, 0)
                    if len(na) != len(active):
                        active = na
                        if not active:
                            break
                        M = active[0] if len(active) == 1 else _prod(active)
                        y %= M
                        x %= M
                        q = 1
            r <<= 1
        surv.extend(active)
    return surv


def _split_gcd(g, active, found):
    gcd = _gcd
    na = []
    for n in active:
        d = gcd(g, n)
        if d == 1 or d == n:
            na.append(n)
        else:
            found[n] = d
    return na


_W210_R = (
    1, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
    53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103,
)


def _pm1_packed(nums, found, b1=1000, b2=28000, pack=6):
    """Zero-CRT packed pure-C Pollard p-1 Stage 1 + Chebyshev Wheel-210 Stage 2."""
    gcd = _gcd
    E = _get_pm1_e(b1)
    k_start = max(1, b1 // 210)
    k_end = (b2 + 105) // 210
    surv = []

    for i in range(0, len(nums), pack):
        active = list(nums[i:i + pack])
        M = active[0] if len(active) == 1 else _prod(active)
        a = _pow(2, E, M)
        g = gcd(a - 1, M)
        if g > 1:
            na = []
            for n in active:
                d = gcd(g, n)
                if d == 1:
                    na.append(n)
                elif d < n:
                    found[n] = d
                else:
                    surv.append(n)
            if not na:
                continue
            if len(na) != len(active):
                active = na
                M = active[0] if len(active) == 1 else _prod(active)
                a %= M

        try:
            ainv = _pow(a, -1, M)
        except ValueError:
            surv.extend(_split_gcd(gcd(a, M), active, found))
            continue

        v1 = (a + ainv) % M
        v2 = (v1 * v1 - 2) % M
        v_odd = [0] * 105
        v_odd[1] = v1
        v_odd[3] = (v2 * v1 - v1) % M
        p2 = v1
        p1 = v_odd[3]
        for r in range(5, 105, 2):
            cur = (v2 * p1 - p2) % M
            v_odd[r] = cur
            p2 = p1
            p1 = cur

        rs = [v_odd[r] for r in _W210_R]
        (R0, R1, R2, R3, R4, R5, R6, R7, R8, R9, R10, R11,
         R12, R13, R14, R15, R16, R17, R18, R19, R20, R21, R22, R23) = rs
        a7 = v_odd[7]
        t2 = (a7 * a7 - 2) % M
        t3 = (a7 * t2 - a7) % M
        a35 = (t2 * t3 - a7) % M
        u2 = (a35 * a35 - 2) % M
        a105 = (a35 * u2 - a35) % M
        G1 = (a105 * a105 - 2) % M

        km = k_start - 1
        if km == 0:
            Gk_prev, Gk = 2 % M, G1
        else:
            cu = G1
            cv = (cu * cu - 2) % M
            for ch in bin(km)[3:]:
                if ch == "0":
                    cv = (cu * cv - G1) % M
                    cu = (cu * cu - 2) % M
                else:
                    cu = (cu * cv - G1) % M
                    cv = (cv * cv - 2) % M
            Gk_prev, Gk = cu, cv

        pr = 1
        cnt = 0
        for _ in range(k_start, k_end + 1):
            p = pr
            p = (p * (Gk - R0)) % M; p = (p * (Gk - R1)) % M; p = (p * (Gk - R2)) % M; p = (p * (Gk - R3)) % M
            p = (p * (Gk - R4)) % M; p = (p * (Gk - R5)) % M; p = (p * (Gk - R6)) % M; p = (p * (Gk - R7)) % M
            p = (p * (Gk - R8)) % M; p = (p * (Gk - R9)) % M; p = (p * (Gk - R10)) % M; p = (p * (Gk - R11)) % M
            p = (p * (Gk - R12)) % M; p = (p * (Gk - R13)) % M; p = (p * (Gk - R14)) % M; p = (p * (Gk - R15)) % M
            p = (p * (Gk - R16)) % M; p = (p * (Gk - R17)) % M; p = (p * (Gk - R18)) % M; p = (p * (Gk - R19)) % M
            p = (p * (Gk - R20)) % M; p = (p * (Gk - R21)) % M; p = (p * (Gk - R22)) % M; p = (p * (Gk - R23)) % M
            pr = p
            Gk_prev, Gk = Gk, (G1 * Gk - Gk_prev) % M
            cnt += 1
            if cnt == 24:
                g = gcd(pr, M)
                cnt = 0
                pr = 1
                if g > 1:
                    na = _split_gcd(g, active, found)
                    if len(na) != len(active):
                        active = na
                        if not active:
                            break
                        M = active[0] if len(active) == 1 else _prod(active)
                        G1 %= M; Gk %= M; Gk_prev %= M
                        rs = [v % M for v in rs]
                        (R0, R1, R2, R3, R4, R5, R6, R7, R8, R9, R10, R11,
                         R12, R13, R14, R15, R16, R17, R18, R19, R20, R21, R22, R23) = rs
        if cnt and active:
            g = gcd(pr, M)
            if g > 1:
                active = _split_gcd(g, active, found)
        surv.extend(active)
    return surv


def _mont_ladder(x1, k, a24, M):
    x0 = x1
    z0 = 1
    u = x1 + 1
    u = (u * u) % M
    v = x1 - 1
    v = (v * v) % M
    t = u - v
    x2 = (u * v) % M
    z2 = (t * (v + a24 * t)) % M
    if M.bit_length() <= 260:
        for ch in bin(k)[3:]:
            if ch == "0":
                a = x0 + z0; b = x0 - z0
                u = (b * (x2 + z2)) % M; v = (a * (x2 - z2)) % M
                t1 = u + v; t2 = u - v
                x2 = (t1 * t1) % M; z2 = (x1 * ((t2 * t2) % M)) % M
                aa = (a * a) % M; bb = (b * b) % M; t = aa - bb
                x0 = (aa * bb) % M; z0 = (t * (bb + a24 * t)) % M
            else:
                a = x2 + z2; b = x2 - z2
                u = ((x0 - z0) * a) % M; v = ((x0 + z0) * b) % M
                t1 = u + v; t2 = u - v
                x0 = (t1 * t1) % M; z0 = (x1 * ((t2 * t2) % M)) % M
                aa = (a * a) % M; bb = (b * b) % M; t = aa - bb
                x2 = (aa * bb) % M; z2 = (t * (bb + a24 * t)) % M
    else:
        for ch in bin(k)[3:]:
            if ch == "0":
                a = x0 + z0; b = x0 - z0
                u = (b * (x2 + z2)) % M; v = (a * (x2 - z2)) % M
                t1 = u + v; t2 = u - v
                x2 = (t1 * t1) % M; z2 = (x1 * ((t2 * t2) % M)) % M
                aa = (a * a) % M; bb = (b * b) % M; t = aa - bb
                x0 = (aa * bb) % M; z0 = (t * (bb + (a24 * t) % M)) % M
            else:
                a = x2 + z2; b = x2 - z2
                u = ((x0 - z0) * a) % M; v = ((x0 + z0) * b) % M
                t1 = u + v; t2 = u - v
                x0 = (t1 * t1) % M; z0 = (x1 * ((t2 * t2) % M)) % M
                aa = (a * a) % M; bb = (b * b) % M; t = aa - bb
                x2 = (aa * bb) % M; z2 = (t * (bb + (a24 * t) % M)) % M
    return x0, z0, x2, z2


def _batch_inv(xs, zs, M):
    n = len(zs)
    pref = [0] * n
    acc = 1
    for i in range(n):
        acc = (acc * zs[i]) % M
        pref[i] = acc
    g = _gcd(acc, M)
    if g > 1:
        return None, g
    inv_acc = _pow(acc, -1, M)
    aff = [0] * n
    for i in range(n - 1, 0, -1):
        aff[i] = (xs[i] * ((inv_acc * pref[i - 1]) % M)) % M
        inv_acc = (inv_acc * zs[i]) % M
    aff[0] = (xs[0] * inv_acc) % M
    return aff, 1


def _ecm_w60(nums, found, b1, b2, curves, pack, sigma_start):
    """Packed Montgomery ECM (Suyama curves, inlined Wheel-60 batch-inverted Stage 2)."""
    gcd = _gcd
    E_odd, twos = _get_ecm_e(b1)
    k_start = max(1, b1 // 60)
    k_end = (b2 + 30) // 60
    pool = list(nums)
    sigma = sigma_start

    for _ in range(curves):
        if not pool:
            break
        sigma += 1
        next_pool = []
        for idx in range(0, len(pool), pack):
            active = list(pool[idx:idx + pack])
            M = active[0] if len(active) == 1 else _prod(active)
            u = (sigma * sigma - 5) % M
            v = (4 * sigma) % M
            u3 = (u * u % M) * u % M
            v3 = (v * v % M) * v % M
            denom = (16 * u3 * v) % M
            comb = (denom * v3) % M
            g = gcd(comb, M)
            if g > 1:
                next_pool.extend(_split_gcd(g, active, found))
                continue
            inv_comb = _pow(comb, -1, M)
            diff = (v - u) % M
            a24 = ((diff * diff % M) * diff % M) * (3 * u + v) % M * ((inv_comb * v3) % M) % M
            x1 = (u3 * ((inv_comb * denom) % M)) % M

            xq, zq, _, _ = _mont_ladder(x1, E_odd, a24, M)
            for _ in range(twos):
                ud = xq + zq; ud = (ud * ud) % M
                vd = xq - zq; vd = (vd * vd) % M
                td = ud - vd
                xq = (ud * vd) % M
                zq = (td * (vd + (a24 * td) % M)) % M

            g = gcd(zq, M)
            if g > 1:
                na = _split_gcd(g, active, found)
                if len(na) != len(active):
                    active = na
                    if not active:
                        continue
                    M = active[0] if len(active) == 1 else _prod(active)
                    xq %= M; zq %= M; a24 %= M
                if gcd(zq, M) > 1:
                    next_pool.extend(active)
                    continue

            ud = xq + zq; ud = (ud * ud) % M
            vd = xq - zq; vd = (vd * vd) % M
            td = ud - vd
            x2q = (ud * vd) % M
            z2q = (td * (vd + (a24 * td) % M)) % M
            comb2 = (zq * z2q) % M
            g = gcd(comb2, M)
            if g > 1:
                next_pool.extend(_split_gcd(g, active, found))
                continue
            inv_c2 = _pow(comb2, -1, M)
            qx = (xq * ((inv_c2 * z2q) % M)) % M
            q2x = (x2q * ((inv_c2 * zq) % M)) % M
            q2p = q2x + 1
            q2m = q2x - 1

            bx = [0] * 30
            bz = [0] * 30
            bx[1] = qx
            bz[1] = 1
            u = (q2m * (qx + 1)) % M
            v = (q2p * (qx - 1)) % M
            t1 = u + v
            t2 = u - v
            bx[3] = (t1 * t1) % M
            bz[3] = (qx * ((t2 * t2) % M)) % M
            px0, pz0 = qx, 1
            px1, pz1 = bx[3], bz[3]
            for r in range(5, 30, 2):
                u = ((px1 - pz1) * q2p) % M
                v = ((px1 + pz1) * q2m) % M
                t1 = u + v
                t2 = u - v
                nx = (pz0 * ((t1 * t1) % M)) % M
                nz = (px0 * ((t2 * t2) % M)) % M
                bx[r] = nx
                bz[r] = nz
                px0, pz0 = px1, pz1
                px1, pz1 = nx, nz

            gx, gz = bx[15], bz[15]
            for _ in range(2):
                ud = gx + gz; ud = (ud * ud) % M
                vd = gx - gz; vd = (vd * vd) % M
                td = ud - vd
                gx = (ud * vd) % M
                gz = (td * (vd + (a24 * td) % M)) % M

            aff_r, g = _batch_inv([bx[r] for r in _W60] + [gx], [bz[r] for r in _W60] + [gz], M)
            if aff_r is None:
                next_pool.extend(_split_gcd(g, active, found))
                continue
            R0, R1, R2, R3, R4, R5, R6, R7, gx_base = aff_r

            gbp = gx_base + 1
            gbm = gx_base - 1
            if k_start == 1:
                prev_x, prev_z = gx_base, 1
                ud = (gbp * gbp) % M
                vd = (gbm * gbm) % M
                td = ud - vd
                cur_x = (ud * vd) % M
                cur_z = (td * (vd + (a24 * td) % M)) % M
                g_xs = [gx_base, cur_x]
                g_zs = [1, cur_z]
                rem = k_end - 2
            else:
                prev_x, prev_z, cur_x, cur_z = _mont_ladder(gx_base, k_start - 1, a24, M)
                g_xs = [cur_x]
                g_zs = [cur_z]
                rem = k_end - k_start
            for _s in range(max(0, rem)):
                u = ((cur_x - cur_z) * gbp) % M
                v = ((cur_x + cur_z) * gbm) % M
                t1 = u + v
                t2 = u - v
                nx = (prev_z * ((t1 * t1) % M)) % M
                nz = (prev_x * ((t2 * t2) % M)) % M
                prev_x, prev_z = cur_x, cur_z
                cur_x, cur_z = nx, nz
                g_xs.append(nx)
                g_zs.append(nz)

            aff_g, g = _batch_inv(g_xs, g_zs, M)
            if aff_g is None:
                next_pool.extend(_split_gcd(g, active, found))
                continue
            pr = 1
            for Gk in aff_g:
                p = pr
                p = (p * (Gk - R0)) % M; p = (p * (Gk - R1)) % M; p = (p * (Gk - R2)) % M; p = (p * (Gk - R3)) % M
                p = (p * (Gk - R4)) % M; p = (p * (Gk - R5)) % M; p = (p * (Gk - R6)) % M; p = (p * (Gk - R7)) % M
                pr = p
            g = gcd(pr, M)
            if g > 1:
                active = _split_gcd(g, active, found)
            next_pool.extend(active)
        pool = next_pool
    return pool


def _strip_chunks(x, g, chunks):
    gcd = _gcd
    ans = 1
    for sub_p, ps in chunks:
        sg = gcd(g, sub_p)
        if sg > 1:
            for p in ps:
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
    return ans, x


def _fermat_probe(n, r):
    isqrt = _isqrt
    a = r + 1
    diff = a * a - n
    for _ in range(8):
        if (0x213 >> (diff & 15)) & 1:
            b = isqrt(diff)
            if b * b == diff:
                return a - b
        diff += (a << 1) + 1
        a += 1
    return 0


def solve_batch(nums):
    """Compute exact sigma(x) for every x in `nums`."""
    isqrt = _isqrt
    gcd = _gcd
    results = {}
    deferred = {}
    comp_set = set()
    prime_cache = set()
    stage1_comps = []

    for x in nums:
        if x in results or x in deferred:
            continue
        orig_x = x
        ans = 1
        tz = (x & -x).bit_length() - 1
        if tz:
            x >>= tz
            ans = (1 << (tz + 1)) - 1
            if x == 1:
                results[orig_x] = ans
                continue
        g = gcd(x, _P1)
        if g > 1:
            a1, x = _strip_chunks(x, g, _P1_SUB)
            ans *= a1
            if x == 1:
                results[orig_x] = ans
                continue
        if x < 3481:
            results[orig_x] = ans * (x + 1)
            continue
        g = gcd(x, _P2)
        if g > 1:
            a2, x = _strip_chunks(x, g, _P2_SUB)
            ans *= a2
            if x == 1:
                results[orig_x] = ans
                continue
        if x < 69169 or x in prime_cache or is_prime(x):
            prime_cache.add(x)
            results[orig_x] = ans * (x + 1)
            continue
        stage1_comps.append((orig_x, ans, x))
        deferred[orig_x] = None

    use_med = len(stage1_comps) >= 3
    if use_med:
        med_p, med_ch = _get_med_prim()

    for orig_x, ans, x in stage1_comps:
        r = isqrt(x)
        fd = -1 if r * r == x else _fermat_probe(x, r)

        if fd == 0 and use_med:
            g = gcd(x, med_p)
            if g > 1:
                am, x = _strip_chunks(x, g, med_ch)
                ans *= am
                if x == 1:
                    del deferred[orig_x]
                    results[orig_x] = ans
                    continue
                if x < 67256401 or x in prime_cache or is_prime(x):
                    prime_cache.add(x)
                    del deferred[orig_x]
                    results[orig_x] = ans * (x + 1)
                    continue

        factors = {}
        pending = []
        if fd == -1:
            stack = [(r, 2, False)]
        elif fd > 0:
            stack = [(fd, 1, False), (x // fd, 1, False)]
        else:
            stack = [(x, 1, True)]

        while stack:
            cur, m, is_c = stack.pop()
            if cur == 1:
                continue
            if not is_c:
                if cur in prime_cache or is_prime(cur):
                    prime_cache.add(cur)
                    factors[cur] = factors.get(cur, 0) + m
                    continue
            r = isqrt(cur)
            if r * r == cur:
                stack.append((r, m << 1, False))
                continue
            fd2 = _fermat_probe(cur, r)
            if fd2:
                stack.append((fd2, m, False))
                stack.append((cur // fd2, m, False))
                continue
            if cur >= 18191447:
                cb = int(cur ** (1.0 / 3.0) + 0.5)
                cb3 = cb * cb * cb
                if cb3 < cur:
                    cb += 1
                    cb3 = cb * cb * cb
                elif cb3 > cur:
                    cb -= 1
                    cb3 = cb * cb * cb
                if cb3 == cur:
                    stack.append((cb, m * 3, False))
                    continue
            pending.append((cur, m))
            comp_set.add(cur)

        if not pending:
            for p, e in factors.items():
                if e == 1:
                    ans *= p + 1
                elif e == 2:
                    ans *= 1 + p + p * p
                else:
                    ans *= (p ** (e + 1) - 1) // (p - 1)
            del deferred[orig_x]
            results[orig_x] = ans
        else:
            deferred[orig_x] = (ans, factors, pending)

    if comp_set:
        split_cache = {}

        def _enqueue(fmap, dest):
            for c, d in fmap.items():
                for part in (d, c // d):
                    if part > 1 and part not in prime_cache and part not in split_cache:
                        if is_prime(part):
                            prime_cache.add(part)
                        else:
                            r = isqrt(part)
                            if r * r == part:
                                split_cache[part] = r
                                if r not in prime_cache and r not in split_cache:
                                    if is_prime(r):
                                        prime_cache.add(r)
                                    else:
                                        dest.add(r)
                            else:
                                dest.add(part)

        hard_wave = set()
        probe_queue = sorted(comp_set)
        while probe_queue:
            f1 = {}
            s1 = _packed_brent(probe_queue, f1, max_r=64, batch_size=8)
            split_cache.update(f1)
            nxt = set()
            _enqueue(f1, nxt)
            small_s = []
            for s in s1:
                if s < (1 << 42):
                    small_s.append(s)
                else:
                    hard_wave.add(s)
            if small_s:
                f2 = {}
                _packed_brent(small_s, f2, max_r=0, batch_size=8)
                split_cache.update(f2)
                _enqueue(f2, nxt)
            probe_queue = sorted(nxt)

        wave = sorted(hard_wave)
        while wave:
            fh = {}
            sh = _pm1_packed(wave, fh, b1=1000, b2=28000, pack=6)
            if sh:
                sh = _ecm_w60(sh, fh, 140, 5400, 6, 8, 6)
            if sh:
                sh = _ecm_w60(sh, fh, 280, 14000, 12, 8, 15)
            if sh:
                _packed_brent(sh, fh, max_r=0, batch_size=8)
            split_cache.update(fh)
            nxt = set()
            _enqueue(fh, nxt)
            # Route any newly exposed small composites (< 2^42) to fast packed Brent, not back to p-1/ECM!
            small_nxt = []
            hard_nxt = []
            for p_rem in nxt:
                if p_rem < (1 << 42):
                    small_nxt.append(p_rem)
                else:
                    hard_nxt.append(p_rem)
            while small_nxt:
                fs = {}
                _packed_brent(small_nxt, fs, max_r=0, batch_size=8)
                split_cache.update(fs)
                nxt2 = set()
                _enqueue(fs, nxt2)
                small_nxt = sorted(nxt2)
            wave = sorted(hard_nxt)

        for x, (ans, factors, pending) in deferred.items():
            stack = list(pending)
            while stack:
                cur, m = stack.pop()
                if cur == 1:
                    continue
                if cur in prime_cache:
                    factors[cur] = factors.get(cur, 0) + m
                elif cur in split_cache:
                    d = split_cache[cur]
                    stack.append((d, m))
                    stack.append((cur // d, m))
                elif is_prime(cur):
                    prime_cache.add(cur)
                    factors[cur] = factors.get(cur, 0) + m
                else:
                    d = pollard_brent(cur, 0)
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


def sigma(x):
    return solve_batch([x])[0]


def main():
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
