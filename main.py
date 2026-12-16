from sys import stdin, stdout
from math import gcd, isqrt, log2, prod

# primes up to 10000 (sieve) and their odd primorial, for batch stripping
_B = 10000
_bs = bytearray(b"\x01") * (_B + 1)
_bs[0:2] = b"\x00\x00"
for _i in range(2, 101):
    if _bs[_i]:
        _bs[_i * _i :: _i] = b"\x00" * ((_B - _i * _i) // _i + 1)
PRIMES = [i for i in range(2, _B + 1) if _bs[i]]
PRIMORIAL = prod(PRIMES[1:])
del _bs, _i

# Pollard p-1 staged exponents: checkpoints at bounds 200/600/1000/1400.
# Each stage raises the previous value to the ratio of successive
# exponents, so splits are caught as soon as they appear and the
# modulus shrinks for later (more expensive) stages.
def _pm1_e(bound):
    e = 1
    for p in PRIMES:
        if p > bound:
            break
        q = p
        while q * p <= bound:
            q *= p
        e *= q
    return e


_PM1_ES = [_pm1_e(b) for b in (200, 600, 1000, 1400)]
PM1_RATIOS = [_PM1_ES[0]] + [
    _PM1_ES[i] // _PM1_ES[i - 1] for i in range(1, len(_PM1_ES))
]
del _PM1_ES

_GROUP_BITS = 250
_RHO_BATCH = 64
_RHO_CAP = 2200  # steps per group before hard comps go to QS
_TABLES = {}
_PRIME_CACHE = {}
_QS_CACHE = {}


def is_prime(m):
    # caller guarantees: no prime factor <= 10000
    if m < 100140049:  # 10007^2
        return True
    cached = _PRIME_CACHE.get(m)
    if cached is not None:
        return cached
    result = _is_prime_uncached(m)
    _PRIME_CACHE[m] = result
    return result


def _is_prime_uncached(m):
    if m < 4759123141:
        bases = (2, 7, 61)
    elif m < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif m < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif m < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = m - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    mm1 = m - 1
    for a in bases:
        x = pow(a, d, m)
        if x == 1 or x == mm1:
            continue
        for _ in range(s - 1):
            x = x * x % m
            if x == mm1:
                break
        else:
            return False
    return True


def pm1_stage(comps, out):
    """Packed Pollard p-1. Splits go to out; unsplit comps returned."""
    # small comps are cheaper for rho than for a packed p-1 exponentiation
    small = [c for c in comps if c[0] < 1_000_000_000_000]
    comps = [c for c in comps if c[0] >= 1_000_000_000_000]
    if not comps:
        return small
    comps = sorted(comps, key=lambda t: -t[0].bit_length())
    unsplit = []
    group = []
    bits = 0
    groups = []
    for comp in comps:
        b = comp[0].bit_length()
        if group and bits + b > _GROUP_BITS:
            groups.append(group)
            group = []
            bits = 0
        group.append(comp)
        bits += b
    if group:
        groups.append(group)
    for group in groups:
        P = prod(m for m, _ in group)
        a = 2
        for ratio in PM1_RATIOS:
            if not group:
                break
            a = pow(a, ratio, P)
            g = gcd(a - 1, P)
            if g == 1:
                continue
            rem = []
            for m, idx in group:
                gm = gcd(g, m)
                if 1 < gm < m:
                    out.append((gm, idx))
                    out.append((m // gm, idx))
                else:
                    rem.append((m, idx))
            group = rem
            if group:
                P = prod(m for m, _ in group)
                a %= P
        unsplit.extend(group)
    return small + unsplit


def _split_group(group, g, out):
    """Remove comps split by g. Returns (remaining, any_full)."""
    remaining = []
    full = False
    for m, idx in group:
        gm = gcd(g, m)
        if gm == 1:
            remaining.append((m, idx))
        elif gm < m:
            out.append((gm, idx))
            out.append((m // gm, idx))
        else:
            remaining.append((m, idx))
            full = True
    return remaining, full


def rho_group(group, out, c=1, seed=2, cap=None):
    """Packed Brent rho over group=[(m,idx),...]; splits appended to out.
    Returns comps still unsplit when the step cap is hit."""
    P = prod(m for m, _ in group)
    x = seed % P
    r = 1
    steps = 0
    while group:
        if cap is not None and steps + r > cap:
            return group
        y = x
        for _ in range(r):
            x = (x * x + c) % P
        steps += r
        k = 0
        while k < r and group:
            if cap is not None and steps > cap:
                return group
            ys = x
            q = 1
            batch = _RHO_BATCH if r - k > _RHO_BATCH else r - k
            left = batch
            while left >= 2:
                x = (x * x + c) % P
                d = x - y
                x = (x * x + c) % P
                q = q * d * (x - y) % P
                left -= 2
            if left:
                x = (x * x + c) % P
                q = q * (x - y) % P
            steps += batch
            g = gcd(q, P)
            if g > 1:
                group, full = _split_group(group, g, out)
                if not group:
                    break
                P = prod(m for m, _ in group)
                x %= P
                y %= P
                if full:
                    # backtrack step by step to isolate the full collisions
                    xs = ys % P
                    for _ in range(batch):
                        xs = (xs * xs + c) % P
                        gg = gcd(xs - y, P)
                        if gg > 1:
                            group, full2 = _split_group(group, gg, out)
                            if not group:
                                break
                            if full2:
                                # collision mod whole comp in one step:
                                # retry those solo with another polynomial
                                retry = []
                                keep = []
                                for m, idx in group:
                                    if gcd(gg, m) == m:
                                        retry.append((m, idx))
                                    else:
                                        keep.append((m, idx))
                                group = keep
                                for comp in retry:
                                    rho_group([comp], out, c + 2, seed + 1)
                                if not group:
                                    break
                            P = prod(m for m, _ in group)
                            x %= P
                            y %= P
                            xs %= P
                    if not group:
                        break
                    P = prod(m for m, _ in group)
                    x %= P
                    y %= P
            k += batch
        r <<= 1
        if r > (1 << 23):  # safety: restart remaining solo, new polynomial
            for comp in group:
                rho_group([comp], out, c + 2, seed + 1)
            return []
    return []


_TONELLI_PARAMS = {}


def _tonelli(n, p):
    """sqrt(n) mod p, or None if n is a non-residue. p prime."""
    if p == 2:
        return n & 1
    n %= p
    if n == 0:
        return 0
    prm = _TONELLI_PARAMS.get(p)
    if prm is None:
        if p % 4 == 3:
            prm = (0, (p + 1) // 4)
        else:
            q = p - 1
            s = 0
            while q % 2 == 0:
                q //= 2
                s += 1
            z = 2
            while pow(z, (p - 1) // 2, p) != p - 1:
                z += 1
            prm = (1, q, s, pow(z, q, p))
        _TONELLI_PARAMS[p] = prm
    if prm[0] == 0:
        r = pow(n, prm[1], p)
        return r if r * r % p == n else None
    _, q, s, c = prm
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    r = pow(n, (q + 1) // 2, p)
    t = pow(n, q, p)
    m = s
    while t != 1:
        i = 1
        tt = t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        r = r * b % p
        c = b * b % p
        t = t * c % p
        m = i
    return r


def _qs_attempt(n, B, M, slack):
    """One single-polynomial QS attempt; returns a factor or None."""
    a = isqrt(n)
    fb = []
    roots = []
    for p in PRIMES:
        if p > B:
            break
        r = _tonelli(n, p)
        if r is not None:
            fb.append(p)
            if p == 2 or r == 0:
                roots.append((-a + r) % p)
                roots.append(None)
            else:
                roots.append((-a + r) % p)
                roots.append((-a - r) % p)
    size = 2 * M
    arr = bytearray(size)
    for j, p in enumerate(fb):
        table = _TABLES.get(p)
        if table is None:
            lp = int(round(log2(p) * 4))
            table = bytes(range(lp, 256)) + b"\xff" * lp
            _TABLES[p] = table
        for root in (roots[2 * j], roots[2 * j + 1]):
            if root is None:
                continue
            start = (root + M) % p
            arr[start::p] = arr[start::p].translate(table)
    qbits = (2 * M * a).bit_length()
    thresh = (qbits - slack) * 4
    if thresh < 1:
        thresh = 1
    if thresh > 255:
        return None
    mask = bytes(arr).translate(b"\x00" * thresh + b"\x01" * (256 - thresh))
    cand = []
    pos = mask.find(b"\x01")
    while pos >= 0:
        cand.append(pos)
        pos = mask.find(b"\x01", pos + 1)
    cand.sort(key=lambda i: abs(i - M))
    col = {p: j + 1 for j, p in enumerate(fb)}
    fb_bits = [(p, 1 << (j + 1)) for j, p in enumerate(fb)]
    rels = []  # (a+x, Q)
    pivots = [None] * (len(fb) + 1)  # highest bit -> (row mask, combo)
    need = len(fb) + 60
    for i in cand:
        if len(rels) >= need:
            break
        x = i - M
        q = (a + x) * (a + x) - n
        sign = 1 if q < 0 else 0
        if sign:
            q = -q
        row = sign
        qq = q
        for p, bit in fb_bits:
            if p * p > qq:
                break
            if qq % p == 0:
                while qq % p == 0:
                    qq //= p
                    row ^= bit
                if qq == 1:
                    break
        if qq > 1:
            j = col.get(qq) if qq <= B else None
            if j is None:
                continue
            row ^= 1 << j
        # insert relation, look for a dependency
        combo = 1 << len(rels)
        rels.append((a + x, q if not sign else -q))
        rrow = row
        while rrow:
            hb = rrow.bit_length() - 1
            piv = pivots[hb]
            if piv is None:
                pivots[hb] = (rrow, combo)
                break
            rrow ^= piv[0]
            combo ^= piv[1]
        else:
            # dependency: product of selected Q is a perfect square
            X = 1
            prod_q = 1
            cc = combo
            while cc:
                lsb = cc & -cc
                idx = lsb.bit_length() - 1
                vx, vq = rels[idx]
                X = X * vx % n
                prod_q *= vq if vq > 0 else -vq
                cc ^= lsb
            Y = isqrt(prod_q) % n
            for cand_g in (gcd(X - Y, n), gcd(X + Y, n)):
                if 1 < cand_g < n:
                    return cand_g
    return None


def qs_factor(n):
    if n in _QS_CACHE:
        return _QS_CACHE[n]
    g = _qs_factor_uncached(n)
    _QS_CACHE[n] = g
    return g


def _qs_factor_uncached(n):
    bits = n.bit_length()
    if bits >= 59:
        B, M = 1700, 75000
    elif bits >= 55:
        B, M = 1500, 65000
    else:
        B, M = 1300, 55000
    g = _qs_attempt(n, B, M, 13)
    if g is None:
        g = _qs_attempt(n, B + B // 2, M * 2, 14)
    return g


def _pack_groups(comps):
    comps = sorted(comps, key=lambda t: -t[0].bit_length())
    groups = []
    group = []
    bits = 0
    for comp in comps:
        b = comp[0].bit_length()
        if group and bits + b > _GROUP_BITS:
            groups.append(group)
            group = []
            bits = 0
        group.append(comp)
        bits += b
    if group:
        groups.append(group)
    return groups


def rho_stage(comps, out):
    # With a moderate number of comps, extended packed rho is amortized
    # over the group and splits unbalanced factors QS would pay full
    # price for; with few or very many (balanced-heavy) comps, go to
    # QS sooner.
    cap = 4100 if 10 <= len(comps) <= 30 else _RHO_CAP
    hard = []
    for group in _pack_groups(comps):
        mx = max(m.bit_length() for m, _ in group)
        if mx >= 57:
            hard.extend(rho_group(group, out, cap=cap))
        elif mx >= 50:
            # tail insurance: rho usually wins here, but a group still
            # unsplit after 16000 steps is QS territory
            hard.extend(rho_group(group, out, cap=16000))
        else:
            rho_group(group, out)
    if not hard:
        return
    rest = []
    for m, idx in hard:
        if m.bit_length() >= 50:
            g = qs_factor(m)
            if g is not None:
                out.append((g, idx))
                out.append((m // g, idx))
                continue
        rest.append((m, idx))
    for group in _pack_groups(rest):
        rho_group(group, out, c=3, seed=3)


def factor_all(xs):
    factors = [[] for _ in xs]
    pending = []
    # strip powers of two, collect odd parts
    odd = []
    for idx, x in enumerate(xs):
        if x < 2:
            continue
        tz = (x & -x).bit_length() - 1
        if tz:
            factors[idx].extend([2] * tz)
            x >>= tz
        if x > 1:
            odd.append((x, idx))
    if odd:
        # batch strip primes <= 10000 via one primorial gcd per number
        P = prod(m for m, _ in odd)
        R = PRIMORIAL % P
        g_cache = {}
        for m, idx in odd:
            g = gcd(m, R % m)
            if g > 1:
                primes_g = g_cache.get(g)
                if primes_g is None:
                    primes_g = []
                    gg = g
                    for p in PRIMES:
                        if p * p > gg:
                            break
                        if gg % p == 0:
                            primes_g.append(p)
                            while gg % p == 0:
                                gg //= p
                    if gg > 1:  # remaining prime factor of g
                        primes_g.append(gg)
                    g_cache[g] = primes_g
                for p in primes_g:
                    while m % p == 0:
                        m //= p
                        factors[idx].append(p)
            if m > 1:
                pending.append((m, idx))
    while pending:
        comps = []
        nxt = []
        for m, idx in pending:
            if m == 1:
                continue
            if is_prime(m):
                factors[idx].append(m)
                continue
            r = isqrt(m)
            if r * r == m:
                nxt.append((r, idx))
                nxt.append((r, idx))
                continue
            t = round(m ** (1.0 / 3.0))
            for tt in (t - 1, t, t + 1):
                if tt > 1 and tt * tt * tt == m:
                    nxt.extend([(tt, idx)] * 3)
                    break
            else:
                comps.append((m, idx))
        if comps:
            comps = pm1_stage(comps, nxt)
            if comps:
                rho_stage(comps, nxt)
        pending = nxt
    return factors


def main():
    data = stdin.buffer.read().split()
    if not data:
        return
    n = int(data[0])
    xs = list(map(int, data[1 : 1 + n]))
    uniq = list(dict.fromkeys(xs))
    fac = factor_all(uniq)
    memo = {x: " ".join(map(str, sorted(f))) for x, f in zip(uniq, fac)}
    stdout.write("\n".join(memo[x] for x in xs) + "\n")


if __name__ == "__main__":
    main()
