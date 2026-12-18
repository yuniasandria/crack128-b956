from math import gcd, isqrt
import os

# --- small primes and their primorial, built as a product tree ---
def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            step = i
            start = i * i
            bs[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(limit + 1) if bs[i]]

PRIMES = _sieve(5000)
SMALL = frozenset(PRIMES)

# chunk primorials: groups of primes whose product stays near 512 bits,
# plus a binary tree over the chunks for fast factor extraction.
_CHUNKS = []
_cur = []
_cur_bits = 0
for _p in PRIMES:
    _cur.append(_p)
    _cur_bits += _p.bit_length()
    if _cur_bits >= 512:
        _CHUNKS.append(_cur)
        _cur = []
        _cur_bits = 0
if _cur:
    _CHUNKS.append(_cur)

def _prod(vals):
    vals = list(vals)
    while len(vals) > 1:
        nxt = []
        for i in range(0, len(vals) - 1, 2):
            nxt.append(vals[i] * vals[i + 1])
        if len(vals) % 2:
            nxt.append(vals[-1])
        vals = nxt
    return vals[0] if vals else 1

_CHUNK_PROD = [_prod(c) for c in _CHUNKS]
PRIMORIAL = _prod(_CHUNK_PROD)

# tree nodes: (product, left, right, chunk_index or -1)
def _tree(lo, hi):
    if hi - lo == 1:
        return (_CHUNK_PROD[lo], None, None, lo)
    mid = (lo + hi) // 2
    left = _tree(lo, mid)
    right = _tree(mid, hi)
    return (left[0] * right[0], left, right, -1)

_TREE = _tree(0, len(_CHUNKS))

def _extract_small(g, out):
    """Append distinct prime factors of g (all <= 5000) to out."""
    stack = [_TREE]
    while stack:
        prod, left, right, ci = stack.pop()
        if gcd(g, prod) == 1:
            continue
        if ci >= 0:
            for p in _CHUNKS[ci]:
                if g % p == 0:
                    out.append(p)
            continue
        stack.append(left)
        stack.append(right)

_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def _is_prime(n):
    if n < 2:
        return False
    if n in SMALL:
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True

def _cube_root(n):
    r = round(n ** (1.0 / 3.0))
    for c in (r - 2, r - 1, r, r + 1, r + 2):
        if c > 1 and c * c * c == n:
            return c
    return 0

def _pack(residues, moduli):
    """CRT-pack residues into one integer modulo prod(moduli)."""
    total = 1
    for m in moduli:
        total *= m
    x = 0
    for r, m in zip(residues, moduli):
        rest = total // m
        x += r * rest * pow(rest, -1, m)
    return x % total, total

def _rho_batch(items, results):
    """items: list of [index, n] composite, no small factors.
    Fills results[index] with a proper factor of n for each.
    Brent rho on CRT-packed quads: one big-int iteration advances
    four moduli at once; the q-product batches the gcd tests."""
    pending = sorted(items, key=lambda t: -t[1])
    attempt = 0
    while pending:
        attempt += 1
        # CRT packing needs pairwise coprime moduli; a shared factor
        # between two pending numbers is itself a free proper factor.
        group = []
        deferred = []
        group_prod = 1
        for idx, n in pending:
            if len(group) >= 4:
                deferred.append([idx, n])
                continue
            g = gcd(n, group_prod)
            if g == 1:
                group.append([idx, n])
                group_prod *= n
            elif g < n:
                results[idx] = g
            else:
                deferred.append([idx, n])
        pending = deferred
        # state per component: [index, n, y_residue, x_residue, c]
        comps = [[idx, n, 2 + attempt, 2 + attempt, attempt] for idx, n in group]
        failed = []
        r = 1
        while comps:
            moduli = [c[1] for c in comps]
            y, big_n = _pack([c[2] for c in comps], moduli)
            cpack, _ = _pack([c[4] for c in comps], moduli)
            x = y
            for c in comps:
                c[3] = c[2]
            # Brent phase, first half: advance y by r steps, no gcd work
            for _ in range(r):
                y = (y * y + cpack) % big_n
            remaining = r
            while remaining > 0 and comps:
                block = 128 if remaining >= 128 else remaining
                y_start = y
                q = 1
                for _ in range(block):
                    y = (y * y + cpack) % big_n
                    q = (q * (x - y)) % big_n
                remaining -= block
                if gcd(q, big_n) == 1:
                    continue
                survivors = []
                for c in comps:
                    idx, n = c[0], c[1]
                    gi = gcd(q, n)
                    if gi == 1:
                        c[2] = y % n
                        survivors.append(c)
                    elif gi < n:
                        results[idx] = gi
                    else:
                        # backtrack this block scalar-ly for this modulus
                        yi = y_start % n
                        xi = c[3]
                        found = 0
                        for _ in range(block):
                            yi = (yi * yi + c[4]) % n
                            d = gcd(xi - yi, n)
                            if 1 < d < n:
                                found = d
                                break
                            if d == n:
                                break
                        if found:
                            results[idx] = found
                        else:
                            failed.append([idx, n])
                comps = survivors
                if comps and remaining > 0:
                    moduli = [c[1] for c in comps]
                    y, big_n = _pack([c[2] for c in comps], moduli)
                    x, _ = _pack([c[3] for c in comps], moduli)
                    cpack, _ = _pack([c[4] for c in comps], moduli)
            if comps:
                for c in comps:
                    c[2] = y % c[1]
                r <<= 1
                if r > (1 << 22):
                    for c in comps:
                        failed.append([c[0], c[1]])
                    comps = []
        if failed:
            pending = failed + pending
            if attempt > 40:
                for idx, n in pending:
                    if idx not in results:
                        results[idx] = _rho_scalar(n)
                return

def _rho_scalar(n):
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = 2
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                block = 128 if r - k >= 128 else r - k
                for _ in range(block):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = gcd(q, n)
                k += block
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g < n:
            return g
        c += 1

def factor_all(numbers):
    answers = [[] for _ in numbers]
    # work stack entries: (index, n, strip_small_flag)
    stack = [(i, n, True) for i, n in enumerate(numbers)]
    while stack:
        rho_items = []
        rho_pos = {}
        while stack:
            idx, n, strip = stack.pop()
            if n == 1:
                continue
            if strip:
                if n in SMALL:
                    answers[idx].append(n)
                    continue
                g = gcd(n, PRIMORIAL)
                if g > 1:
                    smalls = []
                    _extract_small(g, smalls)
                    for p in smalls:
                        while n % p == 0:
                            answers[idx].append(p)
                            n //= p
                    if n == 1:
                        continue
                    if n in SMALL:
                        answers[idx].append(n)
                        continue
            r = isqrt(n)
            if r * r == n:
                stack.append((idx, r, False))
                stack.append((idx, r, False))
                continue
            if _is_prime(n):
                answers[idx].append(n)
                continue
            c = _cube_root(n)
            if c:
                stack.append((idx, c, False))
                stack.append((idx, c, False))
                stack.append((idx, c, False))
                continue
            rho_pos[idx] = rho_pos.get(idx, 0)
            # key rho results by (idx, n) via a unique slot list
            rho_items.append([idx, n])
        if not rho_items:
            break
        # rho_batch keys results by position in rho_items
        keyed = [[pos, n] for pos, (_idx, n) in enumerate(rho_items)]
        results = {}
        _rho_batch(keyed, results)
        for pos, (idx, n) in enumerate(rho_items):
            d = results[pos]
            stack.append((idx, d, False))
            stack.append((idx, n // d, False))
    for ans in answers:
        ans.sort()
    return answers

def main():
    names = os.listdir("/input")
    with open("/input/" + names[0], "rb") as f:
        data = f.read().split()
    count = int(data[0])
    numbers = [int(tok) for tok in data[1:1 + count]]
    answers = factor_all(numbers)
    out = "\n".join(" ".join(map(str, ans)) for ans in answers) + "\n"
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + names[0][:-3] + ".out", "w") as f:
        f.write(out)

if __name__ == "__main__":
    main()
