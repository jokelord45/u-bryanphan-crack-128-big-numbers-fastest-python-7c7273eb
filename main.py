"""Factor up to 128 integers below 2**62 into primes, fast.

Pipeline:
  1. One gcd against the primorial of the primes below 1000 (a single
     C-level gcd replaces 168 Python trial divisions).  Chunked
     sub-products of that primorial localise which small primes divide
     each number, so extraction only scans a handful of primes.
  2. Perfect-square / perfect-cube checks via isqrt and a float cube
     root corrected exactly (prime powers are common in the tests and
     Pollard's rho is comparatively slow on them).
  3. Primality: deterministic Miller-Rabin bases 2, 7, 61 for small
     remainders; otherwise Baillie-PSW (strong Miller-Rabin base 2 plus
     a strong Lucas test with Selfridge parameters), which has no
     counterexample below 2**64 -- verified exhaustively against the
     list of base-2 strong pseudoprimes in that range.
  4. If many composites remain, one batch trial-division pass: the
     primorial of the primes in (1000, 6000] reduced modulo the product
     of all composite remainders, then one gcd per remainder.  This is
     Bernstein's batch-gcd trick; the big division is done once in C
     instead of trial-dividing every number in Python.
  5. Pollard's rho with Brent's cycle search, batched five numbers at
     a time via CRT packing: with R the product of the five moduli,
     iterating y = (y*y + c) % R advances the rho walk modulo each of
     the five numbers simultaneously, because y mod n_i follows the
     same recurrence.  One Python loop step (two C-level mulmods on a
     ~310-bit integer) does the work of five separate steps; five is
     the measured optimum before the quadratic cost of the packed
     mulmod outweighs the saved Python loop overhead.  Solved
     numbers drop out and R is rebuilt from the survivors.
     A Pollard p-1 attempt (one C-level pow with the exponent
     lcm(1..2000)) is made for walks still running at phase 4096,
     where the smallest factor is likely large and p-1 smoothness
     gives a cheap chance of finishing immediately.
"""

from math import gcd, isqrt, prod
from os import listdir


def _primes_below(limit):
    size = (limit + 1) // 2
    sieve = bytearray(b"\x01") * size
    sieve[0] = 0
    for i in range(3, isqrt(limit) + 1, 2):
        if sieve[i // 2]:
            start = i * i // 2
            sieve[start:size:i] = b"\x00" * ((size - 1 - start) // i + 1)
    primes = [2]
    i = sieve.find(1, 1)
    while i != -1:
        primes.append(2 * i + 1)
        i = sieve.find(1, i + 1)
    return primes


_PRIMES_2000 = _primes_below(2000)
_SMALL = [p for p in _PRIMES_2000 if p < 1000]
_PRIMORIAL = prod(_SMALL)

# Partition the small primes into chunks whose product fits in 63 bits;
# gcd(g, chunk) then tells us which chunk holds a dividing prime.
_CHUNKS = []
_chunk = []
_chunk_prod = 1
for _p in _SMALL:
    if _chunk_prod * _p >= 1 << 63:
        _CHUNKS.append((_chunk_prod, tuple(_chunk)))
        _chunk = []
        _chunk_prod = 1
    _chunk.append(_p)
    _chunk_prod *= _p
if _chunk:
    _CHUNKS.append((_chunk_prod, tuple(_chunk)))
del _chunk, _chunk_prod, _p


def _jacobi_d(d_param, n):
    """Jacobi symbol (d_param / n) for Selfridge d_param (1 mod 4).

    Quadratic reciprocity gives (D / n) = (n / |D|) when D = 1 (mod 4),
    so this only needs n modulo the small |D| and a Jacobi loop on
    small integers, instead of arithmetic on the full n.
    """
    m = -d_param if d_param < 0 else d_param
    a = n % m
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            r = m % 8
            if r == 3 or r == 5:
                t = -t
        a, m = m, a
        if a % 4 == 3 and m % 4 == 3:
            t = -t
        a %= m
    return t if m == 1 else 0


def _lucas_strong(n):
    """Strong Lucas probable-prime test, Selfridge parameters.

    Caller guarantees n is odd, composite-or-prime, not a perfect
    square, and has no prime factor below 1000.
    """
    d_param = 5
    while True:
        j = _jacobi_d(d_param, n)
        if j == -1:
            break
        if j == 0:
            return False  # a nontrivial factor of n divides d_param
        d_param = -(d_param + 2) if d_param > 0 else -(d_param - 2)
    q_param = (1 - d_param) // 4
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Lucas ladder for (U_d, V_d, Q^d) with P = 1, starting from k = 1.
    u = 1
    v = 1
    qk = q_param % n
    for bit in bin(d)[3:]:
        u = u * v % n
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if bit == "1":
            t1 = u + v
            t2 = d_param * u + v
            u = t1 // 2 if t1 % 2 == 0 else (t1 + n) // 2
            if u >= n:
                u -= n
            v = (t2 // 2 if t2 % 2 == 0 else (t2 + n) // 2) % n
            qk = qk * q_param % n
    if u == 0 or v == 0:
        return True
    for _ in range(s - 1):
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if v == 0:
            return True
    return False


def is_prime(n):
    """Primality for odd n with no prime factor below 1000, n > 10**6,
    and n not a perfect square (the caller checks squares first)."""
    if n < 4759123141:
        # Jaeschke's bases, deterministic below 4,759,123,141.
        d = n - 1
        s = (d & -d).bit_length() - 1
        d >>= s
        for a in (2, 7, 61):
            x = pow(a, d, n)
            if x == 1 or x == n - 1:
                continue
            for _ in range(s - 1):
                x = x * x % n
                if x == n - 1:
                    break
            else:
                return False
        return True
    # Baillie-PSW: strong Miller-Rabin base 2, then strong Lucas.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return _lucas_strong(n)


_PMINUS_EXPONENT = None


def _pminus1(n):
    """One Pollard p-1 attempt with B = 2000; factor or None."""
    global _PMINUS_EXPONENT
    if _PMINUS_EXPONENT is None:
        prime_powers = []
        for p in _PRIMES_2000:
            q = p
            while q * p <= 2000:
                q *= p
            prime_powers.append(q)
        _PMINUS_EXPONENT = prod(prime_powers)
    g = gcd(pow(2, _PMINUS_EXPONENT, n) - 1, n)
    return g if 1 < g < n else None


def _prod_tree(values):
    values = list(values)
    while len(values) > 1:
        nxt = [values[i] * values[i + 1]
               for i in range(0, len(values) - 1, 2)]
        if len(values) % 2:
            nxt.append(values[-1])
        values = nxt
    return values[0]


def rho_batch(work, c, splits, retries):
    """Pollard-Brent on up to five composites at once (CRT packing).

    work: list of (factors, m) with m composite, no factor < 1000.
    Appends (factors, part) split pieces to splits; numbers whose
    backtrack failed (both factors caught at once, inseparable) go to
    retries for another polynomial.
    """
    ns = [m for _, m in work]
    active = list(range(len(work)))
    big_r = prod(ns)
    y = 2
    r = 1
    pminus_done = False
    while active:
        if r == 4096 and not pminus_done:
            pminus_done = True
            solved = []
            for idx in active:
                g = _pminus1(ns[idx])
                if g is not None:
                    solved.append((idx, g))
            if solved:
                for idx, g in solved:
                    factors, m = work[idx]
                    splits.append((factors, g))
                    splits.append((factors, m // g))
                    active.remove(idx)
                if not active:
                    break
                big_r = prod(ns[i] for i in active)
                y %= big_r
        x = y
        if r < 8:
            for _ in range(r):
                y = (y * y + c) % big_r
        else:
            for _ in range(r >> 3):
                y = (y * y + c) % big_r
                y = (y * y + c) % big_r
                y = (y * y + c) % big_r
                y = (y * y + c) % big_r
                y = (y * y + c) % big_r
                y = (y * y + c) % big_r
                y = (y * y + c) % big_r
                y = (y * y + c) % big_r
        done_steps = 0
        while done_steps < r and active:
            ys = y
            q = 1
            batch = 64 if r - done_steps > 64 else r - done_steps
            if batch == 64:
                for _ in range(8):
                    y = (y * y + c) % big_r
                    q = q * (x - y) % big_r
                    y = (y * y + c) % big_r
                    q = q * (x - y) % big_r
                    y = (y * y + c) % big_r
                    q = q * (x - y) % big_r
                    y = (y * y + c) % big_r
                    q = q * (x - y) % big_r
                    y = (y * y + c) % big_r
                    q = q * (x - y) % big_r
                    y = (y * y + c) % big_r
                    q = q * (x - y) % big_r
                    y = (y * y + c) % big_r
                    q = q * (x - y) % big_r
                    y = (y * y + c) % big_r
                    q = q * (x - y) % big_r
            else:
                for _ in range(batch):
                    y = (y * y + c) % big_r
                    q = q * (x - y) % big_r
            solved = []
            for idx in active:
                g = gcd(q, ns[idx])
                if g > 1:
                    solved.append((idx, g))
            if solved:
                for idx, g in solved:
                    factors, m = work[idx]
                    if g == m:
                        # Replay this batch modulo m alone to isolate
                        # one factor.
                        ys_i = ys % m
                        x_i = x % m
                        g = 1
                        for _ in range(batch):
                            ys_i = (ys_i * ys_i + c) % m
                            g = gcd(x_i - ys_i, m)
                            if g > 1:
                                break
                    if 1 < g < m:
                        splits.append((factors, g))
                        splits.append((factors, m // g))
                    else:
                        retries.append((factors, m))
                    active.remove(idx)
                if not active:
                    break
                big_r = prod(ns[i] for i in active)
                y %= big_r
                x %= big_r
            done_steps += 64
        r <<= 1


def classify(work, composites):
    """Resolve work items that are 1, prime, or prime powers.

    Appends prime factors to each item's factor list; items proven
    composite are appended to composites as (factors, m).
    """
    stack = list(work)
    while stack:
        factors, m = stack.pop()
        if m == 1:
            continue
        if m <= 1000000:
            # No prime factor below 1000 (inherited from the original
            # number), and a composite would need one <= sqrt(m).
            factors.append(m)
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append((factors, root))
            stack.append((factors, root))
            continue
        k = round(m ** (1.0 / 3.0))
        while (k + 1) * (k + 1) * (k + 1) <= m:
            k += 1
        while k * k * k > m:
            k -= 1
        if k * k * k == m:
            stack.append((factors, k))
            stack.append((factors, k))
            stack.append((factors, k))
            continue
        if is_prime(m):
            factors.append(m)
        else:
            composites.append((factors, m))


def batch_trial(composites):
    """One batch trial-division pass for prime factors in (1000, 6000].

    Returns (rho_pool, split_parts): composites with no such factor
    (or with all factors in the interval) go to rho_pool; pieces split
    off go to split_parts for classification.
    """
    primes = [p for p in _primes_below(6000) if p > 1000]
    primorial = _prod_tree(primes)
    product = _prod_tree([m for _, m in composites])
    reduced = primorial % product
    rho_pool = []
    split_parts = []
    for factors, m in composites:
        g = gcd(m, reduced)
        if g == 1 or g == m:
            rho_pool.append((factors, m))
        elif g < 1018081:
            # g's prime factors are >= 1009, and 1009**2 > g, so g is
            # itself prime: divide it out with multiplicity.
            while m % g == 0:
                factors.append(g)
                m //= g
            if m > 1:
                split_parts.append((factors, m))
        else:
            split_parts.append((factors, g))
            split_parts.append((factors, m // g))
    return rho_pool, split_parts


def factor_all(numbers):
    """Return a list of sorted prime-factor lists, one per number."""
    unique = {}
    order = []
    for x in numbers:
        if x not in unique:
            factors = []
            unique[x] = factors
            order.append((x, factors))
    work = []
    for x, factors in order:
        g = gcd(x, _PRIMORIAL)
        if g > 1:
            for chunk_prod, chunk_primes in _CHUNKS:
                cg = gcd(g, chunk_prod)
                if cg > 1:
                    for p in chunk_primes:
                        if cg % p == 0:
                            while x % p == 0:
                                factors.append(p)
                                x //= p
                            cg //= p
                            if cg == 1:
                                break
            if x == 1:
                continue
            if x <= 1000000:
                factors.append(x)
                continue
        work.append((factors, x))
    composites = []
    classify(work, composites)
    if len(composites) >= 16:
        rho_pool, split_parts = batch_trial(composites)
        classify(split_parts, rho_pool)
        composites = rho_pool
    c = 1
    while composites:
        # Group similar-sized composites so batch mates finish at
        # roughly the same phase and the packed modulus stays useful.
        composites.sort(key=lambda item: item[1].bit_length(),
                        reverse=True)
        splits = []
        retries = []
        for i in range(0, len(composites), 5):
            rho_batch(composites[i:i + 5], c, splits, retries)
        composites = []
        classify(splits, composites)
        if retries:
            # Rare: rerun those with the next polynomial, together
            # with any fresh composites from the splits.
            composites.extend(retries)
            c += 1
    result = []
    for x in numbers:
        factors = unique[x]
        factors.sort()
        result.append(factors)
    return result


def main():
    name = listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    numbers = [int(token) for token in data[1:1 + count]]
    lines = [" ".join(map(str, factors))
             for factors in factor_all(numbers)]
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
