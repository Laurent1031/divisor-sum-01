import os
from math import gcd, isqrt

# Primes up to 1000 and their product (primorial), built once at startup.
# One gcd against the primorial finds every prime factor <= 1000 of a
# number far faster than trial-dividing by each prime in Python.
_sieve = bytearray(b"\x01") * 1001
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:1001:_i] = b"\x00" * ((1000 - _i * _i) // _i + 1)
PRIMES = [i for i in range(2, 1001) if _sieve[i]]
del _sieve, _i
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p
del _p

# Deterministic Miller-Rabin base sets.  The last set (Sinclair's) is
# proven for every n < 2**64; the smaller tiers are the proven
# thresholds for their base sets, so strong pseudoprimes to small
# prime bases are still judged composite.
_BASES_1 = (2,)
_BASES_2 = (2, 3)
_BASES_2B = (31, 73)
_BASES_3 = (2, 7, 61)
_BASES_5 = (2, 3, 5, 7, 11)
_BASES_6 = (2, 3, 5, 7, 11, 13)
_BASES_7 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # Most remainders reaching here are large, so test that tier first.
    if n >= 3474749660383:
        bases = _BASES_7
    elif n >= 2152302898747:
        bases = _BASES_6
    elif n >= 4759123141:
        bases = _BASES_5
    elif n >= 9080191:
        bases = _BASES_3
    elif n >= 1373653:
        bases = _BASES_2B
    elif n >= 2047:
        bases = _BASES_2
    elif n == 2:
        return True
    else:
        bases = _BASES_1
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


_PM1_EXPONENTS = {}


def pm1_probe(n, bound=1500):
    """One Pollard p-1 stage-1 shot at n with the given bound.

    pow() runs in C, so raising 2 to lcm(1..bound) modulo n is far
    cheaper than the rho steps it can replace: it splits n whenever
    some prime factor p of n has p - 1 with no prime-power divisor
    above the bound, which random 30-bit primes satisfy surprisingly
    often.  Each bound's exponent is built once, on first use, and
    cached.  Returns a proper factor, or 0 when the shot misses
    (including the case where every factor is caught at once and
    the gcd is n itself).
    """
    exponent = _PM1_EXPONENTS.get(bound)
    if exponent is None:
        sieve = bytearray(b"\x01") * (bound + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, isqrt(bound) + 1):
            if sieve[i]:
                sieve[i * i:bound + 1:i] = \
                    b"\x00" * ((bound - i * i) // i + 1)
        exponent = 1
        for p in range(2, bound + 1):
            if sieve[p]:
                power = p
                while power * p <= bound:
                    power *= p
                exponent *= power
        _PM1_EXPONENTS[bound] = exponent
    g = gcd(pow(2, exponent, n) - 1, n)
    return g if 1 < g < n else 0


def rho_factor(n):
    """Return a nontrivial factor of composite n (Pollard-Brent).

    The polynomial constant and start are derived from n itself, so
    numbers built to make x^2+1 from 2 close its cycle without a
    factor do not stall this; a failed attempt retries with the next
    constant.  Differences are accumulated eight at a time before a
    modular reduction, and a gcd is taken every 64 steps.  Once the
    search window reaches 512 on a large n, a p-1 probe with bound
    1500 is fired: easy factors are already found by then, and for
    the hard semiprimes that remain the probe pays for itself many
    times over when it lands.  If rho is still running when the
    window reaches 2048 and n is larger still, a second, wider
    probe with bound 4000 follows; surviving that long means the
    smallest factor is likely big enough that the wider shot's
    extra reach is worth its higher price.
    """
    c = 1 + (n >> 32) % 999983
    y0 = 2 + n % 999983
    probes_fired = 0
    while True:
        y = y0 % n
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1 and r <= 1048576:
            if r == 512 and probes_fired == 0 and n > (1 << 48):
                probes_fired = 1
                d = pm1_probe(n, 1500)
                if d:
                    return d
            elif r == 2048 and probes_fired == 1 and n > (1 << 54):
                probes_fired = 2
                d = pm1_probe(n, 4000)
                if d:
                    return d
            x = y
            rem = r
            while rem >= 16:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rem -= 16
            while rem >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rem -= 8
            for _ in range(rem):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 64 if r - k > 64 else r - k
                i = 0
                while i + 8 <= lim:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    i += 8
                while i < lim:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i += 1
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:
            # Backtrack through the last batch one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1
        y0 += 1


def cube_root_if_cube(n):
    """Return r if n == r**3, else 0.  Caller ensures n > 10**9."""
    # Cubes mod 9 are only 0, 1, 8 (bits 0, 1, 8 of 259); this cheap
    # filter rejects two thirds of non-cubes before the float root.
    if not (259 >> (n % 9)) & 1:
        return 0
    r = round(n ** (1.0 / 3.0))
    while r * r * r > n:
        r -= 1
    while (r + 1) * (r + 1) * (r + 1) <= n:
        r += 1
    return r if r * r * r == n else 0


def factor_dict(n, known_composite=False, root=None):
    """Factor n (coprime to every prime <= 1000) into {prime: exponent}."""
    factors = {}
    stack = [(n, 1, known_composite, root)]
    while stack:
        m, mult, composite, r = stack.pop()
        if m == 1:
            continue
        if m < 1018081:
            # Coprime to every prime <= 1000 and below 1009**2, so
            # no two prime factors can fit: m itself is prime.
            factors[m] = factors.get(m, 0) + mult
            continue
        if r is None:
            r = isqrt(m)
            if r * r == m:
                stack.append((r, mult * 2, False, None))
                continue
            if m > 1000000000:
                cr = cube_root_if_cube(m)
                if cr:
                    stack.append((cr, mult * 3, False, None))
                    continue
            if is_prime(m):
                factors[m] = factors.get(m, 0) + mult
                continue
        # m is composite, r = floor(sqrt(m)), r*r < m.
        # A few Fermat steps catch products of two close primes,
        # which rho would otherwise spend ~sqrt(p) steps on.
        a = r + 1
        b2 = a * a - m
        d = 0
        for _ in range(8):
            br = isqrt(b2)
            if br * br == b2:
                d = a - br
                break
            b2 += 2 * a + 1
            a += 1
        if d > 1:
            stack.append((d, mult, False, None))
            stack.append((m // d, mult, False, None))
            continue
        d = rho_factor(m)
        stack.append((d, mult, False, None))
        stack.append((m // d, mult, False, None))
    return factors


def sigma_from_factors(factors):
    result = 1
    for p, e in factors.items():
        if e == 1:
            result *= p + 1
        else:
            result *= (p ** (e + 1) - 1) // (p - 1)
    return result


def sigma(x):
    n = x
    result = 1
    g = gcd(n, PRIMORIAL)
    if g > 1:
        # g is the product of the distinct primes <= 1000 dividing n.
        # Trial-divide g itself; once p*p exceeds what is left of g,
        # the remainder of g is a single prime factor of n.
        for p in PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                g //= p
                if p == 2:
                    e = (n & -n).bit_length() - 1
                    n >>= e
                else:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                if e == 1:
                    result *= p + 1
                else:
                    result *= (p ** (e + 1) - 1) // (p - 1)
                if g == 1:
                    break
        if g > 1:
            p = g
            if p == 2:
                e = (n & -n).bit_length() - 1
                n >>= e
            else:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
            if e == 1:
                result *= p + 1
            else:
                result *= (p ** (e + 1) - 1) // (p - 1)
    if n == 1:
        return result
    if n < 1018081:
        # Same 1009**2 argument as in factor_dict: n is prime.
        return result * (n + 1)
    r = isqrt(n)
    if r * r == n:
        factors = factor_dict(r)
        for p in factors:
            factors[p] *= 2
        return result * sigma_from_factors(factors)
    if n > 1000000000:
        cr = cube_root_if_cube(n)
        if cr:
            factors = factor_dict(cr)
            for p in factors:
                factors[p] *= 3
            return result * sigma_from_factors(factors)
    if is_prime(n):
        return result * (n + 1)
    return result * sigma_from_factors(
        factor_dict(n, known_composite=True, root=r))


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read().split()
    count = int(data[0])
    cache = {}
    answers = []
    for x in map(int, data[1:1 + count]):
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        answers.append(ans)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    text = "\n".join(map(str, answers)) + "\n"
    try:
        with open(os.path.join(out_dir, out_name), "w") as f:
            f.write(text)
    except FileNotFoundError:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, out_name), "w") as f:
            f.write(text)


main()
