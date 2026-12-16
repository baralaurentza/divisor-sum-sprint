import os
from math import gcd, isqrt

# Small primes to 1000 by sieve, built once at import.
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * ((999 - _i * _i) // _i + 1)
SMALL = tuple(i for i in range(1000) if _sieve[i])
del _sieve, _i

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if a == 0:
            continue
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


def rho(n):
    """Pollard-Brent; deterministic c sequence, batched gcd."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor_into(n, out):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factor_into(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    d = rho(n)
    factor_into(d, out)
    factor_into(n // d, out)


def sigma(x):
    if x == 1:
        return 1
    n = x
    fac = {}
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
            if n == 1:
                break
    if n > 1:
        factor_into(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    names = os.listdir("/input")
    src = os.path.join("/input", names[0])
    with open(src, "rb") as f:
        data = f.read().split()
    nums = [int(t) for t in data]
    count = nums[0]
    cache = {}
    lines = []
    for x in nums[1 : 1 + count]:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    os.makedirs("/output", exist_ok=True)
    out = os.path.join("/output", names[0].rsplit(".", 1)[0] + ".out")
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")


main()
