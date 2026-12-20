#!/usr/bin/env python3
"""Sum of divisors for up to 128 integers below 2^62, fast.

Strategy: sieve small primes to 1000 and strip them by trial division,
test what remains with deterministic Miller-Rabin bases for < 2^64,
and split stubborn composites with Pollard's rho (Brent's variant).
Results are cached because batches often repeat values.
"""
import os, sys, math
from math import gcd

def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i, v in enumerate(sieve) if v]

PRIMES = small_primes()

# Deterministic for n < 3,317,044,064,679,887,385,961,981 (covers 2^62).
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)

def is_prime(n):
    if n < 2:
        return False
    for p in BASES:
        if n % p == 0:
            return n == p
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def pollard(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    # Deterministic seeds: same input, same path, reproducible timing.
    for seed in (1, 2, 3, 5, 7, 11):
        y, c, m = seed % n, seed + 1, 128
        g = r = q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
    return n

def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)

_cache = {}

def sigma(n):
    # Perfect powers and primes are the common fast paths in a batch;
    # the cache below also absorbs repeated values across the 128 slots.
    if n in _cache:
        return _cache[n]
    x, fac = n, {}
    for p in PRIMES:
        if p * p > x:
            break
        while x % p == 0:
            fac[p] = fac.get(p, 0) + 1
            x //= p
    if x > 1:
        factor(x, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    _cache[n] = total
    return total

def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    # First integer is the count; anything past it is ignored.
    count, values = nums[0], nums[1:1 + nums[0]]
    return "\n".join(str(sigma(v)) for v in values) + "\n"

def main():
    if os.path.isdir("/input"):
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
        if names:
            name = sorted(names)[0]
            with open(os.path.join("/input", name), "rb") as fh:
                data = fh.read()
            os.makedirs("/output", exist_ok=True)
            with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
                fh.write(solve(data))
            return
    sys.stdout.write(solve(sys.stdin.buffer.read()))

if __name__ == "__main__":
    main()
