#!/usr/bin/env python3
"""Sum of divisors sigma(X) for up to 128 integers X < 2^62.

Strategy: strip small prime factors by trial division, decide primality
exactly for 64-bit inputs with a deterministic Miller-Rabin base set,
and split remaining composites with Pollard's rho (Brent cycle search,
batched gcd, restart with a fresh constant whenever a cycle closes
without yielding a factor). sigma follows from the prime exponents.
"""
import os
from math import gcd, isqrt


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


SMALL = small_primes()
# Product of the small primes: one C-speed gcd tells whether any of
# them divides a number, so prime-heavy inputs skip trial division.
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p

# Deterministic for every n < 2^64 (well-known seven-base set).
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d & 1 == 0:
        d >>= 1
        s += 1
    for a in MR_BASES:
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


def pollard_brent(n):
    """Return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    attempt = 0
    while True:
        attempt += 1
        y = 2 + attempt
        c = attempt  # x^2 + c; c = 1 first, then fresh constants on restart
        batch = 256
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(batch, r - k)):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = gcd(q, n)
                k += batch
            r <<= 1
            if r > (1 << 23):
                break
        if g == n:
            # Backtrack through the last batch one step at a time.
            g = 1
            steps = 0
            while g == 1 and steps <= batch + 2:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
                steps += 1
        if 1 < g < n:
            return g
        # Cycle closed without a factor (or ran too long): restart.


def factor_into(n, counts):
    """Add the prime factorization of n into counts dict."""
    if n == 1:
        return
    if is_prime(n):
        counts[n] = counts.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n:
        # Squares (incl. prime squares and fourth powers) split at once
        # instead of making rho hunt for a repeated factor.
        sub = {}
        factor_into(root, sub)
        for prime, exp in sub.items():
            counts[prime] = counts.get(prime, 0) + 2 * exp
        return
    d = pollard_brent(n)
    factor_into(d, counts)
    factor_into(n // d, counts)


def sigma(x, cache):
    if x in cache:
        return cache[x]
    counts = {}
    rest = x
    shared = gcd(rest, PRIMORIAL)
    if shared > 1:
        for p in SMALL:
            if p > shared:
                break
            if shared % p:
                continue
            shared //= p
            e = 0
            while rest % p == 0:
                rest //= p
                e += 1
            counts[p] = e
            if rest == 1:
                break
    if rest > 1:
        factor_into(rest, counts)
    total = 1
    for p, e in counts.items():
        # 1 + p + ... + p^e, built iteratively to stay in exact integers.
        term = 1
        power = 1
        for _ in range(e):
            power *= p
            term += power
        total *= term
    cache[x] = total
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    numbers = [int(tok) for tok in data[1:]] if data else []
    cache = {}
    lines = [str(sigma(x, cache)) for x in numbers]
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")
    try:
        os.chmod(out_path, 0o644)
    except OSError:
        pass


if __name__ == "__main__":
    main()
