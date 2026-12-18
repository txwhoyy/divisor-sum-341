#!/usr/bin/env python3
"""Exact divisor sum sigma(X) for X < 2^62.

Reads every ``<id>.in`` file from the input directory
(``MAKEFUN_INPUT_DIR``, default ``/input``) and writes the matching
``<id>.out`` file to the output directory
(``MAKEFUN_OUTPUT_DIR``, default ``/output``), one sigma value per
line, in input order.

Input format: the first integer is N (1..128), followed by N integers
X (2 <= X < 2^62).  Whitespace layout is irrelevant.  If the token
count does not match that shape, all tokens are treated as values.

Method: trial division by small primes, deterministic Miller-Rabin
for 64-bit integers, and Pollard-Brent factorisation with batched
gcd.  If a Pollard polynomial/start pair fails (gcd collapses to n),
the next attempt uses a different constant and a different start,
so the classic x^2+1-from-2 failure mode cannot stall the run.
Everything is deterministic: no randomness anywhere.
"""

import os
import sys
from math import gcd, isqrt

# Deterministic Miller-Rabin bases, valid for all n < 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


_SMALL_PRIMES = _small_primes()


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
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


def _pollard_brent(n):
    """Return a non-trivial factor of composite n (deterministic)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    # Attempt k uses polynomial x^2 + c and start y0, both derived
    # from k, so a failed attempt is always followed by a genuinely
    # different polynomial and starting point.
    attempt = 0
    while True:
        attempt += 1
        c = attempt  # 1, 2, 3, ...
        y = (2 + attempt) % n
        m = 128
        g = 1
        r = 1
        q = 1
        x = 0
        ys = 0
        # Cap the search radius per attempt; a hard semiprime factor
        # near 2^31 is found after ~sqrt(p) ~ 5e4 steps, far below
        # this cap, so hitting it means this polynomial is unlucky.
        while g == 1 and r <= (1 << 22):
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    diff = x - y
                    if diff < 0:
                        diff = -diff
                    q = (q * diff) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Batched product collapsed: replay the last block one
            # step at a time to isolate the factor.
            g = 1
            steps = 0
            while g == 1 and steps <= m + 2:
                ys = (ys * ys + c) % n
                diff = x - ys
                if diff < 0:
                    diff = -diff
                g = gcd(diff, n)
                steps += 1
        if 1 < g < n:
            return g
        # g == n even after backtracking, or radius cap hit:
        # retry with the next constant/start pair.


def _factor_into(n, out):
    stack = [n]
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        if is_prime(v):
            out.append(v)
            continue
        # Perfect squares (e.g. p^2 with p near 2^31, a plausible hard
        # case) split instantly instead of relying on Pollard-Brent
        # to rediscover the repeated factor.
        root = isqrt(v)
        if root * root == v:
            stack.append(root)
            stack.append(root)
            continue
        d = _pollard_brent(v)
        stack.append(d)
        stack.append(v // d)


def sigma(x):
    """Exact sum of all positive divisors of x (x >= 1)."""
    if x <= 1:
        return 1
    n = x
    counts = {}
    for p in _SMALL_PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            counts[p] = e
        if n == 1:
            break
    if n > 1:
        factors = []
        _factor_into(n, factors)
        for p in factors:
            counts[p] = counts.get(p, 0) + 1
    result = 1
    for p, e in counts.items():
        # (p^(e+1) - 1) / (p - 1), computed exactly.
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def parse_values(text):
    tokens = [int(t) for t in text.split()]
    if not tokens:
        return []
    first = tokens[0]
    if 1 <= first <= 128 and len(tokens) - 1 >= first:
        return tokens[1:1 + first]
    return tokens


def main(argv):
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    if len(argv) > 1:
        input_dir = argv[1]
    if len(argv) > 2:
        output_dir = argv[2]
    os.makedirs(output_dir, exist_ok=True)
    cache = {}
    names = sorted(name for name in os.listdir(input_dir)
                   if name.endswith(".in"))
    for name in names:
        with open(os.path.join(input_dir, name), "r", encoding="utf-8") as fh:
            values = parse_values(fh.read())
        lines = []
        for v in values:
            ans = cache.get(v)
            if ans is None:
                ans = sigma(v)
                cache[v] = ans
            lines.append(str(ans))
        out_name = name[:-3] + ".out"
        with open(os.path.join(output_dir, out_name), "w",
                  encoding="utf-8") as fh:
            if lines:
                fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main(sys.argv)
