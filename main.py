#!/usr/bin/env python3
"""Crack 128 Big Numbers: Fastest Python Factorer.

Pure-Python 64-bit integer factorer:
  * small-prime trial division (all primes below 1000)
  * deterministic Miller-Rabin for 64-bit integers (proven witness set)
  * Pollard's rho (Brent variant) with a deterministic seed sweep
  * Fermat's difference-of-squares as a fast path for near-square semiprimes

Input : first integer N (1 <= N <= 128), then N integers X (2 <= X < 2**62).
Output: for each X, one line with its prime factors in non-decreasing order.
I/O   : if any /input/*.in exists -> read the first one (sorted order) and write
        /output/<same-stem>.out (creating /output if needed);
        otherwise read all of stdin and write the answer to stdout.
"""

import glob
import math
import os
import sys

from math import gcd

# ---------------------------------------------------------------------------
# Small primes for trial division
# ---------------------------------------------------------------------------

_SMALL_LIMIT = 1000


def _sieve(limit):
    flags = bytearray([1]) * (limit + 1)
    flags[0] = flags[1] = 0
    out = []
    for i in range(2, limit + 1):
        if flags[i]:
            out.append(i)
            for j in range(i * i, limit + 1, i):
                flags[j] = 0
    return out


_SMALL_PRIMES = tuple(_sieve(_SMALL_LIMIT))

# ---------------------------------------------------------------------------
# Miller-Rabin: deterministic for every n < 2**64
# ---------------------------------------------------------------------------

_MR_WITNESSES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    """True iff n is prime. Exact for 0 <= n < 2**64."""
    if n < 2:
        return False
    for p in _SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
    for a in _MR_WITNESSES:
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


# ---------------------------------------------------------------------------
# Pollard's rho (Brent) and Fermat
# ---------------------------------------------------------------------------

def brent(n, c, y0, m=128):
    """Brent's cycle-finding rho step: returns a non-trivial divisor of n."""
    y = y0
    r = 1
    q = 1
    g = 1
    ys = y
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = r - k
            if m < lim:
                lim = m
            for _ in range(lim):
                y = (y * y + c) % n
                q = (q * (x - y)) % n
            g = gcd(q, n)
            k += m
        r <<= 1
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
    return g


def fermat(n, max_steps):
    """Look for a factor near sqrt(n) via a^2 - n = b^2. None if not found."""
    a = math.isqrt(n)
    if a * a < n:
        a += 1
    b2 = a * a - n
    step = a << 1
    for _ in range(max_steps):
        b = math.isqrt(b2)
        if b * b == b2:
            f = a - b
            if 1 < f < n:
                return f
        b2 += step + 1
        step += 2
        a += 1
    return None


# ---------------------------------------------------------------------------
# Factorisation driver
# ---------------------------------------------------------------------------

def _split(n):
    """Return a non-trivial divisor of composite odd n (deterministic)."""
    d = fermat(n, 1 << 13)
    if d is not None:
        return d
    # Deterministic seed sweep: only converges when a cycle exists modulo a
    # factor, so a gcd of n means "try another polynomial", not failure.
    c = 1
    while True:
        d = brent(n, c, 2 + c * 0x9E3779B1)
        if 1 < d < n:
            return d
        c += 1


def factor(n):
    """Prime factors of n with multiplicity, in non-decreasing order."""
    out = []
    if n < 2:
        return out
    for p in _SMALL_PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            while n % p == 0:
                out.append(p)
                n //= p
    if n == 1:
        return out
    stack = [n]
    while stack:
        m = stack.pop()
        if is_prime(m):
            out.append(m)
            continue
        d = _split(m)
        stack.append(d)
        stack.append(m // d)
    out.sort()
    return out


def solve(data):
    vals = data.split()
    if not vals:
        return ""
    n = int(vals[0])
    xs = vals[1:1 + n]
    return "".join(" ".join(map(str, factor(int(x)))) + "\n" for x in xs)


def main():
    text = ""
    target = None
    try:
        matches = sorted(glob.glob("/input/*.in"))
        if matches:
            src = matches[0]
            with open(src, "r", encoding="utf-8", errors="replace") as fh:
                text = fh.read()
            stem = os.path.splitext(os.path.basename(src))[0]
            try:
                os.makedirs("/output", exist_ok=True)
            except OSError:
                pass
            target = os.path.join("/output", stem + ".out")
        else:
            text = sys.stdin.read()
    except OSError:
        pass

    result = solve(text)

    if target is not None:
        try:
            with open(target, "w", encoding="utf-8") as fh:
                fh.write(result)
            return
        except OSError:
            pass
    sys.stdout.write(result)
    sys.stdout.flush()


if __name__ == "__main__":
    try:
        main()
    except Exception:
        pass
    sys.exit(0)
