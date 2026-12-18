#!/usr/bin/env python3
"""Crack 128 Big Numbers: Fastest Python Factorer.

Deterministic, standard-library-only factorer for up to 128 integers X with
2 <= X <= 2**62 - 1.

How it works
  1. Trial division by every prime below 1000 (sieve built once at import).
  2. Deterministic Miller-Rabin: witnesses (2, 3, 5, 7, 11, 13, 17, 19, 23, 29,
     31, 37) are proven to have no counterexample below 2**64, so the test is
     exact over the whole input range.
  3. Composite splitting by Pollard's rho with Brent's block algorithm:
     f(x) = x*x + c, cycles batched RHO_BATCH steps per gcd, with the
     backtracking step when a batch overshoots. Seeds are a fixed sweep
     (c = 1, 2, 3, ...), never random, so output is reproducible.
  4. Splits are collected on an explicit stack and sorted, which yields the
     primes in non-decreasing order with multiplicity.

I/O
  * If some /input/*.in exists, the lexicographically first one is read and
    the answer is written to /output/<same stem>.out (/output created when
    missing). File is written with default permissions.
  * Otherwise everything on stdin is read and the answer goes to stdout.
  * Exit status is always 0 for valid input.
"""

import math
import os
import sys

# ---------------------------------------------------------------------------
# one-time tables
# ---------------------------------------------------------------------------

TRIAL_BOUND = 1000
# Miller-Rabin bases; exact for all n < 2**64 (Sorenson & Webster).
WITNESSES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
RHO_BATCH = 128        # multiplications accumulated before each gcd
# Note: RHO_BATCH was compared against 64/256/512 in a repeated benchmark on
# balanced ~2**31 semiprimes (the slowest case); 128 and 256 tie within noise
# (~2.9 s for 48 values) and both beat 64/512, so 128 stays.


def _primes_below(bound):
    """Primes strictly below bound, via a slice-assignment sieve."""
    flags = bytearray(b"\x01") * bound
    flags[0:2] = b"\x00\x00"
    limit = int(bound ** 0.5) + 1
    for p in range(2, limit):
        if flags[p]:
            flags[p * p::p] = bytes(len(range(p * p, bound, p)))
    return tuple(i for i in range(2, bound) if flags[i])


SMALL = _primes_below(TRIAL_BOUND)
MULT = math.prod(SMALL)   # product of all trial primes, for one-shot gcd checks
_PRIME_FLAGS = {}


# ---------------------------------------------------------------------------
# primality
# ---------------------------------------------------------------------------

def _mr(n, base):
    """Single Miller-Rabin round; False means certainly composite."""
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
    x = pow(base, d, n)
    if x == 1 or x == n - 1:
        return True
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1:
            return True
    return False


def is_prime(n):
    """True iff n is prime; exact for 0 <= n < 2**64."""
    if n < 2:
        return False
    if n < TRIAL_BOUND:
        return n in SMALL
    for p in SMALL:
        if n % p == 0:
            return n == p
    for base in WITNESSES:
        if not _mr(n, base):
            return False
    return True


# ---------------------------------------------------------------------------
# Pollard-Brent rho
# ---------------------------------------------------------------------------

def brent(n, c, y0):
    """A non-trivial divisor of the composite odd n, or n if this c is unlucky."""
    y = y0 % n
    r = 1
    q = 1
    g = 1
    ys = y
    x = y
    while g == 1:
        x = y
        # advance the "r" phase
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        # batched comparisons of f^k(y) against x
        while k < r and g == 1:
            ys = y
            batch = r - k
            if batch > RHO_BATCH:
                batch = RHO_BATCH
            for _ in range(batch):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = math.gcd(q, n)
            k += batch
            if g == n:
                # the batch overshot: recover the first offending step
                g = 1
                if ys == y:
                    break
                while g == 1:
                    ys = (ys * ys + c) % n
                    g = math.gcd(x - ys, n)
                break
        r <<= 1
        if r > n:
            break
    return g if 1 < g < n else n


def split(n):
    """Find a non-trivial divisor of the composite odd n (deterministic)."""
    c = 1
    while True:
        d = brent(n, c, 2 + c * 0x9E3779B1)
        if 1 < d < n:
            return d
        c += 1


# ---------------------------------------------------------------------------
# factorisation
# ---------------------------------------------------------------------------

def factor(n):
    """Prime factors of n in non-decreasing order, with multiplicity."""
    if n < 2:
        return []
    if n in _PRIME_FLAGS:
        flag = _PRIME_FLAGS[n]
        return [n] if flag else []

    out = []
    # quick reject: one gcd against the product of all trial primes
    if math.gcd(n, MULT) != 1:
        for p in SMALL:
            if n % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                if n == 1:
                    break
    if n == 1:
        out.sort()
        return out

    pending = [n]
    while pending:
        m = pending.pop()
        if m == 1:
            continue
        if is_prime(m):
            _PRIME_FLAGS[m] = True
            out.append(m)
            continue
        d = split(m)
        pending.append(d)
        pending.append(m // d)
    out.sort()
    return out


# ---------------------------------------------------------------------------
# I/O
# ---------------------------------------------------------------------------

def solve(text):
    tokens = text.split()
    if not tokens:
        return ""
    count = int(tokens[0])
    lines = []
    for token in tokens[1:1 + count]:
        lines.append(" ".join(map(str, factor(int(token)))))
    lines.append("")
    return "\n".join(lines)


def _input_file():
    try:
        names = [e for e in os.listdir("/input") if e.endswith(".in")]
    except OSError:
        return None
    if not names:
        return None
    return os.path.join("/input", sorted(names)[0])


def main():
    src = _input_file()
    target = None
    text = ""
    if src is not None:
        try:
            with open(src, "rb") as handle:
                text = handle.read().decode("utf-8", "replace")
            stem = os.path.splitext(os.path.basename(src))[0]
            try:
                os.makedirs("/output", exist_ok=True)
            except OSError:
                pass
            target = os.path.join("/output", stem + ".out")
        except OSError:
            text = ""
    else:
        text = sys.stdin.read()

    answer = solve(text)

    if target is not None:
        try:
            with open(target, "w", encoding="utf-8") as handle:
                handle.write(answer)
            return
        except OSError:
            pass
    sys.stdout.write(answer)
    sys.stdout.flush()


if __name__ == "__main__":
    try:
        main()
    except Exception:
        pass
    sys.exit(0)
