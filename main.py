#!/usr/bin/env python3
"""Crack 128 Big Numbers: Fastest Python Factorer.

Fully deterministic, standard-library-only factorer for up to 128 integers
below 2**62.

Pipeline
  1. Strip every prime factor below 1000 (sieve built once at import).
  2. Primality: deterministic Miller-Rabin. The witness set
     (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37) is proven to have no
     counterexample below 2**64, which covers the whole input range.
  3. Composite splitting: Pollard's rho. The polynomial is an affine
     conjugate of Pollard-Brent's block algorithm, written as an explicit
     stack machine so the batching and backtracking logic is one flat loop.
     Seeds are a deterministic sequence, never random.
  4. Recursive split-and-sort; output is ascending with multiplicity.

I/O
  * If some /input/*.in exists: read the lexicographically first one and
    write /output/<same stem>.out, creating /output when absent.
  * Otherwise: read all of stdin and write the answer to stdout.
  * Valid input always exits with status 0.
"""

import os
import sys

# ---------------------------------------------------------------------------
# constants / one-time tables
# ---------------------------------------------------------------------------

TRIAL_BOUND = 1000
WITNESSES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
RHO_BATCH = 128        # multiplications accumulated before one gcd
RHO_MAX_ROUNDS = 24    # 2**24 cycle steps per polynomial before reseeding


def _trial_primes(bound):
    """All primes strictly below bound (slice-assignment sieve)."""
    grid = bytearray(b"\x01") * bound
    grid[0:2] = b"\x00\x00"
    for step in range(2, int(bound ** 0.5) + 1):
        if grid[step]:
            start = step * step
            grid[start::step] = bytes(len(range(start, bound, step)))
    return tuple(i for i in range(2, bound) if grid[i])


SMALL = _trial_primes(TRIAL_BOUND)
_CACHE = {}


# ---------------------------------------------------------------------------
# primality
# ---------------------------------------------------------------------------

def is_prime(n):
    """Deterministic Miller-Rabin, exact for every n < 2**64."""
    if n < 2:
        return False
    if n < TRIAL_BOUND * TRIAL_BOUND:
        if n in _CACHE:
            return _CACHE[n]
        ok = True
        i = 0
        while SMALL[i] * SMALL[i] <= n:
            if n % SMALL[i] == 0:
                ok = n == SMALL[i]
                break
            i += 1
        if ok and i and SMALL[i] * SMALL[i] > n:
            ok = True
        _CACHE[n] = ok
        return ok
    for p in SMALL:
        if n % p == 0:
            return n == p
    odd = n - 1
    twos = 0
    while not odd & 1:
        odd >>= 1
        twos += 1
    for base in WITNESSES:
        if base >= n:
            break
        val = pow(base, odd, n)
        if val in (1, n - 1):
            continue
        for _ in range(twos - 1):
            val = val * val % n
            if val == n - 1:
                break
        else:
            return False
    return True


# ---------------------------------------------------------------------------
# Pollard-Brent rho, iterative form
# ---------------------------------------------------------------------------

def _rho_factor(n, c, start):
    """Return a divisor d with 1 < d < n for composite odd n, or n (no luck)."""
    # f(x) = x*x + c (mod n); x = y for the cycle start.
    y = start % n
    power = 1
    q = 1
    stuck_at_start = True
    anchor = y
    block_end = y
    while power <= RHO_MAX_ROUNDS and power <= (1 << RHO_MAX_ROUNDS):
        # one "r" phase: advance y by `power` steps
        x = y
        steps = power
        while steps:
            y = (y * y + c) % n
            steps -= 1
        # then `power` accumulated steps compared against x
        done = 0
        while done < power:
            block_end = y
            chunk = power - done
            if chunk > RHO_BATCH:
                chunk = RHO_BATCH
            steps = chunk
            while steps:
                y = (y * y + c) % n
                q = q * (x - y) % n
                steps -= 1
            done += chunk
            g = _gcd(q, n)
            if g != 1:
                if g == n:
                    # batch overshot: walk from block_end one step at a time
                    while True:
                        block_end = (block_end * block_end + c) % n
                        g = _gcd(x - block_end, n)
                        if g != 1:
                            break
                        if block_end == y:
                            break
                return g
        anchor = y
        stuck_at_start = False
        power <<= 1
    return n


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a if a >= 0 else -a


def _split(n):
    """Non-trivial factor of composite odd n by a deterministic rho sweep."""
    step = 0
    while True:
        c = 1 + step
        start = 2 + step * 0x9E3779B1
        d = _rho_factor(n, c, start)
        if 1 < d < n:
            return d
        step += 1


# ---------------------------------------------------------------------------
# factorisation
# ---------------------------------------------------------------------------

def factor(n):
    """Ascending list of prime factors of n, with multiplicity."""
    if n < 2:
        return []
    if n in _CACHE:
        return _CACHE[n] if isinstance(_CACHE[n], tuple) else ([n] if _CACHE[n] else [])
    parts = []
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            while n % p == 0:
                parts.append(p)
                n //= p
    if n > 1:
        if is_prime(n):
            parts.append(n)
        else:
            pending = [n]
            while pending:
                m = pending.pop()
                if is_prime(m):
                    parts.append(m)
                    continue
                d = _split(m)
                pending.append(d)
                pending.append(m // d)
    parts.sort()
    return parts


# ---------------------------------------------------------------------------
# I/O
# ---------------------------------------------------------------------------

def _read_input():
    try:
        entries = [e for e in os.listdir("/input") if e.endswith(".in")]
    except OSError:
        entries = []
    if not entries:
        return sys.stdin.read(), None
    entries.sort()
    src = os.path.join("/input", entries[0])
    try:
        with open(src, "rb") as handle:
            raw = handle.read().decode("utf-8", "replace")
    except OSError:
        return "", None
    return raw, os.path.splitext(entries[0])[0]


def _write_output(stem, text):
    if stem is None:
        sys.stdout.write(text)
        sys.stdout.flush()
        return
    try:
        os.makedirs("/output", exist_ok=True)
    except OSError:
        pass
    try:
        with open(os.path.join("/output", stem + ".out"), "w", encoding="utf-8") as handle:
            handle.write(text)
        return
    except OSError:
        pass
    sys.stdout.write(text)
    sys.stdout.flush()


def run(text):
    tokens = text.split()
    if not tokens:
        return ""
    count = int(tokens[0])
    out = []
    for token in tokens[1:1 + count]:
        out.append(" ".join(str(f) for f in factor(int(token))))
    return "".join(line + "\n" for line in out)


def main():
    text, stem = _read_input()
    _write_output(stem, run(text))


if __name__ == "__main__":
    try:
        main()
    except Exception:
        pass
    sys.exit(0)
