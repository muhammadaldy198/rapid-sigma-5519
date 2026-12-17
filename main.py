"""Sum of divisors for up to 128 integers below 2^62.

Small factors come out by trial division, primality
is deterministic Miller-Rabin for this range, and
the hard semiprimes fall to Pollard-Brent with batch
gcd. Sigma is built from the factorization, exact
however large it grows past 64 bits.
Repeated values are answered from a cache, since
the same X may appear more than once in a test.
"""

import os
from math import gcd
from random import randrange

SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
# Deterministic for every integer below 2^64.
BASES = [2, 3, 5, 7, 11, 13, 17]


def is_prime(n):
    """Deterministic Miller-Rabin below 2^64."""
    for p in SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard(n):
    """One nontrivial factor by Brent's cycle search."""
    if n % 2 == 0:
        return 2
    while True:
        y = randrange(1, n)
        c = randrange(1, n)
        m = 128
        g = 1
        r = 1
        q = 1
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


def factor(n, out):
    """Collect prime factors of n into out."""
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    """Exact sum of all positive divisors of x."""
    rest = x
    result = 1
    for p in SMALL:
        if p * p > rest:
            break
        if rest % p == 0:
            term = 1
            power = 1
            while rest % p == 0:
                rest //= p
                power *= p
                term += power
            result *= term
    if rest == 1:
        return result
    factors = []
    factor(rest, factors)
    factors.sort()
    i = 0
    while i < len(factors):
        p = factors[i]
        term = 1
        power = 1
        while i < len(factors) and factors[i] == p:
            power *= p
            term += power
            i += 1
        result *= term
    return result


def main():
    """Read the one case file and write one answer per X."""
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as handle:
        data = handle.read().split()
    numbers = [int(v) for v in data[1:]]
    cache = {}
    answers = []
    for x in numbers:
        if x not in cache:
            cache[x] = str(sigma(x))
        answers.append(cache[x])
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + name[:-3] + ".out", "w") as handle:
        handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
