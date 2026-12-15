"""Sum of positive divisors sigma(X) for up to 128 integers below 2^62.

Small factors are stripped by trial division, primality is decided by the
deterministic seven-base Miller-Rabin test that is exact below 2^64, and
remaining composites are split with Pollard's rho (Brent cycle search,
batched gcd, fresh constant on failure). sigma is then the product over
prime powers p^e of (p^(e+1) - 1) / (p - 1), in exact integer arithmetic.
"""
import os
import sys
from math import gcd, isqrt

BOUND = 250  # tuned on the public examples: as fast as 1000, less startup
_sieve = bytearray(b"\x01") * BOUND
for _i in range(2, isqrt(BOUND) + 1):
    if _sieve[_i]:
        _sieve[_i * _i:: _i] = b"\x00" * len(_sieve[_i * _i:: _i])
PRIMES = [i for i in range(2, BOUND) if _sieve[i]]
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < BOUND * BOUND:
        return True  # trial division already removed every factor < BOUND
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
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
    """A nontrivial factor of composite n; retries with new constants."""
    c = 1
    while True:
        y, r, g = 2, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys, q = y, 1
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 128
            r *= 2
        if g == n:  # backtrack through the last batch one step at a time
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def collect(n, fac):
    stack = [n]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        if is_prime(n):
            fac[n] = fac.get(n, 0) + 1
            continue
        r = isqrt(n)
        if r * r == n:
            stack += (r, r)
        else:
            d = rho(n)
            stack += (d, n // d)


def sigma(n):
    fac = {}
    for p in PRIMES:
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
        collect(n, fac)
    out = 1
    for p, e in fac.items():
        out *= (p ** (e + 1) - 1) // (p - 1)
    return out


def main():
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read().split()
    else:
        name = None
        data = sys.stdin.buffer.read().split()
    nums = list(map(int, data))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        if x not in cache:
            cache[x] = str(sigma(x))
        lines.append(cache[x])
    text = "\n".join(lines) + "\n"
    if name is None:
        sys.stdout.write(text)
    else:
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
