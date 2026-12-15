# Factor up to 128 integers below 2^62, fastest Python.
# Per distinct number: one gcd against the primorial of the primes up
# to 251 strips all small factors; an isqrt check splits squares;
# deterministic Miller-Rabin (proven base sets, Sinclair's seven bases
# below 2^64) decides primality; Pollard-Brent splits the rest, its gcd
# batched over 16 differences accumulated without modular reduction.
# Deterministic throughout, and repeated inputs are factored once.

from math import gcd, isqrt, prod
from os import _exit, environ, listdir

# Primes up to 251.  Their product is the trial-division sieve: one gcd
# against it reveals every prime factor of n that is at most 251.
SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
    211, 223, 227, 229, 233, 239, 241, 251,
)
PRIMORIAL = prod(SMALL)
SMALL_SQUARED = 251 * 251

# Deterministic Miller-Rabin base sets, smallest first.  Each tuple is
# proven to decide primality for every n below its bound; the last set
# (Sinclair's seven bases) decides every n below 2^64, which covers the
# whole input range (n <= 2^62 - 1) with room to spare.  Strong
# pseudoprimes to small prime bases and Carmichael numbers are caught
# because the sets are proven, not sampled.
BASE_SETS = (
    (3215031751, (2, 3, 5, 7)),
    (4759123141, (2, 7, 61)),
    (1152302898747, (2, 3, 5, 7, 11)),
    (1 << 64, (2, 325, 9375, 28178, 450775, 9780504, 1795265022)),
)


def is_prime(n):
    """Deterministic primality for odd n with no factor <= 251."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for bound, bases in BASE_SETS:
        if n < bound:
            break
    for a in bases:
        a %= n
        if a == 0:
            # n itself divides this base (e.g. 407521 | 9780504); the
            # base says nothing about n, so skip it rather than read
            # pow(...) == 0 as a witness of compositeness.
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


def brent_split(n, _gcd=gcd):
    """Return a nontrivial factor of composite n via Pollard-Brent.

    The scan phase accumulates the product of 16 differences at a time
    with no modular reduction and takes one gcd per block; that measured
    about 1.4x faster than reducing the accumulator modulo n at every
    step with a gcd every 128 steps.  If a block's gcd comes back as n
    itself, the block is replayed one step at a time to isolate the
    factor; if even that yields n (both factors collided in the same
    step), the next polynomial constant is tried.
    """
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            # Advance r steps (the anchor phase does no gcd work, so it
            # is unrolled by eight to cut loop overhead).
            left = r
            while left >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                left -= 8
            while left:
                y = (y * y + c) % n
                left -= 1
            k = 0
            while k < r:
                ys = y
                q = 1
                if r - k >= 16:
                    # Full block, unrolled: 16 steps, one gcd.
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
                else:
                    for _ in range(r - k):
                        y = (y * y + c) % n
                        q *= x - y
                g = _gcd(q, n)
                if g > 1:
                    break
                k += 16
            r <<= 1
        if g < n:
            return g
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = _gcd(x - ys, n)
        if g < n:
            return g
        c += 1


def factor_into(n, out, clean=False):
    """Append the prime factors of n (with multiplicity) to out.

    clean=True means the caller already proved n has no prime factor
    at most 251 (true for both halves of a Brent split and for the
    root of a square, since the parent had none), so the primorial
    gcd is skipped for those subproblems.
    """
    g = 1 if clean else gcd(n, PRIMORIAL)
    if g > 1:
        # g is the product of the distinct small primes dividing n;
        # walk them in order and divide each out with multiplicity.
        for p in SMALL:
            if p * p > g:
                break
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
                if g == 1:
                    break
        if g > 1:
            # What is left of g is a single prime (g was squarefree and
            # every smaller prime factor has been divided out above).
            while n % g == 0:
                out.append(g)
                n //= g
        if n == 1:
            return
    # No prime factor <= 251 remains.
    if n < SMALL_SQUARED:
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        start = len(out)
        factor_into(root, out, clean=True)
        out.extend(out[start:])
        return
    if is_prime(n):
        out.append(n)
        return
    d = brent_split(n)
    factor_into(d, out, clean=True)
    factor_into(n // d, out, clean=True)


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = ""
    for entry in listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read()
    values = list(map(int, data.split()))
    count = values[0]
    cache = {}
    lines = []
    for n in values[1:count + 1]:
        line = cache.get(n)
        if line is None:
            factors = []
            factor_into(n, factors)
            factors.sort()
            line = " ".join(map(str, factors))
            cache[n] = line
        lines.append(line)
    with open(out_dir + "/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")
    _exit(0)


main()
