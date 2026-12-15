# crack-128-big-numbers

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/vivekanope123/crack-128-big-numbers/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/vivekanope123/crack-128-big-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Prime factorization of up to 128 integers below 2^62, built for speed in
pure Python 3.13 (standard library only).

## How it works

Each distinct input number goes through a short pipeline:

1. **Primorial gcd trial division.** One `gcd` against the product of
   the primes up to 251 reveals every small prime factor at once, in a
   single C-level call; each is then divided out with multiplicity.
2. **Perfect-square split.** `math.isqrt` catches prime squares and
   squared semiprimes instantly instead of leaving them to rho.
3. **Deterministic Miller-Rabin.** Size-adaptive proven base sets, with
   Sinclair's seven bases deciding every `n < 2^64` — so strong
   pseudoprimes to small prime bases and Carmichael numbers are
   classified correctly, never sampled.
4. **Pollard-Brent.** The remaining composites are split with Brent's
   cycle search. The gcd is batched over blocks of 16 differences
   accumulated *without* modular reduction (the product stays under
   ~1000 bits), which measured about 1.4x faster than reducing the
   accumulator modulo `n` at every step with a gcd every 128 steps.
   The anchor and scan phases are unrolled to cut loop overhead, and
   subproblems inherit the parent's "no factor ≤ 251" proof so the
   primorial gcd is not repeated.

Repeated input values are factored once and cached. Everything is
deterministic — fixed polynomial constants, no randomness — so repeated
runs write identical bytes.

Verified against the kit's four public examples (4/4, exact match) and
against an independent oracle (product of the reported factors equals
the input, every factor prime under a separate 13-base Miller-Rabin,
factors non-decreasing) on 753 constructed numbers: primes up to 2^62,
semiprimes with factors up to 2^31, prime squares and cubes, smooth
numbers, uniform draws, Carmichael numbers, and published strong
pseudoprimes.

## Run it

The grader runs `python3.13 -P -s main.py` with the case in
`$MAKEFUN_INPUT_DIR` (fallback `/input`) and expects the answer in
`$MAKEFUN_OUTPUT_DIR` (fallback `/output`), one line of space-separated
prime factors per input number, in input order.

```sh
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3.13 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=vivekanope&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
