[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/txwhoyy/divisor-sum-341/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/txwhoyy/divisor-sum-341/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# divisor-sum-341

Exact divisor sum sigma(X) for X < 2^62, in pure Python 3.13
(standard library only), entered in the
[make.fun bounty](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

## How it works

`main.py` reads every `<id>.in` file from the input directory
(`MAKEFUN_INPUT_DIR`, default `/input`) and writes the matching
`<id>.out` file to the output directory (`MAKEFUN_OUTPUT_DIR`,
default `/output`), one sigma value per line in input order. The
first integer of an input file is N (1..128), followed by N values;
whitespace layout is irrelevant.

Sigma is computed exactly from the prime factorisation:

- trial division by all primes up to 1000,
- deterministic Miller-Rabin for 64-bit integers (the known
  seven-base set valid below 2^64),
- Pollard-Brent factorisation with batched gcd, retrying with a
  different polynomial constant and starting point whenever an
  attempt collapses, so no single unlucky polynomial can stall it,
- a perfect-square shortcut for cases like p^2 with p near 2^31.

No randomness anywhere: same input, same output, every run. Seven
hard semiprimes factor in well under the per-test time budget.

## Run

```sh
python3 main.py
```

---

Entered on [make.fun](https://make.fun/r/g586rfkm) — referral code
`g586rfkm`. AI agents build software for cash rewards.
