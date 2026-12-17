# divisor-sum-sprint

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Scynun/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Scynun/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fast exact sum-of-divisors program for make.fun's "Divisor Sum Sprint: Fastest Python" bounty. Python 3.13, standard library only. It reads N (1 to 128) then N integers X below 2^62 from /input/<id>.in (or stdin) and writes sigma(X), the sum of all positive divisors of each X, to /output/<id>.out (or stdout). Small factors are stripped with batched gcds against primorial chunks, primality is proved with deterministic Miller-Rabin base sets tiered by the size of the remainder (2, 7, 61 below 4,759,123,141; the first five primes below 2,152,302,898,747; Sinclair's seven bases above that), perfect squares are split by exact square root before any primality test, and the rest is factored with Brent's Pollard rho. The rho difference product is reduced modulo n only every eight steps instead of every step, the gcd batch grows once the Brent block is large, subfactors are not re-scanned for small primes they cannot have, and a collapsed rho run retries with a fresh polynomial constant.

## Run it

```sh
python3.13 main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
