# u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/jokelord45/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/jokelord45/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fastest-Python factorer for batches of up to 128 integers below 2^62.
`main.py` strips small factors with a single gcd against the primorial
of the primes below 1000, checks perfect squares and cubes directly,
proves primality with Baillie-PSW (strong Miller-Rabin base 2 plus a
strong Lucas test, no counterexample below 2^64), runs one batch
trial-division pass for factors in (1000, 6000] using Bernstein's
batch-gcd trick, and finishes hard composites with Pollard's rho
(Brent cycle search) batched five numbers at a time via CRT packing:
iterating modulo the product of the five moduli advances all five rho
walks in one Python loop step. A Pollard p-1 attempt is made for walks
still running at phase 4096. Output is one line per input number with
its prime factors in non-decreasing order.

## Run it

```sh
# Reads the single case file in /input/<id>.in and writes the answer
# to /output/<id>.out, as the make.fun grader does.
python3 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=zba7a30c&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
