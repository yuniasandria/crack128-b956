# crack128-b956

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/yuniasandria/crack128-b956/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/yuniasandria/crack128-b956/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fastest-Python prime factorer for batches of up to 128 integers below 2^62.
Stdlib only, deterministic, no network.

Design: one primorial batch-GCD per number strips every prime factor up to
5000 (extracted through a chunk-product tree, with multiplicity), perfect
squares fall to `isqrt`, primality is the deterministic seven-base
Miller-Rabin set for below 2^64, cubes are checked exactly, and the remaining
hard composites go to Pollard-Brent rho CRT-packed four moduli at a time —
one big-int iteration advances four numbers at once, with the difference
product batching the gcd tests. Shared factors between pending numbers are
harvested for free, and solved components are repacked out of the batch.

Reads the single `/input/<id>.in` file (first token N, then N integers) and
writes prime factors in non-decreasing order, space separated, to
`/output/<id>.out`.
