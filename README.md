# Validation at the Edge of Reach — computations

Programs and output logs for the computations used in the four validation
records of the paper *Validation at the Edge of Reach: The Divisor-Sum Inequality for Twenty-Six-Free
Integers, Wasserstein Contraction of Maxwell Molecules, Black Hole Counts in
Extremal Gravity and Signs of Six-Point Amplitudes* by Deep Bhattacharjee and Ushashi Bhattacharya (the next version
of Preprints 202104.0353, *The Clampdown Effect*).

| Folder | Record | What the programs do |
|---|---|---|
| `record1-robin-26-free/` | Record 1: Robin's inequality for 26-free integers | Segmented sieve over all primes below 2^47 with certified (error-free) summation of log p/(p-1) and log p, block maxima of E(p) on [x0, 2^47), the analytic tail beyond 2^47 (`tail.py`), run logs and per-chunk statistics |
| `record3-extremal-gravity/` | Record 3: black hole counts in extremal 3D gravity | Exact primary counts from the Hecke formulae, every explicit constant of the circle-method and ratio-lemma bounds, the Ramond index and Ramond primaries, the three necessary conditions and exact linear algebra for extremal N=2 elliptic genera, tables; `logs/` holds the outputs |
| `record4-six-point-amplitudes/` | Record 4: signs of the six-point amplitude at one and two loops | `part1/`: exact symbolic identities and the ball-arithmetic certificate (Arb, 128 bits) for the one-loop ratio function; `part2/`: identities, line checks and evidence for the two-loop MHV amplitude |

Record 2 (Wasserstein distance and power-law kernels) is proved analytically
and needs no computation.

## Requirements

Python 3 with `mpmath`, `python-flint` and `matplotlib`; a C++17 compiler for
`record1-robin-26-free/scan.cpp` and `comb2.cpp`. The Record 1 sieve takes about
6.5 hours on four cores; everything else runs in minutes.

## Licence

See `LICENSE`.
