# Density-batch benchmark

`HelmholtzDensityBatchBench.cpp` is a `COOLPROP_MY_MAIN` program. `Main check` compares the batch with the
scalar code for every fluid and instruction set; `Main Water R134a Ammonia mixtures` prints timings.
`build_linux.sh` builds it for generic x86-64 and for the local CPU, and `time_when_idle.sh <output directory>`
times both on a quiet Linux machine.

## Results

Pressure at 60 densities on one isotherm, `update()` loop → `fast_evaluate`, ns per state. One thread, generic
build (the instruction set is chosen at run time), GCC 15.2, commit 4c721b947, mean of two rounds on AWS. Pure
fluids at 1.1 Tc; mixtures with the phase imposed for both.

| | Zen 5, AVX-512 (c8a) | Sapphire Rapids, AVX-512 (c7i) | Zen 3, AVX2 (c6a) | Graviton4, NEON (c8g) |
|---|---|---|---|---|
| Water | 917 → 24 (39x) | 1313 → 32 (42x) | 1610 → 62 (26x) | 1706 → 120 (14x) |
| R134a | 207 → 11 (19x) | 306 → 15 (21x) | 401 → 26 (16x) | 351 → 37 (9x) |
| Ammonia | 849 → 17 (49x) | 1136 → 25 (45x) | 1450 → 49 (30x) | 1499 → 82 (18x) |
| CO2–water | 2288 → 44 (52x) | 3147 → 61 (52x) | 3873 → 116 (33x) | 4119 → 260 (16x) |
| Ten-component natural gas | 13337 → 82 (163x) | 17724 → 122 (146x) | 29346 → 211 (139x) | 20730 → 407 (51x) |

- The gain needs many densities per temperature: a batch of one runs at 0.6x to 3.3x the speed of `update()`
  for the pure fluids (0.9 and 1.1 Tc, one or five outputs).
- Water's pressure kernel alone on Zen 5: 473 ns scalar, 61 ns merged terms with SSE2, 34 ns AVX2, 17 ns AVX-512.
- `Main check`: every fluid within 1e-11 of the scalar code on SSE2, AVX2, AVX-512 and NEON.
