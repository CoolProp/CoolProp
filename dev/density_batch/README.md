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

## A temperature per state (prototype, kernel only)

`Main mixed` times `mixed_delta_derivatives` with every state at its own random temperature (0.8 to 3 Tc), and
`Main checkmixed` compares it with `all()`. Pressure, ns per state in batches of 16, against the scalar
`calc_pressure_nocache`; same machines and build as above. No phase lookup, and not wired into `fast_evaluate`.

| | Zen 5, AVX-512 | Sapphire Rapids, AVX-512 | Zen 3, AVX2 | Graviton4, NEON |
|---|---|---|---|---|
| Water | 479 → 30 (16x) | 759 → 55 (14x) | 804 → 92 (8.7x) | 916 → 233 (3.9x) |
| R134a | 97 → 12 (8.3x) | 148 → 21 (7.1x) | 172 → 33 (5.2x) | 178 → 80 (2.2x) |
| n-Propane | 133 → 18 (7.6x) | 204 → 34 (6.1x) | 236 → 53 (4.4x) | 217 → 131 (1.7x) |
| R125 | 110 → 15 (7.5x) | 168 → 28 (6.0x) | 191 → 43 (4.4x) | 195 → 120 (1.6x) |

A block costs the same however full it is (16 states with AVX-512, 8 otherwise), so one state alone runs at 0.2x to
1.1x the scalar speed; batching pays from 2 or 3 states on x86 and from 3 to 5 on Graviton4 (water: 1 to 3).
