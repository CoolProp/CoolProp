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

## A temperature per state (kernel only)

`Main mixed` times `mixed_delta_derivatives` with every state at its own random temperature (0.8 to 3 Tc), and
`Main checkmixed` compares it with `all()`. Pressure, ns per state in batches of 16, against the scalar
`calc_pressure_nocache`; same machines and build as above. No phase lookup or other overhead of `fast_evaluate`.

| | Zen 5, AVX-512 | Sapphire Rapids, AVX-512 | Zen 3, AVX2 | Graviton4, NEON |
|---|---|---|---|---|
| Water | 479 → 30 (16x) | 759 → 55 (14x) | 804 → 92 (8.7x) | 916 → 233 (3.9x) |
| R134a | 97 → 12 (8.3x) | 148 → 21 (7.1x) | 172 → 33 (5.2x) | 178 → 80 (2.2x) |
| n-Propane | 133 → 18 (7.6x) | 204 → 34 (6.1x) | 236 → 53 (4.4x) | 217 → 131 (1.7x) |
| R125 | 110 → 15 (7.5x) | 168 → 28 (6.0x) | 191 → 43 (4.4x) | 195 → 120 (1.6x) |

A block costs the same however full it is (16 states with AVX-512, 8 otherwise), so one state alone runs at 0.2x to
1.1x the scalar speed; batching pays from 2 or 3 states on x86 and from 3 to 5 on Graviton4 (water: 1 to 3).

## Densities from pressure and temperature

With `PT_INPUTS`, `fast_evaluate` takes Halley steps on all unconverged states together, each at its own temperature.
`Main checkpt` compares the densities with polished roots for the 131 pure fluids, and `Main pt` times `fast_evaluate`
with PT and DT inputs against `update()`.

The table is from the prototype at commit f7b38eb4e, the same iteration outside `fast_evaluate` and without its check
that a root is on the side of its phase: ns per state, batches of 60, density only, against `update(PT_INPUTS)` with the
same imposed phase; same machines and build as above.

| Scattered temperatures | Zen 5, AVX-512 | Sapphire Rapids, AVX-512 | Zen 3, AVX2 | Graviton4, NEON |
|---|---|---|---|---|
| Water, gas | 2312 → 102 (23x) | 3210 → 167 (19x) | 3806 → 269 (14x) | 4056 → 634 (6.4x) |
| Water, liquid | 3136 → 120 (26x) | 4531 → 207 (22x) | 5312 → 334 (16x) | 5578 → 821 (6.8x) |
| Water, supercritical | 2614 → 145 (18x) | 3728 → 241 (15x) | 4262 → 387 (11x) | 4716 → 926 (5.1x) |
| R134a, gas | 729 → 55 (13x) | 977 → 81 (12x) | 1218 → 129 (9.4x) | 1090 → 268 (4.1x) |
| R134a, liquid | 851 → 51 (17x) | 1221 → 82 (15x) | 1529 → 140 (11x) | 1334 → 312 (4.3x) |
| R134a, supercritical | 690 → 70 (9.8x) | 976 → 107 (9.1x) | 1176 → 172 (6.8x) | 1121 → 354 (3.2x) |
| n-Propane, gas | 878 → 70 (12x) | 1159 → 109 (11x) | 1453 → 181 (8.0x) | 1267 → 415 (3.1x) |
| n-Propane, liquid | 1106 → 79 (14x) | 1550 → 130 (12x) | 1964 → 225 (8.7x) | 1720 → 545 (3.2x) |
| n-Propane, supercritical | 867 → 89 (9.7x) | 1186 → 140 (8.5x) | 1452 → 239 (6.1x) | 1326 → 556 (2.4x) |

With one temperature per batch of 60, the isotherm kernel gives 11x to 37x with AVX-512, 10x to 25x with AVX2 and 4.9x
to 12x with NEON. One state at a time runs at 0.7x to 2.2x on x86 and 0.3x to 0.9x on Graviton4.
