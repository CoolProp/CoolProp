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

With `PT_INPUTS`, `fast_evaluate` takes Halley steps on all unconverged states together, each at its own temperature. If no
phase is imposed, tables of the saturation pressure and the melting line find it, and `update()` handles the states close
to those lines.
`Main checkpt` compares the densities with polished roots for the 131 pure fluids, and `Main pt` times `fast_evaluate`
with PT and DT inputs against `update()`.

Measured at commit 8769bd3e2 on the same machines and build as above: ns per state for an `update()` loop → batches of
60, every state at its own temperature, both finding the phase themselves. Repeat runs agreed to 0.4% in the median and
to 19% at worst.

| PT, density only | Zen 5, AVX-512 | Sapphire Rapids, AVX-512 | Zen 3, AVX2 | Graviton4, NEON |
|---|---|---|---|---|
| Water, gas | 2754 → 125 (22.0x) | 4118 → 236 (17.5x) | 4416 → 311 (14.2x) | 4778 → 676 (7.1x) |
| Water, liquid | 3649 → 138 (26.3x) | 5633 → 272 (20.7x) | 6046 → 370 (16.4x) | 6389 → 856 (7.5x) |
| Water, supercritical | 3019 → 160 (18.9x) | 4629 → 308 (15.0x) | 4898 → 414 (11.8x) | 5358 → 954 (5.6x) |
| R134a, gas | 866 → 74 (11.8x) | 1246 → 130 (9.6x) | 1432 → 164 (8.8x) | 1449 → 304 (4.8x) |
| R134a, liquid | 983 → 65 (15.1x) | 1564 → 125 (12.5x) | 1756 → 167 (10.5x) | 1589 → 341 (4.7x) |
| R134a, supercritical | 736 → 84 (8.8x) | 1142 → 153 (7.5x) | 1287 → 196 (6.6x) | 1192 → 395 (3.0x) |
| n-Propane, gas | 1049 → 91 (11.6x) | 1470 → 162 (9.1x) | 1719 → 218 (7.9x) | 1557 → 450 (3.5x) |
| n-Propane, liquid | 1273 → 95 (13.4x) | 1922 → 185 (10.4x) | 2236 → 256 (8.7x) | 2022 → 574 (3.5x) |
| n-Propane, supercritical | 966 → 103 (9.4x) | 1390 → 191 (7.3x) | 1619 → 264 (6.1x) | 1449 → 584 (2.5x) |

| PT; density, h, s, cp, w | Zen 5, AVX-512 | Sapphire Rapids, AVX-512 | Zen 3, AVX2 | Graviton4, NEON |
|---|---|---|---|---|
| Water, gas | 3934 → 267 (14.7x) | 5926 → 478 (12.4x) | 6439 → 604 (10.7x) | 6901 → 1179 (5.9x) |
| Water, liquid | 4854 → 281 (17.3x) | 7461 → 525 (14.2x) | 8094 → 664 (12.2x) | 8530 → 1359 (6.3x) |
| Water, supercritical | 4192 → 298 (14.1x) | 6454 → 553 (11.7x) | 6917 → 705 (9.8x) | 7440 → 1454 (5.1x) |
| R134a, gas | 1396 → 197 (7.1x) | 2025 → 353 (5.7x) | 2332 → 395 (5.9x) | 2383 → 622 (3.8x) |
| R134a, liquid | 1526 → 188 (8.1x) | 2291 → 350 (6.6x) | 2654 → 398 (6.7x) | 2497 → 659 (3.8x) |
| R134a, supercritical | 1277 → 206 (6.2x) | 1918 → 373 (5.1x) | 2191 → 427 (5.1x) | 2184 → 713 (3.1x) |
| n-Propane, gas | 1562 → 197 (7.9x) | 2222 → 352 (6.3x) | 2622 → 435 (6.0x) | 2393 → 802 (3.0x) |
| n-Propane, liquid | 1805 → 201 (9.0x) | 2679 → 368 (7.3x) | 3128 → 473 (6.6x) | 2862 → 926 (3.1x) |
| n-Propane, supercritical | 1499 → 210 (7.1x) | 2146 → 382 (5.6x) | 2511 → 483 (5.2x) | 2285 → 936 (2.4x) |

With DT inputs the region hardly matters; these are the supercritical states:

| DT | Zen 5, AVX-512 | Sapphire Rapids, AVX-512 | Zen 3, AVX2 | Graviton4, NEON |
|---|---|---|---|---|
| Water; p | 887 → 42 (21.0x) | 1430 → 78 (18.4x) | 1558 → 112 (14.0x) | 1531 → 268 (5.7x) |
| R134a; p | 180 → 21 (8.7x) | 301 → 38 (7.8x) | 355 → 52 (6.8x) | 301 → 100 (3.0x) |
| n-Propane; p | 254 → 28 (9.2x) | 399 → 53 (7.5x) | 492 → 74 (6.7x) | 384 → 154 (2.5x) |
| Water; p, h, s, cp, w | 1223 → 147 (8.3x) | 1855 → 266 (7.0x) | 2119 → 309 (6.8x) | 2132 → 519 (4.1x) |
| R134a; p, h, s, cp, w | 519 → 130 (4.0x) | 832 → 207 (4.0x) | 973 → 246 (3.9x) | 961 → 331 (2.9x) |
| n-Propane; p, h, s, cp, w | 519 → 114 (4.5x) | 797 → 203 (3.9x) | 975 → 233 (4.2x) | 851 → 365 (2.3x) |

- Batch size: 16 states get most of the gain with AVX-512, 8 with AVX2 and NEON. One state at a time runs at 0.4x to
  2.5x, so `update()` is often the better choice there.
- One temperature per batch of 60 is faster still: 12x to 40x with AVX-512, 9x to 25x with AVX2 and 5x to 14x with NEON,
  over all of these inputs and outputs.
- Five outputs at scattered temperatures gain less because the ideal-gas part is computed one temperature at a time.
- Finding the phase adds at most 14 ns per state to the batch. `update()` pays more for it, so these speedups are a
  little above those with the phase imposed on both.
