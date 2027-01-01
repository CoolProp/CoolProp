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
to those lines. The timings below predate that and have the phase imposed; the benchmark's "phase found" rows compare
against `update()` with no phase imposed.
`Main checkpt` compares the densities with polished roots for the 131 pure fluids, and `Main pt` times `fast_evaluate`
with PT and DT inputs against `update()`.

Measured at commit 9c120a2e8 on the same machines and build as above: ns per state for an `update()` loop → batches of
60, every state at its own temperature, the same phase imposed on both. Repeat runs agreed to 0.5% in the median and to
17% at worst.

| PT, density only | Zen 5, AVX-512 | Sapphire Rapids, AVX-512 | Zen 3, AVX2 | Graviton4, NEON |
|---|---|---|---|---|
| Water, gas | 2319 → 117 (19.8x) | 3520 → 216 (16.3x) | 3879 → 296 (13.1x) | 4074 → 662 (6.2x) |
| Water, liquid | 3147 → 131 (24.0x) | 4924 → 255 (19.3x) | 5446 → 355 (15.4x) | 5598 → 844 (6.6x) |
| Water, supercritical | 2623 → 156 (16.9x) | 3967 → 293 (13.5x) | 4344 → 405 (10.7x) | 4709 → 945 (5.0x) |
| R134a, gas | 730 → 68 (10.7x) | 1056 → 116 (9.1x) | 1320 → 153 (8.6x) | 1089 → 292 (3.7x) |
| R134a, liquid | 859 → 60 (14.3x) | 1322 → 110 (12.0x) | 1600 → 157 (10.2x) | 1341 → 331 (4.0x) |
| R134a, supercritical | 698 → 81 (8.6x) | 1069 → 143 (7.5x) | 1226 → 191 (6.4x) | 1133 → 386 (2.9x) |
| n-Propane, gas | 900 → 83 (10.8x) | 1256 → 147 (8.5x) | 1476 → 205 (7.2x) | 1272 → 437 (2.9x) |
| n-Propane, liquid | 1105 → 88 (12.5x) | 1697 → 167 (10.2x) | 1995 → 243 (8.2x) | 1741 → 563 (3.1x) |
| n-Propane, supercritical | 876 → 99 (8.8x) | 1287 → 180 (7.1x) | 1491 → 258 (5.8x) | 1334 → 575 (2.3x) |

| PT; density, h, s, cp, w | Zen 5, AVX-512 | Sapphire Rapids, AVX-512 | Zen 3, AVX2 | Graviton4, NEON |
|---|---|---|---|---|
| Water, gas | 3539 → 259 (13.7x) | 5272 → 455 (11.6x) | 5879 → 590 (10.0x) | 6154 → 1164 (5.3x) |
| Water, liquid | 4380 → 273 (16.1x) | 6678 → 494 (13.5x) | 7471 → 649 (11.5x) | 7686 → 1347 (5.7x) |
| Water, supercritical | 3843 → 293 (13.1x) | 5768 → 524 (11.0x) | 6338 → 697 (9.1x) | 6759 → 1444 (4.7x) |
| R134a, gas | 1265 → 191 (6.6x) | 1811 → 326 (5.6x) | 2166 → 384 (5.6x) | 2132 → 613 (3.5x) |
| R134a, liquid | 1385 → 183 (7.6x) | 2096 → 326 (6.4x) | 2492 → 388 (6.4x) | 2208 → 653 (3.4x) |
| R134a, supercritical | 1251 → 203 (6.2x) | 1827 → 354 (5.2x) | 2114 → 421 (5.0x) | 2078 → 709 (2.9x) |
| n-Propane, gas | 1434 → 189 (7.6x) | 1977 → 324 (6.1x) | 2379 → 423 (5.6x) | 2092 → 790 (2.6x) |
| n-Propane, liquid | 1629 → 194 (8.4x) | 2447 → 343 (7.1x) | 2888 → 461 (6.3x) | 2554 → 916 (2.8x) |
| n-Propane, supercritical | 1435 → 206 (7.0x) | 2022 → 358 (5.6x) | 2361 → 476 (5.0x) | 2161 → 928 (2.3x) |

With DT inputs the region hardly matters; these are the supercritical states:

| DT | Zen 5, AVX-512 | Sapphire Rapids, AVX-512 | Zen 3, AVX2 | Graviton4, NEON |
|---|---|---|---|---|
| Water; p | 886 → 42 (21.0x) | 1408 → 74 (19.0x) | 1566 → 111 (14.1x) | 1640 → 267 (6.1x) |
| R134a; p | 181 → 21 (8.6x) | 305 → 37 (8.3x) | 350 → 52 (6.7x) | 299 → 100 (3.0x) |
| n-Propane; p | 253 → 27 (9.3x) | 399 → 50 (8.0x) | 490 → 74 (6.7x) | 389 → 154 (2.5x) |
| Water; p, h, s, cp, w | 1226 → 147 (8.4x) | 1834 → 254 (7.2x) | 2110 → 310 (6.8x) | 2128 → 517 (4.1x) |
| R134a; p, h, s, cp, w | 530 → 130 (4.1x) | 811 → 202 (4.0x) | 970 → 246 (3.9x) | 961 → 331 (2.9x) |
| n-Propane; p, h, s, cp, w | 524 → 114 (4.6x) | 797 → 191 (4.2x) | 971 → 234 (4.1x) | 851 → 365 (2.3x) |

- Batch size: 16 states get most of the gain with AVX-512, 8 with AVX2 and NEON. One state at a time runs at 0.4x to
  2.3x, so `update()` is often the better choice there.
- One temperature per batch of 60 is faster still: 12x to 38x with AVX-512, 9x to 24x with AVX2 and 5x to 14x with NEON,
  over all of these inputs and outputs.
- Five outputs at scattered temperatures gain less because the ideal-gas part is computed one temperature at a time.
