#!/bin/bash
# Build the density-batch benchmark twice, for generic x86-64 and for this CPU.  Run from the repo root.
set -euo pipefail
src=$PWD/dev/density_batch/HelmholtzDensityBatchBench.cpp
jobs=${JOBS:-4}   # unity-sized translation units: more jobs can exhaust 30 GB
for v in generic native; do
    flags=""; [ "$v" = native ] && flags="-march=native"
    cmake -S . -B "build_batch_$v" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="$flags" -DCOOLPROP_MY_MAIN="$src" > "build_batch_$v.log" 2>&1
    cmake --build "build_batch_$v" --target Main -j"$jobs" >> "build_batch_$v.log" 2>&1
done
