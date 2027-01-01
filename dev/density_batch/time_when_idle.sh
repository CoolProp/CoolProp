#!/bin/bash
# Time both builds on a quiet Linux machine, one after the other on one core, for two rounds.  A run is
# kept only if no other process used noticeable CPU during it.  Run from the repo root.
set -uo pipefail
out=dev/density_batch
ticks() { awk '/^cpu /{print $2+$3+$4+$7+$8}' /proc/stat; }   # busy jiffies, all CPUs
own() { awk '{print $14+$15+$16+$17}' "/proc/$$/stat"; }      # this script and its finished children
quiet() {  # 10 s with under 0.3 CPUs busy
    local a b; a=$(ticks); sleep 10; b=$(ticks); [ $((b - a)) -lt 300 ]
}
for round in 1 2; do
    for v in generic native; do
        while :; do
            until quiet; do sleep 20; done
            a=$(ticks); o=$(own); t=$(date +%s)
            taskset -c 2 "./build_batch_$v/Main" Water R134a > "$out/tmp.txt" || exit 1
            other=$(( $(ticks) - a - $(own) + o )); el=$(( $(date +%s) - t ))
            # jiffies are 1/100 s: allow other processes 0.3 CPUs on average
            if [ "$other" -lt $((30 * (el + 1))) ]; then
                mv "$out/tmp.txt" "$out/boltzmann_${v}_$round.txt"; echo "$v round $round: kept (${el}s, other load $other jiffies)"; break
            fi
            echo "$v round $round: discarded (other load $other jiffies in ${el}s)"
        done
    done
done
