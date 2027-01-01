#!/bin/bash
# Time both builds on a quiet Linux machine, one after the other on one core, for two rounds.  A run is
# kept only if no other process used noticeable CPU during it.  Run from the repo root.
# Usage: [CORE=2] time_when_idle.sh <output directory> [benchmark arguments...]; writes time_{generic,native}_{1,2}.txt there.
set -uo pipefail
core=${CORE:-2}
out=${1:?usage: time_when_idle.sh <output directory>}
mkdir -p "$out" || exit 1
shift
[ $# -gt 0 ] || set -- Water R134a Ammonia mixtures
# The thresholds below are in 1/100 s
[ "$(getconf CLK_TCK)" = 100 ] || { echo "expected 100 clock ticks per second" >&2; exit 1; }
sibs=$(tr ',' ' ' < "/sys/devices/system/cpu/cpu$core/topology/thread_siblings_list") || exit 1
case " $sibs " in
    *-*) echo "cannot parse sibling list '$sibs'" >&2; exit 1 ;;
    *" $core "*) ;;
    *) echo "sibling list '$sibs' does not contain cpu$core" >&2; exit 1 ;;
esac

# Every reading goes through num(): a missing one must stop the script, not count as "no load"
num() { case "$1" in '' | *[!0-9]*) echo "bad reading '$1' for $2" >&2; exit 1 ;; *) echo "$1" ;; esac; }
busy() { num "$(awk -v c="$1" '$1==c{print $2+$3+$4+$7+$8+$9}' /proc/stat)" "$1"; }  # busy or stolen jiffies of "cpu" (all) or "cpuN"
own() { num "$(awk '{print $14+$15+$16+$17}' "/proc/$$/stat")" own; }             # this script and its finished children
sibling() {  # busy jiffies of the other hardware thread(s) of our core
    local s t=0 b
    for s in $sibs; do
        [ "$s" = "$core" ] && continue
        b=$(busy "cpu$s") || exit 1
        t=$((t + b))
    done
    echo "$t"
}
quiet() {  # 10 s with under 0.3 CPUs busy
    local a b
    a=$(busy cpu) || exit 1
    sleep 10
    b=$(busy cpu) || exit 1
    [ "$b" -ge "$a" ] && [ $((b - a)) -lt 300 ]
}

for round in 1 2; do
    for v in generic native; do
        while :; do
            until quiet; do sleep 20; done
            a=$(busy cpu) && c=$(busy "cpu$core") && o=$(own) && s=$(sibling) || exit 1
            t=$(date +%s)
            taskset -c "$core" "./build_batch_$v/Main" "$@" > "$out/tmp.txt" || exit 1
            a2=$(busy cpu) && c2=$(busy "cpu$core") && o2=$(own) && s2=$(sibling) || exit 1
            el=$(($(date +%s) - t))
            [ "$a2" -gt "$a" ] && [ "$o2" -gt "$o" ] || { echo "CPU counters did not advance" >&2; exit 1; }
            other=$((a2 - a - o2 + o)) sib=$((s2 - s)) same=$((c2 - c - o2 + o))
            # Jiffies are 1/100 s: allow others 0.3 CPUs on average, and 2% of our core or its other thread
            if [ "$other" -lt $((30 * (el + 1))) ] && [ "$sib" -le $((2 * (el + 1))) ] && [ "$same" -le $((2 * (el + 1))) ]; then
                mv "$out/tmp.txt" "$out/time_${v}_$round.txt" || exit 1
                echo "$v round $round: kept (${el}s, other load $other, same core $same, sibling thread $sib jiffies)"
                break
            fi
            echo "$v round $round: discarded (other load $other, same core $same, sibling thread $sib jiffies in ${el}s)"
        done
    done
done
