"""Run two genexp_timing builds alternately and tabulate the speedup (temporary CI tooling, COO-235).

    python dev/ci/genexp_timing/compare.py --base <master Main> --pr <branch Main> [--rounds 5]

Both executables run on the same machine, interleaved (base, pr, base, pr, ...), and each
measurement keeps its best time over the rounds, so drift in machine load hits both builds alike.
The Markdown table goes to stdout and, on GitHub Actions, to the job summary; the raw numbers go
to genexp_timing.json.
"""
import argparse
import json
import math
import os
import platform
import subprocess
import sys


def run(exe):
    out = subprocess.run([exe], check=True, capture_output=True, text=True).stdout
    res = {}
    for line in out.splitlines():
        parts = line.split()
        if len(parts) == 4 and parts[0] == "RESULT":
            res[(parts[1], parts[2])] = float(parts[3])
    if not res:
        sys.exit(f"{exe} printed no RESULT lines:\n{out}")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    ap.add_argument("--pr", required=True)
    ap.add_argument("--rounds", type=int, default=5)
    a = ap.parse_args()

    rounds = {"base": {}, "pr": {}}  # every round's value, per measurement
    for _ in range(a.rounds):
        for which, exe in (("base", a.base), ("pr", a.pr)):
            for key, ns in run(exe).items():
                if not math.isfinite(ns) or ns <= 0:
                    sys.exit(f"{exe}: bad timing {ns} for {key}")
                rounds[which].setdefault(key, []).append(ns)
    best = {w: {k: min(v) for k, v in r.items()} for w, r in rounds.items()}
    # Spread across rounds (max/min - 1) shows how far apart repeat runs of one build land, so a
    # speedup within that much of 1 is noise.
    spread = {w: {k: max(v) / min(v) - 1 for k, v in r.items()} for w, r in rounds.items()}

    if set(best["base"]) != set(best["pr"]):
        sys.exit(f"measurement sets differ: {sorted(set(best['base']) ^ set(best['pr']))}")

    where = f"{os.environ.get('RUNNER_OS', platform.system())} {platform.machine()}"
    lines = [f"### Generalized-exponential timing, {where}", "",
             f"Best of {a.rounds} interleaved rounds (each itself best of 7 trials), ns per call. "
             "Spread = how far the slowest round sits above the fastest, per build; a speedup within it "
             "of 1.00x is noise.", "",
             "| fluid | metric | base | this PR | speedup | spread base / PR |", "|---|---|---:|---:|---:|---:|"]
    for fluid, metric in sorted(best["base"], key=lambda k: (k[0], k[1])):
        b, p = best["base"][(fluid, metric)], best["pr"][(fluid, metric)]
        sb, sp = spread["base"][(fluid, metric)], spread["pr"][(fluid, metric)]
        lines.append(f"| {fluid} | {metric} | {b:.1f} | {p:.1f} | {b / p:.2f}x | {100 * sb:.0f}% / {100 * sp:.0f}% |")
    table = "\n".join(lines) + "\n"
    print(table)
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a") as f:
            f.write(table + "\n")
    with open("genexp_timing.json", "w") as f:
        json.dump({"where": where, "rounds": a.rounds,
                   "results": [{"fluid": k[0], "metric": k[1], "base_rounds_ns": rounds["base"][k], "pr_rounds_ns": rounds["pr"][k]}
                               for k in sorted(best["base"])]}, f, indent=1)


if __name__ == "__main__":
    main()
