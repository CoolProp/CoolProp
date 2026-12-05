#!/usr/bin/env python3
"""Compile Catch2 test sources without ENABLE_CATCH, the way non-Catch targets do.

CoolProp's test sources wrap their Catch2 code in ``#if defined(ENABLE_CATCH)``
because non-Catch targets (the Python module, the docs build) compile them too.
A TEST_CASE left outside that guard still builds in CatchTestRunner, so the
Catch build cannot see the mistake (PR #3617 broke master this way).  This
script takes each given source file that contains a Catch2 test macro, looks up
its compile command in compile_commands.json, drops -DENABLE_CATCH and the
output arguments, and runs it with -fsyntax-only.

Usage: check-catch-guard-compile.py <compile_commands.json> <file>...

Fail-closed: a test source with no compile command, a compile command that
never defined ENABLE_CATCH, or a compiler that cannot be started is an error,
not a skip.  Files without Catch2 test macros are ignored.

Exit status: 0 if every checked file compiles, 1 if any does not, 2 on usage
errors.
"""

import json
import os
import re
import shlex
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

TEST_MACRO = re.compile(r"^\s*(TEST_CASE|TEST_CASE_METHOD|TEMPLATE_TEST_CASE|SCENARIO)\s*\(", re.MULTILINE)


def has_tests(path):
    with open(path, encoding="utf-8", errors="replace") as f:
        return TEST_MACRO.search(f.read()) is not None


def command_args(entry):
    if "arguments" in entry:
        return list(entry["arguments"])
    return shlex.split(entry["command"])


def strip_catch(args):
    """Drop -DENABLE_CATCH, -o <out> and dependency-file output; add -fsyntax-only."""
    out, saw_catch, skip_next = [], False, False
    for a in args:
        if skip_next:
            skip_next = False
            continue
        if a in ("-o", "-MF", "-MT", "-MQ"):
            skip_next = True
            continue
        if a in ("-MD", "-MMD"):
            continue
        if a == "-DENABLE_CATCH" or a.startswith("-DENABLE_CATCH="):
            saw_catch = True
            continue
        out.append(a)
    return out + ["-fsyntax-only"], saw_catch


def main(argv):
    if len(argv) < 2:
        print(__doc__, file=sys.stderr)
        return 2
    db_path, files = argv[0], argv[1:]
    try:
        with open(db_path, encoding="utf-8") as f:
            db = json.load(f)
    except (OSError, ValueError) as e:
        print(f"cannot read {db_path}: {e}", file=sys.stderr)
        return 2
    by_file = {}
    for entry in db:
        p = os.path.realpath(os.path.join(entry["directory"], entry["file"]))
        by_file.setdefault(p, entry)

    jobs, problems = [], []
    for f in files:
        if not os.path.isfile(f) or not has_tests(f):
            continue
        entry = by_file.get(os.path.realpath(f))
        if entry is None:
            problems.append(f"{f}: has Catch2 tests but no entry in {db_path}")
            continue
        args, saw_catch = strip_catch(command_args(entry))
        if not saw_catch:
            problems.append(f"{f}: its compile command does not define ENABLE_CATCH, so it cannot be checked")
            continue
        jobs.append((f, entry["directory"], args))

    def run(job):
        f, cwd, args = job
        try:
            r = subprocess.run(args, cwd=cwd, capture_output=True, text=True)
        except OSError as e:
            return f, 127, str(e)
        return f, r.returncode, r.stderr

    failed = 0
    with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as pool:
        for f, rc, err in pool.map(run, jobs):
            if rc != 0:
                failed += 1
                print(f"--- {f} does not compile without ENABLE_CATCH (exit {rc}):")
                print("\n".join(err.splitlines()[:20]))
    for p in problems:
        print(p)
    print(f"checked {len(jobs)} test source(s) without ENABLE_CATCH: {failed} failed, {len(problems)} could not be checked")
    return 1 if failed or problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
