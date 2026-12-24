#!/usr/bin/env python3
"""Compile Catch2-built sources the way non-Catch targets do: without ENABLE_CATCH.

CoolProp hides its Catch2 code behind ``#if ENABLE_CATCH`` because non-Catch
targets (the Python module, the docs build) compile the same sources and
headers.  Catch code left outside the guard still builds in CatchTestRunner, so
that build cannot see the mistake (PR #3617 broke master this way).

For each source to check, this takes its CatchTestRunner command from
compile_commands.json and removes what only CatchTestRunner has: the
ENABLE_CATCH define and the Catch2 / multicomplex include directories (both
CatchTestRunner-only in CMakeLists.txt).  It also drops the output and
dependency-file arguments, then runs the command with -fsyntax-only.

Which sources:
  * a changed source whose compile command defines ENABLE_CATCH;
  * every such source, when a changed header mentions Catch2 (ENABLE_CATCH,
    catch2/, Catch::, or a Catch2 test, assertion or section macro;
    TestObjects.h and fluids/Helmholtz.h have guarded blocks that library
    sources include), or with --all.

Catch-only include directories are recognised by a whole path segment
(catch2, multicomplex, or those with -src/-build/-subbuild).  Each compile
also runs with -H, and fails if its header trace reaches a catch2 directory:
that is a Catch2 in the compiler's default paths or CPATH, which removing -I
directories does not reach.

Fail-closed: a changed source that mentions Catch2 but has no compile command,
a command that cannot be checked reliably (response files, precompiled
headers, no ENABLE_CATCH define), or a compiler that cannot be started is an
error, not a skip.  Changed files that have nothing to do with Catch2 are
ignored.

Usage: check-catch-guard-compile.py [--jobs N] [--all] <compile_commands.json> [file...]
Exit status: 0 all checked sources compile, 1 otherwise, 2 usage error.
"""

import argparse
import json
import os
import re
import shlex
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HEADER_EXT = (".h", ".hh", ".hpp", ".hxx", ".ipp", ".inl")
SOURCE_EXT = (".c", ".cc", ".cpp", ".cxx")
# Anything that marks a file as Catch-related, for the fail-closed "no compile
# command" error and for headers that trigger a full check
CATCH_MENTION = re.compile(
    # A macro counts at the start of a line or a statement: after {, ;, ) or else,
    # so `inline void f() { REQUIRE(x); }` and `if (a) CHECK(b);` are seen too.
    # [ \t]* after the anchor, not \s*: ^ already covers a macro on a later line,
    # and \s* there made long blank runs scan in worse than quadratic time.  Before
    # the ( it is \s*, tried only after a macro name, so `REQUIRE\n(x)` still counts.
    # Macro names are Catch2's own, so WARNING(), INFOLOG() or FAILED() do not count.
    r"ENABLE_CATCH|catch2/|\bCatch::|(?:^|[{;)]|\belse\b)[ \t]*(?:TEST_CASE\w*|TEMPLATE_\w*TEST_CASE\w*|SCENARIO\w*|"
    r"METHOD_AS_TEST_CASE|REGISTER_TEST_CASE|CATCH_\w+|"
    r"(?:STATIC_)?(?:REQUIRE|CHECK)(?:_[A-Z_]+)?|CHECKED_(?:IF|ELSE)|FAIL(?:_CHECK)?|SECTION|DYNAMIC_SECTION|"
    r"(?:UNSCOPED_)?INFO|CAPTURE|WARN|SUCCEED|SKIP|BENCHMARK(?:_ADVANCED)?|"
    r"(?:AND_)?(?:GIVEN|WHEN|THEN))\s*\(|"
    r"\bGENERATE(?:_COPY|_REF)?\s*\(",
    re.MULTILINE,
)
# Include directories only CatchTestRunner gets (CMakeLists.txt: Catch2::Catch2WithMain
# and the multicomplex target_include_directories), recognised by a whole path
# segment such as .cpm_cache/catch2/<hash>, src/catch2 or _deps/catch2-build, so a
# checkout under e.g. ~/catch2-work/ keeps its own include directories
CATCH_ONLY_SEGMENT = re.compile(r"(?:catch2|multicomplex)(?:-(?:src|build|subbuild))?", re.IGNORECASE)


def catch_only_dir(path):
    return any(CATCH_ONLY_SEGMENT.fullmatch(seg) for seg in re.split(r"[/\\]", path))


# Header lines from -H that resolve into a Catch2 directory: catches a Catch2
# found through the compiler's default paths or CPATH, which no -I removal reaches
CATCH_HEADER_TRACE = re.compile(r"^\.+ (?:.*[/\\])?catch2[/\\].*$", re.IGNORECASE | re.MULTILINE)
FORCED_INCLUDE_PREFIXES = ("-include", "--include", "-imacros", "/FI", "/Yu", "-Xclang")
INCLUDE_FLAGS = ("-I", "-isystem", "-iquote", "-idirafter")
OUTPUT_FLAGS = ("-o", "-MF", "-MT", "-MQ")


def mentions_catch(path):
    try:
        with open(path, encoding="utf-8", errors="replace") as f:
            return CATCH_MENTION.search(f.read()) is not None
    except OSError:
        return False


def command_args(entry):
    if "arguments" in entry:
        return list(entry["arguments"])
    return shlex.split(entry["command"])


def strip_catch(args):
    """Return (args for a non-Catch syntax check, saw ENABLE_CATCH, reason it cannot be checked or None)."""
    out, saw_catch = [], False
    i = 0
    while i < len(args):
        a = args[i]
        nxt = args[i + 1] if i + 1 < len(args) else ""
        if a.startswith("@"):
            return out, saw_catch, "uses a response file, whose contents are not inspected"
        if a.startswith(FORCED_INCLUDE_PREFIXES) or "cmake_pch" in a:
            return out, saw_catch, f"uses {a!r} (a forced include, precompiled header or frontend option), which may carry Catch2"
        # ENABLE_CATCH define, in any spelling
        if re.fullmatch(r"[-/]DENABLE_CATCH(=.*)?", a):
            saw_catch = True
            i += 1
            continue
        if a in ("-D", "/D") and re.fullmatch(r"ENABLE_CATCH(=.*)?", nxt):
            saw_catch = True
            i += 2
            continue
        # Catch-only include directories, split or joined
        if a in INCLUDE_FLAGS:
            if catch_only_dir(nxt):
                i += 2
                continue
            out += [a, nxt]
            i += 2
            continue
        joined = next((f for f in INCLUDE_FLAGS if a.startswith(f) and len(a) > len(f)), None)
        if joined and catch_only_dir(a[len(joined):]):
            i += 1
            continue
        # Outputs and dependency files: a syntax check writes neither
        if a in OUTPUT_FLAGS:
            i += 2
            continue
        if any(a.startswith(f) and len(a) > len(f) for f in OUTPUT_FLAGS) or a in ("-MD", "-MMD") or a.startswith("/Fo"):
            i += 1
            continue
        out.append(a)
        i += 1
    return out + ["-fsyntax-only", "-H"], saw_catch, None


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 2)
    ap.add_argument("--all", action="store_true", help="check every ENABLE_CATCH source in the database")
    ap.add_argument("db")
    ap.add_argument("files", nargs="*")
    opts = ap.parse_args(argv)
    try:
        with open(opts.db, encoding="utf-8") as f:
            db = json.load(f)
    except (OSError, ValueError) as e:
        print(f"cannot read {opts.db}: {e}", file=sys.stderr)
        return 2

    def defines_catch(args):
        return any(re.fullmatch(r"[-/]DENABLE_CATCH(=.*)?", a) for a in args) or any(
            a in ("-D", "/D") and re.fullmatch(r"ENABLE_CATCH(=.*)?", b) for a, b in zip(args, args[1:])
        )

    # A database may list a source more than once (one command per target): keep
    # the first command that defines ENABLE_CATCH, else the first command
    entries = {}  # realpath -> (entry, args)
    for entry in db:
        p = os.path.realpath(os.path.join(entry["directory"], entry["file"]))
        args = command_args(entry)
        if p not in entries or (defines_catch(args) and not defines_catch(entries[p][1])):
            entries[p] = (entry, args)

    catch_sources = {p for p, (_, args) in entries.items() if defines_catch(args)}
    problems, selected, full = [], set(), opts.all
    for f in opts.files:
        if not os.path.isfile(f):
            continue
        p = os.path.realpath(f)
        if f.endswith(HEADER_EXT):
            if mentions_catch(f):
                full = True
        elif p in catch_sources:
            selected.add(p)
        elif f.endswith(SOURCE_EXT) and mentions_catch(f):
            problems.append(f"{f}: mentions Catch2 but has no ENABLE_CATCH compile command in {opts.db}")
    if full:
        selected = set(catch_sources)
        if not selected:
            problems.append(f"no source in {opts.db} defines ENABLE_CATCH")

    jobs = []
    for p in sorted(selected):
        entry, args = entries[p]
        stripped, saw_catch, reason = strip_catch(args)
        if reason:
            problems.append(f"{p}: cannot be checked: {reason}")
        elif not saw_catch:
            problems.append(f"{p}: its compile command does not define ENABLE_CATCH")
        else:
            jobs.append((p, entry["directory"], stripped))

    def run(job):
        p, cwd, args = job
        try:
            r = subprocess.run(args, cwd=cwd, capture_output=True, text=True, check=False)
        except OSError as e:
            return p, 127, str(e)
        err = r.stderr
        traced = CATCH_HEADER_TRACE.findall(err)
        diagnostics = "\n".join(line for line in err.splitlines() if not re.match(r"^\.+ ", line))
        if r.returncode == 0 and traced:
            return p, 1, "compiles, but only by reaching Catch2 headers outside the removed include directories:\n" + "\n".join(traced[:5])
        return p, r.returncode, diagnostics

    failed = 0
    with ThreadPoolExecutor(max_workers=max(1, opts.jobs)) as pool:
        for p, rc, err in pool.map(run, jobs):
            if rc != 0:
                failed += 1
                print(f"--- {os.path.relpath(p)} does not compile without ENABLE_CATCH (exit {rc}):")
                print("\n".join(err.splitlines()[:20]))
    for msg in problems:
        print(msg)
    if full:
        scope = "every ENABLE_CATCH source" + ("" if opts.all else ", since a changed header mentions Catch2")
    else:
        scope = "changed ENABLE_CATCH sources"
    print(f"checked {len(jobs)} source(s) without ENABLE_CATCH ({scope}): {failed} failed, {len(problems)} could not be checked")
    return 1 if failed or problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
