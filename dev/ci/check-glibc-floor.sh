#!/usr/bin/env bash
# Fail if a Linux shared object needs a newer glibc or libstdc++ than the
# manylinux_2_28 baseline (RHEL 8 / AlmaLinux 8), i.e. if it would not load on
# the oldest distributions the released libCoolProp.so promises to support.
#
#   GLIBC_   <= $GLIBC_FLOOR   (default 2.28,  2nd arg overrides)
#   GLIBCXX_ <= $GLIBCXX_FLOOR (default 3.4.25, RHEL 8's system libstdc++)
#   CXXABI_  <= $CXXABI_FLOOR  (default 1.3.11, likewise)
#   DT_NEEDED only libc/libm/libstdc++/libgcc_s/libpthread/libdl/librt/ld-linux
#   (GCC_ versions from libgcc_s are not capped)
#
# GH #3611: 8.1.0 was built on ubuntu-latest after it became Ubuntu 26.04 and
# silently required GLIBC_2.43.  Inside the manylinux image, gcc-toolset links
# the libstdc++ pieces newer than the system library statically, so the
# libstdc++ caps hold there too; built anywhere else they will not.
#
# Reads the ELF version-needs section, which lists every symbol version the
# dynamic loader will demand, rather than grepping strings out of the file.
set -euo pipefail

LIB="${1:-}"
GLIBC_FLOOR="${2:-${GLIBC_FLOOR:-2.28}}"
GLIBCXX_FLOOR="${GLIBCXX_FLOOR:-3.4.25}"
CXXABI_FLOOR="${CXXABI_FLOOR:-1.3.11}"
if [[ -z "${LIB}" || ! -f "${LIB}" ]]; then
    echo "usage: $0 <path-to-shared-object> [max-glibc-version]" >&2
    exit 2
fi
for f in "${GLIBC_FLOOR}" "${GLIBCXX_FLOOR}" "${CXXABI_FLOOR}"; do
    if ! [[ "${f}" =~ ^[0-9]+(\.[0-9]+)+$ ]]; then
        echo "FAIL: floor '${f}' is not a version number" >&2
        exit 2
    fi
done

# Fail closed: if readelf fails, an empty list would read as "needs nothing".
if ! VERNEED="$(readelf -V --wide "${LIB}")"; then
    echo "FAIL: readelf could not read ${LIB}" >&2
    exit 1
fi
NEEDS="$(printf '%s\n' "${VERNEED}" | grep -oE 'Name: [A-Za-z_]+[A-Za-z0-9_.]*' | sed 's/^Name: //' | sort -u || true)"

# Every real shared object against glibc needs some GLIBC_ version.  None means
# the wrong file (a static archive, a non-ELF file, a musl build) -- we cannot
# validate it, so do not report OK.
if ! printf '%s\n' "${NEEDS}" | grep -qE '^GLIBC_[0-9]'; then
    echo "FAIL: ${LIB} has no GLIBC_ version needs -- wrong file? Cannot validate." >&2
    exit 1
fi

# is_newer A B: true when version A sorts strictly after version B.
is_newer() {
    [[ "$1" != "$2" && "$(printf '%s\n%s\n' "$1" "$2" | sort -V | tail -1)" == "$1" ]]
}

fail=0
summary=()
# check PREFIX FLOOR: every PREFIX<version> need must be <= FLOOR, and every
# need of that family must be numeric (GLIBC_PRIVATE is not portable).
check() {
    local prefix="$1" floor="$2" needs newest bad=()
    needs="$(printf '%s\n' "${NEEDS}" | grep -E "^${prefix}" || true)"
    [[ -z "${needs}" ]] && return 0
    while IFS= read -r n; do
        local v="${n#"${prefix}"}"
        if ! [[ "${v}" =~ ^[0-9]+(\.[0-9]+)*$ ]] || is_newer "${v}" "${floor}"; then
            bad+=("${n}")
        fi
    done <<< "${needs}"
    newest="$(printf '%s\n' "${needs}" | sed "s/^${prefix}//" | grep -E '^[0-9]' | sort -V | tail -1 || true)"
    summary+=("${prefix}${newest:-?}<=${floor}")
    if [[ ${#bad[@]} -gt 0 ]]; then
        echo "FAIL: ${LIB} needs ${prefix} versions above the ${floor} floor:" >&2
        printf '  %s\n' "${bad[@]}" >&2
        echo "  symbols responsible:" >&2
        for b in "${bad[@]}"; do
            objdump -T "${LIB}" | grep -E "[( ]${b//./\\.}([) ]|$)" | awk -v b="${b}" '{print "    " b "  " $NF}' >&2 || true
        done
        fail=1
    fi
}
check GLIBC_ "${GLIBC_FLOOR}"
check GLIBCXX_ "${GLIBCXX_FLOOR}"
check CXXABI_ "${CXXABI_FLOOR}"

# Version caps say nothing about a dependency that is not on the target system
# at all (a dynamic libfmt, say), so only allow the toolchain's own libraries.
if ! DYNAMIC="$(readelf -d --wide "${LIB}")"; then
    echo "FAIL: readelf could not read the dynamic section of ${LIB}" >&2
    exit 1
fi
ALLOWED='^(libc\.so\.6|libm\.so\.6|libstdc\+\+\.so\.6|libgcc_s\.so\.1|libpthread\.so\.0|libdl\.so\.2|librt\.so\.1|ld-linux-x86-64\.so\.2|ld-linux-aarch64\.so\.1)$'
DT_NEEDED="$(printf '%s\n' "${DYNAMIC}" | grep -F '(NEEDED)' | sed -E 's/.*\[(.*)\].*/\1/' || true)"
if [[ -z "${DT_NEEDED}" ]]; then
    echo "FAIL: ${LIB} has no DT_NEEDED entries -- wrong file? Cannot validate." >&2
    exit 1
fi
EXTRA="$(printf '%s\n' "${DT_NEEDED}" | grep -vE "${ALLOWED}" || true)"
if [[ -n "${EXTRA}" ]]; then
    echo "FAIL: ${LIB} links shared libraries outside the system toolchain set:" >&2
    printf '%s\n' "${EXTRA}" | sed 's/^/  /' >&2
    fail=1
fi
summary+=("NEEDED=$(printf '%s\n' "${DT_NEEDED}" | paste -sd, -)")

if [[ "${fail}" -ne 0 ]]; then
    exit 1
fi
echo "OK: ${LIB} needs ${summary[*]}"
