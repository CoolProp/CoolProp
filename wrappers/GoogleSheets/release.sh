#!/usr/bin/env bash
# Deploy a built CoolProp Apps Script library and point the template spreadsheet at it.
#
# Usage:
#   wrappers/GoogleSheets/release.sh --init
#       Once: create the "CoolProp" library project and the template spreadsheet in the
#       logged-in Google account, and record their IDs in deploy.json (commit that file).
#   wrappers/GoogleSheets/release.sh <work_dir> [--allow-unmerged]
#       Push <work_dir>/library (from build.sh) as a new library version, then pin the
#       template spreadsheet's script to it.
#
# Needs clasp (npm install -g @google/clasp; set CLASP to use another path) logged in with
# `clasp login` as the account that owns the projects, with the Apps Script API turned on
# at https://script.google.com/home/usersettings. Runs locally on purpose: the Apps Script
# API does not accept service accounts, and a maintainer's Google token does not belong in
# CI secrets.
#
# The library downloads fluid data from GitHub at the commit it was built from, so that
# commit must stay on GitHub: it must be on origin/master or tagged. --allow-unmerged
# skips that check, for trying a branch build; never use it for a release users get.
set -euo pipefail

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo=$(cd "$here/../.." && pwd)
clasp="${CLASP:-clasp}"
config="$here/deploy.json"
stage="$here/stage"

command -v "$clasp" >/dev/null || { echo "clasp not found; npm install -g @google/clasp" >&2; exit 1; }

json_get() {  # json_get <file> <key>
  python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))[sys.argv[2]])' "$1" "$2"
}

if [[ "${1:-}" == "--init" ]]; then
  if [[ -f "$config" ]]; then
    echo "$config already exists; refusing to create a second set of projects." >&2
    exit 1
  fi
  rm -rf "$stage"
  mkdir -p "$stage/library" "$stage/sheet"
  (cd "$stage/library" && "$clasp" create --type standalone --title "CoolProp" --rootDir .)
  (cd "$stage/sheet" && "$clasp" create --type sheets --title "CoolProp for Google Sheets" --rootDir .) \
    | tee "$stage/sheet_create.log"
  sheet_id=$(grep -oE 'spreadsheets/d/[A-Za-z0-9_-]+|id=[A-Za-z0-9_-]+' "$stage/sheet_create.log" \
    | head -1 | sed -E 's#^(spreadsheets/d/|id=)##')
  if [[ -z "$sheet_id" ]]; then
    echo "could not read the new spreadsheet's ID from clasp's output; see $stage/sheet_create.log" >&2
    exit 1
  fi
  python3 - "$config" "$(json_get "$stage/library/.clasp.json" scriptId)" \
    "$(json_get "$stage/sheet/.clasp.json" scriptId)" "$sheet_id" <<'EOF'
import json, sys
path, library, template_script, template_sheet = sys.argv[1:]
json.dump({"library_script_id": library, "template_script_id": template_script,
           "template_spreadsheet_id": template_sheet}, open(path, "w"), indent=2)
open(path, "a").write("\n")
EOF
  cat <<EOF
Created the projects; IDs are in $config (commit it).
Two steps clasp cannot do (it has no Drive access), in Google Drive, once:
  1. Share the "CoolProp" Apps Script project: General access -> Anyone with the link -> Viewer.
     Other people's sheets can use the library only if they can view it.
  2. Share the "CoolProp for Google Sheets" spreadsheet the same way, so the
     "make a copy" link works: https://docs.google.com/spreadsheets/d/$sheet_id/copy
Then build (build.sh) and run: $0 <work_dir>
EOF
  exit 0
fi

if [[ $# -lt 1 ]]; then
  echo "usage: $0 --init | $0 <work_dir> [--allow-unmerged]" >&2
  exit 2
fi
work=$(cd "$1" && pwd)
allow_unmerged=0
if [[ "${2:-}" == "--allow-unmerged" ]]; then
  allow_unmerged=1
elif [[ $# -gt 1 ]]; then
  echo "unknown argument: $2" >&2
  exit 2
fi
[[ -f "$config" ]] || { echo "no $config; run $0 --init first" >&2; exit 1; }
library="$work/library"
[[ -f "$library/build_info.js" ]] || { echo "no build in $library; run build.sh first" >&2; exit 1; }

sha=$(sed -nE 's/.*sha: "([0-9a-f]{40})".*/\1/p' "$library/build_info.js")
[[ -n "$sha" ]] || { echo "no commit recorded in $library/build_info.js" >&2; exit 1; }
if [[ "$sha" != "$(git -C "$repo" rev-parse HEAD)" ]]; then
  echo "the build is of $sha, but HEAD is $(git -C "$repo" rev-parse HEAD); rebuild." >&2
  exit 1
fi
git -C "$repo" fetch -q origin master --tags
if git -C "$repo" merge-base --is-ancestor "$sha" origin/master \
   || [[ -n "$(git -C "$repo" tag --points-at "$sha")" ]]; then
  :
elif [[ $allow_unmerged -eq 1 ]]; then
  echo "WARNING: $sha is not on origin/master or tagged; its fluid data can vanish from GitHub." >&2
else
  echo "$sha is not on origin/master or tagged. The library downloads fluids at that commit," >&2
  echo "so it must stay on GitHub. Release from master or a tag (or --allow-unmerged to test)." >&2
  exit 1
fi

# Every fluid must download at this commit; fetching each once also warms jsDelivr, whose
# first request for a file is slow.
echo "== checking and warming the fluid files on jsDelivr"
index_json=$(python3 -c 'import sys,re; t=open(sys.argv[1]).read(); print(re.search(r"= (\{.*\});", t, re.S).group(1))' \
  "$library/fluid_index.js")
failed=$(python3 - "$sha" "$index_json" <<'EOF'
import json, sys, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
sha, index = sys.argv[1], json.loads(sys.argv[2])
def fetch(item):
    name, stem = item
    url = (f"https://cdn.jsdelivr.net/gh/CoolProp/CoolProp@{sha}/dev/fluids/"
           f"{urllib.parse.quote(stem)}.json")
    try:
        with urllib.request.urlopen(url, timeout=60) as r:
            ok = r.status == 200 and json.loads(r.read())["INFO"]["NAME"] == name
    except Exception:
        ok = False
    return None if ok else name
with ThreadPoolExecutor(8) as pool:
    bad = [n for n in pool.map(fetch, index["files"].items()) if n]
print(" ".join(bad))
EOF
)
if [[ -n "$failed" ]]; then
  echo "these fluids do not download from jsDelivr at $sha: $failed" >&2
  exit 1
fi

major=$(sed -nE 's/^set\(COOLPROP_VERSION_MAJOR ([0-9]+)\)/\1/p' "$repo/CMakeLists.txt")
minor=$(sed -nE 's/^set\(COOLPROP_VERSION_MINOR ([0-9]+)\)/\1/p' "$repo/CMakeLists.txt")
patch=$(sed -nE 's/^set\(COOLPROP_VERSION_PATCH ([0-9]+)\)/\1/p' "$repo/CMakeLists.txt")
revision=$(sed -nE 's/^set\(COOLPROP_VERSION_REVISION ([A-Za-z0-9]*)\)/\1/p' "$repo/CMakeLists.txt")
version="$major.$minor.$patch$revision"

echo "== pushing the library (CoolProp $version, ${sha:0:12})"
rm -rf "$stage"
mkdir -p "$stage/library" "$stage/sheet"
cp "$library"/* "$stage/library/"
printf '{"scriptId": "%s", "rootDir": "."}\n' "$(json_get "$config" library_script_id)" > "$stage/library/.clasp.json"
(cd "$stage/library" && "$clasp" push --force)
created=$(cd "$stage/library" && "$clasp" create-version "CoolProp $version (${sha:0:12})")
echo "$created"
lib_version=$(echo "$created" | sed -nE 's/.*Created version ([0-9]+).*/\1/p')
[[ -n "$lib_version" ]] || { echo "could not read the new version number from clasp" >&2; exit 1; }

echo "== pinning the template spreadsheet to library version $lib_version"
cp "$here/sheet/Code.js" "$stage/sheet/"
python3 "$here/sheet/make_manifest.py" "$(json_get "$config" library_script_id)" "$lib_version" \
  "$stage/sheet/appsscript.json"
printf '{"scriptId": "%s", "rootDir": "."}\n' "$(json_get "$config" template_script_id)" > "$stage/sheet/.clasp.json"
(cd "$stage/sheet" && "$clasp" push --force)

rm -rf "$stage"
cat <<EOF
Released CoolProp $version (${sha:0:12}) as library version $lib_version.
Template: https://docs.google.com/spreadsheets/d/$(json_get "$config" template_spreadsheet_id)/copy
Existing sheets keep their pinned version until their owners change it to $lib_version.
EOF
