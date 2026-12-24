"""Write appsscript.json for a spreadsheet that uses the CoolProp library.

Usage: python make_manifest.py <library_script_id> <library_version> <out_path>
"""
import json
import sys


def main(script_id: str, version: str, out_path: str) -> None:
    """Write the manifest. Custom functions need no OAuth scopes, so none are declared.

    Args:
        script_id: Script ID of the CoolProp library project.
        version: Library version number to pin, e.g. "1".
        out_path: Where to write appsscript.json.
    """
    if not version.isdigit():
        raise ValueError(f"library version must be a version number, got {version!r}")
    manifest = {
        "timeZone": "Etc/UTC",
        "exceptionLogging": "STACKDRIVER",
        "runtimeVersion": "V8",
        "dependencies": {
            "libraries": [
                {"userSymbol": "CoolProp", "libraryId": script_id, "version": version}
            ]
        },
    }
    with open(out_path, "w") as fp:
        json.dump(manifest, fp, indent=2)
        fp.write("\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
