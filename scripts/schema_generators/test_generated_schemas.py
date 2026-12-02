#!/usr/bin/env python3
"""Self-test: validate every generated file in schemas/ as JSON Schema Draft 2020-12.

Checks, for every 'schemas/*.json' file:
  1. the document parses as JSON;
  2. it is a valid Draft 2020-12 schema (jsonschema.Draft202012Validator.check_schema);
  3. every external '$ref' points to a file that exists in schemas/ and
     every local '#/...' pointer resolves inside its own document.

Usage:  python3 test_generated_schemas.py [--schemas-dir DIR]
Exits non-zero on any failure, so it can be used from CI or pytest.
"""

import argparse
import json
import re
import sys
from pathlib import Path

from jsonschema import Draft202012Validator

DEFAULT_SCHEMAS_DIR = Path(__file__).resolve().parents[2] / "schemas"

EXTERNAL_REF = re.compile(r"^(?P<file>[^#/][^#]*\.json)(?P<rest>#.*)?$")


def iter_refs(node):
    """Yield every '$ref' string found anywhere inside a JSON document."""
    if isinstance(node, dict):
        for key, value in node.items():
            if key == "$ref" and isinstance(value, str):
                yield value
            else:
                yield from iter_refs(value)
    elif isinstance(node, list):
        for item in node:
            yield from iter_refs(item)


def resolves_locally(document, pointer):
    """Check that a local JSON pointer like '#/$defs/Foo' exists in the document."""
    if pointer in ("", "#"):
        return True
    if not pointer.startswith("#/"):
        return False
    current = document
    for raw_segment in pointer[2:].split("/"):
        segment = raw_segment.replace("~1", "/").replace("~0", "~")
        if isinstance(current, dict) and segment in current:
            current = current[segment]
        elif isinstance(current, list) and segment.isdigit() and int(segment) < len(current):
            current = current[int(segment)]
        else:
            return False
    return True


def check_file(path, known_files):
    """Return the list of problems found in one schema file."""
    try:
        document = json.loads(path.read_text(encoding="utf-8"))
    except ValueError as exc:  # json.JSONDecodeError is a ValueError subclass
        return [f"invalid JSON: {exc}"]

    problems = []
    try:
        Draft202012Validator.check_schema(document)
    except Exception as exc:  # jsonschema.exceptions.SchemaError
        detail = getattr(exc, "message", None) or str(exc)
        problems.append(f"not a valid Draft 2020-12 schema: {detail}")

    for ref in sorted(set(iter_refs(document))):
        if ref.startswith("#"):
            if not resolves_locally(document, ref):
                problems.append(f"local reference does not resolve: {ref}")
            continue
        match = EXTERNAL_REF.match(ref)
        if match is None:
            problems.append(f"unsupported reference form: {ref}")
        elif match.group("file") not in known_files:
            problems.append(f"external reference points to a missing file: {ref}")
    return problems


def main():
    parser = argparse.ArgumentParser(description="Validate the generated schema files.")
    parser.add_argument("--schemas-dir", type=Path, default=DEFAULT_SCHEMAS_DIR)
    args = parser.parse_args()

    schema_files = sorted(args.schemas_dir.glob("*.json"))
    if not schema_files:
        print(f"FAIL: no JSON files found in {args.schemas_dir} (run the generators first)")
        return 1

    known_files = {path.name for path in schema_files}
    failures = 0
    for path in schema_files:
        problems = check_file(path, known_files)
        if problems:
            failures += 1
            for problem in problems:
                print(f"FAIL {path.name}: {problem}")
        else:
            print(f"OK   {path.name}")

    if failures:
        print(f"{failures} file(s) failed validation")
        return 1
    print(f"All {len(schema_files)} schema file(s) are valid Draft 2020-12")
    return 0


if __name__ == "__main__":
    sys.exit(main())
