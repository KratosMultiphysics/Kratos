"""Shared helpers for the post-compile Kratos JSON-schema generators.

The generators require an importable ``KratosMultiphysics`` (compiled build
on ``PYTHONPATH``), e.g.::

    cd bin/Release
    PYTHONPATH=. python3 ../../scripts/schema_generators/generate_solvers_schema.py \
        --apps StructuralMechanicsApplication FluidDynamicsApplication

Generated files are written to ``<repo-root>/schemas`` by default
(override with ``--output-dir``). Every generated file is a JSON Schema
Draft 2020-12 document: a ``$defs`` map of class schemas plus a
deterministic, alphabetically sorted ``oneOf`` referencing all of them.
"""

import argparse
import importlib
import inspect
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT_DIR = REPO_ROOT / "schemas"
DRAFT_2020_12 = "https://json-schema.org/draft/2020-12/schema#"


def parse_args(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument(
        "--apps",
        nargs="*",
        default=[],
        metavar="APP",
        help="Kratos application names to import before class discovery "
             "(e.g. StructuralMechanicsApplication FluidDynamicsApplication)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help=f"directory for the generated schema (default: {DEFAULT_OUTPUT_DIR})",
    )
    return parser.parse_args()


def import_kratos():
    try:
        import KratosMultiphysics
    except ImportError as exc:
        sys.exit(
            "Could not import KratosMultiphysics "
            f"({exc}). Run against a compiled build, e.g. "
            "'cd bin/Release && PYTHONPATH=. python3 <this script> --apps ...'."
        )
    return KratosMultiphysics


def import_applications(app_names):
    """Import the requested applications, warning (not failing) on missing ones."""
    for name in app_names:
        module_name = f"KratosMultiphysics.{name}"
        try:
            importlib.import_module(module_name)
        except ImportError as exc:
            print(f"warning: could not import '{module_name}' ({exc}); skipping", file=sys.stderr)


def loaded_modules(kratos_multiphysics):
    """The core module plus every loaded 'KratosMultiphysics.<App>Application' module."""
    modules = [kratos_multiphysics]
    for name in sorted(sys.modules):
        if name.startswith("KratosMultiphysics.") and name.endswith("Application"):
            module = sys.modules[name]
            if inspect.ismodule(module) and hasattr(module, "__path__"):
                modules.append(module)
    return modules


def bound_classes(kratos_multiphysics):
    """Yield (module_name, cls) for every class exposed by core/loaded applications."""
    for module in loaded_modules(kratos_multiphysics):
        try:
            members = inspect.getmembers(module, predicate=inspect.isclass)
        except Exception:  # noqa: BLE001 - one broken attribute must not stop discovery
            continue
        for _, cls in members:
            yield module.__name__, cls


def python_modules(kratos_multiphysics):
    """Import the plain-Python modules shipped in the Core and loaded application
    package directories (the installed 'python_scripts' folders).

    Modules are imported defensively: an optional third-party dependency
    (or a module needing an application that was not loaded) only skips it.
    """
    packages = [(kratos_multiphysics.__name__, Path(kratos_multiphysics.__file__).parent)]
    for module in loaded_modules(kratos_multiphysics)[1:]:
        for path in module.__path__:
            packages.append((module.__name__, Path(path)))

    seen_modules = set()
    for package_name, package_dir in packages:
        for py_file in sorted(package_dir.glob("*.py")):
            module_name = f"{package_name}.{py_file.stem}"
            if py_file.stem == "__init__" or module_name in seen_modules:
                continue
            seen_modules.add(module_name)
            try:
                yield importlib.import_module(module_name)
            except ImportError as exc:
                print(f"warning: skipping '{module_name}' (ImportError: {exc})", file=sys.stderr)
            except Exception as exc:  # noqa: BLE001 - module-level side effects must not stop discovery
                print(f"warning: skipping '{module_name}' ({type(exc).__name__}: {exc})", file=sys.stderr)


def is_concrete_subclass(cls, base):
    if cls is base:
        return False
    try:
        return issubclass(cls, base)
    except TypeError:
        return False


def has_own_get_schema(cls):
    """True only if the class defines GetSchema itself (not inherited).

    This is exactly the pybind rule: static methods must be rebound with
    '.def_static' on every class, so a class listed here is one that ships
    its own schema. Classes that merely inherit a parent's GetSchema are
    covered by the parent entry in '$defs'.

    NOTE: a Python '@classmethod' appears in '__dict__' as a classmethod
    DESCRIPTOR, which is not callable when accessed this way, so the value
    is only checked for presence (pybind's def_static stores a plain
    function; '@staticmethod' stores the function itself).
    """
    return cls.__dict__.get("GetSchema") is not None


def extract_schema(cls):
    """Parse 'cls.GetSchema().WriteJsonString()' into a plain dict."""
    schema = json.loads(cls.GetSchema().WriteJsonString())
    # The nested dialect declaration is dropped: the generated file declares
    # Draft 2020-12 once, at the root.
    schema.pop("$schema", None)
    return schema


def registry_classes(kratos_multiphysics, registry_key):
    """Best-effort: classes registered in KratosMultiphysics.Registry under 'registry_key'.

    The Registry stores opaque items (the registration API differs between
    releases); anything that is not a class is silently ignored.
    """
    registry = getattr(kratos_multiphysics, "Registry", None)
    if registry is None:
        return []
    found = []
    try:
        if not registry.HasItem(registry_key):
            return []
        for value in registry.values(registry_key):
            candidate = value
            for accessor in ("GetValue", "Value"):
                getter = getattr(candidate, accessor, None)
                if callable(getter):
                    candidate = getter()
                    break
            if inspect.isclass(candidate):
                found.append(candidate)
    except Exception:  # noqa: BLE001 - Registry API differences between versions
        return []
    return found


def origin_of(module_name):
    """The application (or 'KratosMultiphysics') a discovered class came from."""
    parts = module_name.split(".")
    return parts[1] if len(parts) > 1 else parts[0]


def add_def(defs, class_name, schema, origin):
    """Add one class schema to '$defs', keeping keys unique and deterministic."""
    key = class_name
    if key in defs:
        if defs[key] == schema:
            return  # same class seen again through another module
        key = f"{origin}.{class_name}"
        if key in defs:
            suffix = 2
            while f"{key}#{suffix}" in defs:
                suffix += 1
            key = f"{key}#{suffix}"
    defs[key] = schema


def finalize(file_name, defs):
    """Assemble the final document with sorted '$defs' keys and sorted 'oneOf' refs.

    An empty 'oneOf' is not valid Draft 2020-12 ('minItems: 1'), so it is
    only emitted when at least one class schema was discovered.
    """
    sorted_names = sorted(defs)
    document = {
        "$schema": DRAFT_2020_12,
        "$id": file_name,
        "$defs": {name: defs[name] for name in sorted_names},
    }
    if sorted_names:
        document["oneOf"] = [{"$ref": f"#/$defs/{name}"} for name in sorted_names]
    return document


def write_json(output_dir, file_name, document):
    output_dir.mkdir(parents=True, exist_ok=True)
    path = output_dir / file_name
    path.write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")
    n_defs = len(document.get("$defs", {}))
    print(f"wrote {path} ({n_defs} definition(s))")
