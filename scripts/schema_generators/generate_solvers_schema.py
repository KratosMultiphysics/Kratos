#!/usr/bin/env python3
"""Generate schemas/solvers.json from the Python solver classes of a compiled Kratos.

Discovers concrete subclasses of KratosMultiphysics.python_solver.PythonSolver
that define their own GetSchemaString(), across the core package and the
applications given via --apps (their installed 'python_scripts' modules),
plus KratosMultiphysics.Registry["Solvers"] if populated.
"""

import sys

import common


def main():
    args = common.parse_args(__doc__)
    kratos = common.import_kratos()
    common.import_applications(args.apps)

    try:
        from KratosMultiphysics.python_solver import PythonSolver
    except ImportError as exc:
        sys.exit(f"Could not import KratosMultiphysics.python_solver ({exc}).")

    defs = {}
    seen_classes = set()

    def register(cls, origin):
        identity = (cls.__module__, cls.__name__)
        if identity in seen_classes:
            return
        if common.is_concrete_subclass(cls, PythonSolver) and common.has_own_get_schema(cls):
            seen_classes.add(identity)
            common.add_def(defs, cls.__name__, common.extract_schema(cls), origin)

    for module in common.python_modules(kratos):
        try:
            members = common.inspect.getmembers(module, predicate=common.inspect.isclass)
        except Exception:  # noqa: BLE001 - broken module attribute must not stop discovery
            continue
        for _, cls in members:
            # only classes DEFINED in this module, not merely imported through it
            if cls.__module__ == module.__name__:
                register(cls, common.origin_of(module.__name__))

    for cls in common.registry_classes(kratos, "Solvers"):
        register(cls, "Registry")

    common.write_json(args.output_dir, "solvers.json", common.finalize("solvers.json", defs))


if __name__ == "__main__":
    main()
