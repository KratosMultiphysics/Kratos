#!/usr/bin/env python3
"""Generate schemas/linear_solvers.json from the compiled Kratos bindings.

Discovers every bound subclass of KratosMultiphysics.LinearSolver that
defines its own GetSchemaString() (the base LinearSolver itself is excluded),
across the core module, the applications given via --apps, and
KratosMultiphysics.Registry["LinearSolvers"] if populated.
"""

import sys

import common


def main():
    args = common.parse_args(__doc__)
    kratos = common.import_kratos()
    common.import_applications(args.apps)

    base = kratos.LinearSolver
    defs = {}

    def register(cls, origin):
        if common.is_concrete_subclass(cls, base) and common.has_own_get_schema(cls):
            common.add_def(defs, cls.__name__, common.extract_schema(cls), origin)

    for module_name, cls in common.bound_classes(kratos):
        register(cls, common.origin_of(module_name))

    for cls in common.registry_classes(kratos, "LinearSolvers"):
        register(cls, "Registry")

    common.write_json(args.output_dir, "linear_solvers.json", common.finalize("linear_solvers.json", defs))


if __name__ == "__main__":
    main()
