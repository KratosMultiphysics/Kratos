#!/usr/bin/env python3
"""Generate schemas/processes.json from the compiled bindings and Python process modules.

Discovers concrete subclasses of KratosMultiphysics.Process that define
their own GetSchemaString():

  a) C++-bound subclasses across the core module and the applications given
     via --apps;
  b) Python subclasses in the (installed) 'python_scripts' directories of
     the core package and the loaded applications.

Each process schema describes the INNER 'Parameters' block; this generator
adds the standard ProjectParameters.json process envelope around it.
"""

import sys

import common


def make_envelope(class_name, inner_parameters_schema):
    """Wrap a process' inner Parameters schema in the standard factory envelope."""
    return {
        "type": "object",
        "required": ["Parameters"],
        "properties": {
            "python_module": {"type": "string"},
            "kratos_module": {"type": "string"},
            "process_name": {"const": class_name},
            "Parameters": inner_parameters_schema,
        },
        "additionalProperties": False,
    }


def main():
    args = common.parse_args(__doc__)
    kratos = common.import_kratos()
    common.import_applications(args.apps)

    base = kratos.Process
    defs = {}
    seen_classes = set()

    def register(cls, origin):
        identity = (cls.__module__, cls.__name__)
        if identity in seen_classes:
            return
        if common.is_concrete_subclass(cls, base) and common.has_own_get_schema(cls):
            seen_classes.add(identity)
            envelope = make_envelope(cls.__name__, common.extract_schema(cls))
            common.add_def(defs, cls.__name__, envelope, origin)

    # a) bound (C++) subclasses
    for module_name, cls in common.bound_classes(kratos):
        register(cls, common.origin_of(module_name))

    # b) Python subclasses defined inside the loaded python modules
    for module in common.python_modules(kratos):
        try:
            members = common.inspect.getmembers(module, predicate=common.inspect.isclass)
        except Exception:  # noqa: BLE001 - broken module attribute must not stop discovery
            continue
        for _, cls in members:
            # only classes DEFINED in this module, not merely imported through it
            if cls.__module__ == module.__name__:
                register(cls, common.origin_of(module.__name__))

    common.write_json(args.output_dir, "processes.json", common.finalize("processes.json", defs))


if __name__ == "__main__":
    main()
