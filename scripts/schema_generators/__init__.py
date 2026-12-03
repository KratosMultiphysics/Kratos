"""Generators for the modular Kratos JSON Schema files under ``schemas/``.

Every generator inspects a *compiled* KratosMultiphysics (plus the
applications requested with ``--apps``) and calls the ``GetSchemaString()``
static methods that the classes expose; nothing is hardcoded.
"""
