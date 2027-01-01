# Kratos JSON Schema Generation Specification

You are adding JSON-schema accessors to Kratos Multiphysics classes (C++ and Python) and exposing them via `pybind11`. Follow every rule strictly.

## 1. Method Signature & Binding Rules
- **Method names:** Every schema-carrying class provides a pair:
  - `GetSchemaString` (static, returns the raw JSON schema string) and
  - `GetSchema` (virtual, returns `Kratos::Parameters` built from `GetSchemaString()`).
- **C++ signatures:**
  ```cpp
  static std::string GetSchemaString() { return R"schema({ ... })schema"; }

  virtual Parameters GetSchema() const { return Parameters(GetSchemaString()); }
  ```
  - Both live in the `public:` section; for template classes both are defined inline in the `.h`.
  - `GetSchemaString` must stay `static` (never virtual/const); `GetSchema` is the virtual accessor.
- **pybind11 bindings:** On the `pybind11::class_<...>` of the class, add BOTH:
  ```cpp
  .def_static("GetSchemaString", &ClassName::GetSchemaString)
  .def("GetSchema", &ClassName::GetSchema)
  ```
  - NOTE: pybind11 does not inherit `def_static` entries, so `def_static("GetSchemaString", ...)` is still required on EVERY derived class (the instance `.def("GetSchema", ...)` DOES inherit, but re-add it for consistency).
- **Python class signature:** Each class overrides only `GetSchemaString` (a `@classmethod` returning the JSON string; merge with the parent via `json.loads(super().GetSchemaString())`). The `GetSchema` wrapper lives once on `PythonSolver`:
  ```python
  @classmethod
  def GetSchemaString(cls) -> str:
      return """{ ... }"""

  # inherited from PythonSolver:
  @classmethod
  def GetSchema(cls) -> KratosMultiphysics.Parameters:
      return KratosMultiphysics.Parameters(cls.GetSchemaString())
  ```
