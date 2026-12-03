# Final Stage Stresses Snapshot Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make `ApplyFinalStressesOfPreviousStageToInitialState` use the stresses that existed at the end of the previous stage, instead of stresses recomputed after the next stage's materials were imported.

**Architecture:** At the end of every stage `GeoMechanicsAnalysis.Finalize` calls a new static C++ helper `ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses(ModelPart&)` that stores each element's integration-point stresses (PK2, fallback effective traction) in a new non-historical element variable `FINAL_STAGE_STRESSES`. The process's `ExecuteInitialize` reads that variable instead of calling `CalculateOnIntegrationPoints`.

**Tech Stack:** C++20, pybind11, Python 3, GTest (`KRATOS_TEST_CASE_IN_SUITE`), KratosUnittest.

Spec: `docs/superpowers/specs/2026-12-03-final-stage-stresses-snapshot-design.md`

## Global Constraints

- Do not modify `external_libraries/` or `applications/StructuralMechanicsApplication/`.
- New variable name: `FINAL_STAGE_STRESSES`, type `std::vector<Vector>`, stored as non-historical element data.
- Missing-snapshot error message must contain: `No final stresses of a previous stage are available for element <Id>`.
- Snapshot runs unconditionally in `GeoMechanicsAnalysis.Finalize`, before `super().Finalize()`.
- Build with `kp b` (installs into `bin\Release`). Run C++ unit tests with `kp t`.
- Follow `agents/instructions/cpp-conventions.instructions.md`, `python-conventions.instructions.md`, `testing.instructions.md`.

### Common commands (PowerShell)

Build:

```powershell
kp b
```

C++ tests (after a build):

```powershell
kp t -- --gtest_filter=*ApplyFinalStressesOfPreviousStage*
```

Python tests (after a build, which installs the tests):

```powershell
$env:PYTHONPATH = "C:\checkouts\KratosProjects\dev\bin\Release"
$env:PATH = "C:\checkouts\KratosProjects\dev\bin\Release\libs;$env:PATH"
cd C:\checkouts\KratosProjects\dev\bin\Release\applications\GeoMechanicsApplication\tests
python test_structural_material_switch.py
```

---

### Task 1: `FINAL_STAGE_STRESSES` variable and `StoreFinalStresses` helper

**Files:**
- Modify: `applications/GeoMechanicsApplication/geo_mechanics_application_variables.h` (next to `GEO_PIECEWISE_LINEAR_MOMENT_LAW`, ~line 278)
- Modify: `applications/GeoMechanicsApplication/geo_mechanics_application_variables.cpp` (~line 271)
- Modify: `applications/GeoMechanicsApplication/geo_mechanics_application.cpp` (~line 644)
- Modify: `applications/GeoMechanicsApplication/tests/cpp_tests/geo_mechanics_fast_suite_without_kernel.cpp` (~line 49)
- Modify: `applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.h`
- Modify: `applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.cpp`
- Test: `applications/GeoMechanicsApplication/tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp`

**Interfaces:**
- Produces: `KRATOS_DEFINE_APPLICATION_VARIABLE(GEO_MECHANICS_APPLICATION, std::vector<Vector>, FINAL_STAGE_STRESSES)`
- Produces: `static void ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses(ModelPart& rModelPart);`

- [ ] **Step 1: Extend the stub element so it can also return effective tractions**

In the test file, add `#include "geo_mechanics_application_variables.h"` to the includes and replace the two `Variable<Vector>` overrides and the private members of `StubElementForResetDisplacementTest` with:

```cpp
    void CalculateOnIntegrationPoints(const Variable<Vector>& rVariable,
                                      std::vector<Vector>&    rOutput,
                                      const ProcessInfo&      rCurrentProcessInfo) override
    {
        if (rVariable == PK2_STRESS_VECTOR) rOutput = mIntegrationPointVectors;
        else if (rVariable == GEO_EFFECTIVE_TRACTION_VECTOR) rOutput = mTractionVectors;
    }

    using Element::CalculateOnIntegrationPoints;

    void SetValuesOnIntegrationPoints(const Variable<Vector>&    rVariable,
                                      const std::vector<Vector>& rValues,
                                      const ProcessInfo&) override
    {
        if (rVariable == PK2_STRESS_VECTOR) mIntegrationPointVectors = rValues;
        else if (rVariable == GEO_EFFECTIVE_TRACTION_VECTOR) mTractionVectors = rValues;
    }

    using Element::SetValuesOnIntegrationPoints;

private:
    std::vector<Vector>                   mIntegrationPointVectors = {};
    std::vector<Vector>                   mTractionVectors         = {};
    std::vector<ConstitutiveLaw::Pointer> mConstitutiveLaws        = {};
```

- [ ] **Step 2: Write the failing tests for `StoreFinalStresses`**

Append inside `namespace Kratos::Testing` (before `CheckInfo...`):

```cpp
KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_StoreFinalStressesStoresPK2Stresses,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model      model;
    auto&      model_part = CreateModelPartWithAStubElement(model);
    const auto stresses   = std::vector<Vector>(3, UblasUtilities::CreateVector({1.0, 2.0, 3.0, 4.0}));
    model_part.Elements()[1].SetValuesOnIntegrationPoints(PK2_STRESS_VECTOR, stresses, ProcessInfo{});

    ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses(model_part);

    const auto& r_stored = model_part.Elements()[1].GetValue(FINAL_STAGE_STRESSES);
    KRATOS_EXPECT_EQ(r_stored.size(), stresses.size());
    for (auto i = std::size_t{0}; i < stresses.size(); ++i) {
        KRATOS_EXPECT_VECTOR_NEAR(r_stored[i], stresses[i], 1e-12)
    }
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_StoreFinalStressesFallsBackToEffectiveTractions,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model      model;
    auto&      model_part = CreateModelPartWithAStubElement(model);
    const auto tractions  = std::vector<Vector>(3, UblasUtilities::CreateVector({5.0, 6.0}));
    model_part.Elements()[1].SetValuesOnIntegrationPoints(GEO_EFFECTIVE_TRACTION_VECTOR, tractions, ProcessInfo{});

    ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses(model_part);

    const auto& r_stored = model_part.Elements()[1].GetValue(FINAL_STAGE_STRESSES);
    KRATOS_EXPECT_EQ(r_stored.size(), tractions.size());
    for (auto i = std::size_t{0}; i < tractions.size(); ++i) {
        KRATOS_EXPECT_VECTOR_NEAR(r_stored[i], tractions[i], 1e-12)
    }
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_StoreFinalStressesSkipsElementsWithoutStresses,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);

    ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses(model_part);

    KRATOS_EXPECT_FALSE(model_part.Elements()[1].Has(FINAL_STAGE_STRESSES))
}
```

- [ ] **Step 3: Declare and register the variable**

`geo_mechanics_application_variables.h`, after the `GEO_PIECEWISE_LINEAR_MOMENT_LAW` line:

```cpp
KRATOS_DEFINE_APPLICATION_VARIABLE(GEO_MECHANICS_APPLICATION, std::vector<Vector>, FINAL_STAGE_STRESSES)
```

`geo_mechanics_application_variables.cpp`, after the `GEO_PIECEWISE_LINEAR_MOMENT_LAW` line:

```cpp
KRATOS_CREATE_VARIABLE(std::vector<Vector>, FINAL_STAGE_STRESSES)
```

`geo_mechanics_application.cpp`, after `KRATOS_REGISTER_VARIABLE(GEO_PIECEWISE_LINEAR_MOMENT_LAW)`:

```cpp
    KRATOS_REGISTER_VARIABLE(FINAL_STAGE_STRESSES)
```

`tests/cpp_tests/geo_mechanics_fast_suite_without_kernel.cpp`, after `KRATOS_REGISTER_VARIABLE(GEO_EFFECTIVE_TRACTION_VECTOR)`:

```cpp
    KRATOS_REGISTER_VARIABLE(FINAL_STAGE_STRESSES)
```

- [ ] **Step 4: Declare the helper**

In `apply_final_stresses_of_previous_stage_to_initial_state.h`, in the `public:` section after `Info()`:

```cpp
    static void StoreFinalStresses(ModelPart& rModelPart);
```

Add `class ModelPart;` next to the existing forward declarations (`class Model;`, `class Parameters;`).

- [ ] **Step 5: Build to verify the tests fail**

Build (`kp b`). Expected: link error `unresolved external symbol ...StoreFinalStresses`.

- [ ] **Step 6: Implement the helper**

In `apply_final_stresses_of_previous_stage_to_initial_state.cpp`, add before `CheckRetrievedElementData`:

```cpp
void ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses(ModelPart& rModelPart)
{
    block_for_each(rModelPart.Elements(), [&rModelPart](Element& rElement) {
        std::vector<Vector> stresses_on_integration_points;
        rElement.CalculateOnIntegrationPoints(PK2_STRESS_VECTOR, stresses_on_integration_points,
                                              rModelPart.GetProcessInfo());
        if (stresses_on_integration_points.empty()) {
            rElement.CalculateOnIntegrationPoints(GEO_EFFECTIVE_TRACTION_VECTOR, stresses_on_integration_points,
                                                  rModelPart.GetProcessInfo());
        }
        if (!stresses_on_integration_points.empty()) {
            rElement.SetValue(FINAL_STAGE_STRESSES, stresses_on_integration_points);
        }
    });
}
```

- [ ] **Step 7: Build and run the tests**

Build (`kp b`), then run `kp t -- --gtest_filter=*ApplyFinalStressesOfPreviousStage*`.
Expected: all `*ApplyFinalStressesOfPreviousStage*` tests PASS (existing ones unchanged).

- [ ] **Step 8: Commit**

```powershell
git add applications/GeoMechanicsApplication/geo_mechanics_application_variables.h applications/GeoMechanicsApplication/geo_mechanics_application_variables.cpp applications/GeoMechanicsApplication/geo_mechanics_application.cpp applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.h applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.cpp applications/GeoMechanicsApplication/tests/cpp_tests/geo_mechanics_fast_suite_without_kernel.cpp applications/GeoMechanicsApplication/tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp
git commit -m "[GeoMechanicsApplication] Add StoreFinalStresses helper and FINAL_STAGE_STRESSES variable"
```

---

### Task 2: Snapshot stresses at the end of every stage

**Files:**
- Modify: `applications/GeoMechanicsApplication/custom_python/add_custom_processes_to_python.cpp:190-192`
- Modify: `applications/GeoMechanicsApplication/python_scripts/geomechanics_analysis.py` (`Finalize`, ~line 72)

**Interfaces:**
- Consumes: `ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses(ModelPart&)` (Task 1)
- Produces: Python `KratosGeo.ApplyFinalStressesOfPreviousStageToInitialState.StoreFinalStresses(model_part)`; after every `GeoMechanicsAnalysis.Finalize`, elements of the computing model part carry `FINAL_STAGE_STRESSES`.

- [ ] **Step 1: Expose the helper to Python**

Replace the binding in `add_custom_processes_to_python.cpp`:

```cpp
    py::class_<ApplyFinalStressesOfPreviousStageToInitialState, ApplyFinalStressesOfPreviousStageToInitialState::Pointer, Process>(
        m, "ApplyFinalStressesOfPreviousStageToInitialState")
        .def(py::init<Model&, const Parameters&>())
        .def_static("StoreFinalStresses", &ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses);
```

- [ ] **Step 2: Call it in `GeoMechanicsAnalysis.Finalize`**

Replace the start of `Finalize` in `geomechanics_analysis.py`:

```python
    def Finalize(self):
        KratosGeo.ApplyFinalStressesOfPreviousStageToInitialState.StoreFinalStresses(
            self._GetSolver().GetComputingModelPart())

        super().Finalize()
```

(The rest of `Finalize` stays unchanged.)

- [ ] **Step 3: Build and run regression tests**

Build (`kp b`), then (with the env from "Common commands"), in `bin\Release\applications\GeoMechanicsApplication\tests`:

```powershell
python test_prestress.py
python test_reset_totals.py
python -m unittest test_line_interface_elements
```

Expected: all PASS (behaviour unchanged; the snapshot is stored but not yet consumed).

- [ ] **Step 4: Commit**

```powershell
git add applications/GeoMechanicsApplication/custom_python/add_custom_processes_to_python.cpp applications/GeoMechanicsApplication/python_scripts/geomechanics_analysis.py
git commit -m "[GeoMechanicsApplication] Store final stresses at the end of every stage"
```

---

### Task 3: Process reads the snapshot instead of recomputing stresses

**Files:**
- Modify: `applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.cpp` (`ExecuteInitialize`)
- Test: `applications/GeoMechanicsApplication/tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp`
- Test (existing, unchanged): `applications/GeoMechanicsApplication/tests/test_structural_material_switch.py`

**Interfaces:**
- Consumes: `FINAL_STAGE_STRESSES` (Task 1), snapshot in `Finalize` (Task 2).

- [ ] **Step 1: Update existing C++ tests to provide the snapshot and add the missing-snapshot test**

In the test file:

1. In `ApplyFinalStressesOfPreviousStageToInitialState_SetsInitialStressOfConstitutiveLaws`, replace

```cpp
    const auto     dummy_process_info           = ProcessInfo{};
    model_part.Elements()[1].SetValuesOnIntegrationPoints(
        PK2_STRESS_VECTOR, std::vector<Vector>(number_of_integration_points, initial_stress_vector),
        dummy_process_info);
```

with

```cpp
    model_part.Elements()[1].SetValue(
        FINAL_STAGE_STRESSES, std::vector<Vector>(number_of_integration_points, initial_stress_vector));
```

2. In `..._ThrowsInExecuteInitialize_WhenConstitutiveLawsCannotBeRetrieved`, add after `auto& model_part = ...`:

```cpp
    model_part.Elements()[1].SetValue(FINAL_STAGE_STRESSES, std::vector<Vector>(3, ScalarVector(4, 1.0)));
```

3. Replace the body of `..._ThrowsInExecuteInitialize_WhenStressVectorsCannotBeRetrieved` with:

```cpp
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    model_part.Elements()[1].SetValue(FINAL_STAGE_STRESSES, std::vector<Vector>{});

    const auto parameters = Parameters{R"({"model_part_name_list" : ["MainModelPart"]})"};
    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        process.ExecuteInitialize(),
        "The stress vectors on the integration points could not be retrieved for element 1")
```

4. In `..._WhenStressVectorsAndConstitutiveLawsAreNotTheSameSize`, replace

```cpp
    const auto dummy_process_info = ProcessInfo{};
    model_part.Elements()[1].SetValuesOnIntegrationPoints(
        PK2_STRESS_VECTOR, std::vector<Vector>(2, ScalarVector(4, 1.0)), dummy_process_info);
```

with

```cpp
    model_part.Elements()[1].SetValue(FINAL_STAGE_STRESSES, std::vector<Vector>(2, ScalarVector(4, 1.0)));
```

5. Add a new test:

```cpp
KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_ThrowsInExecuteInitialize_WhenNoFinalStressesAreStored,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    // PK2 stresses are available, but must not be used: only the stored snapshot counts
    model_part.Elements()[1].SetValuesOnIntegrationPoints(
        PK2_STRESS_VECTOR, std::vector<Vector>(3, ScalarVector(4, 1.0)), ProcessInfo{});

    const auto parameters = Parameters{R"({"model_part_name_list" : ["MainModelPart"]})"};
    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        process.ExecuteInitialize(),
        "No final stresses of a previous stage are available for element 1")
}
```

- [ ] **Step 2: Build and run to verify failures**

Build (`kp b`), then run `kp t -- --gtest_filter=*ApplyFinalStressesOfPreviousStage*`.
Expected: `..._WhenNoFinalStressesAreStored` FAILS (no exception), `..._WhenStressVectorsCannotBeRetrieved` and `..._SetsInitialStressOfConstitutiveLaws` FAIL (process still reads PK2).

- [ ] **Step 3: Implement**

Replace `ExecuteInitialize` in `apply_final_stresses_of_previous_stage_to_initial_state.cpp`:

```cpp
void ApplyFinalStressesOfPreviousStageToInitialState::ExecuteInitialize()
{
    for (const auto& r_model_part : mrModelParts) {
        for (auto& r_element : r_model_part.get().Elements()) {
            KRATOS_ERROR_IF_NOT(r_element.Has(FINAL_STAGE_STRESSES))
                << "No final stresses of a previous stage are available for element "
                << r_element.GetId() << std::endl;
            const auto& r_stresses_on_integration_points = r_element.GetValue(FINAL_STAGE_STRESSES);

            std::vector<ConstitutiveLaw::Pointer> constitutive_laws;
            r_element.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws,
                                                   r_model_part.get().GetProcessInfo());

            CheckRetrievedElementData(constitutive_laws, r_stresses_on_integration_points, r_element.GetId());
            mStressesByElementId[r_element.GetId()] = r_stresses_on_integration_points;
        }
    }
}
```

- [ ] **Step 4: Run C++ tests**

Build (`kp b`), then run `kp t -- --gtest_filter=*ApplyFinalStressesOfPreviousStage*`. Expected: all `*ApplyFinalStressesOfPreviousStage*` tests PASS.

- [ ] **Step 5: Run the integration tests**

With the env from "Common commands", in `bin\Release\applications\GeoMechanicsApplication\tests`:

```powershell
python test_structural_material_switch.py
python test_prestress.py
python test_reset_totals.py
python -m unittest test_line_interface_elements
```

Expected: all PASS; in particular stage 2 of `two_truss_prestress` has zero `DISPLACEMENT` at the middle node.

- [ ] **Step 6: Commit**

```powershell
git add applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.cpp applications/GeoMechanicsApplication/tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp
git commit -m "[GeoMechanicsApplication] Use stored final stage stresses in ApplyFinalStressesOfPreviousStageToInitialState"
```
