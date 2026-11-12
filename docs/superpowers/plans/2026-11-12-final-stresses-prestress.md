# Prestress and Material Changes in ApplyFinalStressesOfPreviousStageToInitialState Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make `ApplyFinalStressesOfPreviousStageToInitialState` carry over stresses correctly when truss prestress (`TRUSS_PRESTRESS_PK2`) or material parameters change between stages (#14919).

**Architecture:** The process removes the truss prestress from the stresses it carries over, so the element only adds the current stage's prestress. When the process is also listed in the previous stage, it stores a snapshot of the final stresses on each element (`GEO_STAGE_FINAL_STRESSES`, element data value container) in `ExecuteFinalize`. The next stage's process uses that snapshot instead of recomputing the stresses with the new material parameters. Elements whose constitutive laws are not created yet (first stage) are skipped.

**Tech Stack:** C++20, Kratos GeoMechanicsApplication, GTest (`KRATOS_TEST_CASE_IN_SUITE`), Python `KratosUnittest`.

**Spec:** `docs/superpowers/specs/2026-11-12-final-stresses-prestress-design.md`

## Global Constraints

- No changes to `applications/StructuralMechanicsApplication` (or `external_libraries/`).
- `TRUSS_PRESTRESS_PK2` semantics are absolute: total axial stress at start of stage N+1 = `σ + P_{N+1}`.
- Backward compatible: projects that list the process only in the later stage keep working (now with prestress removed).
- Build command: `kp b` (from the repo root). Test command: `kp t`.
- Faster C++ loop (optional): `bin\Release\test\KratosGeoMechanicsCoreTest.exe --gtest_filter=*ApplyFinalStressesOfPreviousStage*` (after `kp b`).
- Follow `agents/instructions/cpp-conventions.instructions.md` and `agents/instructions/testing.instructions.md`; match existing style in the touched files.
- Commit messages end with the trailer `Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>`.

## Background for the implementer

- Stage ordering (`kratos/python_scripts/analysis_stage.py:70-99`): materials of the new stage are read in `_PrepareModelPart` → process `ExecuteInitialize` → elements `Initialize` (re-clones constitutive laws) → process `ExecuteBeforeSolutionLoop`. `ExecuteFinalize` runs in `Finalize` at the end of the stage.
- Later stages reuse the same `ModelPart` and `Element` objects (`geomechanics_solver.py:35-37`), so the element data value container (`rElement.SetValue/GetValue/Has`, `rElement.GetData().Erase`) survives the stage boundary. Process instances do not.
- All StructuralMechanics truss elements report `PK2_STRESS_VECTOR = CL stress + Properties[TRUSS_PRESTRESS_PK2]` (component 0) and return a null `CONSTITUTIVE_LAW` pointer before `Initialize` (`truss_element_3D2N.cpp:88-100, 553-562`). Computing `PK2_STRESS_VECTOR` before `Initialize` dereferences that null pointer.
- `TRUSS_PRESTRESS_PK2` is available in Geo through `geo_mechanics_application_variables.h:17`.

## File Structure

| File | Change |
|------|--------|
| `applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.cpp` | Prestress removal, skipping uninitialized elements, snapshot store/use/erase |
| `applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.h` | Declare `ExecuteFinalize` |
| `applications/GeoMechanicsApplication/geo_mechanics_application_variables.h` / `.cpp`, `geo_mechanics_application.cpp` | New `Matrix` variable `GEO_STAGE_FINAL_STRESSES` |
| `applications/GeoMechanicsApplication/tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp` | Unit tests |
| `applications/GeoMechanicsApplication/tests/truss_with_prestress_between_stages/*` (new) | Integration test case |
| `applications/GeoMechanicsApplication/tests/test_prestress_between_stages.py` (new), `tests/test_GeoMechanicsApplication.py` | Integration test + suite registration |
| `applications/GeoMechanicsApplication/custom_processes/README.md` | Documentation |

---

### Task 1: Remove truss prestress from carried-over stresses

**Files:**
- Modify: `applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.cpp`
- Test: `applications/GeoMechanicsApplication/tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp`

**Interfaces:**
- Produces (anonymous namespace in the process `.cpp`): `std::vector<Vector> CalculateStressesWithoutPrestress(Element& rElement, const ProcessInfo& rProcessInfo)`
- Produces (anonymous namespace in the test `.cpp`): `void SetStressesOnIntegrationPoints(Element& rElement, const Vector& rStress)` and `std::vector<ConstitutiveLaw::Pointer> GetConstitutiveLaws(Element& rElement, const ProcessInfo& rProcessInfo)`

- [ ] **Step 1: Add test helpers and the failing test**

In the test file, add the include (keep includes alphabetically sorted, directly after `#include "custom_utilities/ublas_utilities.h"`):

```cpp
#include "geo_mechanics_application_variables.h"
```

At the end of the anonymous namespace (directly after `CreateModelPartWithAStubElement`), add:

```cpp
void SetStressesOnIntegrationPoints(Element& rElement, const Vector& rStress)
{
    constexpr auto number_of_integration_points = std::size_t{3};
    rElement.SetValuesOnIntegrationPoints(
        PK2_STRESS_VECTOR, std::vector<Vector>(number_of_integration_points, rStress), ProcessInfo{});
}

std::vector<ConstitutiveLaw::Pointer> GetConstitutiveLaws(Element& rElement, const ProcessInfo& rProcessInfo)
{
    std::vector<ConstitutiveLaw::Pointer> result;
    rElement.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, result, rProcessInfo);
    return result;
}
```

Add this test after `ApplyFinalStressesOfPreviousStageToInitialState_SetsInitialStressOfConstitutiveLaws`:

```cpp
KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_SubtractsTrussPrestressFromInitialStress,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    auto& r_element  = model_part.Elements()[1];
    r_element.GetProperties().SetValue(TRUSS_PRESTRESS_PK2, 0.5);
    SetStressesOnIntegrationPoints(r_element, UblasUtilities::CreateVector({1.0, 2.0, 3.0, 4.0}));

    const auto parameters = Parameters{R"({"model_part_name" : "MainModelPart"})"};
    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);
    process.ExecuteInitialize();
    r_element.Initialize(model_part.GetProcessInfo());
    process.ExecuteBeforeSolutionLoop();

    const auto constitutive_laws = GetConstitutiveLaws(r_element, model_part.GetProcessInfo());
    KRATOS_EXPECT_EQ(constitutive_laws.size(), 3);
    const auto expected_initial_stress = UblasUtilities::CreateVector({0.5, 2.0, 3.0, 4.0});
    for (const auto& p_constitutive_law : constitutive_laws) {
        KRATOS_EXPECT_VECTOR_NEAR(p_constitutive_law->GetInitialState().GetInitialStressVector(),
                                  expected_initial_stress, 1e-12)
    }
}
```

- [ ] **Step 2: Build and run to verify it fails**

Run: `kp b` then `bin\Release\test\KratosGeoMechanicsCoreTest.exe --gtest_filter=*ApplyFinalStressesOfPreviousStage*`
Expected: `ApplyFinalStressesOfPreviousStageToInitialState_SubtractsTrussPrestressFromInitialStress` FAILS (actual first component `1`, expected `0.5`); all other tests pass.

- [ ] **Step 3: Implement prestress removal**

In the process `.cpp`, directly above `namespace Kratos`, add:

```cpp
namespace
{

using namespace Kratos;

std::vector<Vector> CalculateStressesWithoutPrestress(Element& rElement, const ProcessInfo& rProcessInfo)
{
    std::vector<Vector> result;
    rElement.CalculateOnIntegrationPoints(PK2_STRESS_VECTOR, result, rProcessInfo);
    if (result.empty()) {
        rElement.CalculateOnIntegrationPoints(GEO_EFFECTIVE_TRACTION_VECTOR, result, rProcessInfo);
        return result;
    }

    // Truss elements add the prestress of their current properties on top of the constitutive law
    // stress, so it must not become part of the initial state
    if (const auto& r_properties = rElement.GetProperties(); r_properties.Has(TRUSS_PRESTRESS_PK2)) {
        for (auto& r_stress : result) {
            r_stress[0] -= r_properties[TRUSS_PRESTRESS_PK2];
        }
    }
    return result;
}

} // namespace

```

Replace `ExecuteInitialize` with:

```cpp
void ApplyFinalStressesOfPreviousStageToInitialState::ExecuteInitialize()
{
    for (const auto& r_model_part : mrModelParts) {
        for (auto& r_element : r_model_part.get().Elements()) {
            const auto stresses_on_integration_points =
                CalculateStressesWithoutPrestress(r_element, r_model_part.get().GetProcessInfo());
            std::vector<ConstitutiveLaw::Pointer> constitutive_laws;
            r_element.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws,
                                                   r_model_part.get().GetProcessInfo());

            CheckRetrievedElementData(constitutive_laws, stresses_on_integration_points, r_element.GetId());
            mStressesByElementId[r_element.GetId()] = stresses_on_integration_points;
        }
    }
}
```

- [ ] **Step 4: Build and run to verify all pass**

Run: `kp b` then `bin\Release\test\KratosGeoMechanicsCoreTest.exe --gtest_filter=*ApplyFinalStressesOfPreviousStage*`
Expected: all `ApplyFinalStressesOfPreviousStage*` tests PASS.

- [ ] **Step 5: Commit**

```powershell
git add applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.cpp applications/GeoMechanicsApplication/tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp
git commit -m "Remove truss prestress from stresses carried over to the next stage" -m "Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

### Task 2: Skip elements whose constitutive laws are not created yet

**Files:**
- Modify: `applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.cpp`
- Test: `applications/GeoMechanicsApplication/tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp`

**Interfaces:**
- Consumes: `CalculateStressesWithoutPrestress` (Task 1), test helper `GetConstitutiveLaws` (Task 1)
- Produces (anonymous namespace in the process `.cpp`): `std::vector<ConstitutiveLaw::Pointer> GetConstitutiveLaws(Element& rElement, const ProcessInfo& rProcessInfo)` and `bool HasUninitializedConstitutiveLaws(const std::vector<ConstitutiveLaw::Pointer>& rConstitutiveLaws)`

- [ ] **Step 1: Write the failing test**

Add after the test from Task 1:

```cpp
KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_SkipsElementsWithUninitializedConstitutiveLaws,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    auto& r_element  = model_part.Elements()[1];
    // Constitutive laws are only created when the element is initialized, which happens after ExecuteInitialize
    r_element.SetValuesOnIntegrationPoints(
        CONSTITUTIVE_LAW, std::vector<ConstitutiveLaw::Pointer>(3, nullptr), ProcessInfo{});

    const auto parameters = Parameters{R"({"model_part_name" : "MainModelPart"})"};
    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);
    process.ExecuteInitialize();
    r_element.Initialize(model_part.GetProcessInfo());
    process.ExecuteBeforeSolutionLoop();

    for (const auto& p_constitutive_law : GetConstitutiveLaws(r_element, model_part.GetProcessInfo())) {
        KRATOS_EXPECT_FALSE(p_constitutive_law->HasInitialState())
    }
}
```

- [ ] **Step 2: Build and run to verify it fails**

Run: `kp b` then `bin\Release\test\KratosGeoMechanicsCoreTest.exe --gtest_filter=*ApplyFinalStressesOfPreviousStage*`
Expected: `..._SkipsElementsWithUninitializedConstitutiveLaws` FAILS with an exception "The stress vectors on the integration points could not be retrieved for element 1".

- [ ] **Step 3: Implement skipping**

Add `#include <algorithm>` directly above `#include <vector>` in the process `.cpp`. In the anonymous namespace (after `CalculateStressesWithoutPrestress`) add:

```cpp
std::vector<ConstitutiveLaw::Pointer> GetConstitutiveLaws(Element& rElement, const ProcessInfo& rProcessInfo)
{
    std::vector<ConstitutiveLaw::Pointer> result;
    rElement.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, result, rProcessInfo);
    return result;
}

bool HasUninitializedConstitutiveLaws(const std::vector<ConstitutiveLaw::Pointer>& rConstitutiveLaws)
{
    return std::ranges::any_of(rConstitutiveLaws, [](const auto& rpConstitutiveLaw) {
        return rpConstitutiveLaw == nullptr;
    });
}
```

Replace `ExecuteInitialize` and `ExecuteBeforeSolutionLoop` with:

```cpp
void ApplyFinalStressesOfPreviousStageToInitialState::ExecuteInitialize()
{
    for (const auto& r_model_part : mrModelParts) {
        const auto& r_process_info = r_model_part.get().GetProcessInfo();
        for (auto& r_element : r_model_part.get().Elements()) {
            const auto constitutive_laws = GetConstitutiveLaws(r_element, r_process_info);
            // Constitutive laws are created when the elements are initialized, so null pointers mean
            // there is no previous stage to carry stresses over from. Computing stresses would
            // dereference them.
            if (HasUninitializedConstitutiveLaws(constitutive_laws)) continue;

            const auto stresses_on_integration_points =
                CalculateStressesWithoutPrestress(r_element, r_process_info);
            CheckRetrievedElementData(constitutive_laws, stresses_on_integration_points, r_element.GetId());
            mStressesByElementId[r_element.GetId()] = stresses_on_integration_points;
        }
    }
}

void ApplyFinalStressesOfPreviousStageToInitialState::ExecuteBeforeSolutionLoop()
{
    for (const auto& r_model_part : mrModelParts) {
        block_for_each(r_model_part.get().Elements(), [&r_model_part, this](Element& rElement) {
            const auto it = mStressesByElementId.find(rElement.GetId());
            if (it == mStressesByElementId.end()) return;

            const auto& r_stresses_on_integration_points = it->second;
            const auto constitutive_laws = GetConstitutiveLaws(rElement, r_model_part.get().GetProcessInfo());
            for (auto i = std::size_t{0}; i < constitutive_laws.size(); ++i) {
                auto p_initial_state = make_intrusive<InitialState>();
                p_initial_state->SetInitialStressVector(r_stresses_on_integration_points[i]);
                p_initial_state->SetInitialStrainVector(ZeroVector{constitutive_laws[i]->GetStrainSize()});
                constitutive_laws[i]->SetInitialState(p_initial_state);
                constitutive_laws[i]->InitializeMaterial(rElement.GetProperties(), rElement.GetGeometry(), {});
            }
        });
    }
    mStressesByElementId.clear();
}
```

- [ ] **Step 4: Build and run to verify all pass**

Run: `kp b` then `bin\Release\test\KratosGeoMechanicsCoreTest.exe --gtest_filter=*ApplyFinalStressesOfPreviousStage*`
Expected: all `ApplyFinalStressesOfPreviousStage*` tests PASS. This includes the existing `..._ThrowsInExecuteInitialize_WhenConstitutiveLawsCannotBeRetrieved`: an empty list has no null entries, so it still reaches `CheckRetrievedElementData`.

- [ ] **Step 5: Commit**

```powershell
git add applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.cpp applications/GeoMechanicsApplication/tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp
git commit -m "Skip elements without constitutive laws when carrying over stresses" -m "Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

### Task 3: Store final stresses at the end of a stage and use them in the next stage

**Files:**
- Modify: `applications/GeoMechanicsApplication/geo_mechanics_application_variables.h` (after line 126, `GEO_EFFECTIVE_TRACTION_VECTOR`)
- Modify: `applications/GeoMechanicsApplication/geo_mechanics_application_variables.cpp` (after line 123, `GEO_EFFECTIVE_TRACTION_VECTOR`)
- Modify: `applications/GeoMechanicsApplication/geo_mechanics_application.cpp` (after line 482, `KRATOS_REGISTER_VARIABLE(GEO_EFFECTIVE_TRACTION_VECTOR)`)
- Modify: `applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.h`
- Modify: `applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.cpp`
- Test: `applications/GeoMechanicsApplication/tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp`

**Interfaces:**
- Consumes: `CalculateStressesWithoutPrestress`, `GetConstitutiveLaws`, `HasUninitializedConstitutiveLaws` (Tasks 1-2); test helpers `SetStressesOnIntegrationPoints`, `GetConstitutiveLaws` (Task 1)
- Produces: variable `Variable<Matrix> GEO_STAGE_FINAL_STRESSES` (one row per integration point); `void ApplyFinalStressesOfPreviousStageToInitialState::ExecuteFinalize() override`

- [ ] **Step 1: Add the variable**

`geo_mechanics_application_variables.h`, after the `GEO_EFFECTIVE_TRACTION_VECTOR` line:

```cpp
KRATOS_DEFINE_APPLICATION_VARIABLE(GEO_MECHANICS_APPLICATION, Matrix, GEO_STAGE_FINAL_STRESSES)
```

`geo_mechanics_application_variables.cpp`, after the `GEO_EFFECTIVE_TRACTION_VECTOR` line:

```cpp
KRATOS_CREATE_VARIABLE(Matrix, GEO_STAGE_FINAL_STRESSES)
```

`geo_mechanics_application.cpp`, after `KRATOS_REGISTER_VARIABLE(GEO_EFFECTIVE_TRACTION_VECTOR)`:

```cpp
    KRATOS_REGISTER_VARIABLE(GEO_STAGE_FINAL_STRESSES)
```

- [ ] **Step 2: Write the failing tests**

Add after the test from Task 2:

```cpp
KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_UsesStressesStoredAtEndOfPreviousStage,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    auto& r_element  = model_part.Elements()[1];
    r_element.GetProperties().SetValue(TRUSS_PRESTRESS_PK2, 0.5);
    SetStressesOnIntegrationPoints(r_element, UblasUtilities::CreateVector({1.0, 2.0, 3.0, 4.0}));

    const auto parameters = Parameters{R"({"model_part_name" : "MainModelPart"})"};
    ApplyFinalStressesOfPreviousStageToInitialState previous_stage_process(model, parameters);
    previous_stage_process.ExecuteFinalize();

    // Reading the material properties of the next stage changes the stresses reported by the element
    r_element.GetProperties().SetValue(TRUSS_PRESTRESS_PK2, 2.0);
    SetStressesOnIntegrationPoints(r_element, UblasUtilities::CreateVector({10.0, 20.0, 30.0, 40.0}));

    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);
    process.ExecuteInitialize();
    r_element.Initialize(model_part.GetProcessInfo());
    process.ExecuteBeforeSolutionLoop();

    const auto constitutive_laws = GetConstitutiveLaws(r_element, model_part.GetProcessInfo());
    KRATOS_EXPECT_EQ(constitutive_laws.size(), 3);
    const auto expected_initial_stress = UblasUtilities::CreateVector({0.5, 2.0, 3.0, 4.0});
    for (const auto& p_constitutive_law : constitutive_laws) {
        KRATOS_EXPECT_VECTOR_NEAR(p_constitutive_law->GetInitialState().GetInitialStressVector(),
                                  expected_initial_stress, 1e-12)
    }
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_ErasesStoredStressesAfterApplyingThem,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    auto& r_element  = model_part.Elements()[1];
    SetStressesOnIntegrationPoints(r_element, UblasUtilities::CreateVector({1.0, 2.0, 3.0, 4.0}));

    const auto parameters = Parameters{R"({"model_part_name" : "MainModelPart"})"};
    ApplyFinalStressesOfPreviousStageToInitialState previous_stage_process(model, parameters);
    previous_stage_process.ExecuteFinalize();
    KRATOS_EXPECT_TRUE(r_element.Has(GEO_STAGE_FINAL_STRESSES))

    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);
    process.ExecuteInitialize();
    r_element.Initialize(model_part.GetProcessInfo());
    process.ExecuteBeforeSolutionLoop();

    KRATOS_EXPECT_FALSE(r_element.Has(GEO_STAGE_FINAL_STRESSES))
}
```

- [ ] **Step 3: Build and run to verify they fail**

Run: `kp b` then `bin\Release\test\KratosGeoMechanicsCoreTest.exe --gtest_filter=*ApplyFinalStressesOfPreviousStage*`
Expected: `..._UsesStressesStoredAtEndOfPreviousStage` FAILS (actual first component `8`, expected `0.5`). `..._ErasesStoredStressesAfterApplyingThem` FAILS on `r_element.Has(GEO_STAGE_FINAL_STRESSES)` is not true. `Process::ExecuteFinalize` is still the base-class no-op.

- [ ] **Step 4: Implement the snapshot**

Header: add the `ExecuteFinalize` declaration so the public block reads:

```cpp
    void                      ExecuteInitialize() override;
    void                      ExecuteBeforeSolutionLoop() override;
    void                      ExecuteFinalize() override;
    [[nodiscard]] std::string Info() const override;
```

Process `.cpp`, anonymous namespace (after `HasUninitializedConstitutiveLaws`):

```cpp
Matrix ToMatrix(const std::vector<Vector>& rVectors)
{
    Matrix result(rVectors.size(), rVectors.empty() ? 0 : rVectors.front().size());
    for (auto i = std::size_t{0}; i < rVectors.size(); ++i) {
        row(result, i) = rVectors[i];
    }
    return result;
}

std::vector<Vector> ToVectors(const Matrix& rMatrix)
{
    std::vector<Vector> result;
    result.reserve(rMatrix.size1());
    for (auto i = std::size_t{0}; i < rMatrix.size1(); ++i) {
        result.emplace_back(row(rMatrix, i));
    }
    return result;
}
```

Replace `ExecuteInitialize` and `ExecuteBeforeSolutionLoop` (the only change there is the added `Erase` line), and add `ExecuteFinalize` directly after `ExecuteBeforeSolutionLoop`:

```cpp
void ApplyFinalStressesOfPreviousStageToInitialState::ExecuteInitialize()
{
    for (const auto& r_model_part : mrModelParts) {
        const auto& r_process_info = r_model_part.get().GetProcessInfo();
        for (auto& r_element : r_model_part.get().Elements()) {
            const auto constitutive_laws = GetConstitutiveLaws(r_element, r_process_info);

            std::vector<Vector> stresses_on_integration_points;
            if (r_element.Has(GEO_STAGE_FINAL_STRESSES)) {
                // Stored by this process at the end of the previous stage, i.e. computed with the
                // material properties of that stage
                stresses_on_integration_points = ToVectors(r_element.GetValue(GEO_STAGE_FINAL_STRESSES));
            } else if (HasUninitializedConstitutiveLaws(constitutive_laws)) {
                // Constitutive laws are created when the elements are initialized, so null pointers
                // mean there is no previous stage to carry stresses over from. Computing stresses
                // would dereference them.
                continue;
            } else {
                stresses_on_integration_points = CalculateStressesWithoutPrestress(r_element, r_process_info);
            }

            CheckRetrievedElementData(constitutive_laws, stresses_on_integration_points, r_element.GetId());
            mStressesByElementId[r_element.GetId()] = stresses_on_integration_points;
        }
    }
}

void ApplyFinalStressesOfPreviousStageToInitialState::ExecuteBeforeSolutionLoop()
{
    for (const auto& r_model_part : mrModelParts) {
        block_for_each(r_model_part.get().Elements(), [&r_model_part, this](Element& rElement) {
            // Stored stresses are only valid for the stage directly after the one that stored them
            rElement.GetData().Erase(GEO_STAGE_FINAL_STRESSES);

            const auto it = mStressesByElementId.find(rElement.GetId());
            if (it == mStressesByElementId.end()) return;

            const auto& r_stresses_on_integration_points = it->second;
            const auto constitutive_laws = GetConstitutiveLaws(rElement, r_model_part.get().GetProcessInfo());
            for (auto i = std::size_t{0}; i < constitutive_laws.size(); ++i) {
                auto p_initial_state = make_intrusive<InitialState>();
                p_initial_state->SetInitialStressVector(r_stresses_on_integration_points[i]);
                p_initial_state->SetInitialStrainVector(ZeroVector{constitutive_laws[i]->GetStrainSize()});
                constitutive_laws[i]->SetInitialState(p_initial_state);
                constitutive_laws[i]->InitializeMaterial(rElement.GetProperties(), rElement.GetGeometry(), {});
            }
        });
    }
    mStressesByElementId.clear();
}

void ApplyFinalStressesOfPreviousStageToInitialState::ExecuteFinalize()
{
    for (const auto& r_model_part : mrModelParts) {
        const auto& r_process_info = r_model_part.get().GetProcessInfo();
        for (auto& r_element : r_model_part.get().Elements()) {
            const auto constitutive_laws = GetConstitutiveLaws(r_element, r_process_info);
            if (HasUninitializedConstitutiveLaws(constitutive_laws)) continue;

            const auto stresses_on_integration_points = CalculateStressesWithoutPrestress(r_element, r_process_info);
            CheckRetrievedElementData(constitutive_laws, stresses_on_integration_points, r_element.GetId());
            r_element.SetValue(GEO_STAGE_FINAL_STRESSES, ToMatrix(stresses_on_integration_points));
        }
    }
}
```

- [ ] **Step 5: Build and run to verify all pass**

Run: `kp b` then `bin\Release\test\KratosGeoMechanicsCoreTest.exe --gtest_filter=*ApplyFinalStressesOfPreviousStage*`
Expected: all `ApplyFinalStressesOfPreviousStage*` tests PASS.

- [ ] **Step 6: Commit**

```powershell
git add applications/GeoMechanicsApplication/geo_mechanics_application_variables.h applications/GeoMechanicsApplication/geo_mechanics_application_variables.cpp applications/GeoMechanicsApplication/geo_mechanics_application.cpp applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.h applications/GeoMechanicsApplication/custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.cpp applications/GeoMechanicsApplication/tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp
git commit -m "Store final stresses at the end of a stage for use in the next stage" -m "Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

### Task 4: Multi-stage truss integration test and documentation

**Files:**
- Create: `applications/GeoMechanicsApplication/tests/truss_with_prestress_between_stages/` (`truss_with_prestress_between_stages.mdpa`, `ProjectParameters_stage1.json`, `ProjectParameters_stage2.json`, `MaterialParameters_prestress_1e9.json`, `MaterialParameters_prestress_3e9.json`, `MaterialParameters_prestress_1e9_half_stiffness.json`)
- Create: `applications/GeoMechanicsApplication/tests/test_prestress_between_stages.py`
- Modify: `applications/GeoMechanicsApplication/tests/test_GeoMechanicsApplication.py` (import + `small_test_cases`)
- Modify: `applications/GeoMechanicsApplication/custom_processes/README.md:72-78`

**Interfaces:**
- Consumes: the full process behaviour from Tasks 1-3.

Physics:
- Setup: a truss of length 1 m and A = 1 m², fixed at x = 0, with a constant point load F = -1e10 N at x = 1 in both stages. Stage 2 uses `reset_totals: true` and already lists the process.
- Stage 1: `E1·ε1 + P1 = F`.
- Stage 2: starts from the carried-over initial stress `σ0 = E1·ε1 = F − P1`. This is computed with stage-1 parameters, either directly when E is unchanged or via the stored snapshot. Equilibrium `σ0 + E2·Δε + P2 = F` gives `Δε = (P1 − P2)/E2`, so the stage-2 displacement is `u_x(x) = Δε·x`.
- Consequences: unchanged prestress gives `Δε = 0`, and a change of only E (with the snapshot) also gives `Δε = 0`.

- [ ] **Step 1: Create the test case files**

Run from the repo root:

```powershell
$src = "applications\GeoMechanicsApplication\tests\truss_with_reset_totals"
$dst = "applications\GeoMechanicsApplication\tests\truss_with_prestress_between_stages"
New-Item -ItemType Directory $dst | Out-Null
Copy-Item "$src\truss_with_reset_totals.mdpa" "$dst\truss_with_prestress_between_stages.mdpa"
foreach ($i in 1, 2) {
    (Get-Content "$src\ProjectParameters_stage$i.json") -replace 'truss_with_reset_totals', 'truss_with_prestress_between_stages' |
        Set-Content "$dst\ProjectParameters_stage$i.json"
}
```

Create `MaterialParameters_prestress_1e9.json` in that folder:

```json
{
   "properties": [{
      "model_part_name":         "PorousDomain.Truss-auto-1",
      "properties_id":           1,
      "Material": {
          "constitutive_law": {
              "name"             :  "KratosMultiphysics.StructuralMechanicsApplication.TrussConstitutiveLaw"
          },
          "Variables": {
              "YOUNG_MODULUS"       :  2069.0e8,
              "POISSON_RATIO"       :  0.29,
              "DENSITY"             :  7850.0,
              "CROSS_AREA"          :  1.0,
              "TRUSS_PRESTRESS_PK2" :  1.0e9
         },
         "Tables": {}
      }
   }]
}
```

Create `MaterialParameters_prestress_3e9.json`: identical, but with `"TRUSS_PRESTRESS_PK2" :  3.0e9`.

Create `MaterialParameters_prestress_1e9_half_stiffness.json`: identical to `MaterialParameters_prestress_1e9.json`, but with `"YOUNG_MODULUS"       :  1034.5e8`.

- [ ] **Step 2: Write the integration test**

Create `applications/GeoMechanicsApplication/tests/test_prestress_between_stages.py`:

```python
import os

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis as analysis
import test_helper

APPLY_FINAL_STRESSES_PROCESS = """{
    "python_module" : "apply_final_stresses_of_previous_stage_to_initial_state",
    "kratos_module" : "KratosMultiphysics.GeoMechanicsApplication",
    "process_name"  : "ApplyFinalStressesOfPreviousStageToInitialState",
    "Parameters"    : {
        "model_part_name": "PorousDomain.Truss-auto-1"
    }
}"""


class KratosGeoMechanicsPrestressBetweenStagesTests(KratosUnittest.TestCase):
    """
    A truss (L = 1 m, A = 1 m2) is fixed at x = 0 and loaded by a constant axial point load at x = 1
    in two stages. Displacements are reset at the start of stage 2, and
    ApplyFinalStressesOfPreviousStageToInitialState carries the stresses of stage 1 over to stage 2.
    Since TRUSS_PRESTRESS_PK2 is the prestress in force in the current stage, the stage-2 strain
    increment is (P_1 - P_2) / E_2.
    """

    young_modulus = 2069.0e8

    def _run_two_stages(self, stage_1_materials, stage_2_materials, carry_over_from_stage_1=False):
        project_path = test_helper.get_file_path("truss_with_prestress_between_stages")
        stage_parameters = []
        for stage_nr, materials_filename in enumerate([stage_1_materials, stage_2_materials], start=1):
            with open(os.path.join(project_path, f"ProjectParameters_stage{stage_nr}.json"), "r") as parameter_file:
                parameters = Kratos.Parameters(parameter_file.read())
            parameters["solver_settings"]["material_import_settings"]["materials_filename"].SetString(materials_filename)
            stage_parameters.append(parameters)

        if carry_over_from_stage_1:
            stage_parameters[0]["processes"]["constraints_process_list"].Append(
                Kratos.Parameters(APPLY_FINAL_STRESSES_PROCESS))

        model = Kratos.Model()
        cwd = os.getcwd()
        os.chdir(project_path)
        try:
            for parameters in stage_parameters:
                stage = analysis.GeoMechanicsAnalysis(model, parameters)
                stage.Run()
        finally:
            os.chdir(cwd)

        return test_helper.get_displacement(stage), test_helper.get_nodal_coordinates(stage)

    def _assert_stage_2_displacements(self, displacements, coordinates, expected_strain_increment):
        for node_index, (displacement, coordinate) in enumerate(zip(displacements, coordinates)):
            self.assertAlmostEqual(displacement[0], expected_strain_increment * coordinate[0],
                                   msg=f"u_x at node {node_index + 1}")

    def test_unchanged_prestress_is_not_applied_twice(self):
        displacements, coordinates = self._run_two_stages("MaterialParameters_prestress_1e9.json",
                                                          "MaterialParameters_prestress_1e9.json")

        self._assert_stage_2_displacements(displacements, coordinates, expected_strain_increment=0.0)

    def test_changed_prestress_replaces_prestress_of_previous_stage(self):
        prestress_stage_1 = 1.0e9
        prestress_stage_2 = 3.0e9

        displacements, coordinates = self._run_two_stages("MaterialParameters_prestress_1e9.json",
                                                          "MaterialParameters_prestress_3e9.json")

        self._assert_stage_2_displacements(displacements, coordinates,
                                           expected_strain_increment=(prestress_stage_1 - prestress_stage_2) / self.young_modulus)

    def test_changed_young_modulus_keeps_stresses_of_previous_stage(self):
        displacements, coordinates = self._run_two_stages("MaterialParameters_prestress_1e9.json",
                                                          "MaterialParameters_prestress_1e9_half_stiffness.json",
                                                          carry_over_from_stage_1=True)

        self._assert_stage_2_displacements(displacements, coordinates, expected_strain_increment=0.0)


if __name__ == '__main__':
    KratosUnittest.main()
```

Register it in `test_GeoMechanicsApplication.py`. Add the import directly after `from test_reset_totals import KratosGeoMechanicsResetTotalsTests`:

```python
from test_prestress_between_stages import KratosGeoMechanicsPrestressBetweenStagesTests
```

In `small_test_cases`, add it directly after `KratosGeoMechanicsResetTotalsTests,`:

```python
                        KratosGeoMechanicsPrestressBetweenStagesTests,
```

- [ ] **Step 3: Update the documentation**

In `applications/GeoMechanicsApplication/custom_processes/README.md`, replace the section from `## Apply Final Stresses Of Previous Stage To Initial State Process` up to (not including) `## $K_0$ procedure process` with:

```markdown
## Apply Final Stresses Of Previous Stage To Initial State Process
The `ApplyFinalStressesOfPreviousStageToInitialState` process carries the stresses at the end of the previous stage over to the current stage, by setting them as the initial stresses (`InitialState`) of the constitutive laws. It is typically applied to structural and interface elements in combination with `"reset_totals": true`, such that the displacements of the current stage are relative to the start of that stage, while the stress state is preserved.

### Prestress of truss elements
Truss and cable elements add the `TRUSS_PRESTRESS_PK2` of their current material properties on top of the stress computed by the constitutive law. The process removes this prestress from the stresses it carries over. Therefore, `TRUSS_PRESTRESS_PK2` always denotes the prestress that is in force in the current stage: keeping the value unchanged keeps the prestress, changing it replaces the prestress of the previous stage, and setting it to zero removes it.

### Material parameters that change between stages
By default, the stresses are retrieved at the start of the current stage, after the material parameters of the current stage have been read. Elements that compute their stresses on demand (such as truss elements) then evaluate the state of the previous stage with the material parameters of the current stage. When material parameters (e.g. `YOUNG_MODULUS`) change between stages, also add the process to the previous stage. The process then stores the final stresses at the end of that stage on the elements (`GEO_STAGE_FINAL_STRESSES`), and the process in the next stage uses those stored stresses. Elements whose constitutive laws have not been created yet (i.e. in the first stage) are skipped.

### Requirements
For this process to work, the following requirements have to be met:
1. The elements in the model part that the process is applied to should have an implementation for `CalculateOnIntegrationPoints` that calculates the PK2_STRESS_VECTOR as well as an overload of `CalculateOnIntegrationPoints` that returns a list of ConstitutiveLaw::Pointer objects for each integration point.
2. The ConstitutiveLaw used in the elements this process is applied to should use the `InitialState` to apply the initial stresses to the calculated stresses.

```

- [ ] **Step 4: Build and run the tests**

Run: `kp b` then `kp t`
Expected: all GeoMechanics C++ and Python tests PASS, including the three tests of `KratosGeoMechanicsPrestressBetweenStagesTests`.
Without Tasks 1-3, the first two tests would fail with stage-2 displacements `-P1/E·x` and `-P2/E·x` (prestress counted twice), and the third would crash in stage 1 on a null constitutive law.

- [ ] **Step 5: Commit**

```powershell
git add applications/GeoMechanicsApplication/tests/truss_with_prestress_between_stages applications/GeoMechanicsApplication/tests/test_prestress_between_stages.py applications/GeoMechanicsApplication/tests/test_GeoMechanicsApplication.py applications/GeoMechanicsApplication/custom_processes/README.md
git commit -m "Add multi-stage truss prestress test and document the process" -m "Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```
