"""What a structure's stress is measured with when Kratos carries it into the next stage.
A process of the deck's own, for two Kratos limitations. One part of it is TEMPORARY: the
prestress (see "Removing the prestress part" below).

This file is not imported by this application. The exporter copies it, unchanged, into
every deck that needs it, as `kratos_gui_carried_stress.py`
(`core.kratos.deck_files.CARRIED_STRESS_NAME`). Kratos then runs it as a user-defined
process, with the Python that Kratos is installed for. So it imports Kratos and nothing
from this application, and the server never imports it.

The problem
-----------
At the start of every stage, GeoMechanics resets DISPLACEMENT to zero. A structural
element computes its strain from DISPLACEMENT, so it only keeps its stress in the next
stage through `ApplyFinalStressesOfPreviousStageToInitialState`. In its
`ExecuteInitialize`, that process does not read back the stress each element ended the
stage with: it evaluates it again (`PK2_STRESS_VECTOR`, or an interface's
`GEO_EFFECTIVE_TRACTION_VECTOR`) from the displacement of the stage before. Its
`ExecuteBeforeSolutionLoop` then gives that stress to the element's new constitutive law
as its initial stress.

The evaluation reads the element's `Properties` as they are at that moment, and by then
Kratos has read the new stage's materials file into them. Two things go wrong:

*   **A structure of another material.** A beam's and a truss's laws are total
    (`N = EA·ε + N₀`, `M = EI·κ + M₀`), and an interface's traction is `t₀ + K·δ` from
    the stage's start, because `UPwInterfaceElement` never finalises its law. Evaluated
    with the new stage's stiffness, the stress carried is not the one the stage ended
    with, and a stage that changes nothing else moves. In the staged excavation of
    `tests/models/excavation.py`, a wall made twice as stiff moved the model 0.36 mm and
    raised the wall's moment by 11 %; an interface made twice as stiff, or a soil whose
    interfaces take their stiffness from it, moved it about 5 mm. The soil itself is not
    affected: its element keeps its own stress and gives it to the new law.
*   **A prestressed anchor (TEMPORARY).** An anchor is a `LinearTrussElement`. Its
    `PK2_STRESS_VECTOR` includes the prestress (`TRUSS_PRESTRESS_PK2`), because the
    element adds the property to the stress its law computes. The element also adds the
    property to its internal force. When the stress is carried with it, the prestress
    becomes part of the law's initial stress, and the element then adds it again: each
    stage after the anchor's installation added the full prestress to it once more, and
    moved the wall 0.28 mm in a stage that changed nothing.

What this process does
----------------------
It gives each part's properties, for as long as Kratos' process measures the stress,
the values that the stress the stage ended with is measured with: the previous stage's
stiffness for a structure the stage makes of another material, and a prestress of zero
for a prestressed anchor. The exporter writes these values ("values", by part and by
variable name), and only those that differ from the ones the stage reads.

Kratos' process measures the stresses in `ExecuteInitialize`. This process comes directly
before it in the same process list:

*   `ExecuteInitialize` gives the properties the values, so the stress that Kratos stores
    is the one the stage ended with.
*   `ExecuteBeforeSolutionLoop` sets the stage's own values back, after the stresses are
    stored and before anything is solved.

The order matters. The exporter writes this process directly before
`ApplyFinalStressesOfPreviousStageToInitialState` in the same list
(`core.kratos.parameters._auxiliary`). Kratos runs the `ExecuteInitialize` of every
process in list order, then initialises the solver, then runs the
`ExecuteBeforeSolutionLoop` of every process in list order. So the stage's values are
back before Kratos' process initialises each new law again in its own
`ExecuteBeforeSolutionLoop`: a law that keeps a copy of its properties, such as the
Coulomb interface law, keeps the stage's own.

Between the two calls, the solver initialises its elements, which clone their laws (and
an interface's retention law) from the properties. That is why the exporter never gives
this process a retention variable, only the stiffness variables the stress is measured
with (`core.kratos.writer.MEASURED_WITH`). A strength is not one of them: the Coulomb
interface law that measures the stress keeps a copy of the strengths it started the
stage with.

Why not a copy of Kratos' process that stores the stresses it should? Kratos' Python
interface has no `InitialState`, so only C++ code can set the initial stress.

Removing the prestress part
---------------------------
When Kratos counts the prestress once, `test_kratos_still_counts_the_prestress_twice` in
`tests/kratos/test_live_prestress.py` fails. Then delete these:

*   `_Deck.prestressed` in `core/kratos/writer.py`, and `Stage.prestressed` with the
    prestress it adds to the values in `core/kratos/parameters.py`;
*   the tests that check these.

Anchors then are measured as every other structure is.

Removing the rest
-----------------
When Kratos stores the stress each element ended the stage with instead of evaluating it
again, `test_kratos_still_measures_the_carried_stress_with_the_new_material` in
`tests/kratos/test_live_stage_materials.py` fails. Then delete this file,
`CARRIED_STRESS_*` in `core/kratos/deck_files.py`, `Stage.measured_with` and
`_measure_carried_stress` in `core/kratos/parameters.py`, `_measured_with` in
`core/kratos/writer.py`, and the tests that check them.
"""

import KratosMultiphysics as Kratos
# Registers the structural variables by name, the prestress among them.
import KratosMultiphysics.StructuralMechanicsApplication  # noqa: F401


def Factory(settings, model):
    if not isinstance(settings, Kratos.Parameters):
        raise TypeError("expected input shall be a Parameters object, encapsulating a json string")
    return MeasureCarriedStress(model, settings["Parameters"])


class MeasureCarriedStress(Kratos.Process):
    """Gives the properties of the parts in "values" the values given there, while
    `ApplyFinalStressesOfPreviousStageToInitialState` measures their stresses, and sets
    each one back afterwards. See the module docstring."""

    def __init__(self, model, parameters):
        super().__init__()
        parameters.ValidateAndAssignDefaults(Kratos.Parameters("""{
            "model_part_name_list": [],
            "values": {}
        }"""))
        values = parameters["values"]
        self._values = [
            (model[name], [(Kratos.KratosGlobals.GetVariable(variable),
                            values[name][variable].GetDouble())
                           for variable in values[name].keys()])
            for name in values.keys()]
        self._swapped = []

    def ExecuteInitialize(self):
        """Give each part's properties the values to measure the stress with. Kratos'
        process comes next in the list and stores the stresses measured with them."""
        seen = set()
        for model_part, values in self._values:
            for element in model_part.Elements:
                properties = element.Properties
                if properties.Id in seen:
                    continue
                seen.add(properties.Id)
                for variable, value in values:
                    if not properties.Has(variable):
                        continue
                    own = properties.GetValue(variable)
                    if own != value:
                        self._swapped.append((properties, variable, own))
                        properties.SetValue(variable, value)

    def ExecuteBeforeSolutionLoop(self):
        """Set each value back to the stage's own. The stresses are stored by now, and
        nothing is solved yet."""
        for properties, variable, own in self._swapped:
            properties.SetValue(variable, own)
        self._swapped = []
