import KratosMultiphysics
from KratosMultiphysics.StructuralMechanicsApplication.verification_config_validation import Schema_Validation
from KratosMultiphysics.StructuralMechanicsApplication.structural_components.structural_component_factory import CreateStructuralComponent
from KratosMultiphysics.StructuralMechanicsApplication.verification_methods.verification_method_factory import CreateVerificationMethod

def Factory(settings: KratosMultiphysics.Parameters, model: KratosMultiphysics.Model) -> KratosMultiphysics.Process:
    if not isinstance(settings, KratosMultiphysics.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return StructuralVerificationProcess(model, settings["Parameters"])

class StructuralVerificationProcess(KratosMultiphysics.Process):
    """Runs verification methods on structural components and stores the reserve factors."""

    def __init__(self, model: KratosMultiphysics.Model, settings: KratosMultiphysics.Parameters):
        super().__init__()
        Schema_Validation(settings)
        self.model_part = model.GetModelPart("Structure")
        self.component_definitions = settings["Structural_Components"]
        self.evaluations = []
        self.results = {}

    def ExecuteBeforeSolutionLoop(self):
        for definition in self.component_definitions.values():
            component = CreateStructuralComponent(self.model_part, definition)
            methods = [CreateVerificationMethod(name, settings) for name, settings in definition["analysis_methods"].items()]

            evaluations = []
            for method in methods:
                for target in component.GetVerificationTargets(method):
                    method.CheckCompatibility(target)
                    evaluations.append((method, target))
            component.Initialize()
            self.evaluations.append((component, evaluations))

    def ExecuteFinalizeSolutionStep(self):
        #LinearLoadCombinationStage: This function is called after each combination (can be used to collect data over loadcases)
        self.results = {}
        for component, evaluations in self.evaluations:
            component.PrepareAnalysis()
            for method, target in evaluations:
                if target is component:
                    result_name = component.name
                else:
                    result_name = f"{component.name}.{target.name}"

                self.results[(result_name, method.name)] = method.Evaluate(target)

    def ExecuteFinalize(self):
        #LinearLoadCombinationStage: This function is called after all combinations in that stage have been processed
        pass

    def GetReserveFactors(self) -> dict[str, float]:
        """Fixed keys '<component>.<method>'; inf if not applicable, never NaN."""
        return {f"{component_name}.{method_name}": result.value
                for (component_name, method_name), result in self.results.items()}
