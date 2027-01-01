import os
import KratosMultiphysics
import KratosMultiphysics.LinearSolversApplication
import KratosMultiphysics.FluidDynamicsApplication
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.PoromechanicsApplication

from KratosMultiphysics.PoromechanicsApplication.poromechanics_analysis import PoromechanicsAnalysis

if __name__ == "__main__":
    case_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(case_dir)

    with open("ProjectParameters.json", "r") as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    model = KratosMultiphysics.Model()
    simulation = PoromechanicsAnalysis(model, parameters)
    simulation.Run()
