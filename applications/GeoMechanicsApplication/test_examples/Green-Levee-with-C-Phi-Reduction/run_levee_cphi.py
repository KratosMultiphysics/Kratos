import argparse
import importlib
import json
from pathlib import Path
import re
import tempfile

import KratosMultiphysics as Kratos
from KratosMultiphysics.project import Project


_NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
_TRIAL = re.compile(
    rf"Try a c-phi reduction factor ({_NUMBER}) \(safety factor ({_NUMBER})\)"
    rf" Previous reduction = ({_NUMBER}) Reduction increment = ({_NUMBER})"
)
_REACHED = re.compile(rf"Reached safety factor so far = ({_NUMBER})")
_FINAL = re.compile(rf"Final safety factor = ({_NUMBER})")
_PROJECT_PARAMETERS_FILES = {
    "pre-cphi-stages": "pre-cphi-stages.json",
    "cphi-stage": "../common/cphi-stage.json",
}


def read_cphi_results(log_path):
    """Read reported C-Phi factors; numbers have the precision of the Kratos log."""
    events = []
    with open(log_path, "r", encoding="utf-8") as log_file:
        for line in log_file:
            if "ApplyCPhiReductionProces" not in line:
                continue
            trial = _TRIAL.search(line)
            reached = _REACHED.search(line)
            final = _FINAL.search(line)
            if trial:
                reduction, safety, previous, increment = map(float, trial.groups())
                events.append({
                    "type": "trial",
                    "reduction_factor": reduction,
                    "safety_factor": safety,
                    "previous_reduction_factor": previous,
                    "reduction_increment": increment,
                })
            elif reached:
                events.append({"type": "reached", "safety_factor": float(reached[1])})
            elif final:
                events.append({"type": "final", "safety_factor": float(final[1])})
    return events


def run_with_cphi_capture(run):
    """Run a simulation and save its Kratos log and reported C-Phi events."""
    output_dir = Path(tempfile.mkdtemp(prefix="cphi_run_", dir=".")).resolve()
    log_path = output_dir / "kratos.log"
    results_path = output_dir / "cphi_results.json"
    print(f"C-Phi Kratos log: {log_path}", flush=True)
    print(f"C-Phi results: {results_path}", flush=True)

    log_output = Kratos.FileLoggerOutput(str(log_path))
    log_output.SetSeverity(Kratos.Logger.Severity.INFO)
    Kratos.Logger.AddOutput(log_output)
    completed = False
    try:
        run()
        completed = True
    finally:
        Kratos.Logger.Flush()
        Kratos.Logger.RemoveOutput(log_output)
        del log_output
        events = read_cphi_results(log_path)
        results = {"run_completed": completed, "events": events}
        with open(results_path, "w", encoding="utf-8") as results_file:
            json.dump(results, results_file, indent=2)
            results_file.write("\n")
    return results


def _has_cphi_process(settings):
    stages = settings["stages"]
    execution_list = settings["orchestrator"]["settings"].get(
        "execution_list", list(stages)
    )
    for stage_name in execution_list:
        processes = stages[stage_name].get("stage_settings", {}).get("processes", {})
        for process_list in processes.values():
            if any(
                process.get("python_module") == "apply_c_phi_reduction_process"
                for process in process_list
            ):
                return True
    return False


def run_project(stage):
    """Run the project and return C-Phi results, or None if no reduction is configured."""
    parameters_file = _PROJECT_PARAMETERS_FILES[stage]
    with open(parameters_file, "r", encoding="utf-8") as parameter_file:
        project_parameters = Kratos.Parameters(parameter_file.read())

    capture_cphi = _has_cphi_process(json.loads(project_parameters.PrettyPrintJsonString()))
    project = Project(project_parameters)

    orchestrator_reg_entry = Kratos.Registry[
        project.GetSettings()["orchestrator"]["name"].GetString()
    ]
    orchestrator_module = importlib.import_module(orchestrator_reg_entry["ModuleName"])
    orchestrator_class = getattr(
        orchestrator_module, orchestrator_reg_entry["ClassName"]
    )
    orchestrator_instance = orchestrator_class(project)
    if capture_cphi:
        return run_with_cphi_capture(orchestrator_instance.Run)
    orchestrator_instance.Run()
    return None


def _main():
    parser = argparse.ArgumentParser(description="Run a Kratos multistage project.")
    parser.add_argument(
        "stage",
        choices=("pre-cphi-stages", "cphi-stage"),
        help="Select the project settings file.",
    )
    args = parser.parse_args()
    run_project(args.stage)


if __name__ == "__main__":
    _main()
