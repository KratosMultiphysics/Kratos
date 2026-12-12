import argparse
import atexit
import sys


def _clean_up_api_object(api_object):
    del api_object


def _ignore(value):
    pass


def run_flow_analysis(
    working_dir,
    project_parameters_filename,
    critical_head_boundary_model_part_name,
    *,
    critical_head_range=(0.0, 0.0, 0.0),
    report_progress=_ignore,
    report_textual_progress=_ignore,
) -> int:
    """Run DGeoFlow with an optional (minimum, maximum, step) head search.

    A zero step disables the search. The callbacks receive progress fractions
    and head-level messages, respectively.
    """
    import KratosMultiphysics.GeoMechanicsApplication as GeoMechanicsApplication

    minimum, maximum, step = critical_head_range
    if step != 0.0 and minimum + step <= minimum:
        raise ValueError("The critical head step must advance the head level.")
    critical_head_info = GeoMechanicsApplication.KratosExecuteCriticalHeadInfo(
        minimum, maximum, step
    )

    do_not_cancel = lambda: False
    callbacks = GeoMechanicsApplication.KratosExecuteCallBackFunctions(
        _ignore, report_progress, report_textual_progress, do_not_cancel
    )

    flow_api = GeoMechanicsApplication.CustomWorkflowFactory.CreateKratosGeoFlow()
    atexit.register(_clean_up_api_object, flow_api)
    return flow_api.ExecuteFlowAnalysis(
        working_dir,
        project_parameters_filename,
        critical_head_info,
        critical_head_boundary_model_part_name,
        callbacks,
    )


def _main() -> int:
    parser = argparse.ArgumentParser(
        description="Run GeoMechanics backward erosion piping analysis"
    )
    parser.add_argument(
        "project_parameters_filename",
        metavar="PROJECT_PARAMETERS_FILENAME",
        help="'ProjectParameters.json' filename",
    )
    parser.add_argument(
        "-w", "--working-dir", help="working directory of the analysis run", default="."
    )
    parser.add_argument(
        "--critical-head-boundary-model-part-name",
        help="Model part name of the critical head boundary; may be empty",
        default="",
    )

    args = parser.parse_args()

    return run_flow_analysis(
        args.working_dir,
        args.project_parameters_filename,
        args.critical_head_boundary_model_part_name,
    )


if __name__ == "__main__":
    sys.exit(_main())
