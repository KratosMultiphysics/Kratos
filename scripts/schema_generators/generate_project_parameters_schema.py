#!/usr/bin/env python3
"""Generate schemas/project_parameters.json: the root schema for ProjectParameters.json.

This is the fixed, hand-written root document (no class discovery): it wires
the modular files together by referencing 'solvers.json' for the
'solver_settings' block and 'processes.json' for every process group.
"""

import sys

import common

# Process groups recognised by the standard Kratos AnalysisStage.
KNOWN_PROCESS_GROUPS = [
    "BoundaryConditions",
    "Constraints",
    "LoadingConditions",
    "Meshing",
    "OtherProcesses",
    "Output",
    "Reorder",
    "Settings",
]


def build_document():
    process_array = {
        "type": "array",
        "items": {"$ref": "processes.json"},
        "default": [],
    }
    return {
        "$schema": common.DRAFT_2020_12,
        "$id": "project_parameters.json",
        "type": "object",
        "required": ["problem_data", "solver_settings"],
        "properties": {
            "problem_data": {
                "type": "object",
                "required": ["start_time", "end_time"],
                "properties": {
                    "problem_name": {"type": "string"},
                    "start_time": {
                        "type": ["number", "string"],
                        "description": "Start time of the analysis (a string is interpreted as a date).",
                    },
                    "end_time": {
                        "type": ["number", "string"],
                        "description": "End time of the analysis (a string is interpreted as a date).",
                    },
                },
                "description": "Basic data defining the analysis time interval.",
            },
            "echo_level": {
                "type": "integer",
                "default": 0,
                "minimum": 0,
                "description": "Global echo level forwarded to the solver.",
            },
            "solver_settings": {
                "$ref": "solvers.json",
                "description": "The solver settings, validated against the schema of the selected solver_type.",
            },
            "processes": {
                "type": "object",
                "properties": {group: dict(process_array) for group in KNOWN_PROCESS_GROUPS},
                "additionalProperties": process_array,
                "description": "Groups of processes to be executed by the analysis.",
            },
        },
    }


def main():
    args = common.parse_args(__doc__)  # --apps is accepted but has no effect here
    common.write_json(args.output_dir, "project_parameters.json", build_document())


if __name__ == "__main__":
    main()
