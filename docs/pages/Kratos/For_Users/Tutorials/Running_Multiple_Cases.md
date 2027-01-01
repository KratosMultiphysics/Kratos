---
title: Running multiple cases with one MainKratos.py
keywords: parametric study, subprocess, timeout
tags: [MainKratos.py, Python, multiple cases]
sidebar: kratos_for_users
summary:
---

A crash in one simulation can stop a whole parameter study if all cases share a Python process. This driver runs independent cases one at a time. If a case crashes or takes too long, the driver records the result and starts the next case.

## Set up the cases

Use one `MainKratos.py` that reads `ProjectParameters.json` from the current working directory, as in [Kratos Input Files and IO](Kratos_Input_Files_And_Io.html#21-mainkratospy). Put each case's inputs in a separate directory. For example, you can use the same mesh with different loads.

```text
study/
    MainKratos.py
    run_cases.py
    case_1/
        ProjectParameters.json
        mesh.mdpa
    case_2/
        ProjectParameters.json
        mesh.mdpa
```

Include any other required files, such as materials, in each case directory. Use paths relative to that directory for inputs and outputs. Then both cases can write to `VTK_Output`, for example, without overwriting each other's results.

## Run the cases in order

Save the following driver as `run_cases.py`. Adjust the case names and the time limit per case to suit your study.

```python
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parent
timeout_seconds = 3600

with (root / "results.txt").open("w", encoding="utf-8") as results:
    for name in ("case_1", "case_2"):
        case = root / name
        try:
            with (case / "run.log").open("w") as log:
                run = subprocess.run(
                    [sys.executable, "-u", root / "MainKratos.py"],
                    cwd=case,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    timeout=timeout_seconds,
                )
            status = f"exit {run.returncode}"
        except subprocess.TimeoutExpired:
            status = "timeout"
        except OSError as error:
            status = f"could not start ({error})"
        print(name, status, file=results, flush=True)
```

Run the driver from `study` in the Python environment you use for Kratos.

```sh
python run_cases.py
```

`sys.executable` selects the same Python interpreter as the driver. `cwd` sets the working directory for each case. The driver saves standard output and errors in each case's `run.log` and records the exit code in `study/results.txt`. Each run replaces these logs and the results file.

If a case exceeds the time limit, `subprocess.run` kills the child process and waits for it to exit. The driver then records `timeout` and continues. This example assumes a single process per case.

An exit code of `0` means the script finished normally. A solver can report non-convergence as a warning and still exit with `0`. If your study requires convergence, make `MainKratos.py` report a failed step with a nonzero exit code. For the structural example, you can override `SolveSolutionStep` in a subclass of `StructuralMechanicsAnalysis` and raise an exception if `super().SolveSolutionStep()` returns `False`.

## Check that the second case runs

Start with two copies of a working case in fresh directories. Temporarily rename `case_1/ProjectParameters.json` and run the driver. With the linked `MainKratos.py`, you should see these two lines in `results.txt`.

```text
case_1 exit 1
case_2 exit 0
```

Check that `case_1/run.log` reports the missing file and that `case_2` contains its own simulation output, such as `VTK_Output` if VTK output is enabled. Restore the first input file before running the study again.
