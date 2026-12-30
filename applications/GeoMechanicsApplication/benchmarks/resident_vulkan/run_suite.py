"""Run the selected resident FEM solver and check each result after completion."""

import argparse
import csv
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

from checks import CASES, PRIMARY, check, require


def load(path):
    return json.loads(path.read_text())


def solve(executable, root, out, tag, bits, batch, refine, device, repeat, cpu=False):
    stem = out / f"{tag}-{bits}-{repeat}"
    source = root / "inputs" / (tag + ".json")
    target = stem.with_suffix(".json")
    command = [
        str(executable),
        str(source),
        str(target),
        str(bits),
        str(batch),
        str(refine),
    ]
    if cpu:
        command = [
            str(executable / f"cpu{bits}" / "fem_cpu"),
            str(source),
            str(target),
            str(refine),
        ]
    elif device:
        command.append(device)
    log_path = stem.with_suffix(".log")
    # Keep progress visible during long validation runs, including a stopped solve.
    with log_path.open("w") as stream:
        start = time.perf_counter()
        proc = subprocess.run(
            command, stdout=stream, stderr=subprocess.STDOUT, check=False
        )
        process = time.perf_counter() - start
    log = log_path.read_text()
    require(proc.returncode == 0, f"Solver exited {proc.returncode}. See {log_path}")
    require(
        "VUID-" not in log and "Validation Error" not in log,
        f"Vulkan validation failed. See {log_path}",
    )
    line = next(s for s in log.splitlines() if s.startswith("RESULT "))
    measured = float(re.search(r"\btotal=(\S+)", line).group(1))
    result = load(target)
    require(result["precision"] == bits, "Requested precision was unavailable")
    require(
        result["buffer_bytes"] <= 24000000000, "Application allocation cap exceeded"
    )
    if cpu:
        require(
            result["device"] == "OpenMP CPU" and result["workers"] >= 1,
            "Unexpected CPU backend",
        )
    else:
        require(
            0 < result["input_scalar_bytes"] < result["input_bytes"]
            and result["input_scalar_bytes"] % (bits // 8) == 0,
            "Invalid packed scalar input size",
        )
        require(
            result["status_bytes"] == 4 * (result["polls"] + 1),
            "Unexpected synchronization traffic",
        )
        require(
            result["result_bytes"] + result["status_bytes"] == result["read_bytes"],
            "Mismatched read accounting",
        )
        require(
            result["transfer_submissions"]
            == (0 if result["memory"] == "unified" else 3),
            "Unexpected transfer submissions",
        )
        if result.get("backend") == "cuda":
            require(result["polls"] == 1, "CUDA must complete in one solve graph")
    # The solver never receives the comparison targets.
    errors = check(tag, load(source), result, load(root / "targets" / (tag + ".json")))
    row = {
        "case": tag,
        "bits": bits,
        "run": repeat,
        "total_s": measured,
        "process_s": process,
    }
    if cpu:
        row["workers"] = result["workers"]
    else:
        for key in (
            "polls",
            "input_bytes",
            "input_scalar_bytes",
            "status_bytes",
            "result_bytes",
            "read_bytes",
            "transfer_submissions",
        ):
            row[key] = result[key]
    for key in (
        "device",
        "memory",
        "linear_solver",
        "equations",
        "elements",
        "completed",
        "accepted",
        "newton",
        "retries",
        "evaluations",
        "buffer_bytes",
        "iterations_s",
        "solve_s",
    ):
        row[key] = result[key]
    row.update({"timing_" + key: value for key, value in result["timing_s"].items()})
    row.update(errors)
    return row


def write_results(out, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with (out / "verified.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parent,
        help="contains inputs/ and targets/",
    )
    parser.add_argument("--bits", nargs="+", type=int, choices=(32, 64), default=[32])
    parser.add_argument(
        "--cases", nargs="+", choices=CASES, help="default is all cases"
    )
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument(
        "--repeat-primary",
        type=int,
        default=1,
        help="minimum repetitions on primary cases",
    )
    parser.add_argument(
        "--cpu",
        action="store_true",
        help="Use the CPU executables in the specified build directory",
    )
    parser.add_argument("--device", default="")
    parser.add_argument("--batch", type=int, default=8)
    parser.add_argument("--refinements", type=int, default=2)
    args = parser.parse_args()
    if args.cpu:
        if args.device:
            parser.error("The CPU backend has no Vulkan device selector")
        os.environ.setdefault("OMP_NUM_THREADS", str(os.cpu_count() or 1))
        os.environ.setdefault("OMP_DYNAMIC", "FALSE")
        os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
        os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    out = args.output.resolve()
    if args.repeat < 1 or args.repeat_primary < 1:
        parser.error("Repetitions must be positive")
    if out.exists() and any(out.iterdir()):
        parser.error("Use an empty results directory to keep runs separate")
    out.mkdir(exist_ok=True, parents=True)
    rows = []
    failures = []
    for bits in args.bits:
        for run in range(1, 1 + max(args.repeat, args.repeat_primary)):
            for tag in args.cases or CASES:
                if run > args.repeat and (
                    tag not in PRIMARY or run > args.repeat_primary
                ):
                    continue
                try:
                    row = solve(
                        args.executable.resolve(),
                        args.root.resolve(),
                        out,
                        tag,
                        bits,
                        args.batch,
                        args.refinements,
                        args.device,
                        run,
                        args.cpu,
                    )
                    rows.append(row)
                    print(
                        f"PASS {tag} FP{bits} run {run} in {row['total_s']:.6f} s",
                        flush=True,
                    )
                    write_results(out, rows)
                except (
                    OSError,
                    ValueError,
                    KeyError,
                    IndexError,
                    TypeError,
                    StopIteration,
                ) as err:
                    msg = f"FAIL {tag} FP{bits} run {run}. {err}"
                    failures.append(msg)
                    print(msg, file=sys.stderr, flush=True)
                    (out / "failures.log").write_text("\n".join(failures) + "\n")
    print(f"Verified {len(rows)} runs with {len(failures)} failures.")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
