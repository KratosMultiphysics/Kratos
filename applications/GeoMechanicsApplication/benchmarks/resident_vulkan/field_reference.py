"""Time one full archived Area IV study using the local Kratos build."""

import argparse
import json
import os
import sys
from functools import partial
from pathlib import Path
from time import perf_counter

import KratosMultiphysics as KM


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("law", choices=["SS", "SSC", "CC", "MCC"])
    parser.add_argument("study", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[4]
    os.environ.update(
        ROOT=str(root), K=str(root), G="applications/GeoMechanicsApplication"
    )
    sys.path.insert(0, str(args.study.resolve()))
    args.output.mkdir(exist_ok=True, parents=True)
    os.chdir(args.output)
    KM.ParallelUtilities.SetNumThreads(args.threads)
    if args.law.startswith("S"):
        import ska

        ska.solve = partial(ska.solve, threads=args.threads)
        start = perf_counter()
        steps = ska.run(law=args.law)
    else:
        import p1

        start = perf_counter()
        site = p1.AreaIV(args.law, threads=args.threads)
        steps = p1.solve(site, site.stages(45 * p1.YEAR))
    elapsed = perf_counter() - start
    workers = KM.ParallelUtilities.GetNumThreads()
    if workers != args.threads:
        raise RuntimeError("Incorrect OpenMP allocation")
    result = {
        "law": args.law,
        "threads": workers,
        "elapsed_s": elapsed,
        "accepted": len(steps),
    }
    Path(f"{args.law}.json").write_text(json.dumps(result) + "\n")
    print("RESULT", result, flush=True)


if __name__ == "__main__":
    main()
