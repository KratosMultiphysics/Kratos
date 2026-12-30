#!/usr/bin/env bash
# Recreate Vulkan inputs using the existing local study directories.
set -euo pipefail
out="${1:?supply an output folder}"
mkdir -p "$out"
out="$(cd "$out" && pwd)"
cd "$(dirname "$0")"
root="$(cd ../../../.. && pwd)"
work="${STUDY_DIR:-$root/output/resident}"
python="${KRATOS_PYTHON:-$root/build/soil-python}"
soft="${SOFT_SOIL_STUDY:?set the Soft Soil study directory}"
cam="${CAM_CLAY_STUDY:?set the Cam Clay study directory}"
export OMP_NUM_THREADS=1
mkdir -p "$out/inputs" "$out/controls" "$out/fine"
bash export_geometry.sh "$out"
bash export_geometry.sh "$out" hardening
"$python" specimens.py "$out/inputs"
"$python" hardening_paths.py "$out" --loads
python3 field_cases.py "$out/inputs" --soft-study "$soft" --cam-study "$cam"
python3 cases.py texas "$work/n9.in" "$out/inputs/n9.json" --stations "$work/stations.txt"
for n in 10 12; do
    src="$work/diagnostic/graded/n$n-outer8"
    # Reuse the station coordinates alone. No response enters the model.
    awk -F, 'NR>1{print $1}' "$src-kratos.csv" >"$out/hs/graded$n-stations.txt"
    python3 cases.py texas "$src.in" "$out/inputs/g$n.json" --stations "$out/hs/graded$n-stations.txt"
    python3 cases.py texas "$work/diagnostic/n$n.in" "$out/controls/n$n.json"
done
for n in 1 2 3 4 5 6 8; do
    python3 cases.py singapore ../resident_section/cards.in "$out/inputs/sg$n.json" --divisions "$n"
done
python3 cases.py singapore ../resident_section/cards.in "$out/fine/sgfine.json" --divisions 8 --max-spacing 0.5
python3 cases.py singapore ../resident_section/cards.in "$out/controls/hs1.json" --model hs
python3 - "$out" <<'PY'
import json,sys
from pathlib import Path
folder=Path(sys.argv[1])
for name in ("n10","n12","hs1"):
    path=folder/"controls"/(name+".json")
    case=json.loads(path.read_text())
    for material in case["materials"].values():
        if material["law"].startswith("hardening_soil"):
            material["max_substeps"]=64
    path.write_text(json.dumps(case,separators=(",",":"))+"\n")
for name,absolute,relative in [("medium",2.e-5,1.5e-5),("fine",2.e-6,1.5e-6),("strict",1.e-8,1.e-7)]:
    d=json.loads((folder/"inputs/n9.json").read_text())
    for stage in d["stages"]:
        stage.update(absolute_tolerance=absolute,relative_tolerance=relative)
    (folder/"controls"/f"n9-{name}.json").write_text(json.dumps(d,separators=(",",":"))+"\n")
PY
