#!/usr/bin/env bash
# Proves the runtime image works end to end: tool versions, a ready
# environment receipt, one tiny docking and one short GROMACS energy
# minimization, both through the audited runners. The CPU image docks with
# AutoDock Vina under the cpu-fallback profile; the GPU image docks with GNINA
# and runs GROMACS on the GPU under the container-gpu profile. The molecules
# are synthetic and carry no scientific meaning.
set -euo pipefail

if [[ "${XORBIT_VARIANT:-cpu}" == "gpu" ]]; then
	PROFILE="container-gpu"
	ENGINE="gnina"
else
	PROFILE="cpu-fallback"
	ENGINE="vina"
fi

OUT="${1:-$(mktemp -d /tmp/xorbit-smoke.XXXXXX)}"
mkdir -p "$OUT"
cd "$OUT"

echo "== tool versions =="
gmx --version | grep -m1 "GROMACS version"
vina --version
obabel -V
acpype --version | grep -m1 ACPYPE
mkdssp --version 2>&1 | head -n1
gmx_MMPBSA --version | tail -n1
if [[ "$PROFILE" == "container-gpu" ]]; then
	gnina --version
	gmx --version | grep -m1 "GPU support"
	nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
fi

echo "== environment receipt ($PROFILE) =="
xorbit environment verify --profile "$PROFILE" --output-dir "$OUT/environment" >/dev/null
python - "$OUT/environment/environment_receipt.json" <<'PY'
import json, sys
receipt = json.load(open(sys.argv[1]))
print("ready:", receipt["ready"], "| warnings:", receipt["warnings"])
print("runtime image:", receipt["report"]["runtime_image"])
sys.exit(0 if receipt["ready"] is True and receipt["report"]["runtime_image"]["detected"] else 1)
PY

echo "== receptor preparation into the audit chain =="
obabel -:"CC(N)C(=O)NCC(=O)NC(C)C(=O)O" --gen3d -opdb -O receptor.pdb >/dev/null 2>&1
obabel -:"CCO" --gen3d -opdbqt -O ligand.pdbqt >/dev/null 2>&1
xorbit receptor-prep inventory --receptor receptor.pdb --output "$OUT/prep/inventory.json" >/dev/null
chain="$(python - "$OUT/prep/inventory.json" <<'PY'
import json, sys
print(json.load(open(sys.argv[1]))["chains"][0]["chain"])
PY
)"
xorbit receptor-prep plan --inventory "$OUT/prep/inventory.json" \
	--environment-receipt "$OUT/environment/environment_receipt.json" \
	--keep-chains "$chain" --protonation-ph 7.4 --output "$OUT/prep/plan.json" >/dev/null
xorbit receptor-prep execute --plan "$OUT/prep/plan.json" \
	--output-dir "$OUT/prep/prepared" --output "$OUT/prep/receipt.json" >/dev/null
xorbit receptor-prep verify --receipt "$OUT/prep/receipt.json" >/dev/null
receptor="$OUT/prep/prepared/receptor.pdbqt"

echo "== tiny $ENGINE docking through the audited runner, two seeds =="
center="$(python - "$receptor" <<'PY'
import sys
xyz = [tuple(float(line[c:c + 8]) for c in (30, 38, 46)) for line in open(sys.argv[1]) if line.startswith(("ATOM", "HETATM"))]
print(",".join(f"{sum(axis) / len(xyz):.3f}" for axis in zip(*xyz)))
PY
)"
xorbit dock run --backend "$ENGINE" --profile "$PROFILE" \
	--receptor "$receptor" --ligand ligand.pdbqt \
	--receptor-preparation "$OUT/prep/receipt.json" \
	--center "$center" --size 16,16,16 --seed 7 --replicates 2 \
	--environment-receipt "$OUT/environment/environment_receipt.json" \
	--output-dir "$OUT/docking" >/dev/null
python - "$OUT/docking/docking_manifest.json" <<'PY'
import json, sys
manifest = json.load(open(sys.argv[1]))
agreement = manifest["reproducibility"]
print("replicates:", agreement["completed"], "of", agreement["replicates"], "| seeds:", agreement["seeds"])
print("receptor preparation bound:", bool(manifest["receptor_preparation"]))
sys.exit(0 if agreement["completed"] == 2 and manifest["receptor_preparation"] else 1)
PY
python - "$OUT/docking/ranked_poses.json" <<'PY'
import json, sys
data = json.load(open(sys.argv[1]))
poses = data["poses"] if isinstance(data, dict) else data
print("poses:", len(poses), "| scores:", sorted(poses[0]["scores"]) if poses else [])
sys.exit(0 if poses else 1)
PY

echo "== GROMACS energy minimization through the audited grompp and run steps =="
# A small water box. The run manifest is written by hand here because this
# test checks the runtime only; real projects get it from `xorbit md-run prepare`.
mkdir -p "$OUT/md"
cd "$OUT/md"
gmx solvate -cs spc216.gro -box 2 2 2 -o water.gro >/dev/null 2>&1
cat >topol.top <<TOP
#include "oplsaa.ff/forcefield.itp"
#include "oplsaa.ff/spce.itp"

[ system ]
XORBIT smoke-test water box

[ molecules ]
SOL $(($(sed -n 2p water.gro) / 3))
TOP
cat >em.mdp <<'MDP'
integrator    = steep
nsteps        = 50
emtol         = 100
cutoff-scheme = Verlet
coulombtype   = PME
rcoulomb      = 0.9
rvdw          = 0.9
MDP
python - "$OUT" "$PROFILE" <<'PY'
import json, pathlib, sys
out = pathlib.Path(sys.argv[1])
(out / "md" / "md_run_manifest.json").write_text(json.dumps({
    "schema_version": "1.0",
    "artifact_type": "md_run_manifest",
    "work_dir": str(out / "md"),
    "duration_plan": {"profile": sys.argv[2]},
    "environment_receipt": {"path": str(out / "environment" / "environment_receipt.json"), "ready": True},
    "stages": {},
}, indent=2) + "\n")
PY
xorbit md-run plan-stage --stage em --deffnm em --profile "$PROFILE" --threads 2 --output em_stage_plan.json >/dev/null
xorbit md-run plan-grompp --manifest md_run_manifest.json --stage-plan em_stage_plan.json \
	--mdp em.mdp --topology topol.top --coordinate water.gro --maxwarn 0 --output em_grompp_plan.json >/dev/null
xorbit md-run grompp --plan em_grompp_plan.json --manifest md_run_manifest.json --stage-plan em_stage_plan.json \
	--mdp em.mdp --topology topol.top --coordinate water.gro --output em_grompp_receipt.json >/dev/null
xorbit md-run run --manifest md_run_manifest.json --stage-plan em_stage_plan.json --output md_run_manifest.json >/dev/null
python - md_run_manifest.json em_grompp_receipt.json <<'PY'
import json, sys
stage = json.load(open(sys.argv[1]))["stages"]["em"]
grompp = json.load(open(sys.argv[2]))
print("grompp:", grompp["status"], "with", grompp["gromacs_executable"])
print("em:", stage["status"], "| artifacts:", sorted(stage["artifacts"]))
print("mdrun:", " ".join(stage["command"]))
sys.exit(0 if grompp["status"] == stage["status"] == "completed" else 1)
PY

echo "== figure with provenance (matplotlib, SciPy and fonts in the image) =="
# Arial metrics, so a figure from the image matches one made outside it.
ls /usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf
# Synthetic series: this step checks that the plotting stack renders and that a
# figure carries a fingerprint, not that the numbers mean anything.
cd "$OUT"
python - distance.xvg <<'PY'
import math, sys
rows = "".join(f"{i * 10:g} {1.2 + 0.1 * math.sin(i / 7):.4f}\n" for i in range(200))
open(sys.argv[1], "w").write('@    xaxis  label "Time (ps)"\n' + rows)
PY
xorbit md-plot advanced-geometry --sys1-dist distance.xvg --metric-name "Smoke-test distance" \
	--output "$OUT/figure" --formats png --stamp >/dev/null
xorbit md-plot verify --figure "$OUT/figure.png" >/dev/null
python - "$OUT/figure.png" <<'PY'
import sys
from PIL import Image
with Image.open(sys.argv[1]) as image:
    font = image.info.get("Software", "")
    print("figure:", image.size[0], "x", image.size[1], "|", font)
    print("fingerprint:", image.info.get("xorbit-data-sha256", "")[:16])
sys.exit(0 if image.info.get("xorbit-data-sha256") else 1)
PY

echo "== MCP server =="
xorbit mcp --self-check

echo "XORBIT smoke test passed. Outputs: $OUT"
