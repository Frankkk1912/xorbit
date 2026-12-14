#!/usr/bin/env bash
# Proves the runtime image works end to end: tool versions, a ready
# environment receipt, and one tiny AutoDock Vina docking through the audited
# runner. The molecules are synthetic and carry no scientific meaning.
set -euo pipefail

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

echo "== environment receipt (cpu-fallback) =="
xorbit environment verify --profile cpu-fallback --output-dir "$OUT/environment" >/dev/null
python - "$OUT/environment/environment_receipt.json" <<'PY'
import json, sys
receipt = json.load(open(sys.argv[1]))
print("ready:", receipt["ready"], "| warnings:", receipt["warnings"])
print("runtime image:", receipt["report"]["runtime_image"])
sys.exit(0 if receipt["ready"] is True and receipt["report"]["runtime_image"]["detected"] else 1)
PY

echo "== tiny Vina docking through the audited runner =="
obabel -:"CC(N)C(=O)NCC(=O)NC(C)C(=O)O" --gen3d -opdb -O receptor.pdb >/dev/null 2>&1
obabel receptor.pdb -xr -opdbqt -O receptor.pdbqt >/dev/null 2>&1
obabel -:"CCO" --gen3d -opdbqt -O ligand.pdbqt >/dev/null 2>&1
center="$(python - <<'PY'
xyz = [tuple(float(line[c:c + 8]) for c in (30, 38, 46)) for line in open("receptor.pdbqt") if line.startswith(("ATOM", "HETATM"))]
print(",".join(f"{sum(axis) / len(xyz):.3f}" for axis in zip(*xyz)))
PY
)"
xorbit dock run --backend vina --profile cpu-fallback \
	--receptor receptor.pdbqt --ligand ligand.pdbqt \
	--center "$center" --size 16,16,16 --seed 7 \
	--environment-receipt "$OUT/environment/environment_receipt.json" \
	--output-dir "$OUT/docking" >/dev/null
python - "$OUT/docking/ranked_poses.json" <<'PY'
import json, sys
data = json.load(open(sys.argv[1]))
poses = data["poses"] if isinstance(data, dict) else data
print("poses:", len(poses))
sys.exit(0 if poses else 1)
PY

echo "XORBIT smoke test passed. Outputs: $OUT"
