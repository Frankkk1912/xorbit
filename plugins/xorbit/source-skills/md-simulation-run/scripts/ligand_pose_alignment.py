#!/usr/bin/env python3
"""Rigidly align complete ligand GRO coordinates to a named-atom docking pose.

The fit is a least-squares superposition over every heavy atom the two files
share by name, so no single atom decides where the ligand ends up.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path


class AlignmentError(ValueError):
    pass


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def scale(a, s):
    return [x * s for x in a]


def norm(a):
    return math.sqrt(dot(a, a))


def sha(path: Path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pdbqt_atoms(path: Path):
    atoms = {}
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            name, xyz = (
                line[12:16].strip(),
                [float(line[30:38]), float(line[38:46]), float(line[46:54])],
            )
        except ValueError:
            fields = line.split()
            name, xyz = fields[2], list(map(float, fields[6:9]))
        if name in atoms:
            raise AlignmentError(f"Duplicate docking atom name: {name}")
        atoms[name] = scale(xyz, 0.1)  # Angstrom to nm
    return atoms


def gro_atoms(path: Path):
    lines = path.read_text().splitlines()
    if len(lines) < 3:
        raise AlignmentError("GRO file is incomplete.")
    try:
        count = int(lines[1].strip())
    except ValueError as exc:
        raise AlignmentError("GRO atom count is invalid.") from exc
    if len(lines) < count + 3:
        raise AlignmentError("GRO atom records are incomplete.")
    atoms = []
    for line in lines[2 : 2 + count]:
        try:
            atom = {
                "resnr": int(line[:5]),
                "resid": line[5:10].strip(),
                "name": line[10:15].strip(),
                "nr": int(line[15:20]),
                "xyz": [float(line[20:28]), float(line[28:36]), float(line[36:44])],
            }
        except ValueError as exc:
            raise AlignmentError(f"Invalid GRO atom record: {line}") from exc
        atoms.append(atom)
    return lines[0], atoms, lines[2 + count]


def centroid(points):
    return scale([sum(point[axis] for point in points) for axis in range(3)], 1 / len(points))


def symmetric_eigen(matrix):
    """Eigenvalues and eigenvectors of a small symmetric matrix (cyclic Jacobi)."""
    size = len(matrix)
    a = [row[:] for row in matrix]
    vectors = [[1.0 if row == column else 0.0 for column in range(size)] for row in range(size)]
    for _ in range(100):
        off = sum(a[row][column] ** 2 for row in range(size) for column in range(row + 1, size))
        if off < 1e-30:
            break
        for p in range(size):
            for q in range(p + 1, size):
                if abs(a[p][q]) < 1e-300:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = (1 if theta >= 0 else -1) / (abs(theta) + math.sqrt(theta * theta + 1))
                c = 1 / math.sqrt(t * t + 1)
                s = t * c
                for k in range(size):
                    a[k][p], a[k][q] = c * a[k][p] - s * a[k][q], s * a[k][p] + c * a[k][q]
                for k in range(size):
                    a[p][k], a[q][k] = c * a[p][k] - s * a[q][k], s * a[p][k] + c * a[q][k]
                for k in range(size):
                    vectors[k][p], vectors[k][q] = (
                        c * vectors[k][p] - s * vectors[k][q],
                        s * vectors[k][p] + c * vectors[k][q],
                    )
    order = sorted(range(size), key=lambda index: a[index][index], reverse=True)
    return [a[index][index] for index in order], [[vectors[row][index] for row in range(size)] for index in order]


def rigid_fit(source, target):
    """Least-squares rotation and translation taking `source` onto `target`.

    Horn's closed-form quaternion solution over every mapped atom. It always
    returns a proper rotation (never a mirror image) and, unlike a frame built
    from three atoms, spreads coordinate error over the whole ligand.
    """
    source_center, target_center = centroid(source), centroid(target)
    s = [[0.0] * 3 for _ in range(3)]
    for point, image in zip(source, target):
        a, b = sub(point, source_center), sub(image, target_center)
        for row in range(3):
            for column in range(3):
                s[row][column] += a[row] * b[column]
    (sxx, sxy, sxz), (syx, syy, syz), (szx, szy, szz) = s
    n = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ]
    values, vectors = symmetric_eigen(n)
    spread = sum(dot(sub(point, source_center), sub(point, source_center)) for point in source)
    if spread < 1e-12 or values[0] - values[1] < 1e-9 * spread:
        raise AlignmentError(
            "Mapped heavy atoms are collinear or duplicated; they do not fix the ligand orientation."
        )
    q0, qx, qy, qz = vectors[0]
    rotation = [
        [q0 * q0 + qx * qx - qy * qy - qz * qz, 2 * (qx * qy - q0 * qz), 2 * (qx * qz + q0 * qy)],
        [2 * (qy * qx + q0 * qz), q0 * q0 - qx * qx + qy * qy - qz * qz, 2 * (qy * qz - q0 * qx)],
        [2 * (qz * qx - q0 * qy), 2 * (qz * qy + q0 * qx), q0 * q0 - qx * qx - qy * qy + qz * qz],
    ]

    def move(point):
        delta = sub(point, source_center)
        return add(target_center, [dot(row, delta) for row in rotation])

    return move


def is_heavy(name: str) -> bool:
    return not name.upper().startswith("H")


def align_pose_to_gro(pose: Path, ligand_gro: Path, output: Path):
    dock = pdbqt_atoms(pose)
    title, atoms, box = gro_atoms(ligand_gro)
    gro = {atom["name"]: atom["xyz"] for atom in atoms}
    if len(gro) != len(atoms):
        raise AlignmentError("Ligand GRO atom names are not unique.")
    shared = [name for name in gro if name in dock and is_heavy(name)]
    if len(shared) < 3:
        raise AlignmentError(
            "At least three shared non-hydrogen atom names are required."
        )
    move = rigid_fit([gro[name] for name in shared], [dock[name] for name in shared])
    for atom in atoms:
        atom["xyz"] = move(atom["xyz"])
    placed = {atom["name"]: atom["xyz"] for atom in atoms}
    deviations = [norm(sub(placed[name], dock[name])) for name in shared]
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(
        title
        + "\n"
        + str(len(atoms))
        + "\n"
        + "".join(
            f"{a['resnr']:5d}{a['resid']:<5}{a['name']:>5}{a['nr']:5d}{a['xyz'][0]:8.3f}{a['xyz'][1]:8.3f}{a['xyz'][2]:8.3f}\n"
            for a in atoms
        )
        + box
        + "\n"
    )
    return {
        "method": "least-squares rigid fit over all mapped heavy atoms (Horn quaternion)",
        "mapped_heavy_atoms": shared,
        "unmapped_heavy_atoms": {
            "ligand_gro": [name for name in gro if is_heavy(name) and name not in dock],
            "pose": [name for name in dock if is_heavy(name) and name not in gro],
        },
        "heavy_atom_rmsd_nm": math.sqrt(sum(value * value for value in deviations) / len(deviations)),
        "max_heavy_atom_deviation_nm": max(deviations),
        "pose": {"path": str(pose.resolve()), "sha256": sha(pose)},
        "source": {"path": str(ligand_gro.resolve()), "sha256": sha(ligand_gro)},
        "coordinates": {"path": str(output.resolve()), "sha256": sha(output)},
    }


RMSD_LIMIT_NM = 0.01
CONFORMER_HINT = (
    "A rigid fit can move and turn the ligand but cannot change its torsions. The parameterized "
    "coordinates have a different conformation from the docked pose (or the atom names do not "
    "refer to the same atoms). Build the ligand topology from the docked pose's conformation, "
    "then align again."
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pose", type=Path, required=True)
    parser.add_argument("--ligand-gro", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    try:
        data = align_pose_to_gro(args.pose, args.ligand_gro, args.output)
    except AlignmentError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        raise SystemExit(1)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(data, indent=2) + "\n")
    if data["heavy_atom_rmsd_nm"] > RMSD_LIMIT_NM:
        print(
            f"Warning: heavy-atom RMSD after the fit is {data['heavy_atom_rmsd_nm']:.4f} nm "
            f"(limit {RMSD_LIMIT_NM} nm), so assembly will refuse this alignment. {CONFORMER_HINT}",
            file=sys.stderr,
        )
    print(f"Success! Data written to: {args.report}")


if __name__ == "__main__":
    main()
