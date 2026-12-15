"""Validate the entire 20261213 export before writing portable scientific records."""
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np


def read_host(folder, count):
    names = {"properties.json", "conformers.csv"} | {
        f"conformer-{i}.xyz" for i in range(1, count+1)}
    manifest = (folder/"records.sha256").read_text().splitlines()
    hashes = {name: digest for digest, name in (line.split() for line in manifest)}
    if set(hashes) != names or len(manifest) != len(names):
        raise ValueError(f"Incomplete manifest for {folder.name}")
    files = {name: (folder/name).read_bytes() for name in names}
    for name, blob in files.items():
        if hashlib.sha256(blob).hexdigest() != hashes[name]:
            raise ValueError(f"Checksum mismatch for {folder/name}")
    src = json.loads(files["properties.json"])
    rows = list(csv.DictReader(files["conformers.csv"].decode().splitlines()))
    if src["host"] != folder.name or len(rows) != count or len(src["records"]) != count:
        raise ValueError("Unexpected host or group count")
    result = {k: src[k] for k in ("host", "geometry_method", "property_method")}
    result["source_sha256"] = hashes
    result["records"] = []
    for i, (row, r) in enumerate(zip(rows, src["records"]), 1):
        if int(row["group"]) != i or r["group"] != i or not r["minimum_mode_cm_inverse"] > 0:
            raise ValueError("Invalid group order or minimum")
        mu = r.get("dipole_D", r.get("dipole_vector_D"))
        alpha = r.get("polarizability_bohr3", r.get("polarizability_xyz_bohr3"))
        atoms = r["fit_atoms"]
        xyz = files[f"conformer-{i}.xyz"].decode().splitlines()
        lines = [line.split() for line in xyz[2:] if line.strip()]
        if int(xyz[0]) != len(atoms) or [a["element"] for a in atoms] != [p[0] for p in lines]:
            raise ValueError("XYZ mismatch")
        coords = np.array([a["xyz_A"] for a in atoms])
        charges = [a["chelpg_e"] for a in atoms]
        np.testing.assert_allclose(coords, np.array([p[1:] for p in lines], float), atol=1e-6)
        np.testing.assert_allclose(sum(charges), 0, atol=1e-5)
        np.testing.assert_allclose(np.linalg.norm(mu), float(row["dipole_magnitude_D"]), atol=1e-8)
        np.testing.assert_allclose(np.trace(alpha)/3, float(row["polarizability_isotropic_bohr3"]))
        np.testing.assert_allclose(r["E_Eh"], float(row["E_Eh"]), atol=1e-9, rtol=0)
        result["records"].append(dict(group=i, E_Eh=r["E_Eh"], dipole_D=mu,
            polarizability_bohr3=alpha, minimum_mode_cm_inverse=r["minimum_mode_cm_inverse"],
            atoms_xyz_A_chelpg_e=[[a["element"], *a["xyz_A"], q] for a,q in zip(atoms,charges)]))
    return result


if __name__ == "__main__":
    root = Path(sys.argv[1])
    hosts = [read_host(root/name, count) for name, count in (("CBP",2),("mCP",2),("DPEPO",9))]
    target = Path(__file__).resolve().parents[1]/"host_data"/"gas_phase_baseline_20261213"
    target.mkdir(parents=True, exist_ok=True)
    for host in hosts:
        # Keep each group on one line and omit cluster paths and job metadata.
        records = host.pop("records")
        data = json.dumps(host, indent=2)[:-2] + ',\n  "records": [\n    '
        data += ',\n    '.join(json.dumps(r, allow_nan=False) for r in records)
        (target/(host["host"]+".json")).write_text(data + '\n  ]\n}\n')
