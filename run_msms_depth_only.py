#!/usr/bin/env python3
"""
Compute triangulated Connolly surface residue depth (all-atom mean and C-alpha)
via MSMS (1.50 A probe) for candidate phosphorylation sites on Drosophila Atg8a (Q9W2S2).
"""

import os
import sys
import json
import shutil
import urllib.request
from Bio.PDB import PDBParser, ResidueDepth

PDB_FILE = "AF-Q9W2S2-F1.pdb"

if not os.path.isfile(PDB_FILE):
    url = "https://alphafold.ebi.ac.uk/files/AF-Q9W2S2-F1-model_v4.pdb"
    print(f"Downloading {PDB_FILE} from AlphaFold DB...")
    urllib.request.urlretrieve(url, PDB_FILE)

msms_path = shutil.which("msms")
if msms_path is None:
    sys.exit(
        "ERROR: 'msms' executable not found in PATH.\n"
        "Install it via: conda install -y -c bioconda -c conda-forge msms"
    )

CANDIDATE_SITES = [53, 56, 87, 88, 90, 93, 110]

parser = PDBParser(QUIET=True)
structure = parser.get_structure("AF_Q9W2S2_F1", PDB_FILE)
model = structure[0]
chain = next(model.get_chains())

# Native MSMS Residue Depth (1.50 A Connolly surface probe)
rd = ResidueDepth(model, msms_exec=msms_path)

print(f"\nInput PDB    : {PDB_FILE} (Chain {chain.id})")
print(f"MSMS Binary  : {msms_path}")
print("Depth Engine : MSMS (Bio.PDB.ResidueDepth, 1.50 A probe)\n")

header = f"{'Site':<8} | {'Mean Depth (A)':>14} | {'CA Depth (A)':>12}"
print(header)
print("-" * len(header))

results = []
for res in chain:
    if res.id[0] != " " or res.id[1] not in CANDIDATE_SITES:
        continue

    resnum = res.id[1]
    resname = res.get_resname().strip()
    mean_depth, ca_depth = rd[(chain.id, res.id)]
    label = f"{resname.capitalize()}{resnum}"

    print(f"{label:<8} | {mean_depth:14.2f} | {ca_depth:12.2f}")

    results.append({
        "site": label,
        "resnum": resnum,
        "resname": resname,
        "mean_depth_A": round(float(mean_depth), 2),
        "ca_depth_A": round(float(ca_depth), 2),
    })

out_json = "AF-Q9W2S2-F1_7sites_msms_depth.json"
with open(out_json, "w") as f:
    json.dump(results, f, indent=2)

print(f"\nSaved MSMS depth results to {out_json}")
