#!/usr/bin/env python3
"""
Compute Shrake-Rupley SASA and Tien et al. (2013) relative SASA (rSASA)
for candidate phosphorylation sites on monomeric Drosophila Atg8a (Q9W2S2).
"""

import os
import json
import urllib.request
from Bio.PDB import PDBParser, SASA

PDB_FILE = "AF-Q9W2S2-F1.pdb"

if not os.path.isfile(PDB_FILE):
    url = "https://alphafold.ebi.ac.uk/files/AF-Q9W2S2-F1-model_v4.pdb"
    print(f"Downloading {PDB_FILE} from AlphaFold DB...")
    urllib.request.urlretrieve(url, PDB_FILE)

CANDIDATE_SITES = [53, 56, 87, 88, 90, 93, 110]

# Theoretical maximum SASA (Angstrom^2) from Tien et al. (2013) PLoS ONE
TIEN_MAX_SASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}

parser = PDBParser(QUIET=True)
structure = parser.get_structure("AF_Q9W2S2_F1", PDB_FILE)
model = structure[0]
chain = next(model.get_chains())

# Shrake-Rupley SASA (1.40 A probe radius, 960 sphere points)
sr = SASA.ShrakeRupley(probe_radius=1.40, n_points=960)
sr.compute(model, level="R")

print(f"\nInput PDB : {PDB_FILE} (Chain {chain.id})")
print("Engine    : Shrake-Rupley SASA (1.40 A probe)\n")

header = f"{'Site':<8} | {'SASA (A^2)':>10} | {'SASA (nm^2)':>11} | {'rSASA':>7} | {'Exposure Class'}"
print(header)
print("-" * len(header))

results = []
for res in chain:
    if res.id[0] != " " or res.id[1] not in CANDIDATE_SITES:
        continue

    resnum = res.id[1]
    resname = res.get_resname().strip()
    sasa_a2 = float(res.sasa)
    sasa_nm2 = sasa_a2 / 100.0
    rsasa = sasa_a2 / TIEN_MAX_SASA.get(resname, 160.0)

    if rsasa >= 0.50:
        exp_class = "Highly Exposed (Surface)"
    elif rsasa >= 0.25:
        exp_class = "Partially Exposed"
    else:
        exp_class = "Buried"

    label = f"{resname.capitalize()}{resnum}"
    print(f"{label:<8} | {sasa_a2:10.2f} | {sasa_nm2:11.3f} | {rsasa:7.3f} | {exp_class}")

    results.append({
        "site": label,
        "resnum": resnum,
        "resname": resname,
        "sasa_A2": round(sasa_a2, 2),
        "sasa_nm2": round(sasa_nm2, 4),
        "rsasa": round(rsasa, 3),
        "exposure_class": exp_class,
    })

out_json = "AF-Q9W2S2-F1_7sites_sasa.json"
with open(out_json, "w") as f:
    json.dump(results, f, indent=2)

print(f"\nSaved SASA results to {out_json}")
