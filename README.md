# atg8a_code

# Drosophila Atg8a Structural Accessibility Analysis (`atg8a_code`)

Reproducible structural triage scripts evaluating solvent accessibility (`rSASA`) and molecular surface residue depth (`MSMS`) across candidate phosphorylation sites on monomeric *Drosophila melanogaster* Atg8a (`UniProt: Q9W2S2`, AlphaFold2 model `AF-Q9W2S2-F1`).

## Repository Layout

```text
atg8a-code/
├── README.md
├── run_sasa_only.py
└── run_msms_depth_only.py

```

## Installation

```bash
conda create -y -n atg8a-struct python=3.11
conda activate atg8a-struct
conda install -y -c bioconda -c conda-forge biopython numpy msms

```

## Usage

Both scripts automatically download `AF-Q9W2S2-F1.pdb` from the AlphaFold Protein Structure Database if it is not already present in the working directory.

```bash
# 1. Calculate Shrake-Rupley SASA (1.40 A probe) and Tien et al. (2013) rSASA
python3 run_sasa_only.py

# 2. Calculate MSMS all-atom mean and C-alpha residue depth (1.50 A probe)
LC_ALL=C python3 run_msms_depth_only.py

```

## Reference Summary (7 Candidate Sites)

| Site | Region | rSASA | Mean Depth (Å) | Cα Depth (Å) | Gating Outcome |
| --- | --- | --- | --- | --- | --- |
| **Ser88** | 87–93 Loop | 0.814 | 1.55 | 2.00 | **Selected (Primary)** |
| **Thr87** | 87–93 Loop | 0.540 | 1.66 | 2.71 | **Selected (Primary)** |
| **Ser93** | 87–93 Loop | 0.329 | 1.59 | 2.22 | **Selected (Primary)** |
| **Thr56** | β2/α3 Turn | 0.407 | 1.93 | 2.95 | Deferred (Outside loop) |
| **Thr90** | 87–93 Loop | 0.284 | 2.00 | 2.58 | Deferred (Inward-facing) |
| **Ser53** | β2 Strand | 0.240 | 1.78 | 2.77 | Excluded (`rSASA < 0.25`) |
| **Ser110** | Core β-Sheet | 0.001 | 3.74 | 4.20 | Excluded (Core-buried) |

## References

* **MSMS:** Sanner, M. F., Olson, A. J., & Spehner, J. C. (1996). *Biopolymers*, 38(3), 305–320.
* **Residue Depth:** Chakravarty, S., & Varadarajan, R. (1999). *Structure*, 7(7), 723–732.
* **Max SASA Normalization:** Tien, M. Z., et al. (2013). *PLoS ONE*, 8(11), e80635.

```

```
