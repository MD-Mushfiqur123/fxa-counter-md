# Factor Xa Counter-MD Selectivity Study (DENV 3U1I vs. Human Factor Xa 1XKA)

This repository contains the OpenMM molecular dynamics (MD) scripts, input complexes, and audit reports for testing off-target selectivity of Dengue NS2B-NS3 protease (`3U1I`) lead compounds against human Factor Xa (`1XKA`).

## Background

Three shortlisted lead candidates (`P5-002_anion`, `P5-093`, `P5-002`) were evaluated with explicit-solvent MD against Dengue protease (`3U1I`). In the Dengue runs, `P5-093` showed stable binding (`1.84 ± 0.57 Å` ligand RMSD, `93.8%` catalytic Ser132 H-bond occupancy).

To verify selectivity and rule out off-target Factor Xa binding, each candidate requires a 1 ns counter-MD simulation against human Factor Xa (`1XKA`, ~126,000 atoms, TIP3P water, `0.15 M` NaCl, PME `1.0 nm` cutoff, `300 K` / `1 bar`, `2 fs` timestep, `500,000` steps).

## Repository Contents

- `md_inputs_fxa.zip` — Prepared complex PDBs (`1XKA` receptor + docked pose) and ligand SDF files for all three candidates.
- `notebooks/` — Single-cell and 9-segment Colab/GPU notebooks (`colab_part1_p5_002_anion.ipynb`, `colab_part2_p5_093.ipynb`, `colab_part3_p5_002.ipynb`, and `colab_seg1a` through `colab_seg3c`).
- `scripts/` — Input export and trajectory audit scripts (`21_audit_fxa_counter_md.py`, `24_md_audit_metrics.py`, `26_export_fxa_md_inputs.py`).
- `reports/` — Phase 5 Dengue MD audit metrics, per-residue RMSF CSVs, and H-bond occupancy tables.

## Running the Counter-MD Pipeline

1. Clone this repository and unzip `md_inputs_fxa.zip` into `md_inputs_fxa/`.
2. Run the three candidate notebooks (`colab_part1_p5_002_anion.ipynb`, `colab_part2_p5_093.ipynb`, `colab_part3_p5_002.ipynb`) on an A100, H100, or B200 GPU.
3. Run `scripts/21_audit_fxa_counter_md.py` on the resulting trajectories to compute ligand RMSD, backbone RMSD, H-bond occupancy, and Factor Xa S4 pocket contact retention (`Tyr99`, `Phe174`, `Trp215`).
