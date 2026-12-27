# FXa Counter-MD — Dengue vs Factor Xa Selectivity (MD-Mushfiqur123)

Computational drug-discovery study: shortlisted anti-Dengue candidates
(DENV NS2B-NS3 protease, PDB **3U1I**) are counter-screened against human
Factor Xa (PDB **1XKA**) with explicit-solvent OpenMM molecular dynamics,
to flag selectivity risk before any wet-lab work.

## Status

| Stage | Status |
|---|---|
| Phase 5 docking gate (21 leads, DENV + FXa + trypsin) | Complete — 0/21 pass both targets strict gate |
| DENV MD (3 candidates, 1 ns, TIP3P, PME, 300 K/1 bar) | **Complete** (Kaggle T4 x2) |
| FXa counter-MD (same 3 candidates, 1XKA) | Prepared & smoke-tested — GPU compute sought |

## DENV MD results (CA-superposed, 501 frames)

| Candidate | Backbone RMSD (Å) | Ligand RMSD (Å) | Top catalytic H-bond |
|---|---|---|---|
| P5-002_anion | 1.200 ± 0.183 | 3.067 ± 0.908 | ASP32:O 77.8% |
| P5-002 | 1.338 ± 0.139 | 2.850 ± 0.502 | PHE127:O 52.9% |
| **P5-093** | 1.373 ± 0.172 | **1.843 ± 0.571** | **SER132:N 93.8%**, THR131:N 70.7% |

**Interim conclusion:** P5-093 is the DENV pose-stability leader
(lowest ligand drift, strongest catalytic-triad H-bonds). FXa selectivity
is the open question this repository is set up to answer.

## FXa counter-MD design

- System: 1XKA complex per candidate, TIP3P 1.0 nm padding, 0.15 M NaCl,
  PME, 300 K / 1 bar, ~126,000 atoms, 1 ns = 500,000 steps (2 fs).
- Outputs per candidate: `ligand_rmsd.csv`, `backbone_rmsd.csv`,
  `hbond_occupancy.csv`, `summary.json`, trajectory (solute-only frames).
- Verdict rule (script 21): GO = DENV-stable AND FXa ligand RMSD > 3.5 Å
  (or > 3.0 Å with S4-pocket occupancy < 10%); NO-GO (selectivity) =
  DENV-locked but FXa-stable (≤ 2.5 Å); otherwise WATCH.

## Repository contents

- `notebooks/colab_seg1a..seg3c_*.ipynb` — 9-segment Colab GPU notebooks
  (3 candidates × 3 sequential segments; each segment uploads its zip to
  Hugging Face, the final segment merges 501 frames and analyses).
- `notebooks/colab_part*.ipynb`, `fxa_serious_noerror.ipynb` — earlier
  single-part full-run notebooks.
- `md_inputs_fxa.zip` — the 6 input files (3 complexes + 3 ligand SDFs).
- `scripts/21_audit_fxa_counter_md.py` — final selectivity audit/verdict.
- `scripts/24_md_audit_metrics.py`, `26_export_fxa_md_inputs.py` — audit
  and input-export utilities.
- `reports/PHASE5_UNIFIED_REPORT.md`, `reports/md_phase5_audit/` — Phase 5
  report and DENV MD audit metrics.

## Run it (Colab, no manual uploads)

Inputs auto-download from this repo inside the notebook. Open any segment
notebook via Colab-on-GitHub, set **Runtime → T4 GPU**, Run, answer STEP 0
(HF token/repo), then let it run unattended to `VERIFIED`.

## Compute needed

Free T4 instances time out on 126k-atom trajectories and local payment
restrictions block direct Modal billing from Bangladesh. A few hours on
an A100 / H100 / B200 (segmented or full runs) would finish the three FXa
runs. Compute support will be formally acknowledged in the manuscript.

## Contact

GitHub: https://github.com/MD-Mushfiqur123 — DMs open for collaboration.
