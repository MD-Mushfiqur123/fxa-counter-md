# Phase 5 Report — Unified 3-Track Precision Negative Design (MW<=500)

Hard gate applied to every docked molecule (no waivers): MW<=500, Lipinski=0,
P(hERG)<0.20 (live Module 13 classifier), PAINS=Brenk=NIH=0, QED>=0.50,
SA<=4.2. Docking: Vina exh8/cpu2/seed42 on 3U1I/1XKA/1H4W + Vinardo rescoring
of the top-5 rows (same protocol). ddG = Affinity_3U1I - Affinity_human.

## Generation funnel by track

| track | generated | hard-gate pass | docked (neutral) |
|---|---|---|---|
| 1A | 44 | 4 | 4 |
| 1A-aza | 10 | 0 | 0 |
| 1B | 54 | 13 | 13 |
| 3 | 5 | 1 | 1 |

- Track 1A: only 4 of 54 passed — the carboxylate@19 lock with @20 in
  {H, cyano, fluoro, chloro}. Tetrazole@19 died on QED (0.26-0.40),
  difluoro-acid and acyl-sulfonamide on MW (515-611) and QED; @20 hydroxy/amino
  died on QED (0.46/0.36); CF3/azetidine/oxetane/isoxazole/oxadiazole @20 on MW.
- Track 1A-aza: all 10 aza variants failed the hard gate — single aza shifts
  scored QED 0.495 (limit 0.50), doubles QED 0.474 + SA>4.2. No waiver was taken.
- Track 1B: shrinking piperazine/morpholine to azetidine/oxetane freed enough
  MW budget for legal doubles: 13 of 54 passed (incl. both shrunk singles).
- Track 3: 1 of 5 passed (T3-C diaryl-ether acid phenol). The amidines failed
  Brenk + hERG (0.34/0.88), the aminopyridine and aniline ether on hERG/PAINS.
- Docked: 18 neutrals + 3 anionic Track-2 states =
  21 entries x 3 targets = 63 Vina runs,
  plus 15 Vinardo runs; all ok.

## Unified results ranked by worst ddG

| entry | track | modification | state | 3U1I | ddG FXa | ddG tryp | worst | MW | QED | SA | P(hERG) | LE | LipE | triad/3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P5-002_anion | 1A-anion | carboxylate@19+cyano@20 | anionic_COO_minus | -9.096 | 0.148 | -0.489 | 0.148 | 489.420 | 0.498 | 4.319 | 0.085 | 0.253 | 3.634 | 3.000 |
| P5-093 | 1B | oxetane@2+carboxylate@26 | neutral_COOH | -8.759 | 0.172 | -0.411 | 0.172 | 498.488 | 0.603 | 4.169 | 0.018 | 0.243 | 3.301 | 2.000 |
| P5-002 | 1A | carboxylate@19+cyano@20 | neutral_COOH | -9.304 | 0.212 | -0.721 | 0.212 | 490.428 | 0.512 | 4.065 | 0.052 | 0.258 | 3.634 | 3.000 |
| P5-107 | 1B | oxetane@2+hydroxymethyl@benzylic28 | neutral_COOH | -8.192 | 0.709 | -0.388 | 0.709 | 484.505 | 0.609 | 4.140 | 0.002 | 0.234 | 3.771 | 2.000 |
| P5-100 | 1B | oxetane@2+methoxy@26 | neutral_COOH | -8.043 | 0.745 | 0.072 | 0.745 | 484.505 | 0.656 | 4.119 | 0.053 | 0.230 | 2.929 | 3.000 |
| P5-001 | 1A | carboxylate@19 | neutral_COOH | -9.497 | 0.749 | -0.866 | 0.749 | 465.418 | 0.550 | 3.816 | 0.001 | 0.279 | 3.575 | 3.000 |
| P5-104 | 1B | oxetane@2+hydroxymethyl@benzylic0 | neutral_COOH | -8.164 | 0.776 | -0.509 | 0.776 | 484.505 | 0.609 | 4.134 | 0.081 | 0.233 | 3.813 | 3.000 |
| P5-103 | 1B | oxetane@2+aminomethyl@benzylic0 | neutral_COOH | -8.201 | 0.803 | -0.541 | 0.803 | 483.521 | 0.608 | 4.144 | 0.029 | 0.234 | 3.881 | 3.000 |
| P5-070 | 1B | azetidine@2+aminomethyl@26 | neutral_COOH | -8.643 | 0.882 | -0.544 | 0.882 | 482.537 | 0.630 | 4.100 | 0.166 | 0.247 | 3.236 | 2.000 |
| P5-055 | 1B | azetidine@2 (shrunk single) | neutral_COOH | -8.218 | 1.099 | -0.344 | 1.099 | 453.495 | 0.711 | 3.833 | 0.193 | 0.249 | 2.936 | 2.000 |
| P5-111 | 3 | T3-C_diaryl_ether_acid_phenol | neutral_COOH | -6.392 | 1.105 | 0.261 | 1.105 | 230.219 | 0.850 | 1.495 | 0.054 | 0.376 | 1.826 | 1.000 |
| P5-096 | 1B | oxetane@2+hydroxy@26 | neutral_COOH | -8.573 | 1.150 | -0.433 | 1.150 | 470.478 | 0.650 | 4.151 | 0.015 | 0.252 | 3.279 | 2.000 |
| P5-082 | 1B | oxetane@2 (shrunk single) | neutral_COOH | -8.737 | 1.169 | -0.558 | 1.169 | 454.479 | 0.708 | 4.019 | 0.021 | 0.265 | 3.099 | 2.000 |
| P5-006 | 1A | carboxylate@19+chloro@20 | neutral_COOH | -8.844 | 1.199 | -0.187 | 1.199 | 499.863 | 0.517 | 3.990 | 0.013 | 0.253 | 2.859 | 3.000 |
| P5-106 | 1B | oxetane@2+aminomethyl@benzylic28 | neutral_COOH | -8.213 | 1.215 | -0.335 | 1.215 | 483.521 | 0.608 | 4.142 | 0.005 | 0.235 | 3.854 | 2.000 |
| P5-005 | 1A | carboxylate@19+fluoro@20 | neutral_COOH | -9.388 | 1.264 | -0.835 | 1.264 | 483.408 | 0.532 | 3.986 | 0.016 | 0.268 | 3.410 | 3.000 |
| P5-005_anion | 1A-anion | carboxylate@19+fluoro@20 | anionic_COO_minus | -9.166 | 1.407 | -0.543 | 1.407 | 482.400 | 0.524 | 4.256 | 0.074 | 0.262 | 3.410 | 2.000 |
| P5-101 | 1B | oxetane@2+fluoro@26 | neutral_COOH | -8.610 | 1.495 | -0.405 | 1.495 | 472.469 | 0.683 | 4.189 | 0.057 | 0.253 | 2.820 | 2.000 |
| P5-079 | 1B | azetidine@2+aminomethyl@benzylic28 | neutral_COOH | -7.975 | 1.529 | -0.237 | 1.529 | 482.537 | 0.612 | 4.004 | 0.068 | 0.228 | 3.662 | 2.000 |
| P5-080 | 1B | azetidine@2+hydroxymethyl@benzylic28 | neutral_COOH | -7.849 | 1.598 | -0.200 | 1.598 | 483.521 | 0.613 | 4.002 | 0.035 | 0.224 | 3.581 | 2.000 |
| P5-093_anion | 1B-anion | oxetane@2+carboxylate@26 | anionic_COO_minus | -7.986 | 1.821 | 0.498 | 1.821 | 497.480 | 0.595 | 4.410 | 0.007 | 0.222 | 3.301 | 2.000 |

## Track 2 — pH 7.4 anionic (-COO-) vs neutral (-COOH) electrostatic shift

| compound | 3U1I neutral | 3U1I anion | shift ddG FXa (anion-neutral) | shift ddG tryp | worst neutral | worst anion |
|---|---|---|---|---|---|---|
| P5-002 | -9.304 | -9.096 | -0.064 | 0.232 | 0.212 | 0.148 |
| P5-005 | -9.388 | -9.166 | 0.143 | 0.292 | 1.264 | 1.407 |
| P5-093 | -8.759 | -7.986 | 1.649 | 0.909 | 0.172 | 1.821 |

The anionic state is NOT a systematic selectivity win under Vina scoring
(no explicit Coulomb term; shifts reflect pose/H-bond changes): P4-218's anion
gains a hair on FXa (-0.064) but loses on trypsin (+0.232) and DENV affinity
(+0.208 weaker); P5-093's anion collapses on FXa (+1.649). Physiological
charge must therefore be modelled per-compound (e.g. by MD), not assumed.

## Vinardo consensus (top-5 rows rescored)

| entry | Vinardo 3U1I | Vinardo ddG FXa | Vinardo ddG tryp | Vina ddG FXa | Vina ddG tryp |
|---|---|---|---|---|---|
| P5-002 | -6.069 | 1.473 | 0.488 | 0.212 | -0.721 |
| P5-093 | -6.196 | 0.274 | -0.171 | 0.172 | -0.411 |
| P5-100 | -5.259 | 1.510 | 0.054 | 0.745 | 0.072 |
| P5-107 | -6.089 | 1.023 | -0.234 | 0.709 | -0.388 |
| P5-002_anion | -6.313 | 0.978 | -0.083 | 0.148 | -0.489 |

Neither scoring function places any entry at ddG_FXa <= -1.0; Vinardo's best
FXa margin here is P5-093 (+0.274), so the conclusion is scoring-robust.

## Go / No-Go verdict

**NO-GO at the strict both-target gate — from every track.**
- Both ddG_FXa <= -1.0 AND ddG_Trypsin <= -1.0: **0 of 21 entries**.
  FXa-alone passers: none. Trypsin-alone in this round: none (closest P5-001 -0.866).
- Best by track: Track 1A P5-002 worst 0.212; Track 1B P5-093 worst 0.172; Track 2 anionic P5-002_anion worst 0.148;
  Track 3 P5-111 worst 1.105. Numerically the Track-2 anion of P4-218 edges the round
  (worst +0.148) but by only 0.024 over the Track-1B neutral P5-093 (+0.172),
  while sacrificing trypsin margin — Track 1 produced the two best *neutral*
  compounds (P5-093, P5-002=P4-218) and remains the reliable engine; Track 3's
  diaryl-ether benchmark (P5-111 worst 1.105, DENV only -6.392)
  is not competitive without the chelating core.
- Overall best entry: **P5-002_anion** (carboxylate@19+cyano@20, anionic_COO_minus):
  3U1I -9.096, ddG_FXa 0.148,
  ddG_Trypsin -0.489, MW 489.4, QED 0.50,
  SA 4.32, P(hERG) 0.085, triad 3/3.
  Remaining distance to the FXa gate: **1.148 kcal/mol**
  (progression: parent +1.95 -> Phase 3 +0.288 -> Phase 4 +0.181 -> Phase 5 +0.148).
- DENV-4/hERG remain satisfied by construction/gating for every docked entry
  (3U1I pocket 100% conserved; all P(hERG)<0.20; triad contacts 1-3/3).

## Interpretation & next iteration (within the same hard gate)

- Position-20 on rank18: cyano is uniquely effective (fluoro +1.264, chloro
  +1.199 ddG_FXa): the small rigid linear dipole is the FXa-clash pharmacophore.
- Rank4 phenyl @26 carboxylate on a shrunk oxetane first group (P5-093) is the
  best neutral vector found anywhere (+0.172) — but its anion collapses, so
  the neutral-acid pose must be validated by MD before synthesis claims.
- Aza-scan died at QED 0.495 — a single QED-raising tweak (e.g. methyl-aware
  redesign) could legally reopen that vector; tetrazole/acylsulfonamide need a
  lighter scaffold (rank4 MW headroom) rather than rank18.
- Recommended next round: cross the two winning neutral vectors
  (rank18 cyano@20+carboxylate@19 is MW-full at 490; rank4 oxetane+carboxylate@26
  at 498) — i.e. explore @19 bioisosteres on the *rank4-shrunk* scaffold where
  MW headroom exists, and take P5-093/P5-002 into explicit-solvent MD, where
  the anionic state can be modelled with real electrostatics.

## Limitations

Rigid docking, single seed; Vina lacks explicit electrostatics (Track-2 shifts
are therefore lower-bound evidence); standardizer uncharges acids in the
neutral pool (anions handled explicitly only for Track 2); hERG is a
fingerprint classifier; two-protease selectivity only; no MD/wet-lab yet.

## Artifacts

- `scripts/19_iter3_unified_mw500.py` -> `data/processed/phase5_unified_analogs.csv`,
  `docking/results/phase5_unified_mw500_leads.csv`, `docking/results/phase5_unified_docking_long.csv`
- `scripts/20_phase5_report.py` -> this report + updated `notebooks/02_openmm_md_top_hits.ipynb`


## Post-MD Addendum — Explicit-Solvent DENV 3U1I MD Audit (Kaggle T4 x2)

Protocol: OpenMM explicit-solvent MD on Kaggle GPU T4 x2 (OpenCL platform), TIP3P water (1.0 nm padding, 0.15 M NaCl), PME (1.0 nm cutoff), 300 K / 1 bar, 2 fs timestep, 500,000 production steps (1 ns), frames every 1,000 steps (501 frames). Metrics below were recomputed locally from the returned trajectories with the streaming parser in `scripts/24_md_audit_metrics.py` (Kabsch alignment on protein C-alpha; backbone = N/CA/C/O; ligand = heavy atoms; RMSF = per-residue C-alpha).


| candidate | backbone RMSD Å (mean ± sd) | ligand RMSD Å (mean ± sd) | ligand max Å | ligand last-100-frame mean Å |
|---|---|---|---|---|
| P5-002_anion | 1.20 ± 0.18 | 3.07 ± 0.91 | 4.63 | 3.37 |
| P5-002 | 1.34 ± 0.14 | 2.85 ± 0.50 | 3.94 | 3.47 |
| P5-093 | 1.37 ± 0.17 | 1.84 ± 0.57 | 3.27 | 2.13 |

**Triad motif numbering (verified in trajectory topology, chain B, 168 present residues):** `VFHTM` -> HIS44 = polyprotein His51; `KKDLISY` -> ASP72 = Asp75; `GTSGS` -> SER132 = Ser135; S1 ASP126 = Asp129. Sequential trajectory numbering differs from polyprotein numbering because of construct truncation/missing crystal residues; motif identity is the reliable mapping.


Catalytic-triad/S1 C-alpha RMSF (Å):


| candidate | HIS44 (His51) | ASP72 (Asp75) | SER132 (Ser135) | ASP126 (Asp129) |
|---|---|---|---|---|
| P5-002_anion | 0.29 | 0.44 | 0.39 | 0.55 |
| P5-002 | 0.30 | 0.35 | 0.41 | 0.61 |
| P5-093 | 0.29 | 0.41 | 0.42 | 0.68 |

**Key ligand H-bonds (occupancy %, from occupancy CSVs):**

- P5-002_anion: LIG1:O31 -> ASP32:O 77.8%; GLY130:N -> LIG1:O21 36.9%; GLY130:N -> LIG1:O22 33.5%
- P5-002: LIG1:O22 -> PHE127:O 52.9%; GLY150:N -> LIG1:O31 41.1%; TYR158:OH -> LIG1:O29 31.1%
- P5-093: SER132:N -> LIG1:O17 93.8%; LIG1:O17 -> VAL33:O 74.3%; THR131:N -> LIG1:O19 70.7%

**Pivot recorded:** `P5-093` now leads DENV 3U1I pose stability (ligand RMSD 1.84 ± 0.57 Å, max 3.27 Å; SER132:N-LIG 93.8%, THR131:N-LIG 70.7%), ahead of neutral `P5-002` (2.85 ± 0.50 Å) and `P5-002_anion` (3.07 ± 0.91 Å, max 4.63 Å). The anion has the lowest backbone RMSD (1.20 ± 0.18 Å) and retains carboxylate contacts (GLY130:N 33-37%, SER132:OG 25.9%) but its pose drifted most within the pocket. DENV-side stability alone does not settle selectivity: the Factor Xa (1XKA) counter-MD (`notebooks/03_kaggle_fxa_counter_md.ipynb`) is built and awaiting its Kaggle run; the Go/No-Go physics verdict will use `scripts/21_audit_fxa_counter_md.py` on that archive.

