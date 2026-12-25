"""Head-to-head FXa (1XKA) counter-MD audit vs DENV (3U1I) reference.

Ingests the Kaggle FXa counter-MD zip (md_fxa_out_results.zip), extracts its
CSVs/logs, recomputes Ligand/Backbone RMSD from the trajectories with a
memory-safe streaming parser (one candidate at a time), evaluates Factor Xa
S4-pocket contact retention (Tyr99/Phe174/Trp215, mapped from the 1XKA
clean receptor order onto trajectory numbering), compares against the DENV
audit metrics in reports/md_phase5_audit/, and emits a Go/No-Go verdict:

  GO    : locked in DENV (ligand RMSD < 2.5 A and triad H-bond >= 50%)
          AND drifting in FXa (ligand RMSD > 3.5 A, or > 3.0 A with severe
          S4 contact loss, S4 max occupancy < 10%).
  NO-GO : DENV-locked but still bound in FXa (ligand RMSD <= 2.5 A).
  WATCH : everything else (including DENV locking criterion not met).

Usage: python3 scripts/21_audit_fxa_counter_md.py [path/to/md_fxa_out_results.zip]
Outputs: reports/fxa_audit/<id>_metrics.json, FXA_VS_DENV_comparison.csv,
FXA_AUDIT_REPORT.md. Exit 2 (clean message) if the FXa zip is not found.
"""
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
CLEAN_FXA = ROOT / "docking/receptor/offtarget/1XKA_human_factor_Xa_clean.pdb"
DENV_METRICS_DIR = ROOT / "reports/md_phase5_audit"
DENV_HBOND_DIR = ROOT / "reports/md_phase5_extracted"
OUTDIR = ROOT / "reports/fxa_audit"
EXTRACT_DIR = ROOT / "reports/fxa_audit_extracted"
WORKDIR = ROOT / "downloads/_fxa_audit_tmp"
CANDIDATES = ["P5-002_anion", "P5-002", "P5-093"]
S4_TARGETS = {99: "TYR", 174: "PHE", 215: "TRP"}  # chymotrypsin numbering in 1XKA clean
BB_NAMES = {"N", "CA", "C", "O"}


# ---------------------------------------------------------------- utilities
def find_fxa_zip(explicit: str | None) -> Path | None:
    if explicit:
        p = Path(explicit)
        return p if p.exists() else None
    patterns = ["md_fxa_out_results.zip", "*fxa*results*.zip", "*FXA*results*.zip"]
    hits = []
    for base in [ROOT / "downloads", ROOT / "uploads", ROOT]:
        if base.exists():
            for pat in patterns:
                hits.extend(base.rglob(pat))
    hits = [h for h in hits if "fxa_audit" not in str(h)]
    if not hits:
        return None
    return max(hits, key=lambda p: p.stat().st_mtime)


def parse_atom_line(line: str) -> dict:
    try:
        resseq = int(line[22:26])
    except ValueError:
        resseq = -1  # OpenMM multi-char chain IDs for solvent residues
    return {
        "record": line[:6].strip(), "name": line[12:16].strip(),
        "resname": line[17:20].strip(), "chain": line[21:22],
        "resseq": resseq,
        "element": line[76:78].strip() if len(line) >= 78 else "",
    }


def protein_residues_from_pdb(path: Path):
    """Ordered unique protein residues (chain, resseq, resname) from a PDB file."""
    residues, seen = [], set()
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("ATOM"):
                a = parse_atom_line(line)
                key = (a["chain"], a["resseq"], a["resname"])
                if key not in seen:
                    seen.add(key)
                    residues.append(key)
    return residues


def first_frame_atoms(path: Path):
    atoms = []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("ENDMDL"):
                break
            if line.startswith(("ATOM", "HETATM")):
                atoms.append(parse_atom_line(line))
    return atoms


def map_s4_targets(clean_residues, traj_protein_residues):
    """Map S4 targets (by clean-PDB resSeq) onto trajectory residue keys.

    Returns (mapping_dict, verification_notes). Mapping is by protein-residue
    ORDER (clean order == trajectory topology order), verified by resname.
    """
    mapping, notes = {}, []
    clean_index = {}
    for idx, (_ch, resseq, resname) in enumerate(clean_residues):
        clean_index.setdefault(resseq, []).append((idx, resname))
    for resseq, expected in S4_TARGETS.items():
        hits = [(i, rn) for i, rn in clean_index.get(resseq, []) if rn == expected]
        if not hits:
            notes.append(f"S4 target {expected}{resseq} NOT verified in clean 1XKA numbering - skipped")
            continue
        idx, _rn = hits[0]
        if idx >= len(traj_protein_residues):
            notes.append(f"S4 {expected}{resseq}: clean order index {idx} beyond trajectory residues - skipped")
            continue
        t_ch, t_seq, t_rn = traj_protein_residues[idx]
        if t_rn != expected:
            notes.append(f"S4 {expected}{resseq}: order-mapping mismatch (traj has {t_rn}{t_seq} at that order) - skipped")
            continue
        mapping[f"{expected}{resseq}"] = {"traj_chain": t_ch, "traj_resseq": t_seq,
                                          "traj_resname": t_rn,
                                          "hbond_key": f"{t_rn}{t_seq}"}
        notes.append(f"S4 {expected}{resseq} (clean) -> traj {t_rn}{t_seq} chain {t_ch}")
    return mapping, notes


def compute_rmsd_from_trajectory(traj_path: Path):
    atoms = first_frame_atoms(traj_path)
    bb_idx, ca_idx, lig_idx = [], [], []
    for i, a in enumerate(atoms):
        if a["record"] == "ATOM" and a["name"] in BB_NAMES:
            bb_idx.append(i)
            if a["name"] == "CA":
                ca_idx.append(i)
        elif a["record"] == "HETATM" and a["resname"] == "LIG":
            if (a["element"] or a["name"][:1]).upper() != "H":
                lig_idx.append(i)
    selected = sorted(set(bb_idx) | set(lig_idx))
    sel_pos = {atom_i: k for k, atom_i in enumerate(selected)}
    ca_pos = [sel_pos[i] for i in ca_idx if i in sel_pos]
    bb_pos = [sel_pos[i] for i in bb_idx if i in sel_pos]
    lig_pos = [sel_pos[i] for i in lig_idx if i in sel_pos]

    frames_bb, frames_lig, frames_ca = [], [], []
    current, atom_counter = {}, -1
    with open(traj_path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("MODEL"):
                atom_counter = -1
                current = {}
                continue
            if line.startswith("ENDMDL"):
                if current:
                    arr = np.array([current[k] for k in selected], dtype=np.float64)
                    frames_bb.append(arr[bb_pos])
                    frames_lig.append(arr[lig_pos])
                    frames_ca.append(arr[ca_pos])
                current = {}
                continue
            if line.startswith(("ATOM", "HETATM")):
                atom_counter += 1
                if atom_counter in sel_pos:
                    current[atom_counter] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    bb_traj = np.array(frames_bb)
    lig_traj = np.array(frames_lig)
    ca_traj = np.array(frames_ca)

    ref_ca = ca_traj[0]
    bb_aligned = np.empty_like(bb_traj)
    lig_aligned = np.empty_like(lig_traj)
    for f in range(len(bb_traj)):
        mc = ca_traj[f].mean(axis=0)
        rc = ref_ca.mean(axis=0)
        P = ca_traj[f] - mc
        Q = ref_ca - rc
        H = P.T @ Q
        U, _S, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(Vt.T @ U.T))
        R = U @ np.diag([1.0, 1.0, d]) @ Vt
        bb_aligned[f] = (bb_traj[f] - mc) @ R + rc
        lig_aligned[f] = (lig_traj[f] - mc) @ R + rc

    def series(traj):
        diff = traj - traj[0]
        return np.sqrt(np.mean(np.sum(diff ** 2, axis=2), axis=1))

    bb_rmsd = series(bb_aligned)
    lig_rmsd = series(lig_aligned)
    traj_protein_residues = []
    seen = set()
    for a in atoms:
        if a["record"] == "ATOM":
            key = (a["chain"], a["resseq"], a["resname"])
            if key not in seen:
                seen.add(key)
                traj_protein_residues.append(key)
    return {
        "n_frames": int(len(bb_rmsd)),
        "backbone_rmsd_A_mean": float(bb_rmsd.mean()), "backbone_rmsd_A_sd": float(bb_rmsd.std()),
        "ligand_rmsd_A_mean": float(lig_rmsd.mean()), "ligand_rmsd_A_sd": float(lig_rmsd.std()),
        "ligand_rmsd_A_max": float(lig_rmsd.max()),
        "traj_protein_residues": traj_protein_residues,
    }


def s4_retention(hbond_csv: Path | None, s4_mapping: dict):
    """Max ligand H-bond occupancy (%) per S4 residue + overall S4 max."""
    if hbond_csv is None or not hbond_csv.exists() or not s4_mapping:
        return {}, None
    df = pd.read_csv(hbond_csv)
    if len(df) == 0:
        return {}, None
    lig = df[(df["acceptor"].str.contains("LIG") | df["donor"].str.contains("LIG"))]
    lig = lig[~(lig["donor"].str.contains("LIG") & lig["acceptor"].str.contains("LIG"))]
    out, overall = {}, None
    for label, m in s4_mapping.items():
        key = m["hbond_key"]
        sub = lig[lig["donor"].str.startswith(key + ":") | lig["acceptor"].str.startswith(key + ":")]
        val = float(sub["occupancy_pct"].max()) if len(sub) else 0.0
        out[label] = {"traj_key": key, "max_occupancy_pct": val, "n_contacts": int(len(sub))}
        overall = val if overall is None else max(overall, val)
    return out, overall


def denv_reference(candidate_id: str):
    m = json.loads((DENV_METRICS_DIR / f"{candidate_id}_metrics.json").read_text(encoding="utf-8"))
    triad_max = 0.0
    hb_path = DENV_HBOND_DIR / f"{candidate_id}_orthosteric_3U1I_hbond_occupancy.csv"
    if hb_path.exists():
        df = pd.read_csv(hb_path)
        lig = df[df["acceptor"].str.contains("LIG") | df["donor"].str.contains("LIG")]
        triad = lig[lig["donor"].str.match(r"(HIS44|ASP72|SER132):") | lig["acceptor"].str.match(r"(HIS44|ASP72|SER132):")]
        if len(triad):
            triad_max = float(triad["occupancy"].max() * 100.0)
    return {"ligand_rmsd_A_mean": m["ligand_rmsd_A_mean"], "ligand_rmsd_A_sd": m["ligand_rmsd_A_sd"],
            "backbone_rmsd_A_mean": m["backbone_rmsd_A_mean"], "backbone_rmsd_A_sd": m["backbone_rmsd_A_sd"],
            "triad_max_hbond_pct": triad_max}


def classify(denv_lig_mean, denv_triad_max_pct, fxa_lig_mean, s4_max_pct):
    denv_locked = (denv_lig_mean < 2.5) and (denv_triad_max_pct >= 50.0)
    severe_s4_loss = (s4_max_pct is not None and s4_max_pct < 10.0)
    if denv_locked and (fxa_lig_mean > 3.5 or (fxa_lig_mean > 3.0 and severe_s4_loss)):
        return "GO"
    if denv_locked and fxa_lig_mean <= 2.5 and not severe_s4_loss:
        return "NO-GO (selectivity)"
    return "WATCH"


def main() -> int:
    zip_path = find_fxa_zip(sys.argv[1] if len(sys.argv) > 1 else None)
    if zip_path is None:
        print("FXa counter-MD zip NOT FOUND. Searched downloads/, uploads/, workspace root "
              "for md_fxa_out_results.zip / *fxa*results*.zip. "
              "Download it from Kaggle Output (md_fxa_out_results.zip) and place it under downloads/ (or pass its path).")
        return 2
    print(f"FXa zip: {zip_path} ({zip_path.stat().st_size/1e6:.0f} MB)", flush=True)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    EXTRACT_DIR.mkdir(parents=True, exist_ok=True)
    WORKDIR.mkdir(parents=True, exist_ok=True)

    with zipfile.ZipFile(zip_path) as zf:
        members = zf.namelist()
        for name in members:
            if name.endswith((".csv", ".json", ".log")) and not name.endswith("/"):
                (EXTRACT_DIR / Path(name).name).write_bytes(zf.read(name))
    print(f"extracted small files -> {EXTRACT_DIR}", flush=True)

    clean_residues = protein_residues_from_pdb(CLEAN_FXA)
    print(f"1XKA clean protein residues: {len(clean_residues)}", flush=True)

    rows = []
    for cid in CANDIDATES:
        traj_members = [m for m in members if cid in m and m.endswith("_trajectory.pdb")]
        if not traj_members:
            print(f"[{cid}] SKIP - no trajectory member in zip", flush=True)
            continue
        member = traj_members[0]
        traj_path = WORKDIR / f"{cid}_trajectory.pdb"
        print(f"[{cid}] extracting {member} ...", flush=True)
        with zipfile.ZipFile(zip_path) as zf, zf.open(member) as src, open(traj_path, "wb") as dst:
            while chunk := src.read(1 << 20):
                dst.write(chunk)
        res = compute_rmsd_from_trajectory(traj_path)
        traj_residues = res.pop("traj_protein_residues")
        s4_mapping, s4_notes = map_s4_targets(clean_residues, traj_residues)
        hb_csv = EXTRACT_DIR / f"{cid}_fxa_hbond_occupancy.csv"
        s4_ret, s4_max = s4_retention(hb_csv if hb_csv.exists() else None, s4_mapping)
        denv = denv_reference(cid)
        verdict = classify(denv["ligand_rmsd_A_mean"], denv["triad_max_hbond_pct"],
                           res["ligand_rmsd_A_mean"], s4_max)
        entry = {
            "candidate_id": cid,
            "fxa": {k: res[k] for k in ("n_frames", "backbone_rmsd_A_mean", "backbone_rmsd_A_sd",
                                        "ligand_rmsd_A_mean", "ligand_rmsd_A_sd", "ligand_rmsd_A_max")},
            "denv_reference": denv,
            "delta_ligand_rmsd_fxa_minus_denv_A": res["ligand_rmsd_A_mean"] - denv["ligand_rmsd_A_mean"],
            "delta_backbone_rmsd_fxa_minus_denv_A": res["backbone_rmsd_A_mean"] - denv["backbone_rmsd_A_mean"],
            "s4_mapping_notes": s4_notes,
            "s4_retention": s4_ret,
            "s4_max_occupancy_pct": s4_max,
            "verdict": verdict,
        }
        (OUTDIR / f"{cid}_fxa_metrics.json").write_text(json.dumps(entry, indent=1), encoding="utf-8")
        rows.append(entry)
        print(f"[{cid}] FXa ligandRMSD {res['ligand_rmsd_A_mean']:.2f}±{res['ligand_rmsd_A_sd']:.2f} A | "
              f"Δlig {entry['delta_ligand_rmsd_fxa_minus_denv_A']:+.2f} A | S4max {s4_max} | verdict={verdict}", flush=True)
        traj_path.unlink(missing_ok=True)

    if not rows:
        print("No candidate trajectories processed - aborting report generation.")
        return 1
    comp = pd.DataFrame([{
        "candidate_id": r["candidate_id"],
        "denv_ligand_rmsd_A": round(r["denv_reference"]["ligand_rmsd_A_mean"], 3),
        "fxa_ligand_rmsd_A": round(r["fxa"]["ligand_rmsd_A_mean"], 3),
        "delta_ligand_rmsd_A": round(r["delta_ligand_rmsd_fxa_minus_denv_A"], 3),
        "denv_backbone_rmsd_A": round(r["denv_reference"]["backbone_rmsd_A_mean"], 3),
        "fxa_backbone_rmsd_A": round(r["fxa"]["backbone_rmsd_A_mean"], 3),
        "delta_backbone_rmsd_A": round(r["delta_backbone_rmsd_fxa_minus_denv_A"], 3),
        "denv_triad_max_hbond_pct": round(r["denv_reference"]["triad_max_hbond_pct"], 1),
        "fxa_s4_max_occupancy_pct": (round(r["s4_max_occupancy_pct"], 1) if r["s4_max_occupancy_pct"] is not None else ""),
        "verdict": r["verdict"],
    } for r in rows])
    comp_path = OUTDIR / "FXA_VS_DENV_comparison.csv"
    comp.to_csv(comp_path, index=False)
    report = OUTDIR / "FXA_AUDIT_REPORT.md"
    with open(report, "w", encoding="utf-8") as fh:
        fh.write("# FXa Counter-MD Audit vs DENV 3U1I Reference\n\n")
        fh.write(f"Source zip: `{zip_path}`\n\n")
        fh.write("## Comparison (FXa 1XKA minus DENV 3U1I)\n\n")
        fh.write(comp.to_string(index=False) + "\n\n")
        fh.write("## Verdict rule\n\n")
        fh.write("- GO: DENV-locked (DENV ligand RMSD < 2.5 A and triad H-bond >= 50%) AND "
                 "FXa-drifting (FXa ligand RMSD > 3.5 A, or > 3.0 A with S4 max occupancy < 10%).\n")
        fh.write("- NO-GO (selectivity): DENV-locked but FXa ligand RMSD <= 2.5 A without severe S4 loss.\n")
        fh.write("- WATCH: all other cases.\n\n")
        for r in rows:
            fh.write(f"### {r['candidate_id']} — {r['verdict']}\n\n")
            fh.write(f"- FXa ligand RMSD: {r['fxa']['ligand_rmsd_A_mean']:.2f} ± {r['fxa']['ligand_rmsd_A_sd']:.2f} Å "
                     f"(max {r['fxa']['ligand_rmsd_A_max']:.2f} Å, {r['fxa']['n_frames']} frames)\n")
            fh.write(f"- FXa backbone RMSD: {r['fxa']['backbone_rmsd_A_mean']:.2f} ± {r['fxa']['backbone_rmsd_A_sd']:.2f} Å\n")
            fh.write(f"- Δ ligand RMSD (FXa − DENV): {r['delta_ligand_rmsd_fxa_minus_denv_A']:+.2f} Å\n")
            fh.write(f"- S4 retention: {json.dumps(r['s4_retention'])}\n")
            fh.write(f"- S4 mapping notes: {'; '.join(r['s4_mapping_notes'])}\n\n")
    print(f"comparison: {comp_path}\nreport: {report}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
