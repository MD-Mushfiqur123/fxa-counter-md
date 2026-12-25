"""Phase 5 DENV MD audit metrics from the Kaggle results zip (low-RAM).

Per candidate (sequential): extract trajectory PDB from the zip if needed,
then STREAM it line-by-line keeping only backbone + ligand-heavy atoms,
Kabsch-align on protein C-alpha (frame 0 reference), and compute:
backbone RMSD, ligand heavy RMSD (mean/sd/max, Angstrom), per-residue
CA RMSF, and catalytic-triad identification by sequence motifs.

Usage: python3 scripts/24_md_audit_metrics.py <candidate_id> <zip_member>
Writes reports/md_phase5_audit/<candidate_id>_metrics.json and reuses an
already-extracted temp trajectory if present.
"""
import json
import sys
import zipfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
ZIP_PATH = ROOT / "downloads/phase5_results_hf/kaggle/working/md_phase5_out_results.zip"
WORKDIR = ROOT / "downloads/_audit_tmp"
OUTDIR = ROOT / "reports/md_phase5_audit"

AA3TO1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLU": "E",
          "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
          "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
          "TYR": "Y", "VAL": "V", "MSE": "M"}
BB_NAMES = {"N", "CA", "C", "O"}


def parse_atom_line(line: str):
    try:
        resseq = int(line[22:26])
    except ValueError:
        # OpenMM writes multi-char chain IDs for solvent residues
        # (e.g. "DA000"); those atoms are never selected - mark resSeq -1.
        resseq = -1
    return {
        "record": line[:6].strip(),
        "name": line[12:16].strip(),
        "resname": line[17:20].strip(),
        "chain": line[21:22],
        "resseq": resseq,
        "element": line[76:78].strip() if len(line) >= 78 else "",
        "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
    }


def first_frame_atoms(path: Path):
    atoms = []
    with open(path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("MODEL"):
                continue
            if line.startswith("ENDMDL"):
                break
            if line.startswith(("ATOM", "HETATM")):
                atoms.append(parse_atom_line(line))
    return atoms


def identify_triad(atoms):
    """Group protein residues by chain (order preserved); motif search."""
    chains = {}
    order = []
    for a in atoms:
        if a["record"] != "ATOM":
            continue
        key = (a["chain"], a["resseq"], a["resname"])
        if a["chain"] not in chains:
            chains[a["chain"]] = []
            order.append(a["chain"])
        if not chains[a["chain"]] or chains[a["chain"]][-1] != key:
            chains[a["chain"]].append(key)
    result = {}
    for ch in order:
        residues = chains[ch]
        if len(residues) < 50:
            continue
        seq = "".join(AA3TO1.get(r[2], "X") for r in residues)
        ser_idx = next((i for i in range(2, len(seq) - 2) if seq[i - 2:i + 3] == "GTSGS"), None)
        if ser_idx is None:
            continue
        his_idx = None
        j = seq.rfind("VFHTM", 0, ser_idx)
        if j >= 0:
            his_idx = j + 2
        asp_idx = None
        if his_idx is not None:
            cands = [i for i in range(his_idx + 10, ser_idx) if seq[i] == "D"]
            if cands:
                asp_idx = min(cands, key=lambda i: abs((i - his_idx) - 24))
        cands129 = [i for i in range(max(0, ser_idx - 12), ser_idx) if seq[i] == "D"]
        asp129_idx = min(cands129, key=lambda i: abs((ser_idx - i) - 6)) if cands129 else None

        def fmt(idx):
            if idx is None:
                return None
            _ch, resseq, resname = residues[idx]
            return {"resname": resname, "resseq": resseq, "chain": ch, "seq_index": idx}

        result[ch] = {
            "n_residues": len(residues),
            "his": fmt(his_idx), "asp": fmt(asp_idx), "ser": fmt(ser_idx),
            "asp129_like": fmt(asp129_idx),
            "context_his": seq[max(0, (his_idx or 0) - 6):(his_idx or 0) + 7] if his_idx is not None else None,
            "context_asp": seq[max(0, (asp_idx or 0) - 6):(asp_idx or 0) + 7] if asp_idx is not None else None,
            "context_ser": seq[ser_idx - 8:ser_idx + 9],
            "sequence": seq,
        }
    return result


def kabsch_align(mobile, ref):
    mc = mobile.mean(axis=0)
    rc = ref.mean(axis=0)
    P = mobile - mc
    Q = ref - rc
    H = P.T @ Q
    U, _S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = U @ D @ Vt
    return P @ R + rc


def main(candidate_id: str, member_name: str) -> None:
    WORKDIR.mkdir(parents=True, exist_ok=True)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    traj_path = WORKDIR / f"{candidate_id}_trajectory.pdb"
    if not traj_path.exists():
        print(f"[{candidate_id}] extracting {member_name} ...", flush=True)
        with zipfile.ZipFile(ZIP_PATH) as zf, zf.open(member_name) as src, open(traj_path, "wb") as dst:
            while True:
                chunk = src.read(1 << 20)
                if not chunk:
                    break
                dst.write(chunk)
    print(f"[{candidate_id}] trajectory ready: {traj_path.stat().st_size/1e6:.0f} MB", flush=True)

    atoms = first_frame_atoms(traj_path)
    triad = identify_triad(atoms)
    print(f"[{candidate_id}] triad: {json.dumps(triad)[:1500]}", flush=True)

    # selected atom global indices (order = file order)
    bb_idx, ca_idx, lig_idx = [], [], []
    for i, a in enumerate(atoms):
        if a["record"] == "ATOM" and a["name"] in BB_NAMES:
            bb_idx.append(i)
            if a["name"] == "CA":
                ca_idx.append(i)
        elif a["record"] == "HETATM" and a["resname"] == "LIG":
            elem = (a["element"] or a["name"][:1]).upper()
            if elem != "H":
                lig_idx.append(i)
    selected = sorted(set(bb_idx) | set(lig_idx))
    sel_pos = {atom_i: k for k, atom_i in enumerate(selected)}
    ca_pos = [sel_pos[i] for i in ca_idx if i in sel_pos]
    bb_pos = [sel_pos[i] for i in bb_idx if i in sel_pos]
    lig_pos = [sel_pos[i] for i in lig_idx if i in sel_pos]
    ca_residues = [(atoms[i]["chain"], atoms[i]["resseq"], atoms[i]["resname"]) for i in ca_idx]

    # stream all frames, keeping selected atoms only
    frames_bb, frames_lig, frames_ca = [], [], []
    current = {}
    atom_counter = -1
    with open(traj_path, "r", encoding="utf-8", errors="ignore") as fh:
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
    ca_traj_raw = np.array(frames_ca)
    print(f"[{candidate_id}] frames={len(bb_traj)} bb_atoms={len(bb_pos)} lig_heavy={len(lig_pos)} ca={len(ca_pos)}", flush=True)

    # Kabsch-align every frame on CA, then RMSDs vs frame 0 (Angstrom)
    ref_ca = ca_traj_raw[0]
    ca_aligned = np.empty_like(ca_traj_raw)
    bb_aligned = np.empty_like(bb_traj)
    lig_aligned = np.empty_like(lig_traj)
    for f in range(len(bb_traj)):
        mc = ca_traj_raw[f].mean(axis=0)
        rc = ref_ca.mean(axis=0)
        P = ca_traj_raw[f] - mc
        Q = ref_ca - rc
        H = P.T @ Q
        U, _S, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(Vt.T @ U.T))
        R = U @ np.diag([1.0, 1.0, d]) @ Vt
        ca_aligned[f] = P @ R + rc
        bb_aligned[f] = (bb_traj[f] - mc) @ R + rc
        lig_aligned[f] = (lig_traj[f] - mc) @ R + rc
    assert np.allclose(ca_aligned[0], ref_ca, atol=1e-6), "Kabsch self-check failed"

    def rmsd_series(traj):
        d = traj - traj[0]
        return np.sqrt(np.mean(np.sum(d ** 2, axis=2), axis=1))

    bb_rmsd = rmsd_series(bb_aligned)
    lig_rmsd = rmsd_series(lig_aligned)
    rmsf = np.sqrt(np.sum(np.var(ca_aligned, axis=0), axis=1))
    rmsf_map = {f"{ch}:{rn}{rs}": float(v) for (ch, rs, rn), v in zip(ca_residues, rmsf)}

    triad_rmsf = {}
    for ch, info in triad.items():
        for label in ("his", "asp", "ser", "asp129_like"):
            e = info.get(label)
            if e:
                key = f"{e['chain']}:{e['resname']}{e['resseq']}"
                triad_rmsf[label] = {"traj_pdb": key, "rmsf_A": rmsf_map.get(key)}

    metrics = {
        "candidate_id": candidate_id,
        "n_frames": int(len(bb_rmsd)),
        "backbone_rmsd_A_mean": float(bb_rmsd.mean()),
        "backbone_rmsd_A_sd": float(bb_rmsd.std()),
        "ligand_rmsd_A_mean": float(lig_rmsd.mean()),
        "ligand_rmsd_A_sd": float(lig_rmsd.std()),
        "ligand_rmsd_A_max": float(lig_rmsd.max()),
        "backbone_rmsd_A_last100_mean": float(bb_rmsd[-100:].mean()),
        "ligand_rmsd_A_last100_mean": float(lig_rmsd[-100:].mean()),
        "mean_ca_rmsf_A": float(rmsf.mean()),
        "triad_identification": triad,
        "triad_ca_rmsf_A": triad_rmsf,
    }
    out_path = OUTDIR / f"{candidate_id}_metrics.json"
    out_path.write_text(json.dumps(metrics, indent=1), encoding="utf-8")
    # per-residue RMSF table
    rmsf_csv = OUTDIR / f"{candidate_id}_per_residue_rmsf.csv"
    with open(rmsf_csv, "w", encoding="utf-8") as fh:
        fh.write("chain,resseq,resname,ca_rmsf_A\n")
        for (ch, rs, rn), v in zip(ca_residues, rmsf):
            fh.write(f"{ch},{rs},{rn},{v:.4f}\n")
    print(f"[{candidate_id}] backboneRMSD {metrics['backbone_rmsd_A_mean']:.3f}±{metrics['backbone_rmsd_A_sd']:.3f} A | "
          f"ligandRMSD {metrics['ligand_rmsd_A_mean']:.3f}±{metrics['ligand_rmsd_A_sd']:.3f} A (max {metrics['ligand_rmsd_A_max']:.2f}) | "
          f"triadRMSF {triad_rmsf}", flush=True)
    traj_path.unlink(missing_ok=True)
    print(f"[{candidate_id}] wrote {out_path} + {rmsf_csv}; temp deleted", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
