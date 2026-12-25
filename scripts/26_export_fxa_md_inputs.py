"""Export FXa (1XKA) counter-MD inputs for P5-002_anion / P5-002 / P5-093.

Same method as the DENV md_inputs_phase5 export: Meeko mk_export.py on the
Phase 5 FXa Vina pose -> SDF; explicit carboxylate deprotonation for the
anionic entry only (degree-1 carboxyl O, enol untouched); RDKit AddHs;
ligand graph verified against the Phase 5 leads CSV; complex PDB =
1XKA clean receptor + ligand HETATM (chain L) in the docked frame.
Outputs md_inputs_fxa/*.pdb/.sdf + md_inputs_fxa.zip (flat filenames).
"""
import subprocess
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import pandas as pd
from rdkit import Chem

ROOT = Path(__file__).resolve().parent.parent
LEADS = ROOT / "docking/results/phase5_unified_mw500_leads.csv"
RECEPTOR = ROOT / "docking/receptor/offtarget/1XKA_human_factor_Xa_clean.pdb"
POSE_DIR = ROOT / "docking/results/offtarget_poses"
OUTDIR = ROOT / "md_inputs_fxa"
ENTRIES = ["P5-002_anion", "P5-002", "P5-093"]


def anionize_heavy(mol):
    em = Chem.RWMol(mol)
    done = False
    for a in em.GetAtoms():
        if a.GetSymbol() != "C" or a.GetIsAromatic():
            continue
        has_carbonyl = any(b.GetBondType() == Chem.BondType.DOUBLE
                           and b.GetOtherAtom(a).GetSymbol() == "O" for b in a.GetBonds())
        if not has_carbonyl:
            continue
        for b in a.GetBonds():
            o = b.GetOtherAtom(a)
            if b.GetBondType() == Chem.BondType.SINGLE and o.GetSymbol() == "O" and o.GetDegree() == 1:
                if o.GetFormalCharge() == -1:
                    done = True
                elif o.GetFormalCharge() == 0:
                    o.SetFormalCharge(-1)
                    o.SetNumExplicitHs(0)
                    done = True
    if not done:
        return None
    out = em.GetMol()
    Chem.SanitizeMol(out)
    return out


def pdb_line(serial, name, resname, chain, resseq, x, y, z, elem):
    return f"HETATM{serial:5d} {name:<4s} {resname:>3s} {chain}{resseq:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}"


def main() -> None:
    leads = pd.read_csv(LEADS)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    for f in OUTDIR.iterdir():
        f.unlink()
    receptor_lines = [l for l in RECEPTOR.read_text().splitlines() if not l.startswith("END")]
    print(f"receptor lines: {len(receptor_lines)}")
    for eid in ENTRIES:
        row = leads[leads["entry_id"] == eid].iloc[0]
        slug = "p5_" + eid.lower()
        pose = POSE_DIR / f"phase5_{slug}_human_factor_Xa_vina_exh8.pdbqt"
        assert pose.exists(), pose
        sdf_raw = OUTDIR / f".tmp_{eid}.sdf"
        res = subprocess.run(["mk_export.py", str(pose), "-s", str(sdf_raw)],
                             capture_output=True, text=True, timeout=300)
        assert res.returncode == 0 and sdf_raw.exists(), res.stderr[-400:]
        mol = next(m for m in Chem.SDMolSupplier(str(sdf_raw), removeHs=False) if m is not None)
        if row["protonation_state"] == "anionic_COO_minus":
            mol = anionize_heavy(mol)
            assert mol is not None, eid
        smi_out = Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True)
        match = smi_out == row["canonical_smiles"]
        mol_h = Chem.AddHs(mol, addCoords=True)
        sdf_path = OUTDIR / f"ligand_{eid}.sdf"
        writer = Chem.SDWriter(str(sdf_path))
        writer.write(mol_h)
        writer.close()
        conf = mol_h.GetConformer()
        lig_lines = []
        serial = len(receptor_lines) + 1
        for a in mol_h.GetAtoms():
            p = conf.GetAtomPosition(a.GetIdx())
            nm = (a.GetSymbol() + str(a.GetIdx()))[:4]
            lig_lines.append(pdb_line(serial, nm, "LIG", "L", 1, p.x, p.y, p.z, a.GetSymbol().upper()))
            serial += 1
        complex_path = OUTDIR / f"complex_{eid}_fxa_1xka.pdb"
        complex_path.write_text("\n".join(receptor_lines + lig_lines + ["END", ""]) + "\n", encoding="utf-8")
        sdf_raw.unlink(missing_ok=True)
        print(f"{eid} | {row['protonation_state']} | smiles_match={match} | heavy={mol.GetNumHeavyAtoms()} | atoms_with_H={mol_h.GetNumAtoms()}")
        assert match, f"SMILES mismatch for {eid}:\n expected {row['canonical_smiles']}\n got      {smi_out}"
    zpath = ROOT / "md_inputs_fxa.zip"
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in sorted(OUTDIR.iterdir()):
            if f.is_file():
                zf.write(f, f.name)
    print(f"zip: {zpath} ({zpath.stat().st_size} bytes)")
    for f in sorted(OUTDIR.iterdir()):
        print(" ", f.name, f.stat().st_size)


if __name__ == "__main__":
    main()
