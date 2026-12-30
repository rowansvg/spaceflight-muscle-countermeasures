#!/usr/bin/env python3
"""
Docking validation and rescoring for ACVR2B (PDB 2QLU).

Two questions are asked of the docking, and both are answered before any score
is interpreted:

  1. Pose:    re-dock the ligand present in the crystal structure. Does the
              scoring function rank the near-native pose first?
  2. Potency: do the scores order 13 compounds of known measured affinity?

The same poses are rescored under three scoring functions (vina, vinardo,
dkoes_scoring) via smina, so that search and scoring are separated: if a
near-native pose is present but ranked low, the search is adequate and the
scoring function is the limiting step.

Usage:
    python 03_docking_rescore.py --dock-dir .cache/dock --binders acvr2b_known_binders.csv
"""
import argparse
import os
import re
import subprocess

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import linear_sum_assignment

SCORING = ("vina", "vinardo", "dkoes_scoring")


def heavy_coords(lines):
    """Heavy-atom coordinates and element symbols from PDB/PDBQT lines."""
    xyz, el = [], []
    for ln in lines:
        if ln.startswith(("ATOM", "HETATM")):
            e = ln[76:78].strip().upper()
            if e.startswith("H"):          # H, HD, HS
                continue
            xyz.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            el.append(e[0])
    return np.array(xyz), el


def sym_rmsd(cA, eA, cB, eB):
    """
    Symmetry-tolerant in-place RMSD: optimal atom assignment within each
    element, no superposition. Superposing would measure shape similarity;
    we want distance from the crystal pose in the crystal frame.
    """
    if len(cA) != len(cB):
        return np.nan
    tot = n = 0
    for e in set(eA):
        ia = [i for i, x in enumerate(eA) if x == e]
        ib = [i for i, x in enumerate(eB) if x == e]
        if len(ia) != len(ib):
            return np.nan
        d2 = ((cA[ia][:, None, :] - cB[ib][None, :, :]) ** 2).sum(-1)
        r, c = linear_sum_assignment(d2)
        tot += d2[r, c].sum()
        n += len(ia)
    return float(np.sqrt(tot / n))


def split_models(path, outdir, stem):
    """Split a multi-MODEL pdbqt into single-model files smina will accept."""
    os.makedirs(outdir, exist_ok=True)
    files, cur = [], []
    for ln in open(path):
        if ln.startswith("MODEL"):
            cur = []
            continue
        if ln.startswith("ENDMDL"):
            f = os.path.join(outdir, f"{stem}_p{len(files) + 1}.pdbqt")
            open(f, "w").writelines(cur)
            files.append(f)
            continue
        cur.append(ln)
    return files


def affinity(receptor, ligand, scoring):
    p = subprocess.run(
        ["smina", "-r", receptor, "-l", ligand, "--score_only", "--scoring", scoring],
        capture_output=True, text=True,
    )
    m = re.search(r"Affinity:\s*(-?\d+\.?\d*)", p.stdout)
    return float(m.group(1)) if m else np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dock-dir", required=True)
    ap.add_argument("--binders", required=True)
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    D = a.dock_dir
    rec = os.path.join(D, "receptor.pdbqt")
    tmp = os.path.join(D, "rescore")

    # ---- 1. pose test ------------------------------------------------------
    cX, eX = heavy_coords(open(os.path.join(D, "ade_xtal.pdb")).read().splitlines(True))
    poses = split_models(os.path.join(D, "ade_out_12.pdbqt"), tmp, "ade")
    rows = []
    for i, f in enumerate(poses, 1):
        cP, eP = heavy_coords(open(f).read().splitlines(True))
        rows.append(dict(pose=i, rmsd=sym_rmsd(cX, eX, cP, eP),
                         **{s: affinity(rec, f, s) for s in SCORING}))
    pose = pd.DataFrame(rows)
    print("\n=== pose test: which scoring function ranks the near-native pose first? ===")
    print(pose.round(3).to_string(index=False))
    for s in SCORING:
        top = pose.loc[pose[s].idxmin()]
        print(f"  {s:14s} top pose RMSD = {top.rmsd:.2f} A"
              f"  {'PASS' if top.rmsd < 2 else 'FAIL'}")
    pose.to_csv(os.path.join(a.outdir, "docking_rescoring_poses.csv"), index=False)

    # ---- 2. potency test ---------------------------------------------------
    binders = pd.read_csv(a.binders)
    rows = []
    for cid in binders.chembl_id:
        fs = split_models(os.path.join(D, "poses", f"{cid}_out.pdbqt"), tmp, cid)
        rows.append({"chembl_id": cid, "n_poses": len(fs),
                     **{s: np.nanmin([affinity(rec, f, s) for f in fs]) for s in SCORING}})
    lig = binders.merge(pd.DataFrame(rows), on="chembl_id")

    n = len(lig)
    crit = stats.t.ppf(0.975, n - 2)
    needed = crit / np.sqrt(n - 2 + crit ** 2)
    print(f"\n=== potency test (n={n}; |rho| > {needed:.3f} required for p<0.05) ===")
    for s in SCORING:
        rho, p = stats.spearmanr(lig[s], lig.pchembl)
        print(f"  {s:14s} Spearman rho = {rho:+.3f} (p={p:.3f})"
              f"  {'PASS' if abs(rho) > needed and rho < 0 else 'FAIL'}")
    lig.to_csv(os.path.join(a.outdir, "docking_rescoring_potency.csv"), index=False)

    print("\nA negative rho is the correct direction: a better (more negative)")
    print("score should go with a higher pChEMBL. A positive rho is backwards.")


if __name__ == "__main__":
    main()
