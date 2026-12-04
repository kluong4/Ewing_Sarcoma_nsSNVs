"""Score AlphaFold 3 model_0 PDBs and export paired mutant/WT scores."""

import argparse
import csv
import math
from importlib import import_module
from pathlib import Path
import re

DEFAULT_ROOT = Path(
    "processed_data/E_Structure_Based_Prediction/folds_2026_10_31_04_27"
)
OMIT_POSITIONS = {8: (), 9: (), 10: (6,), 11: (6, 7)}
MUTATIONS = (
    "TP53 G245V", "TP53 R249M", "YAP1 R335W", "YAP1 R335W",
    "TP53 R249M", "YAP1 R335W", "TP53 C135F",
    "TP53 R273C", "SMO I408T",
)


def score_columns(score, include_ba=False):
    if score is None:
        return ("", "", "") if include_ba else ("", "")

    if score > 0.5:
        category = "Strong binder"
    elif score >= 0.4:
        category = "Medium binder"
    elif score >= 0.1:
        category = "Weak binder"
    else:
        category = "Non-binder"
    if include_ba:
        return (score, round(50_000 ** (1 - score)), category)
    return (score, category)



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("--output", type=Path, help="Override the output CSV path")
    parser.add_argument("--include-ba", action="store_true",
                        help="Include back-transformed predicted affinity in nM")
    args = parser.parse_args()
    root = args.root.expanduser().resolve()
    if not root.is_dir():
        parser.error(f"Input folder not found: {root}")

    output = args.output or root / "3pHLA_model_0_MUT_vs_WT.csv"
    output = output.expanduser()
    scorer = import_module("score3pHLA.score")
    import numpy as np

    def score_rosetta_model(pdb_path, peptide_length):
        if peptide_length not in OMIT_POSITIONS:
            raise ValueError(f"Unsupported peptide length: {peptide_length}")

        scorefxn = scorer.pyrosetta.get_fa_scorefxn()
        pose = scorer.pyrosetta.pose_from_pdb(pdb_path)
        chain = pose.num_chains()
        first = pose.chain_begin(chain)
        last = pose.chain_end(chain)
        if pose.pdb_info().chain(first) != "C" or last - first + 1 != peptide_length:
            raise ValueError("Expected chain C to be the final peptide chain")

        scorefxn(pose)
        energies = pose.energies().residue_total_energies_array()[first - 1:last]
        if peptide_length == 8:
            # Insert a zero feature row at model slot P6, preserving the C-terminal slot.
            energies = np.concatenate(
                (energies[:5], np.zeros_like(energies[:1]), energies[5:]),
                axis=0,
            )
        omitted = OMIT_POSITIONS[peptide_length]
        if omitted:
            energies = np.delete(energies, [position - 1 for position in omitted], axis=0)
        return scorer.pppene_to_array(str(energies))

    scorer.score_rosetta = score_rosetta_model
    inputs = {}
    for folder in sorted(root.iterdir()):
        match = re.fullmatch(r"rank(\d+)_(mut|wt)_(\d+)mer", folder.name, re.I)
        if folder.is_dir() and match:
            rank, label, length = match.groups()
            inputs.setdefault((int(rank), label.lower()), []).append((folder, int(length)))

    def score_candidate(rank, label):
        candidates = inputs.get((rank, label), [])
        if len(candidates) != 1:
            return None, "", f"Expected one folder, found {len(candidates)}"

        folder, length = candidates[0]
        models = sorted(folder.rglob("*model_0.pdb"))
        if len(models) != 1:
            return None, "", f"Expected one model_0 PDB, found {len(models)}"

        pdb_path = models[0]
        relative_path = str(pdb_path.relative_to(root))
        if length not in OMIT_POSITIONS:
            return None, relative_path, f"Unsupported peptide length: {length}"

        try:
            value = float(scorer.score(str(pdb_path), "A0201"))
            if not math.isfinite(value) or not 0 <= value <= 1:
                raise ValueError(f"Invalid 3pHLA-score: {value}")
        except Exception as exc:
            return None, relative_path, f"{type(exc).__name__}: {exc}"

        status = "OK"
        if length == 8:
            status = "OK (exploratory 8-mer, P6 zero-padded)"
        if length == 11:
            status = "OK (exploratory 11-mer, P6/P7 features omitted)"
        return value, relative_path, status

    mut_columns = ["MUT_score"]
    wt_columns = ["WT_score"]
    if args.include_ba:
        mut_columns.append("MUT_ba (nM)")
        wt_columns.append("WT_ba (nM)")
    mut_columns.append("MUT_category")
    wt_columns.append("WT_category")

    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "Rank", "Mutation", "length",
            *mut_columns, *wt_columns,
        ])
        for rank, mutation in enumerate(MUTATIONS, start=1):
            mut, mut_pdb, mut_status = score_candidate(rank, "mut")
            wt, wt_pdb, wt_status = score_candidate(rank, "wt")
            lengths = {
                folders[0][1]
                for label in ("mut", "wt")
                if len(folders := inputs.get((rank, label), [])) == 1
            }
            length = next(iter(lengths)) if len(lengths) == 1 else ""
            if len(lengths) > 1:
                print(f"Rank {rank}: MUT and WT folder lengths differ", flush=True)
            writer.writerow([
                rank, mutation, length, *score_columns(mut, args.include_ba), *score_columns(wt, args.include_ba)
            ])
            print(f"Rank {rank}: MUT {mut_status} | WT {wt_status}", flush=True)
            if mut is None and mut_pdb:
                print(f"  MUT input: {mut_pdb}", flush=True)
            if wt is None and wt_pdb:
                print(f"  WT input: {wt_pdb}", flush=True)

    print(f"Saved: {output.resolve()}")


if __name__ == "__main__":
    main()
