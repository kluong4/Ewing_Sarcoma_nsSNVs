"""Score HADDOCK PDBs and export paired mutant/WT scores."""

import argparse
import csv
import math
from importlib import import_module
from pathlib import Path
import re
from tempfile import TemporaryDirectory

OMIT_POSITIONS = {8: (), 9: (), 10: (6,), 11: (6, 7)}
MUTATIONS = (
    'TP53 G245V',
    'TP53 R249M',
    'YAP1 R335W',
    'YAP1 R335W',
    'TP53 R249M',
    'YAP1 R335W',
    'TP53 C135F',
    'TP53 R273C',
    'SMO I408T',
)

EXPECTED_PEPTIDES = (
    ('YMCNSSCMGG', 'YMCNSSCMGV'),
    ('RRPILTIITL', 'RMPILTIITL'),
    ('AMRNINPST', 'AMWNINPST'),
    ('AMRNINPSTA', 'AMWNINPSTA'),
    ('GMNRRPILTII', 'GMNRMPILTII'),
    ('LLRQAMRNI', 'LLRQAMWNI'),
    ('ALNKMFCQLA', 'ALNKMFFQLA'),
    ('LLGRNSFEVRV', 'LLGRNSFEVCV'),
    ('VLAPIGLVLIV', 'VLAPTGLVLIV'),
)

# Cluster IDs in the supplied HADDOCK workbook's left-to-right score order (MUT, WT).
CLUSTER_ORDER = (
    ((1, 3, 2, 5, 4, 6, 17, 7, 8, 9), (2, 1, 3, 12, 9, 4, 5, 8, 7, 13)),
    ((3, 2, 1, 12, 6, 10, 5, 11, 7, 8), (3, 1, 5, 2, 16, 4, 15, 7, 6, 18)),
    ((2, 10, 1, 3, 4, 9, 7, 5, 11, 8), (10, 2, 1, 4, 5, 7, 3, 6, 12, 8)),
    ((5, 2, 3, 1, 8, 6, 11, 4, 10, 12), (2, 1, 4, 3, 9, 5, 7, 10, 8, 6)),
    ((3, 2, 1, 7, 6, 4, 13, 9, 12, 5), (3, 2, 4, 1, 5, 6, 10, 7, 9, 8)),
    ((), ()),  # Rank 6 has no supplied workbook order.
    ((1, 5, 12, 3, 6, 4, 2, 7, 18, 8), (2, 5, 1, 6, 7, 8, 3, 13, 11, 10)),
    ((3, 2, 1, 6, 9, 15, 5, 18, 10, 8), (4, 3, 1, 2, 5, 8, 6, 12, 9, 7)),
    ((1, 6, 2, 8, 3, 4, 13, 9, 12, 11), (1, 3, 7, 2, 10, 14, 16, 13, 9, 5)),
)


def prepare_haddock_pdb(source, destination):
    """Write heavy-atom coordinates with explicit chain boundaries."""
    previous_chain = None
    with Path(source).open(encoding="ascii") as original, destination.open(
        "w", encoding="ascii"
    ) as prepared:
        for line in original:
            if line.startswith("TER"):
                if previous_chain is not None:
                    prepared.write("TER   \n")
                    previous_chain = None
                continue
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            if line[76:78].strip().upper() in {"H", "D"}:
                continue
            chain = line[21]
            if previous_chain is not None and chain != previous_chain:
                prepared.write("TER   \n")
            prepared.write(line.rstrip("\r\n") + "\n")
            previous_chain = chain
        if previous_chain is not None:
            prepared.write("TER   \n")
        prepared.write("END   \n")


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
    parser.add_argument("--root", type=Path, default=Path(
        "~/Desktop/Practicum/Ewing_Sarcoma_nsSNVs/processed_data/"
        "E_Structure_Based_Prediction/HADDOCK/outputs"
    ))
    parser.add_argument("--list-models", action="store_true",
                        help="List available PDBs without scoring")
    parser.add_argument("--peptide-chain", default="B",
                        help="Peptide chain ID in the HADDOCK PDBs (default B)")
    parser.add_argument("--output", type=Path, help="Override the output CSV path")
    parser.add_argument("--include-ba", action="store_true",
                        help="Include back-transformed predicted affinity in nM")
    args = parser.parse_args()
    root = args.root.expanduser().resolve()
    if not root.is_dir():
        parser.error(f"Input folder not found: {root}")

    inputs = {}
    for folder in sorted(root.iterdir()):
        match = re.fullmatch(r"\d+-rank(\d+)_(mut|wt)_free_summary", folder.name, re.I)
        if folder.is_dir() and match and 1 <= int(match[1]) <= len(MUTATIONS):
            rank, label = match.groups()
            inputs.setdefault((int(rank), label.lower()), []).append(folder)

    if args.list_models:
        for (rank, label), folders in sorted(inputs.items()):
            for folder in folders:
                names = sorted(path.name for path in folder.rglob("cluster*_*.pdb"))
                print(f"Rank {rank} {label.upper()} ({folder.name}): {', '.join(names)}")
        return

    output = args.output or root.parent / "HADDOCK_3pHLA_all_poses_MUT_vs_WT.csv"
    output = output.expanduser()
    scorer = import_module("score3pHLA.score")
    import numpy as np

    def score_rosetta_model(pdb_path, peptide_length):
        if peptide_length not in OMIT_POSITIONS:
            raise ValueError(f"Unsupported peptide length: {peptide_length}")

        scorefxn = scorer.pyrosetta.get_fa_scorefxn()
        with TemporaryDirectory(prefix="haddock-3phla-") as directory:
            prepared_path = Path(directory) / "prepared.pdb"
            prepare_haddock_pdb(pdb_path, prepared_path)
            pose = scorer.pyrosetta.pose_from_pdb(str(prepared_path))
        pdb_info = pose.pdb_info()
        chain_ids = [pdb_info.chain(i) for i in range(1, pose.total_residue() + 1)]
        peptide_rows = [
            index for index, chain_id in enumerate(chain_ids)
            if chain_id == args.peptide_chain
        ]
        if len(peptide_rows) != peptide_length:
            raise ValueError(
                f"PyRosetta retained {len(peptide_rows)} residues for PDB chain "
                f"{args.peptide_chain!r}, expected {peptide_length}. "
                f"Chain IDs after import: {sorted(set(chain_ids))!r}"
            )

        scorefxn(pose)
        energies = pose.energies().residue_total_energies_array()[peptide_rows]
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
    from Bio.PDB import PDBParser
    from Bio.SeqUtils import seq1
    pdb_parser = PDBParser(QUIET=True)

    def collect_models(rank, label, order):
        positions = {cluster: index for index, cluster in enumerate(order, start=1)}
        models = {}
        for folder in inputs.get((rank, label), []):
            for pdb_path in sorted(folder.rglob("*")):
                if not pdb_path.is_file() or pdb_path.suffix.lower() != ".pdb":
                    continue
                match = re.fullmatch(r"cluster(\d+)_(\d+)\.pdb", pdb_path.name, re.I)
                if match:
                    cluster, member = map(int, match.groups())
                    key = (positions.get(cluster, 0), member)
                    if key[0] and key not in models:
                        models[key] = (cluster, pdb_path)
                        continue
                else:
                    cluster = ""
                # Give extra or duplicate structures their own rows after the ranked PDBs.
                models[(0, len(models) + 1)] = (cluster, pdb_path)
        return models

    def score_model(model, expected_sequence):
        if model is None:
            return None, None, "Missing PDB"
        _, pdb_path = model
        print(f"Scoring {pdb_path.relative_to(root)}", flush=True)
        length = None
        try:
            model = pdb_parser.get_structure("complex", str(pdb_path))[0]
            residues = list(model[args.peptide_chain].get_residues())
            length = len(residues)
            sequence = seq1(''.join(residue.resname for residue in residues),
                            custom_map={'HID': 'H', 'HIE': 'H', 'HIP': 'H',
                                        'HSD': 'H', 'HSE': 'H', 'HSP': 'H'})
            if sequence != expected_sequence:
                raise ValueError(f"Expected peptide {expected_sequence}, found {sequence}")
            if length not in OMIT_POSITIONS:
                raise ValueError(f"Unsupported peptide length: {length}")
            value = float(scorer.score(str(pdb_path), "A0201"))
            if not math.isfinite(value) or not 0 <= value <= 1:
                raise ValueError(f"Invalid 3pHLA-score: {value}")
        except Exception as exc:
            return None, length, f"{type(exc).__name__}: {exc}"

        status = "OK"
        if length == 8:
            status = "OK (exploratory 8-mer, P6 zero-padded)"
        if length == 11:
            status = "OK (exploratory 11-mer, P6/P7 features omitted)"
        return value, length, status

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
            "MUT_cluster_rank", "MUT_cluster_name", *mut_columns,
            "WT_cluster_rank", "WT_cluster_name", *wt_columns,
        ])
        for rank, (mut_order, wt_order) in enumerate(CLUSTER_ORDER, start=1):
            wt_sequence, mut_sequence = EXPECTED_PEPTIDES[rank - 1]
            mut_models = collect_models(rank, "mut", mut_order)
            wt_models = collect_models(rank, "wt", wt_order)
            expected = {(position, member) for position in range(1, max(len(mut_order), len(wt_order)) + 1)
                        for member in range(1, 5)}
            keys = sorted(expected | mut_models.keys() | wt_models.keys(),
                          key=lambda key: (key[0] == 0, key))
            for key in keys:
                position, member = key
                mut_model = mut_models.get(key)
                wt_model = wt_models.get(key)
                # Extra PDBs have no workbook rank and are reported independently.
                pairs = [(mut_model, wt_model)] if position else [
                    pair for pair in ((mut_model, None), (None, wt_model)) if any(pair)
                ]
                for mut_input, wt_input in pairs:
                    mut, mut_length, mut_status = score_model(mut_input, mut_sequence)
                    wt, wt_length, wt_status = score_model(wt_input, wt_sequence)
                    lengths = {mut_length, wt_length} - {None}
                    length = next(iter(lengths)) if len(lengths) == 1 else ""
                    mut_name = mut_input[1].stem if mut_input else ""
                    wt_name = wt_input[1].stem if wt_input else ""
                    writer.writerow([
                        rank, MUTATIONS[rank - 1], length,
                        position if mut_input and position else "", mut_name,
                        *score_columns(mut, args.include_ba),
                        position if wt_input and position else "", wt_name,
                        *score_columns(wt, args.include_ba),
                    ])
                    for side, model, status in (
                        ("MUT", mut_input, mut_status), ("WT", wt_input, wt_status)
                    ):
                        if status != "OK" and (model is not None or position):
                            print(
                                f"Rank {rank} {side}, cluster rank {position}, "
                                f"member {member}: {status}", flush=True
                            )

    print(f"Saved: {output.resolve()}")


if __name__ == "__main__":
    main()
