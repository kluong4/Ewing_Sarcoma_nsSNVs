#!/usr/bin/env python3
"""Select TP53 CDSs by GEMORNA naturalness and generate a shared UTR pool."""
import argparse
import csv
from decimal import Decimal
import re
import subprocess
import sys
from pathlib import Path

from itertools import product
from io import StringIO
from urllib.parse import urlencode
from urllib.request import urlopen

REFERENCE_FASTA = (
    "https://raw.githubusercontent.com/NAalytics/"
    "Assemblies-of-putative-SARS-CoV2-spike-encoding-mRNA-sequences-for-vaccines-"
    "BNT-162b2-and-mRNA-1273/main/Figure1Figure2_032321.fasta"
)
REFERENCE_HEADER = "Figure1_032321_Spike-encoding_contig_assembled_from_BioNTech/Pfizer_BNT-162b2_vaccine"

NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
CDS_PATTERN = (
    rf"(?im)^\s*(?:(?:CDS|sequence)\s*[:=]\s*)?"
    rf"(?P<sequence>[ACGTU]{{9,}})\s*(?:[,;]\s*)?"
    rf"(?:naturalness(?:[ _]+score)?\s*[:=]\s*)?(?P<score>{NUMBER})\s*$"
)
UTR_PATTERN = rf"(?im)^\s*(?:(?:[35]'?\s*UTR|UTR|sequence)\s*[:=]\s*)?([ACGTU]{{9,}})(?:[\t ,;]+{NUMBER})?[ \t]*$"
RANKS = ("rank1", "rank2")
LENGTHS = ("short", "medium", "long")
STOPS = {"TAA", "TAG", "TGA"}
CODONS = dict(zip(
    map("".join, product("TCAG", repeat=3)),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
))


def dna(sequence):
    return sequence.upper().replace("U", "T")


def run(args, mode, option, value, log):
    command = [
        sys.executable, "src/generate.py", "--mode", mode,
        "--ckpt_path", f"checkpoints/gemorna_{mode}.pt", option, value,
    ]
    return run_command(args, command, log)


def run_command(args, command, log):
    result = subprocess.run(command, cwd=args.gemorna_repo, capture_output=True, text=True)
    log.write_text(result.stdout + "\n" + result.stderr, encoding="utf-8")
    if result.returncode:
        raise ValueError(f"GEMORNA exited with status {result.returncode}. See {log}")
    return result.stdout


def generate_cds(args, target, pattern):
    rank = target["target_id"]
    peptide = target["mutant_peptide"].strip().upper()
    if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", peptide):
        raise ValueError(f"{rank}: invalid mutant_peptide")
    protein = peptide if peptide.startswith("M") else "M" + peptide
    candidates = {}
    for attempt in range(1, args.max_runs + 1):
        log = args.out / "logs" / f"{rank}_cds_{attempt:02}.log"
        output = run(args, "cds", "--protein_seq", protein, log)
        matches = list(pattern.finditer(output))
        if not matches:
            raise ValueError(f"Could not parse CDS and naturalness from {log}. "
                             "Use --cds-regex if your GEMORNA build prints a different format.")
        for match in matches:
            raw = dna(match["sequence"])
            naturalness = Decimal(match["score"])
            if not 0 <= naturalness <= 1:
                raise ValueError(f"Expected naturalness on the 0–1 scale in {log}")
            appended_stop = len(raw) == 3 * len(protein)
            cds = raw + "TAA" if appended_stop else raw
            if (len(cds) != 3 * (len(protein) + 1) or not cds.startswith("ATG")
                    or cds[-3:] not in STOPS or "".join(CODONS[codon] for codon in re.findall("...", cds[:-3])) != protein):
                continue
            if cds not in candidates or naturalness > candidates[cds]["cds_naturalness"]:
                candidates[cds] = dict(
                    target_id=rank, mutant_peptide=peptide, orf_protein=protein,
                    cds_sequence=cds, scored_sequence=raw, stop_appended=appended_stop,
                    cds_naturalness=naturalness,
                )
            if len(candidates) >= args.cds_count:
                ordered = sorted(candidates.values(), key=lambda row: (
                    -row["cds_naturalness"], row["cds_sequence"]
                ))
                for index, row in enumerate(ordered, 1):
                    row["tx_id"] = f"{rank}_candidate_{index:02}"
                    row["selected"] = index <= 2
                return ordered
    raise ValueError(f"{rank}: obtained {len(candidates)} unique valid CDSs "
                     f"out of {args.cds_count} requested. See the generation logs.")


def generate_utrs(args, mode, length, pattern):
    sequences = {}
    for attempt in range(1, args.max_runs + 1):
        log = args.out / "logs" / f"{mode}_{length}_{attempt:02}.log"
        output = run(args, mode, "--utr_length", length, log)
        matches = list(pattern.finditer(output))
        if not matches:
            raise ValueError(f"Could not parse generated UTR sequences from {log}. "
                             "Use --utr-regex if your GEMORNA build prints a different format.")
        for match in matches:
            sequence = dna(match[1])
            sequences.setdefault(sequence, None)
            if len(sequences) >= args.utr_count:
                return [
                    dict(utr_id=f"{mode}_{length}_{index:02}", utr_type=mode,
                         length_category=length, length_nt=len(seq), utr_sequence=seq)
                    for index, seq in enumerate(sequences, 1)
                ]
    raise ValueError(f"{mode} {length}: obtained {len(sequences)} unique UTRs "
                     f"out of {args.utr_count} requested. See the generation logs.")


def score_utrs(args, rows):
    if not rows:
        raise ValueError("The UTR CSV is empty.")
    required = {"utr_id", "utr_type", "utr_sequence"}
    if not required.issubset(rows[0]):
        raise ValueError("UTR CSV requires utr_id, utr_type, and utr_sequence.")
    ids = [row["utr_id"] for row in rows]
    if len(set(ids)) != len(ids) or any(not re.fullmatch(r"[\w-]+", name) for name in ids):
        raise ValueError("UTR IDs must be unique and contain only letters, numbers, underscores, or hyphens.")
    predictors = {"5utr": ("main_pred5UTR", "5utr"), "3utr": ("main_pred3UTR", "3utr")}
    log_dir = args.out / "utr_score_logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    for row in rows:
        mode = row["utr_type"]
        if mode not in predictors:
            raise ValueError(f"Unknown UTR type: {mode}")
        script, checkpoint = predictors[mode]
        script = f"src/{script}.py"
        checkpoint = f"checkpoints/{checkpoint}.pt"
        for path in (script, checkpoint):
            if not (args.gemorna_repo / path).is_file():
                raise ValueError(f"Missing GEMORNA file: {path}")
        sequence = dna(row["utr_sequence"].strip())
        if not re.fullmatch(r"[ACGT]+", sequence):
            raise ValueError(f"Invalid UTR sequence: {row['utr_id']}")
        log = log_dir / f"{row['utr_id']}.log"
        print(f"Scoring {row['utr_id']}", flush=True)
        output = run_command(args, [
            sys.executable, script, "--ckpt_path", checkpoint, "--sequence", sequence,
        ], log)
        matches = re.findall(rf"(?im)^[ \t]*{sequence}[ \t]+({NUMBER})[ \t]*\r?$", output)
        if len(matches) != 1:
            raise ValueError(f"Expected one GEMORNA prediction for {row['utr_id']}. See {log}")
        row["gemorna_score"] = matches[0]
    return rows


def reference_utrs(path):
    if path is None:
        with urlopen(REFERENCE_FASTA, timeout=45) as response:
            fasta = response.read().decode("utf-8")
    else:
        fasta = path.read_text(encoding="utf-8")
    records = [record.splitlines() for record in fasta.split(">") if record.strip()]
    matches = [record for record in records if record[0].startswith(REFERENCE_HEADER)]
    if len(matches) != 1:
        raise ValueError("Expected one BNT162b2 Figure 1 record in the reference FASTA.")
    sequence = dna("".join("".join(matches[0][1:]).split()))
    # Regulatory coordinates are one-based and inclusive. Position 1 denotes the cap.
    if not re.fullmatch(r"[ACGT]+", sequence) or len(sequence) < 4175 or (
        sequence[:2] != "GA" or sequence[54:57] != "ATG"
        or sequence[3876:3879] not in STOPS or sequence[4174] != "A"
    ):
        raise ValueError("The BNT162b2 assembly does not match the expected UTR boundaries.")
    return [
        dict(utr_id=f"{mode}_reference", utr_type=mode, length_category="reference",
             length_nt=len(utr), utr_sequence=utr)
        for mode, utr in (("5utr", sequence[1:54]), ("3utr", sequence[3879:4174]))
    ]


def reference_cds(target, records, refseq_dir):
    from Bio import SeqIO

    accession = target["accession"]
    if not re.fullmatch(r"NM_\d+\.\d+", accession):
        raise ValueError(f"Expected a versioned RefSeq accession: {accession}")
    if accession not in records:
        if refseq_dir:
            record = SeqIO.read(refseq_dir / f"{accession}.gb", "genbank")
        else:
            query = urlencode(dict(db="nuccore", id=accession, rettype="gb", retmode="text"))
            with urlopen(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?{query}",
                         timeout=45) as response:
                record = SeqIO.read(StringIO(response.read().decode("utf-8")), "genbank")
        features = [feature for feature in record.features if feature.type == "CDS"]
        if record.id != accession or len(features) != 1:
            raise ValueError(f"Expected {accession} with one annotated CDS.")
        records[accession] = dna(str(features[0].extract(record.seq)))

    wild = records[accession]
    start, end = int(target["pep_start"]), int(target["pep_end"])
    variant = re.fullmatch(r"c\.([1-9]\d*)([ACGT])>([ACGT])", target["variant"])
    if not variant or not 1 <= start <= end < len(wild) // 3:
        raise ValueError(f"Invalid CDS variant or peptide window for {target['target_id']}.")
    position, ref, alt = variant.groups()
    index = int(position) - 1
    if not 3 * (start - 1) <= index < 3 * end or wild[index] != ref or ref == alt:
        raise ValueError(f"Variant {variant[0]} disagrees with RefSeq or the peptide window.")
    mutant = wild[:index] + alt + wild[index + 1:]
    payload = mutant[3 * (start - 1):3 * end]
    peptide = target["mutant_peptide"].strip().upper()
    if "".join(CODONS.get(codon, "?") for codon in re.findall("...", payload)) != peptide:
        raise ValueError(f"Reference-derived CDS did not translate to {peptide}.")
    return ("" if peptide.startswith("M") else "ATG") + payload + "TAA"


def select_utrs(rows):
    chosen = []
    for mode in ("5utr", "3utr"):
        candidates = [row for row in rows if row["utr_type"] == mode
                      and row["length_category"] != "reference"]
        ordered = sorted(candidates, key=lambda row: (
            -Decimal(row["gemorna_score"]), row["utr_id"]
        ))
        unique = {}
        for row in ordered:
            unique.setdefault(row["utr_sequence"], row)
        ordered = list(unique.values())
        if len(ordered) < 2:
            raise ValueError(f"Expected at least two distinct generated {mode} sequences.")
        chosen.extend({**row, "selection_rank": index}
                      for index, row in enumerate(ordered[:2], 1))
    return chosen


def assemble_mrna(target_id, design, peptide, cds, utr5, utr3, naturalness):
    return {
        "tx_id": f"{target_id}_{design}",
        "utr5_sequence": utr5["utr_sequence"],
        "cds_sequence": cds,
        "utr3_sequence": utr3["utr_sequence"],
        "mutant_peptide": peptide,
        "length_nt": len(utr5["utr_sequence"]) + len(cds) + len(utr3["utr_sequence"]),
        "cds_naturalness": naturalness,
        "5utr_score": utr5["gemorna_score"],
        "3utr_score": utr3["gemorna_score"],
    }


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--targets", type=Path)
    parser.add_argument("--score-utrs", type=Path, help="Score an existing generated_utrs.csv")
    parser.add_argument("--gemorna-repo", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="New output directory for generation, or results directory for scoring")
    parser.add_argument("--cds-count", type=int, default=10)
    parser.add_argument("--utr-count", type=int, default=5, help="Per UTR type and length")
    parser.add_argument("--max-runs", type=int, default=20, help="Calls per target or UTR category")
    parser.add_argument("--cds-regex", default=CDS_PATTERN,
                        help="Regex with named sequence and score captures")
    parser.add_argument("--utr-regex", default=UTR_PATTERN,
                        help="Regex with UTR sequence in the first capture")
    parser.add_argument("--reference-fasta", type=Path, help="Local copy of the BNT162b2 assembly FASTA")
    parser.add_argument("--refseq-dir", type=Path, help="Local directory of accession-named .gb records")
    args = parser.parse_args()
    try:
        if args.score_utrs:
            if args.targets:
                raise ValueError("Choose --targets for generation or --score-utrs for scoring.")
            scored_path = args.out / "scored_utrs.csv"
            if args.score_utrs.resolve() == scored_path.resolve():
                raise ValueError("The score input and output must be different files.")
            with args.score_utrs.open(newline="", encoding="utf-8-sig") as handle:
                rows = list(csv.DictReader(handle))
            write_csv(scored_path, score_utrs(args, rows))
            print(f"Wrote {len(rows)} scored UTRs to {scored_path}")
            return
        if not args.targets:
            raise ValueError("Provide --targets or --score-utrs.")
        if args.cds_count < 2 or min(args.utr_count, args.max_runs) < 1:
            raise ValueError("Request at least two CDSs and use positive UTR and run counts.")
        with args.targets.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle)
            if not {"target_id", "mutant_peptide", "accession", "variant", "pep_start", "pep_end"}.issubset(reader.fieldnames or ()):
                raise ValueError("Targets CSV needs target_id, mutant_peptide, accession, variant, pep_start, and pep_end.")
            targets = [row for row in reader if row["target_id"] in RANKS]
        if sorted(row["target_id"] for row in targets) != list(RANKS):
            raise ValueError("Targets CSV must contain exactly one rank1 and one rank2 row.")
        for relative in ("src/generate.py", *(f"checkpoints/gemorna_{mode}.pt"
                         for mode in ("cds", "5utr", "3utr"))):
            if not (args.gemorna_repo / relative).is_file():
                raise ValueError(f"Missing GEMORNA file: {relative}")
        cds_pattern, utr_pattern = re.compile(args.cds_regex), re.compile(args.utr_regex)
        if not {"sequence", "score"}.issubset(cds_pattern.groupindex) or not utr_pattern.groups:
            raise ValueError("Check the capture groups in the generation regexes.")
        targets.sort(key=lambda row: row["target_id"])
        refs = reference_utrs(args.reference_fasta)
        records = {}
        ref_cds = {target["target_id"]: reference_cds(target, records, args.refseq_dir)
                   for target in targets}
        args.out.mkdir(parents=True, exist_ok=False)
        (args.out / "logs").mkdir()
        cds_rows = []
        for target in targets:
            print(f"Generating CDSs for {target['target_id']}", flush=True)
            cds_rows.extend(generate_cds(args, target, cds_pattern))
        write_csv(args.out / "cds_candidates.csv", cds_rows)
        selected_cds = [row for row in cds_rows if row["selected"]]
        write_csv(args.out / "selected_cds.csv", selected_cds)

        utr_rows = []
        for mode in ("5utr", "3utr"):
            for length in LENGTHS:
                print(f"Generating {mode} {length}", flush=True)
                utr_rows.extend(generate_utrs(args, mode, length, utr_pattern))
        scored = score_utrs(args, utr_rows + refs)
        write_csv(args.out / "scored_utrs.csv", scored)
        chosen = select_utrs(scored)
        write_csv(args.out / "selected_utrs.csv", chosen)

        designs = []
        for target in targets:
            rank = target["target_id"]
            peptide = target["mutant_peptide"].strip().upper()
            designs.append(assemble_mrna(rank, "reference", peptide, ref_cds[rank],
                                         refs[0], refs[1], "NA"))
            rank_cds = [row for row in selected_cds if row["target_id"] == rank]
            for index, cds in enumerate(rank_cds, 1):
                utr5, utr3 = [row for row in chosen if row["selection_rank"] == index]
                designs.append(assemble_mrna(rank, f"optimized_{index:02}", peptide,
                                             cds["cds_sequence"], utr5, utr3,
                                             cds["cds_naturalness"]))
        write_csv(args.out / "selected_mRNA.csv", designs)
        print(f"Wrote {len(designs)} mRNA designs to {args.out}")
    except (ValueError, OSError, re.error, ImportError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
