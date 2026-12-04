# Ewing sarcoma variant-to-peptide workflow

## Set up the project

Use the directory containing `Ewing_Sarcoma_nsSNVs.Rproj` as the project root. Extract the archive there so that `scripts/` sits beside the project file. Open the project file in RStudio, or run the terminal commands below from the project root. In the RStudio console, use `source("scripts/<filename>.R")` in place of the corresponding `Rscript` command. Run each R step in a fresh session when troubleshooting.

Expected project layout:

``` text
Ewing_Sarcoma_nsSNVs/
├── Ewing_Sarcoma_nsSNVs.Rproj
├── scripts/
├── source_data/
└── processed_data/
    ├── A_Variants/
    ├── B_Proteins/
    ├── C_Peptides/
    ├── D_Sequence_Based_Prediction/
    ├── E_Structure_Based_Prediction/
    │   ├── folds_2026_10_31_04_27/
    │   └── HADDOCK/
    └── F_mRNA_Optimization/
```

The practicum reports R 4.6.0 and Python 3.13.5 for PyMOL preparation. Use a Python interpreter compatible with each external tool. The conversion step needs Biopython, the structure scoring steps need NumPy, PyRosetta, and an importable `score3pHLA.score` module with its model assets, and the mRNA step needs Biopython and a working GEMORNA environment. The scripts archive contains the workflow code. Provide the study data, external tool installations and checkpoints, and prediction exports separately.

## 00–07. Variant annotation, peptide generation, and binding predictions

Run these commands in order and supply the inputs listed in each row before running the corresponding command. Paths in the table are relative to the project root.

| Step and command | Inputs or setup | Outputs |
|------------------------|------------------------|------------------------|
| 00 · `Rscript scripts/00_setup.R` | Optional standalone setup check. Every R analysis script sources this file. It installs missing packages and loads them. If the configured R repositories cannot resolve `pwalign`, install it through Bioconductor with `BiocManager::install("pwalign")`, then rerun setup. | Creates `source_data/` and the A–D folders under `processed_data/`. |
| 01 · `Rscript scripts/01_Compile_Variants.R` | Under `source_data/`, place `somatic_mutations_all.rds` and `pathway_snvs_results.csv` in `tirtei/`, `data_mutations.txt` in `crompton/`, and `supplementary_table_S3.xlsx` and `supplementary_table_S4.xlsx` in `agelopoulos/`. | Study-specific mutation CSVs and `Unannotated_variants.csv` in `processed_data/A_Variants/`. |
| 02a · `Rscript scripts/02a_VEP_Annotations.R` | Step 01 output and access to Ensembl GRCh37 REST. Submits batches of 200 variants and matches RefSeq missense annotations to the input calls. | `processed_data/A_Variants/Annotated_Variants.csv`. |
| 02b · `Rscript scripts/02b_OncoKB_Annotations.R` | Step 02a output and a valid OncoKB API token. Apply the credential change above first. | Updates the same `Annotated_Variants.csv` with OncoKB oncogenicity and mutation effect. Rerun 02b after regenerating 02a. |
| 03 · `Rscript scripts/03_Evidence_Matrix.R` | OncoKB-annotated CSV from step 02b. | `evidence_matrix.csv` and `evidence_matrix.png` in `processed_data/A_Variants/`. |
| 04 · `Rscript scripts/04_Protein_Sequences.R` | Step 03 CSV and `processed_data/B_Proteins/idmapping_2026_11_29.tsv`, a RefSeq protein-to-UniProt export with columns `From`, `Entry`, `Length`, and `Sequence`. Set `idmapping_file` in step 04 if the filename differs. | `processed_data/B_Proteins/Protein_Sequences.csv`. |
| 05 · `Rscript scripts/05_Protein_Mapping.R` | Steps 03 and 04 plus access to UniProt for uncached entries. Step 05 expects lower-case `protein_sequences.csv`, while step 04 writes `Protein_Sequences.csv`. On a case-sensitive filesystem, change `variants_file` in step 05 to use the exact filename written by step 04. | UniProt cache, sequence checks, feature and variant-domain tables, and protein maps in `processed_data/B_Proteins/`. |
| 06 · `Rscript scripts/06_Peptides.R` | `Protein_Sequences.csv` from step 04. Step 05 provides protein feature analysis and is independent of peptide generation. | Matched 8–11-mer mutant and wild-type sequences in `peptides.fasta` and `peptide_metadata.csv`, plus QC tables and a text report in `processed_data/C_Peptides/`. |
| 07 · `Rscript scripts/07_Prioritize_Predicted_Candidates.R` | Step 06 metadata and both IEDB exports described below. | Linked and paired predictions, `ranked_candidates_ba.csv`, and `linkage_qc_ba.csv` in `processed_data/D_Sequence_Based_Prediction/`. |

**Between 06 and 07.** Submit `processed_data/C_Peptides/peptides.fasta` to IEDB Next-Gen Class I for HLA-A\*02:01 with NetMHCpan 4.1 BA (2023.09) and lengths 8–11. Save both CSVs from the same run in `processed_data/D_Sequence_Based_Prediction/`. Step 07 expects `peptide_table_37b797de.csv` and `sequence_table_37b797de.csv`. Update `binding_pred_file` and `binding_seq_file` to point to your actual export names.

## 08. AlphaFold 3 structure analysis

Generate and download the mutant and corresponding wild-type peptide–HLA complexes separately using AlphaFold 3. The archive starts from those downloaded models. Keep a single job for each rank and peptide type in folders named `rank<rank>_mut_<length>mer` and `rank<rank>_wt_<length>mer`. Step 08c expects the peptide in chain C and exactly one `*model_0.pdb` per job folder, including nested folders. Compare the script's `MUTATIONS` list with the particular ranked CSV you are using before interpreting the output labels.

``` bash
AF3_ROOT=processed_data/E_Structure_Based_Prediction/folds_2026_10_31_04_27
```

### 08a. Convert mmCIF structures to PDB

With Biopython installed, convert the model files. The example processes model 0 files recursively. Pass other CIF file paths as positional arguments as needed. The script writes each PDB beside its CIF and skips existing PDBs.

``` bash
find "$AF3_ROOT" -type f -name '*model_0.cif' \
  -exec python scripts/08a_cif_to_pdb.py {} +
```

### 08b. Plot per-position contacts and solvent exposure

Supply `per_position_contacts_burial_summary.csv` in the default AF3 folder above or directly in the project root. This archive has the figure script but no script that generates its input summary. The CSV should have one WT and one MUT row per position per rank, with `source` set to `AF3` and columns `rank`, `mutation`, `peptide_type`, `peptide_length`, `pos`, `aa`, `is_anchor`, `is_mutated_site`, `n_models`, `contacts_mean`, `contacts_sd`, `rel_sasa_mean`, and `rel_sasa_sd`. The script creates PNGs per rank and combined PDFs in `processed_data/E_Structure_Based_Prediction/Figures-Tables/AF3_Contacts/`.

``` bash
Rscript scripts/08b_AF3_Contacts_Figures.R
```

### 08c. Score AlphaFold 3 models

Run in the environment with PyRosetta and 3pHLA-score. The default output is `3pHLA_model_0_MUT_vs_WT.csv` inside the supplied AF3 root. Add `--output PATH` to choose a different output file or `--include-ba` to include the script's back-transformed affinity estimate.

``` bash
python scripts/08c_AF3_3pHLA_score.py --root "$AF3_ROOT"
```

## 09. HADDOCK preparation and scoring

### 09a. Prepare docking inputs in PyMOL

Edit `BASE` in the script to point to your project root. Place the native complex at `source_data/1jf1.pdb` and use the ranked CSV from step 07. The script checks that ranks 1–9 and their sequences exactly match `EXPECTED_PEPTIDES`. Use the matching ranked export for this archive. For another candidate list, review and update the rank mappings in 09a, 08c, and 09b to match the intended inputs.

Run with a Python interpreter that can import PyMOL. The output folder must be new or empty. Set `HADDOCK_RANKED_CSV` to override the default ranked CSV path.

``` bash
export HADDOCK_PREP_OUT="$PWD/processed_data/E_Structure_Based_Prediction/HADDOCK/inputs"
python scripts/09a_prepare_haddock_pymol.py
```

The script writes the HLA receptor, peptide ensembles, candidate ambiguity restraints, length-specific anchor restraints, job settings, and `manifest.csv`. Review `groove_candidates.csv` and `active_residues_to_review.txt`. To write finalized per-job `ambig.tbl` files using the reviewed residue list, use the same output folder:

``` bash
HADDOCK_PREP_ACTION=finalize python scripts/09a_prepare_haddock_pymol.py
```

Use `HADDOCK_PREP_ACTION=unambig` to run just the anchor-restraint generator. Submit the prepared receptor, peptide ensembles, and applicable restraints to HADDOCK separately, with terminal chemistry configured there. Preserve the extracted mutant and wild-type result folders for 09b.

### 09b. Score HADDOCK docking poses

Put the extracted folders under the chosen outputs root. The script recognizes folders named like `12345-rank1_mut_free_summary` and `12346-rank1_wt_free_summary` and searches inside them for `clusterN_M.pdb` files. Use `--list-models` to check discovery before loading PyRosetta. The default peptide chain is B. Supply `--peptide-chain` if the PDB files use a different chain ID. The paired CSV, `HADDOCK_3pHLA_all_poses_MUT_vs_WT.csv`, is written one directory above the outputs root unless `--output PATH` is supplied. The script includes an archive-specific cluster ordering. Review `CLUSTER_ORDER` when using an independently generated docking run.

``` bash
HADDOCK_ROOT=processed_data/E_Structure_Based_Prediction/HADDOCK/outputs
python scripts/09b_HADDOCK_3pHLA_score.py --root "$HADDOCK_ROOT" --list-models
python scripts/09b_HADDOCK_3pHLA_score.py --root "$HADDOCK_ROOT"
```

## 10. GEMORNA mRNA design

Use the Python environment in which the local GEMORNA checkout and its dependencies work. The wrapper calls the checkout's `src/generate.py`, `src/main_pred5UTR.py`, and `src/main_pred3UTR.py`. Place the generation weights `gemorna_cds.pt`, `gemorna_5utr.pt`, and `gemorna_3utr.pt` and the scoring weights `5utr.pt` and `3utr.pt` under its `checkpoints/` directory.

Prepare a targets CSV with headers `target_id,mutant_peptide,accession,variant,pep_start,pep_end` and exactly one row each for `rank1` and `rank2`. Use the mutant amino acid sequence, versioned RefSeq mRNA accession, coding substitution in `c.<position><ref>><alt>` form (for example, `c.123A>G`), and one-based inclusive peptide coordinates in the translated CDS. Cross-check these fields against the ranked candidates and transcript records.

The script retrieves the BNT162b2 reference assembly FASTA and the RefSeq GenBank records when local copies are omitted. To use local copies, pass `--reference-fasta PATH` pointing to the assembly FASTA and `--refseq-dir DIRECTORY` containing `<accession>.gb` records. For generation, choose a new subdirectory under the existing `processed_data/F_mRNA_Optimization/` folder. The path passed to `--out` must be new.

``` bash
GEMORNA_REPO=/absolute/path/to/GEMORNA
python scripts/10_GEMORNA_mRNA_optimization.py \
  --targets path/to/targets.csv --gemorna-repo "$GEMORNA_REPO" \
  --out processed_data/F_mRNA_Optimization/GEMORNA_run
```

Defaults are 10 CDS candidates per target and five UTR candidates per UTR type and length category (short, medium, and long). The output contains `cds_candidates.csv`, `selected_cds.csv`, `scored_utrs.csv`, `selected_utrs.csv`, `selected_mRNA.csv`, and generation and scoring logs. The assembled constructs are in `selected_mRNA.csv`.

For scoring only, supply a separate UTR CSV containing `utr_id`, `utr_type` (`5utr` or `3utr`), and `utr_sequence`. The input CSV can have any filename. This mode writes `scored_utrs.csv` and scoring logs. The full generation command above scores UTRs as part of the run.

``` bash
python scripts/10_GEMORNA_mRNA_optimization.py \
  --score-utrs path/to/utr_candidates.csv --gemorna-repo "$GEMORNA_REPO" \
  --out processed_data/F_mRNA_Optimization/GEMORNA_rescore
```
