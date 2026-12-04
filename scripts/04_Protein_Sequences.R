# ==============================================================================
# Ewing Sarcoma nsSNV Pipeline | 04 | Retrieve protein sequences
# Purpose: Retrieve supplied NP_ proteins directly and construct matched mutants.
# ==============================================================================

message("[00] Loading project setup...")
source("scripts/00_setup.R")

# Build protein sequences from the supplied RefSeq-to-UniProt export.
# Set idmapping_file explicitly if the TSV is stored elsewhere.
if (!exists("idmapping_file")) {
  idmapping_file <- file.path(protein_dir, "idmapping_2026_11_29.tsv")
}

variants <- readr::read_csv(file.path(variants_dir, "evidence_matrix.csv"),
                            show_col_types = FALSE)
id_map <- readr::read_tsv(idmapping_file, show_col_types = FALSE) %>%
  transmute(
    protein_id = trimws(From),
    uniprot_id = Entry,
    protein_length = as.integer(Length),
    protein_sequence = toupper(gsub("[[:space:]]", "", Sequence))
  ) %>%
  distinct()

if (any(is.na(id_map$protein_sequence) | is.na(id_map$protein_length) |
        nchar(id_map$protein_sequence) != id_map$protein_length)) {
  stop("The ID mapping export contains a missing sequence or incorrect sequence length.")
}

protein_change_key <- function(x) {
  aa <- stats::setNames(
    strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]],
    c("ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS",
      "LEU", "MET", "ASN", "PRO", "GLN", "ARG", "SER", "THR", "VAL", "TRP", "TYR")
  )
  fields <- stringr::str_match(toupper(sub("^.*:", "", trimws(x))),
                               "^P\\.\\(?([A-Z]{1,3})([0-9]+)([A-Z]{1,3})\\)?$")
  residue <- function(x) ifelse(x %in% unname(aa), x, unname(aa[x]))
  wt <- residue(fields[, 2])
  mut <- residue(fields[, 4])
  ifelse(is.na(wt) | is.na(mut), NA_character_, paste0(wt, fields[, 3], mut))
}

coding_key <- function(x) {
  sub("^c\\.([ACGT])([0-9]+)([ACGT])$", "c.\\2\\1>\\3", trimws(x))
}

variants <- variants %>%
  mutate(protein_id = trimws(protein_id),
         aa_key = protein_change_key(protein_change),
         codon_key = coding_key(codon_change),
         cds_position = ceiling(as.numeric(stringr::str_match(
           codon_key, "^c\\.([0-9]+)[ACGT]>[ACGT]$")[, 2]) / 3))

result <- variants %>%
  mutate(
    protein_position = as.integer(stringr::str_extract(aa_key, "[0-9]+")),
    WT_AA = substr(aa_key, 1, 1),
    Mut_AA = stringr::str_sub(aa_key, -1),
    protein_change = if_else(coalesce(protein_position == cds_position, FALSE),
                             paste0("p.", aa_key), protein_change),
    protein_position = if_else(!is.na(cds_position) & protein_position != cds_position,
                               NA_integer_, protein_position)
  ) %>%
  left_join(id_map, by = "protein_id", na_matches = "never") %>%
  mutate(
    validated = coalesce(protein_position >= 1L & protein_position <= protein_length &
                           (is.na(cds_position) | protein_position == cds_position) &
                           stringr::str_sub(protein_sequence, protein_position, protein_position) == WT_AA, FALSE),
    mutant_protein_sequence = if_else(
      validated,
      paste0(if_else(protein_position == 1L, "",
                     stringr::str_sub(protein_sequence, 1, protein_position - 1L)),
             Mut_AA, stringr::str_sub(protein_sequence, protein_position + 1L)),
      NA_character_
    )
  )

if (any(!result$validated)) {
  warning(sum(!result$validated), " rows lack a validated mutant sequence.")
}

result <- result %>%
  select(gene, source_event_id, transcript_id, protein_id, protein_change,
         uniprot_id, codon_change, protein_position, WT_AA, Mut_AA,
         protein_length, protein_sequence, mutant_protein_sequence) %>%
  distinct()

result <- result[-c(9, 12, 21), ]

write_csv(result, file.path(protein_dir, "Protein_Sequences.csv"), na = "")
