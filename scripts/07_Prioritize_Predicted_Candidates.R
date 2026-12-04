# ==============================================================================
# Ewing Sarcoma nsSNV Pipeline | 07 | Prioritize predictions
# Purpose: Link external IEDB predictions and rank matched peptide pairs.
# ==============================================================================

message("[00] Loading project setup...")
source("scripts/00_setup.R")

# ------------------------------------------------------------------------------
# 1. Settings, Run Information and Prioritization Criteria
# ------------------------------------------------------------------------------

allele      <- "HLA-A*02:01"
pep_lengths <- 8:11

binding_pred_file <- file.path(seq_pred_dir, "peptide_table_37b797de.csv")
binding_seq_file  <- file.path(seq_pred_dir, "sequence_table_37b797de.csv")
metadata_file     <- file.path(peptide_dir, "peptide_metadata.csv")
event_columns     <- c("gene", "protein_change")


ba_strong  <- 0.5   # mutant NetMHCpan BA percentile <= 0.5 : strong binder
ba_binder  <- 2     # mutant (or WT) NetMHCpan BA percentile <= 2 : binder

# Tier rules (a rule on separate scores, not a combined score):
#   Tier 1: mutant strong binder (<= 0.5)  AND WT not a binder (> 2)
#   Tier 2: mutant binder (<= 2, not strong) AND WT not a binder (> 2)
#   Not prioritized: mutant percentile > 2 or WT percentile <= 2
# Within a tier, order by mutant BA percentile (ascending), then mutant BA IC50
# (ascending, nM). Core/IC50 values are reported but IC50 is not used for tiering.

# Ranked candidate outputs contain tiers 1 and 2 only.

# Helpers ----------------------------------------------------------------------
read_iedb <- function(path) {
  x <- read_csv(path, show_col_types = FALSE, progress = FALSE)
  names(x) <- names(x) %>% tolower() %>%
    str_replace_all("[^a-z0-9]+", "_") %>% str_remove("_$")
  x
}

parse_coords <- function(id) {
  m <- str_match(id, "_([0-9]+)mer_([0-9]+)-([0-9]+)$")
  tibble(length = as.integer(m[, 2]), start = as.integer(m[, 3]),
         end = as.integer(m[, 4]))
}

qc_log <- tibble(check = character(), n_fail = integer(),
                 level = character(), note = character())
add_check <- function(check, ok, level = "hard", note = "") {
  qc_log <<- bind_rows(qc_log, tibble(check = check, n_fail = sum(!ok | is.na(ok)),
                                      level = level, note = note))
}
add_info <- function(check, value) {
  qc_log <<- bind_rows(qc_log, tibble(check = check, n_fail = NA_integer_,
                                      level = "info", note = as.character(value)))
}


# ------------------------------------------------------------------------------
# 2. Read Metadata (the source-event link) and IEDB Outputs
# ------------------------------------------------------------------------------

meta <- read_csv(metadata_file, show_col_types = FALSE) %>%
  dplyr::rename(length_meta = length)                          # length column as written in Part A
meta <- bind_cols(meta, parse_coords(meta$peptide_id)) %>%
  dplyr::rename(length_id = length) %>%                        # length tag parsed from the ID
  mutate(length = nchar(peptide_sequence))              # length from the sequence itself

bind_seq  <- read_csv(binding_seq_file, show_col_types = FALSE) %>%
  dplyr::rename(seq_num = `seq #`, submitted_id = `sequence name`, peptide_sequence = sequence)

# BA output columns (after cleaning): seq, peptide, start, end, peptide_length,
# allele, peptide_index, netmhcpan_ba_core, netmhcpan_ba_icore,
# netmhcpan_ba_ic50, netmhcpan_ba_percentile
bind_pred <- read_iedb(binding_pred_file) %>%
  dplyr::rename(seq_num = seq, pred_peptide = peptide,
                ba_core = netmhcpan_ba_core, ba_icore = netmhcpan_ba_icore,
                ba_ic50 = netmhcpan_ba_ic50, ba_percentile = netmhcpan_ba_percentile) %>%
  # start/end in the prediction table are relative to the submitted peptide.
  select(seq_num, pred_peptide, allele, ba_core, ba_icore, ba_ic50, ba_percentile)

message("Metadata peptides: ", nrow(meta), " | Predictions: ", nrow(bind_pred))


# ------------------------------------------------------------------------------
# 3. Link Binding Run to Every Metadata Peptide
# ------------------------------------------------------------------------------
# Link by sequence so repeated peptide sequences across source events receive
# the same prediction. Filter the requested allele before deduplicating.
run_check_required <- function(ok, message) {
  if (!all(ok) || anyNA(ok)) stop(message, call. = FALSE)
}
run_check_required(!duplicated(meta$peptide_id), "Duplicate peptide IDs in metadata.")
missing_event_columns <- setdiff(event_columns, names(meta))
if (length(missing_event_columns) > 0L) {
  protein_annotation_file <- file.path(protein_dir, "Protein_Sequences.csv")
  protein_annotations <- read_csv(protein_annotation_file, show_col_types = FALSE) %>%
    select(source_event_id, all_of(missing_event_columns)) %>%
    distinct()
  run_check_required(!duplicated(protein_annotations$source_event_id),
                     "Conflicting event annotations in Protein_Sequences.csv.")
  meta <- meta %>% left_join(protein_annotations, by = "source_event_id")
}
run_check_required(!is.na(meta$gene) & nzchar(trimws(meta$gene)) &
                     !is.na(meta$protein_change) & nzchar(trimws(meta$protein_change)),
                   "Missing gene or protein_change for one or more peptide events.")
run_check_required(!duplicated(bind_seq$seq_num), "Duplicate sequence numbers in IEDB sequence table.")
bind_pred <- bind_pred %>% filter(.data$allele == .env$allele)
run_check_required(nrow(bind_pred) > 0L, "No predictions for the requested allele.")
run_check_required(!duplicated(bind_pred$seq_num), "Multiple predictions per sequence for the requested allele.")

bind_tbl <- bind_seq %>%
  left_join(bind_pred, by = "seq_num") %>%
  distinct(peptide_sequence, .keep_all = TRUE)       # one submitted ID per sequence

linked <- meta %>%
  left_join(bind_tbl %>% select(-seq_num), by = "peptide_sequence") %>%
  mutate(binding_link_method = case_when(
    is.na(submitted_id)           ~ "not_found",
    peptide_id == submitted_id    ~ "exact_id",
    TRUE                          ~ "identical_sequence"
  )) %>%
  dplyr::rename(binding_submitted_id = submitted_id)


# ------------------------------------------------------------------------------
# 5. Linkage QC
# ------------------------------------------------------------------------------

sub_coords <- parse_coords(linked$binding_submitted_id)

add_check("IEDB sequence names are all in peptide_metadata",
          bind_seq$submitted_id %in% meta$peptide_id)
add_check("IEDB peptide equals the submitted sequence",
          bind_tbl$pred_peptide == bind_tbl$peptide_sequence)
add_check("Every metadata peptide has a BA prediction",
          linked$binding_link_method != "not_found")
add_check("Identical-sequence links share length/start/end with the submitted ID",
          linked$length == sub_coords$length & linked$start == sub_coords$start &
            linked$end == sub_coords$end)
add_check("Allele is the shared allele for every prediction",
          linked$allele == allele)
add_check("BA percentile and IC50 are present and numeric",
          is.finite(linked$ba_percentile) & is.finite(linked$ba_ic50))
add_check("Peptide length within range", linked$length %in% pep_lengths)
add_check("Peptide ID length tag (e.g. 9mer) equals sequence length",
          meta$length_id == meta$length)
add_check("Metadata length column equals sequence length",
          meta$length_meta == meta$length)
add_info("Link method (exact_id / identical_sequence)",
         paste(names(table(linked$binding_link_method)),
               table(linked$binding_link_method), collapse = "; "))
add_info("Distinct sequences scored", nrow(bind_seq))
add_info("Prediction method", "NetMHCpan 4.1 BA (2023.09), IEDB NG T Cell Class I")

# ------------------------------------------------------------------------------
# 6. Pair Mutant and WT Peptides (same event, length, coordinates)
# ------------------------------------------------------------------------------

score_cols <- c("peptide_id", "peptide_sequence", "binding_submitted_id",
                "ba_core", "ba_ic50", "ba_percentile")

paired <- linked %>%
  mutate(type_tag = if_else(peptide_type == "mutant", "mut", "wt")) %>%
  select(source_event_id, length, start, end, allele, type_tag, all_of(score_cols)) %>%
  pivot_wider(
    id_cols     = c(source_event_id, length, start, end, allele),
    names_from  = type_tag,
    values_from = all_of(score_cols),
    names_glue  = "{type_tag}_{.value}"
  )

add_check("Every mutant peptide has a WT peptide at the same coordinates",
          !is.na(paired$mut_peptide_id) & !is.na(paired$wt_peptide_id))
add_check("Mutant and WT peptide differ at exactly one residue",
          map2_int(paired$mut_peptide_sequence, paired$wt_peptide_sequence,
                   ~ sum(utf8ToInt(.x) != utf8ToInt(.y))) == 1L)


# ------------------------------------------------------------------------------
# 7. Apply Pre-specified Criteria and Rank
# ------------------------------------------------------------------------------

paired <- paired %>%
  mutate(
    mut_binder = mut_ba_percentile < ba_binder,
    mut_strong = mut_ba_percentile < ba_strong,
    wt_binder  = wt_ba_percentile  < ba_binder,
    
    priority_tier = case_when(
      is.na(mut_ba_percentile) | is.na(wt_ba_percentile) ~ NA_integer_,
      mut_strong & !wt_binder ~ 1L,
      mut_binder & !wt_binder ~ 2L,
      TRUE                   ~ NA_integer_
    ),
    
    binding_method = "NetMHCpan 4.1 BA (2023.09)"
  ) %>%
  transmute(
    source_event_id,
    mutant_peptide = mut_peptide_sequence,
    wt_peptide = wt_peptide_sequence,
    length, start, end, allele,
    mut_ba_core, wt_ba_core, mut_ba_ic50, wt_ba_ic50,
    mut_ba_percentile, wt_ba_percentile,
    mutant_peptide_id = mut_peptide_id, wt_peptide_id, binding_method,
    priority_tier
  )

event_annotations <- meta %>%
  select(source_event_id, all_of(event_columns)) %>% distinct()
run_check_required(!duplicated(event_annotations$source_event_id),
                   "Conflicting event annotations in peptide metadata.")
paired <- paired %>% left_join(event_annotations, by = "source_event_id")

ranked <- paired %>%
  filter(priority_tier %in% c(1L, 2L)) %>%
  arrange(priority_tier, mut_ba_percentile, mut_ba_ic50, source_event_id, length, start) %>%
  mutate(rank = row_number()) %>%
  select(
    rank, priority_tier, source_event_id, all_of(event_columns),
    mutant_peptide, wt_peptide,
    length, start, end, allele,
    mut_ba_core, wt_ba_core, mut_ba_ic50, wt_ba_ic50,
    mut_ba_percentile, wt_ba_percentile,
    mutant_peptide_id, wt_peptide_id, binding_method
  )

add_info("Ranked candidates per tier",
         paste(names(table(ranked$priority_tier)), table(ranked$priority_tier),
               sep = ":", collapse = "; "))

# "_ba" suffix so the earlier EL outputs are not overwritten
write_csv(
  linked %>% select(-any_of(c("transcript_id", "protein_id", "codon_change",
                              "protein_position", "WT_AA", "Mut_AA"))),
  file.path(seq_pred_dir, "linked_predictions_all_peptides_ba.csv")
)
write_csv(paired, file.path(seq_pred_dir, "paired_mutant_wt_predictions_ba.csv"))
write_csv(ranked, file.path(seq_pred_dir, "ranked_candidates_ba.csv"))
write_csv(qc_log, file.path(seq_pred_dir, "linkage_qc_ba.csv"))