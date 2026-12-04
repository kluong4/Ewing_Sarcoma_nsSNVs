# ==============================================================================
# Ewing Sarcoma nsSNV Pipeline | 06 | Prepare peptides and QC
# Purpose: Generate matched WT/mutant peptides and validate sequence files.
# ==============================================================================

message("[00] Loading project setup...")
source("scripts/00_setup.R")

# ------------------------------------------------------------------------------
# 1. Settings and Paths
# ------------------------------------------------------------------------------
pep_lengths       <- 8:11

input_file         <- file.path(protein_dir, "Protein_Sequences.csv")
fasta_file         <- file.path(peptide_dir, "peptides.fasta")
metadata_file      <- file.path(peptide_dir, "peptide_metadata.csv")
qc_checks_file     <- file.path(peptide_dir, "qc_checks.csv")
qc_event_file      <- file.path(peptide_dir, "qc_per_event.csv")
qc_fail_file       <- file.path(peptide_dir, "qc_failures.csv")
qc_report_file     <- file.path(peptide_dir, "qc_report.txt")

valid_aa <- "^[ACDEFGHIKLMNPQRSTVWY]+$"

# Stop immediately if an input-level check fails (used before anything is written).
run_check <- function(condition, description) {
  if (!all(condition, na.rm = FALSE) || anyNA(condition)) {
    stop("CHECK FAILED: ", description,
         " (", sum(!condition | is.na(condition)), " failure(s))", call. = FALSE)
  }
  message("PASS: ", description)
}


# ------------------------------------------------------------------------------
# 2. Read Input and Confirm Variant Information
# ------------------------------------------------------------------------------

variants <- read_csv(input_file)

required_cols <- c(
  "gene", "source_event_id", "transcript_id", "protein_position",
  "WT_AA", "Mut_AA", "protein_sequence", "mutant_protein_sequence"
)
missing_input_cols <- setdiff(required_cols, colnames(variants))
if (length(missing_input_cols) > 0) {
  stop("Input is missing columns: ", paste(missing_input_cols, collapse = ", "))
}

expected_variants <- nrow(variants)
if (expected_variants == 0L) stop("No input variants for peptide generation.")

variants <- variants %>%
  mutate(
    protein_position = as.integer(protein_position),
    protein_sequence = toupper(str_trim(protein_sequence)),
    mutant_protein_sequence = toupper(str_trim(mutant_protein_sequence)),
    protein_change   = paste0(WT_AA, protein_position, Mut_AA)
  )

message("Variants selected for peptides: ", nrow(variants))

run_check(!duplicated(variants$source_event_id), "source_event_id is unique")

run_check(variants$protein_position >= 1 &
            variants$protein_position <= nchar(variants$protein_sequence),
          "protein position falls within the WT protein")

run_check(str_sub(variants$protein_sequence,
                  variants$protein_position, variants$protein_position) ==
            variants$WT_AA,
          "WT protein has the expected reference amino acid at the position")

run_check(str_sub(variants$mutant_protein_sequence,
                  variants$protein_position, variants$protein_position) ==
            variants$Mut_AA,
          "mutant protein has the expected altered amino acid at the position")

n_protein_diffs <- map2_int(
  variants$protein_sequence, variants$mutant_protein_sequence,
  ~ if (nchar(.x) != nchar(.y)) NA_integer_
  else sum(utf8ToInt(.x) != utf8ToInt(.y))
)
run_check(!is.na(n_protein_diffs) & n_protein_diffs == 1,
          "mutant protein differs from WT at exactly one residue")


# ------------------------------------------------------------------------------
# 3. Generate Mutant and WT Peptides (sliding window over the variant)
# ------------------------------------------------------------------------------
# For each length L, every window containing the altered residue:
#   start = (pos - L + 1) ... pos, limited to the protein ends.
# 38 windows per variant for lengths 8-11, fewer near the N-/C-terminus.

window_starts <- function(protein_position, protein_length, L) {
  first_start <- max(1L, protein_position - L + 1L)
  last_start  <- min(protein_position, protein_length - L + 1L)
  if (first_start > last_start) integer(0) else first_start:last_start
}

generate_peptides <- function(source_event_id, protein_position,
                              protein_sequence, mutant_protein_sequence,
                              lengths = pep_lengths, ...) {
  protein_length <- nchar(mutant_protein_sequence)
  map_dfr(lengths, function(L) {
    starts <- window_starts(protein_position, protein_length, L)
    if (length(starts) == 0) return(NULL)
    tibble(
      source_event_id = source_event_id,
      length          = L,
      start           = starts,
      end             = starts + L - 1L,
      mutant          = str_sub(mutant_protein_sequence, start, end),
      WT              = str_sub(protein_sequence, start, end)
    )
  })
}

peptides_wide <- variants %>%
  select(source_event_id, protein_position,
         protein_sequence, mutant_protein_sequence) %>%
  pmap_dfr(generate_peptides)

message("Peptide windows generated: ", nrow(peptides_wide),
        " (each has a mutant and a WT peptide)")


# ------------------------------------------------------------------------------
# 4. Long-format Peptide Table, Peptide FASTA and Metadata
# ------------------------------------------------------------------------------
# peptide_id = source_event_id _ type _ length mer _ start-end
#   e.g. chr17_7577121_G_A_mut_9mer_265-273 / chr17_7577121_G_A_WT_9mer_265-273

peptides_long <- peptides_wide %>%
  pivot_longer(cols = c(mutant, WT),
               names_to = "peptide_type", values_to = "peptide_sequence") %>%
  mutate(
    type_tag   = if_else(peptide_type == "mutant", "mut", "WT"),
    peptide_id = paste(source_event_id, type_tag, paste0(length, "mer"),
                       paste0(start, "-", end), sep = "_"),
    type_order = if_else(peptide_type == "mutant", 1L, 2L)
  ) %>%
  arrange(source_event_id, length, start, type_order) %>%
  select(peptide_id, source_event_id, peptide_sequence, length, peptide_type,
         start, end)

peptide_metadata <- peptides_long %>%
  select(peptide_id, source_event_id, peptide_sequence, length, peptide_type)

write_csv(peptide_metadata, metadata_file)
writeLines(as.vector(rbind(paste0(">", peptide_metadata$peptide_id),
                           peptide_metadata$peptide_sequence)),
           fasta_file)


# ==============================================================================
# 5. INPUT SEQUENCE QC (re-reads the files that were just written)
# ==============================================================================

# ---- helpers -----------------------------------------------------------------
read_fasta <- function(path) {
  x <- readLines(path, warn = FALSE)
  x <- trimws(x[nzchar(trimws(x))])
  is_hdr <- startsWith(x, ">")
  grp    <- cumsum(is_hdr)
  ids    <- sub("^>", "", x[is_hdr])
  seqs   <- tapply(x[!is_hdr], grp[!is_hdr], paste, collapse = "")
  # tapply() returns a 1-d array; as.character() drops the dim so downstream
  # columns are plain vectors (otherwise write_csv fails on "matrix columns")
  seqs   <- toupper(as.character(seqs[as.character(seq_along(ids))]))
  seqs[is.na(seqs)] <- ""
  tibble(peptide_id = as.character(ids), peptide_sequence = seqs)
}

n_diff <- function(a, b) {
  if (is.na(a) || is.na(b) || nchar(a) != nchar(b)) return(NA_integer_)
  sum(utf8ToInt(a) != utf8ToInt(b))
}
diff_at <- function(a, b) {                       # 1-based offset of the single diff
  if (is.na(a) || is.na(b) || nchar(a) != nchar(b)) return(NA_integer_)
  d <- which(utf8ToInt(a) != utf8ToInt(b))
  if (length(d) == 1) d else NA_integer_
}

# QC log: one row per check.  level = hard (must pass) or info (reported only).
qc_log <- tibble(section = character(), check = character(),
                 n_fail = integer(), level = character(), note = character())
add_check <- function(section, check, ok, level = "hard", note = "") {
  nf <- sum(!ok | is.na(ok))
  qc_log <<- bind_rows(qc_log, tibble(section = section, check = check,
                                      n_fail = nf, level = level, note = note))
}
add_info <- function(section, check, value) {
  qc_log <<- bind_rows(qc_log, tibble(section = section, check = check,
                                      n_fail = NA_integer_, level = "info",
                                      note = as.character(value)))
}

# ---- 7a. Read back files -----------------------------------------------------
pep_fa   <- read_fasta(fasta_file)
pep_meta <- read_csv(metadata_file, show_col_types = FALSE)

# ==============================================================================
# 5b. PEPTIDE-LEVEL QC
# ==============================================================================
S <- "Peptide"

id_pat <- "^(.+)_(mut|WT)_([0-9]+)mer_([0-9]+)-([0-9]+)$"
m <- str_match(pep_fa$peptide_id, id_pat)

pep <- pep_fa %>%
  mutate(
    source_event_id = m[, 2],
    type_hdr        = m[, 3],
    len_hdr         = as.integer(m[, 4]),
    start           = as.integer(m[, 5]),
    end             = as.integer(m[, 6]),
    len_seq         = nchar(peptide_sequence)
  ) %>%
  left_join(
    variants %>% select(source_event_id, protein_position, WT_AA, Mut_AA,
                        protein_sequence, mutant_protein_sequence),
    by = "source_event_id"
  ) %>%
  mutate(
    offset      = protein_position - start + 1L,
    chk_header_parse   = !is.na(type_hdr),
    chk_valid_aa       = str_detect(peptide_sequence, valid_aa),
    chk_length_range   = len_seq %in% pep_lengths,
    chk_len_matches    = !is.na(len_hdr) & len_seq == len_hdr,
    chk_coord_len      = !is.na(start) & (end - start + 1L) == len_seq,
    chk_id_unique      = !(duplicated(peptide_id) | duplicated(peptide_id, fromLast = TRUE)),
    chk_source_linked  = !is.na(protein_position),
    chk_within_protein = start >= 1L & end <= nchar(mutant_protein_sequence),
    chk_contains_var   = start <= protein_position & protein_position <= end,
    chk_matches_source = if_else(type_hdr == "mut",
                                 peptide_sequence == str_sub(mutant_protein_sequence, start, end),
                                 peptide_sequence == str_sub(protein_sequence, start, end)),
    chk_residue        = if_else(type_hdr == "mut",
                                 str_sub(peptide_sequence, offset, offset) == Mut_AA,
                                 str_sub(peptide_sequence, offset, offset) == WT_AA)
  )

add_check(S, "Header parses (event_type_Nmer_start-end)", pep$chk_header_parse)
add_check(S, "Only valid amino-acid letters",               pep$chk_valid_aa)
add_check(S, "Length within 8-11",                          pep$chk_length_range)
add_check(S, "Sequence length matches header length",       pep$chk_len_matches)
add_check(S, "Coordinates consistent (end - start + 1 = length)", pep$chk_coord_len)
add_check(S, "peptide_id unique",                           pep$chk_id_unique)
add_check(S, "Linked to a source variant",                  pep$chk_source_linked)
add_check(S, "Window lies within the protein",              pep$chk_within_protein)
add_check(S, "Window contains the variant position",        pep$chk_contains_var)
add_check(S, "Peptide equals the source protein at its coordinates", pep$chk_matches_source)
add_check(S, "Mutant peptide carries Mut_AA / WT peptide carries WT_AA at variant offset",
          pep$chk_residue)

# Matched mutant/WT pairing at identical coordinates
pep <- pep %>% mutate(pair_key = paste(source_event_id, len_hdr, start, end, sep = "|"))
mut_p <- pep %>% filter(type_hdr == "mut") %>%
  select(pair_key, source_event_id, start, mut_seq = peptide_sequence)
wt_p  <- pep %>% filter(type_hdr == "WT") %>%
  select(pair_key, wt_seq = peptide_sequence)

add_check(S, "Every mutant peptide has a WT peptide at identical coordinates",
          mut_p$pair_key %in% wt_p$pair_key)
add_check(S, "Every WT peptide has a mutant peptide at identical coordinates",
          wt_p$pair_key %in% mut_p$pair_key)

pairs <- inner_join(mut_p, wt_p, by = "pair_key") %>%
  mutate(
    n_diff_pos  = map2_int(mut_seq, wt_seq, n_diff),
    var_offset  = map2_int(mut_seq, wt_seq, diff_at),
    abs_var_pos = start + var_offset - 1L
  )
add_check(S, "Mutant and WT peptide differ at exactly one residue", pairs$n_diff_pos == 1)

# Identical-sequence duplicates (information only)
add_info(S, "Peptides in FASTA",     nrow(pep_fa))
add_info(S, "Mutant peptides",       sum(pep$type_hdr == "mut", na.rm = TRUE))
add_info(S, "WT peptides",           sum(pep$type_hdr == "WT",  na.rm = TRUE))
add_info(S, "Unique peptide sequences overall", n_distinct(pep$peptide_sequence))
add_info(S, "Mutant sequences shared by >1 peptide_id",
         sum(duplicated(pep$peptide_sequence[pep$type_hdr == "mut"])))
add_info(S, "WT sequences that are also a mutant sequence elsewhere",
         sum(pep$peptide_sequence[pep$type_hdr == "WT"] %in%
               pep$peptide_sequence[pep$type_hdr == "mut"]))

# ---- Peptide FASTA <-> metadata concordance ----------------------------------
names(pep_meta) <- tolower(names(pep_meta))
meta_need <- c("peptide_id", "source_event_id", "peptide_sequence", "length", "peptide_type")
add_check(S, "Metadata has all required columns", meta_need %in% names(pep_meta))

cc <- full_join(pep_fa %>% dplyr::rename(seq_fa = peptide_sequence),
                pep_meta %>% select(any_of(meta_need)) %>% dplyr::rename(seq_meta = peptide_sequence),
                by = "peptide_id") %>%
  left_join(pep %>% select(peptide_id, len_seq, type_hdr, source_event_id_hdr = source_event_id),
            by = "peptide_id") %>%
  mutate(type_meta = case_when(str_detect(tolower(peptide_type), "^mut") ~ "mut",
                               str_detect(tolower(peptide_type), "^(wt|wild)") ~ "WT",
                               TRUE ~ NA_character_))
add_check(S, "Every FASTA ID is in metadata",  !is.na(cc$seq_meta) | is.na(cc$seq_fa))
add_check(S, "Every metadata ID is in FASTA",  !is.na(cc$seq_fa)   | is.na(cc$seq_meta))
add_check(S, "FASTA and metadata sequences identical", cc$seq_fa == cc$seq_meta | is.na(cc$seq_fa) | is.na(cc$seq_meta))
add_check(S, "Metadata length equals sequence length", cc$length == cc$len_seq | is.na(cc$length) | is.na(cc$len_seq))
add_check(S, "Metadata source_event_id matches header", cc$source_event_id == cc$source_event_id_hdr | is.na(cc$source_event_id) | is.na(cc$source_event_id_hdr))
add_check(S, "Metadata peptide_type matches header", cc$type_meta == cc$type_hdr | is.na(cc$type_meta) | is.na(cc$type_hdr))

# ==============================================================================
# 5c. SOURCE PROTEIN QC (input sequences only; no protein files are written)
# ==============================================================================
S <- "Source protein"

add_check(S, "WT and mutant proteins contain only valid amino-acid letters",
          str_detect(variants$protein_sequence, valid_aa) &
            str_detect(variants$mutant_protein_sequence, valid_aa))
add_check(S, "WT and mutant protein have equal length",
          nchar(variants$protein_sequence) == nchar(variants$mutant_protein_sequence))
add_check(S, "WT and mutant protein differ at exactly one residue",
          n_protein_diffs == 1)
add_check(S, "The single protein difference is at protein_position",
          map2_int(variants$protein_sequence, variants$mutant_protein_sequence,
                   diff_at) == variants$protein_position)
add_check(S, "Peptide-level variant position equals source protein position",
          pairs$abs_var_pos == variants$protein_position[match(pairs$source_event_id, variants$source_event_id)])

# ==============================================================================
# 5d. VARIANT-LEVEL (completeness)
# ==============================================================================
S <- "Variant"

events <- sort(unique(na.omit(pep$source_event_id)))

expected_per_event <- variants %>%
  mutate(expected_mut = map2_int(protein_position, nchar(mutant_protein_sequence),
                                 ~ sum(map_int(pep_lengths,
                                               function(L) length(window_starts(.x, .y, L)))))) %>%
  select(source_event_id, gene, protein_change, protein_position, expected_mut)

per_event <- variants %>%
  select(source_event_id) %>%
  left_join(
    pep %>% filter(type_hdr == "mut") %>%
      count(source_event_id, name = "n_mut"), by = "source_event_id") %>%
  left_join(
    pep %>% filter(type_hdr == "WT") %>%
      count(source_event_id, name = "n_wt"), by = "source_event_id") %>%
  left_join(
    pep %>% filter(type_hdr == "mut") %>%
      count(source_event_id, len_seq) %>%
      pivot_wider(names_from = len_seq, values_from = n,
                  names_prefix = "n_", names_glue = "n_{len_seq}mer", values_fill = 0L),
    by = "source_event_id") %>%
  left_join(pairs %>% group_by(source_event_id) %>%
              summarise(n_pairs = n(),
                        variant_positions = paste(sort(unique(na.omit(abs_var_pos))), collapse = ","),
                        one_variant_position = n_distinct(abs_var_pos, na.rm = TRUE) == 1,
                        .groups = "drop"),
            by = "source_event_id") %>%
  left_join(expected_per_event, by = "source_event_id") %>%
  mutate(
    across(c(n_mut, n_wt, n_pairs), ~ coalesce(.x, 0L)),
    complete_vs_expected = n_mut == expected_mut & n_wt == expected_mut,
    full_38 = n_mut == 38 & n_wt == 38,
    near_terminus = expected_mut < 38
  ) %>%
  select(source_event_id, gene, protein_change, protein_position,
         starts_with("n_"), expected_mut, n_pairs, variant_positions,
         one_variant_position, complete_vs_expected, full_38, near_terminus)

add_check(S, "Number of variants equals expected",
          length(events) == expected_variants,
          note = paste0("found ", length(events), ", expected ", expected_variants))
add_check(S, "Every variant has at least one peptide", variants$source_event_id %in% pep$source_event_id)
add_check(S, "Mutant and WT peptide counts match the expected window count",
          per_event$complete_vs_expected)
add_check(S, "Single consistent variant position per variant", per_event$one_variant_position)

add_info(S, "Variants with fewer than 38 windows (near a terminus)", sum(per_event$near_terminus))
add_info(S, "Total expected mutant peptides", sum(per_event$expected_mut))
add_info(S, "Total observed mutant / WT peptides",
         paste(sum(per_event$n_mut), "/", sum(per_event$n_wt)))
add_info(S, "Reference total if all variants had 38 windows",
         paste0(expected_variants * 38, " per type"))

# ---- 7e. Failures table ------------------------------------------------------
row_checks <- grep("^chk_", names(pep), value = TRUE)
qc_failures <- pep %>%
  filter(!if_all(all_of(row_checks), ~ .x %in% TRUE)) %>%
  select(peptide_id, peptide_sequence, all_of(row_checks))

# ---- 7f. Save QC tables ------------------------------------------------------
write_csv(qc_log,      qc_checks_file)
write_csv(per_event,   qc_event_file)
write_csv(qc_failures, qc_fail_file)

# ---- 7g. Text report ---------------------------------------------------------
hard_fail <- qc_log %>% filter(level == "hard", n_fail > 0)
overall_pass <- nrow(hard_fail) == 0

report <- c(
  "INPUT SEQUENCE QC SUMMARY",
  format(Sys.time()),
  R.version.string,
  "",
  paste("Input table:      ", input_file),
  paste("Peptide FASTA:    ", fasta_file),
  paste("Peptide metadata: ", metadata_file),
  paste("Peptide lengths:  ", paste(range(pep_lengths), collapse = "-")),
  "",
  "CHECKS (hard checks must have 0 failures; info rows are reported only)",
  capture.output(print(as.data.frame(qc_log), row.names = FALSE, right = FALSE)),
  "",
  "PER-VARIANT COMPLETENESS",
  capture.output(print(as.data.frame(per_event), row.names = FALSE)),
  "",
  paste("Peptide rows failing any row-level check:", nrow(qc_failures)),
  if (length(events) != expected_variants)
    paste0("WARNING: ", length(events), " variants found vs ", expected_variants,
           " expected. Identify missing variants (no transcript match, protein edge, filtered) and document why."),
  if (any(per_event$near_terminus))
    paste0("NOTE: ", sum(per_event$near_terminus),
           " variant(s) lie near a protein terminus and have <38 windows; this is expected, not an error."),
  "",
  paste("OVERALL HARD-CHECK STATUS:", if (overall_pass) "PASS" else "FAIL / REVIEW")
)
writeLines(report, qc_report_file)
cat(report, sep = "\n")

message(
  "\n========================================\n",
  " Preparation + QC complete\n",
  "   Variants:          ", nrow(variants), "\n",
  "   Mutant peptides:   ", sum(peptide_metadata$peptide_type == "mutant"), "\n",
  "   WT peptides:       ", sum(peptide_metadata$peptide_type == "WT"), "\n",
  "   Peptide FASTA:     ", fasta_file, "\n",
  "   QC report:         ", qc_report_file, "\n",
  "   OVERALL QC:        ", if (overall_pass) "PASS" else "FAIL / REVIEW", "\n",
  "========================================\n"
)

if (!overall_pass) warning("One or more hard QC checks failed. See ", qc_report_file)