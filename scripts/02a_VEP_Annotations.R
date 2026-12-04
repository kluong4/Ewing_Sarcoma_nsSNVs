# ==============================================================================
# Ewing Sarcoma nsSNV Pipeline | 02 | Add annotations
# Purpose: Annotate variants with GRCh37 VEP, OncoKB, and COSMIC.
# ==============================================================================

message("[00] Loading project setup...")
source("scripts/00_setup.R")

message(
  "-------------------------------------------------------------------------\n",
  "Task 01: VEP Annotations\n",
  "-------------------------------------------------------------------------\n"
)

## ---- Setup -----------------------------------------------------------------
variants <- read_csv(
  file.path(variants_dir, "Unannotated_variants.csv"),
  col_types = cols(
    chr = col_character(),
    nm_transcript = col_character(),
    protein_change = col_character()
  )
)

## ---- Running Ensembl VEP ---------------------------------------------------
run_vep <- function(variant_table, batch_size = 200, n_connections = 4) {
  
  # Validate required columns
  required_cols <- c("chr", "pos", "ref", "alt", "source_event_id")
  missing_cols <- setdiff(required_cols, names(variant_table))
  
  if (length(missing_cols) > 0) {stop("Missing required columns: ", paste(missing_cols, collapse = ", "))}
  if (nrow(variant_table) == 0) {stop("No variants were supplied.")}
  
  # Ensembl GRCh37 VEP endpoint
  endpoint <- paste0("https://grch37.rest.ensembl.org", "/vep/homo_sapiens/region")
  
  # Clean and standardize variants
  cleaned_variants <- variant_table %>% transmute(
    chr = sub("^chr", "", trimws(as.character(chr)), ignore.case = TRUE),
    pos = suppressWarnings(as.numeric(as.character(pos))),
    ref = toupper(trimws(as.character(ref))),
    alt = toupper(trimws(as.character(alt))),
    source_event_id = trimws(as.character(source_event_id))
  ) %>% distinct()
  
  # Create VEP input strings
  vep_strings <- paste(
    cleaned_variants$chr,
    format(cleaned_variants$pos, scientific = FALSE, trim = TRUE),
    cleaned_variants$source_event_id,
    cleaned_variants$ref, cleaned_variants$alt,
    ".",  ".", ".",
    sep = "\t"
  )
  
  # Split into batches
  batches <- split(vep_strings, ceiling(seq_along(vep_strings) / batch_size))
  n_batches <- length(batches)
  
  message(
    "Submitting ", nrow(cleaned_variants), " variants to GRCh37 VEP in ",
    n_batches, " batches (", batch_size, " variants/batch, ",
    n_connections, " concurrent connections)..."
  )
  
  # Build HTTP requests
  requests <- lapply(
    batches,
    function(batch) {
      httr2::request(endpoint) |>
        httr2::req_headers(Accept = "application/json") |>
        httr2::req_url_query(
          refseq = 1, hgvs = 1, canonical = 1, numbers = 1,
          SIFT = 1, PolyPhen = 1, AlphaMissense = 1
        ) |>
        httr2::req_body_json(list(variants = unname(as.list(batch)))) |>
        httr2::req_retry(max_tries = 5) |>
        httr2::req_timeout(seconds = 120)
    }
  )
  
  message("Running VEP requests using ", n_connections, " concurrent connections...")
  responses <- vector("list", length(requests))
  
  for (start in seq(1, length(requests), by = n_connections)) {
    end <- min(start + n_connections - 1, length(requests))
    idx <- start:end
    message("Running batches ", start, "-", end, " of ", length(requests), "...")
    
    batch_responses <- tryCatch(
      {httr2::req_perform_parallel(requests[idx])},
      error = function(e) {stop("VEP request group ", start, "-", end, " failed: ", conditionMessage(e))}
    )
    responses[idx] <- batch_responses
  }
  
  # Parse JSON responses
  all_results <- lapply(responses, httr2::resp_body_json, simplifyVector = FALSE)
  results <- unlist(all_results, recursive = FALSE)
  
  # Keep only NM_ transcript consequences
  results <- lapply(
    results,
    function(variant) {
      consequences <- variant$transcript_consequences
      if (is.null(consequences)) {consequences <- list()}
      keep <- vapply(
        consequences,
        function(tc) {
          id <- tc$transcript_id
          is.character(id) && length(id) == 1L && !is.na(id) && startsWith(id, "NM_")
        },
        logical(1)
      )
      variant$transcript_consequences <- consequences[keep]
      variant
    }
  )
  
  # Count NM consequences
  n_nm <- vapply(results, function(x) {length(x$transcript_consequences)}, integer(1))
  
  # Summary
  message("Returned ", length(results), " variant records with ", sum(n_nm), " NM_ transcript consequences.")
  if (any(n_nm == 0L)){warning(sum(n_nm == 0L), " returned variants have no NM_ transcript consequence. Their variant records were retained for review.")}
  return(results)
}

message("Preparing variants for Ensembl VEP...")
vep_input <- variants %>% select(chr, pos, ref, alt, source_event_id) %>% distinct()
message("Unique variants submitted to VEP: ", nrow(vep_input))

message("Running Ensembl VEP...")
vep_raw <- run_vep(variant_table = vep_input, batch_size = 200)


## ---- Parsing VEP transcript annotations ------------------------------------
message("Parsing VEP transcript annotations...")
parse_vep <- function(vep_raw) {
  # 1. Validate input and define the output schema
  if (!is.list(vep_raw)) {stop("vep_raw must be a list returned by run_vep().")}
  
  defaults <- list(
    variant_id = NA_character_,
    source_event_id = NA_character_,
    chr = NA_character_, pos = NA_real_, ref = NA_character_, alt = NA_character_,
    gene = NA_character_,
    transcript_id = NA_character_,
    transcript_base = NA_character_,
    SIFT_class = NA_character_, SIFT_score = NA_real_,
    PolyPhen_class = NA_character_, PolyPhen_score = NA_real_,
    AlphaMissense = NA_character_,
    consequence = NA_character_, impact = NA_character_,
    hgvsc = NA_character_, hgvsp = NA_character_,
    amino_acids = NA_character_,
    codons = NA_character_,
    cdna_start = NA_real_, cdna_end = NA_real_,
    cds_start = NA_real_, cds_end = NA_real_,
    protein_start = NA_real_, protein_end = NA_real_,
    strand = NA_real_,
    canonical = NA_character_, mane_select = NA_character_,
    variant_allele = NA_character_,
    most_severe_consequence = NA_character_
  )
  
  if (length(vep_raw) == 0L) {return(tibble::as_tibble(defaults)[0, ])}
  
  # 2. Extraction helpers
  get_scalar <- function(x, field, default = NA_character_) {
    value <- x[[field]]
    if (is.list(value)) {value <- unlist(value, use.names = FALSE)}
    if (is.null(value) || length(value) == 0L) {return(default)}
    as.character(value[[1]])
  }
  get_numeric <- function(x, field) {suppressWarnings(as.numeric(get_scalar(x, field)))}
  collapse_value <- function(x, separator = "&") {
    if (is.list(x)) {x <- unlist(x, use.names = FALSE)}
    x <- as.character(x)
    x <- unique(x[!is.na(x) & nzchar(x)])
    if (length(x) == 0L) {return(NA_character_)}
    paste(x, collapse = separator)
  }
  
  # Extract the AlphaMissense classification only; discard numerical scores.
  get_alpha_missense <- function(tc) {
    possible_fields <- c("alphamissense", "alpha_missense", "AlphaMissense")
    
    for (field in possible_fields) {
      value <- tc[[field]]
      if (is.list(value)) {value <- unlist(value, use.names = TRUE)}
      value <- as.character(value)
      value <- value[!is.na(value) & nzchar(value)]
      classification <- value[grepl("pathogenic|ambiguous|benign", value, ignore.case = TRUE)]
      if (length(classification) == 0L) {next}
      classification <- tolower(sub("[:;,| ].*$", "", classification[[1]]))
      if (classification %in% c("pathogenic", "ambiguous", "benign")) {return(classification)}
    }
    NA_character_
  }
  
  # Recover coordinates and source ID from the original tab-delimited input.
  parse_input <- function(input) {
    fallback <- defaults[c("chr", "pos", "source_event_id", "ref", "alt")]
    if (is.null(input) || length(input) == 0L) {return(fallback)}
    input <- as.character(input)[[1]]
    if (is.na(input) || !nzchar(input)) {return(fallback)}
    fields <- strsplit(input, "\t", fixed = TRUE)[[1]]
    if (length(fields) < 5L) {return(fallback)}
    list(
      chr = fields[[1]], pos = suppressWarnings(as.numeric(fields[[2]])),
      source_event_id = fields[[3]], ref = fields[[4]], alt = fields[[5]]
    )
  }
  
  # 3. Parse each variant and its NM transcript consequences
  parse_variant <- function(variant) {
    input_info <- parse_input(variant$input)
    if (is.na(input_info$chr) || !nzchar(input_info$chr)) {input_info$chr <- get_scalar(variant, "seq_region_name")}
    if (is.na(input_info$pos)) {input_info$pos <- get_numeric(variant, "start")}
    
    # Shared fields are defined once for all transcripts of this variant.
    variant_row <- utils::modifyList(defaults, input_info)
    variant_row$variant_id <- with(input_info, paste(chr, pos, ref, alt, sep = "_"))
    variant_row$most_severe_consequence <- get_scalar(variant, "most_severe_consequence")
    consequences <- variant$transcript_consequences
    if (is.null(consequences)) {consequences <- list()}
    
    consequences <- Filter(
      function(tc) {
        transcript_id <- get_scalar(tc, "transcript_id")
        !is.na(transcript_id) && startsWith(transcript_id, "NM_")
      },
      consequences
    )
    
    # Preserve variants without an NM transcript, with missing annotations.
    if (length(consequences) == 0L) {return(tibble::as_tibble(variant_row))}
    
    parsed <- lapply(consequences, function(tc) {
      transcript_fields <- list(
        gene = get_scalar(tc, "gene_symbol"),
        transcript_id = get_scalar(tc, "transcript_id"),
        transcript_base = sub(
          "\\.[0-9]+$", "", get_scalar(tc, "transcript_id")
        ),
        SIFT_class = get_scalar(tc, "sift_prediction"),
        SIFT_score = get_numeric(tc, "sift_score"),
        PolyPhen_class = get_scalar(tc, "polyphen_prediction"),
        PolyPhen_score = get_numeric(tc, "polyphen_score"),
        AlphaMissense = get_alpha_missense(tc),
        consequence = collapse_value(tc$consequence_terms),
        impact = get_scalar(tc, "impact"),
        hgvsc = get_scalar(tc, "hgvsc"),
        hgvsp = get_scalar(tc, "hgvsp"),
        amino_acids = get_scalar(tc, "amino_acids"),
        codons = get_scalar(tc, "codons"),
        cdna_start = get_numeric(tc, "cdna_start"),
        cdna_end = get_numeric(tc, "cdna_end"),
        cds_start = get_numeric(tc, "cds_start"),
        cds_end = get_numeric(tc, "cds_end"),
        protein_start = get_numeric(tc, "protein_start"),
        protein_end = get_numeric(tc, "protein_end"),
        strand = get_numeric(tc, "strand"),
        canonical = get_scalar(tc, "canonical"),
        mane_select = get_scalar(tc, "mane_select"),
        variant_allele = get_scalar(tc, "variant_allele")
      )
      
      tibble::as_tibble(
        utils::modifyList(variant_row, transcript_fields)
      )
    })
    
    dplyr::bind_rows(parsed)
  }
  
  # 4. Combine, standardize, and summarize
  message("Parsing ", length(vep_raw), " VEP variant records...")
  result <- dplyr::bind_rows(lapply(vep_raw, parse_variant))
  result$chr <- sub("^chr", "", result$chr, ignore.case = TRUE)
  result <- dplyr::distinct(result)
  message("Parsed ", length(vep_raw), " VEP variant records into ", nrow(result), " variant-transcript rows.")
  message("Unique variants: ", dplyr::n_distinct(result$source_event_id))
  message("Unique NM transcripts: ", dplyr::n_distinct(result$transcript_base, na.rm = TRUE))
  message("Rows with SIFT: ", sum(!is.na(result$SIFT_class)))
  message("Rows with PolyPhen: ", sum(!is.na(result$PolyPhen_class)))
  message("Rows with AlphaMissense: ", sum(!is.na(result$AlphaMissense)))
  
  return(result)
}

vep_clean <- parse_vep(vep_raw)

# Compare amino acid, residue number, and substitution after normalizing HGVS.
normalize_protein_change <- function(x) {
  aa_one <- stats::setNames(
    strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]],
    c("ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS",
      "LEU", "MET", "ASN", "PRO", "GLN", "ARG", "SER", "THR", "VAL",
      "TRP", "TYR")
  )
  change <- toupper(sub("^.*:", "", trimws(x)))
  fields <- stringr::str_match(
    change, "^P\\.\\(?([A-Z]{1,3})([0-9]+)([A-Z]{1,3})\\)?$"
  )
  normalize_residue <- function(residue) {
    ifelse(residue %in% unname(aa_one), residue, unname(aa_one[residue]))
  }
  ref_aa <- normalize_residue(fields[, 2])
  alt_aa <- normalize_residue(fields[, 4])
  ifelse(is.na(ref_aa) | is.na(alt_aa), NA_character_,
         paste0(ref_aa, fields[, 3], alt_aa))
}

transcript_version <- function(x) {
  stringr::str_extract(x, "(?<=\\.)[0-9]+$")
}

source_variants <- variants %>%
  mutate(
    source_row = row_number(),
    chr = sub("^chr", "", trimws(chr), ignore.case = TRUE),
    source_event_id = trimws(source_event_id),
    ref = toupper(trimws(ref)),
    alt = toupper(trimws(alt)),
    transcript_base = sub("\\.[0-9]+$", "", trimws(nm_transcript)),
    protein_key = normalize_protein_change(protein_change)
  )

vep_missense <- vep_clean %>%
  filter(grepl("(^|&)missense_variant(&|$)", consequence)) %>%
  mutate(
    # Some VEP responses give the version only in the coding HGVS prefix.
    hgvsc_transcript = stringr::str_extract(hgvsc, "^NM_[0-9]+\\.[0-9]+(?=:)"),
    vep_version = coalesce(
      transcript_version(transcript_id),
      if_else(sub("\\.[0-9]+$", "", hgvsc_transcript) == transcript_base,
              transcript_version(hgvsc_transcript), NA_character_)
    ),
    protein_key = normalize_protein_change(hgvsp)
  ) %>%
  rename(SIFT = SIFT_class, PolyPhen = PolyPhen_class) %>%
  select(-variant_id, -mane_select, -variant_allele,
         -most_severe_consequence, -hgvsc_transcript)

# Match the base NM_ accession regardless of the transcript version.
exact_matches <- source_variants %>%
  inner_join(
    vep_missense %>% select(-gene, -canonical),
    by = c("source_event_id", "chr", "pos", "ref", "alt",
           "transcript_base", "protein_key"),
    na_matches = "never",
    relationship = "many-to-many"
  )

# Try the same NM_ accession and amino-acid substitution at a different
# position only after the full protein change fails to match.
substitution_key <- function(protein_key) {
  sub("^([A-Z])[0-9]+([A-Z])$", "\\1>\\2", protein_key)
}

shifted_matches <- source_variants %>%
  anti_join(exact_matches %>% select(source_row), by = "source_row") %>%
  mutate(substitution = substitution_key(protein_key)) %>%
  inner_join(
    vep_missense %>%
      select(-gene, -canonical) %>%
      rename(vep_protein_key = protein_key) %>%
      mutate(substitution = substitution_key(vep_protein_key)),
    by = c("source_event_id", "chr", "pos", "ref", "alt",
           "transcript_base", "substitution"),
    na_matches = "never",
    relationship = "many-to-many"
  ) %>%
  filter(protein_key != vep_protein_key) %>%
  distinct() %>%
  group_by(source_row) %>%
  filter(n() == 1L) %>%
  ungroup()

position_shift_matches <- shifted_matches %>%
  transmute(
    sample_id, gene, source_event_id,
    source_transcript = nm_transcript,
    source_coding_change = coding_change,
    source_protein_change = protein_change,
    vep_transcript = if_else(is.na(vep_version), transcript_id,
                             paste0(transcript_base, ".", vep_version)),
    vep_coding_change = sub("^.*:", "", hgvsc),
    vep_protein_change = sub("^.*:", "", hgvsp)
  )

# Require the same genomic variant and amino-acid substitution.
# For alternate transcripts, prefer an exact position, then VEP canonical.
alternate_matches <- source_variants %>%
  anti_join(exact_matches %>% select(source_row), by = "source_row") %>%
  anti_join(shifted_matches %>% select(source_row), by = "source_row") %>%
  mutate(substitution = substitution_key(protein_key)) %>%
  inner_join(
    vep_missense %>%
      rename(vep_gene = gene, vep_transcript_base = transcript_base,
             vep_protein_key = protein_key) %>%
      mutate(substitution = substitution_key(vep_protein_key)),
    by = c("source_event_id", "chr", "pos", "ref", "alt", "substitution"),
    na_matches = "never",
    relationship = "many-to-many"
  ) %>%
  filter(!is.na(transcript_base), transcript_base != vep_transcript_base) %>%
  arrange(source_row, desc(protein_key == vep_protein_key),
          desc(coalesce(canonical == "1", FALSE)),
          vep_transcript_base, desc(as.integer(vep_version)),
          transcript_id, hgvsc, hgvsp) %>%
  distinct(source_row, .keep_all = TRUE)

transcript_fallback_matches <- alternate_matches %>%
  transmute(
    sample_id, gene, vep_gene, source_event_id,
    source_transcript = nm_transcript,
    source_coding_change = coding_change,
    source_protein_change = protein_change,
    vep_transcript = if_else(is.na(vep_version), transcript_id,
                             paste0(vep_transcript_base, ".", vep_version)),
    vep_coding_change = sub("^.*:", "", hgvsc),
    vep_protein_change = sub("^.*:", "", hgvsp)
  )

matched_vep <- bind_rows(
  exact_matches,
  shifted_matches %>%
    mutate(
      coding_change = sub("^.*:", "", hgvsc),
      protein_change = sub("^.*:", "", hgvsp)
    ) %>%
    select(-substitution, -vep_protein_key),
  alternate_matches %>%
    mutate(
      transcript_base = vep_transcript_base,
      coding_change = sub("^.*:", "", hgvsc),
      protein_change = sub("^.*:", "", hgvsp)
    ) %>%
    select(-vep_gene, -vep_transcript_base, -canonical,
           -vep_protein_key, -substitution)
) %>%
  arrange(source_row)

message("Matched ", nrow(shifted_matches), " source rows with a protein position shift.")
message("Matched ", nrow(alternate_matches), " source rows using an alternate NM_ transcript.")

no_transcript <- variants %>%
  slice(setdiff(seq_len(nrow(variants)), matched_vep$source_row))

if (nrow(no_transcript) > 0L) {
  warning(nrow(no_transcript), " source rows had no VEP missense consequence ",
          "meeting the transcript and protein-change matching rules. ",
          "See no_transcript for the original source annotations.")
}

# Preserve OncoKB fields if they were supplied with the input variants.
for (field in setdiff(c("oncogenicity", "mutation_effect"), names(matched_vep))) {
  matched_vep[[field]] <- rep(NA_character_, nrow(matched_vep))
}

vep_annotated <- matched_vep %>%
  mutate(
    transcript_id = if_else(is.na(vep_version), transcript_id,
                            paste0(transcript_base, ".", vep_version)),
    codon_change = coalesce(na_if(trimws(coding_change), ""),
                            sub("^.*:", "", hgvsc)),
    protein_id = stringr::str_extract(hgvsp, "^[NX]P_[0-9]+(?:\\.[0-9]+)?(?=:)")
  ) %>%
  select(
    source_row, sample_id, gene, source_event_id, chr, pos, ref, alt,
    SIFT, SIFT_score, PolyPhen, PolyPhen_score, AlphaMissense, consequence,
    transcript_id, codon_change, protein_id, protein_change, amino_acids, codons,
    cdna_start, cdna_end, cds_start, cds_end, protein_start, protein_end, strand,
    oncogenicity, mutation_effect
  ) %>%
  distinct() %>%
  select(-source_row)

## ---- Updating Annotated_Variants.csv ---------------------------------------
message("Writing Annotated_Variants.csv with VEP annotations...")
write_csv(vep_annotated, file.path(variants_dir, "Annotated_Variants.csv"))
