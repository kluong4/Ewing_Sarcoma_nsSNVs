# ==============================================================================
# Ewing Sarcoma nsSNV Pipeline | 02b | Add annotations
# Purpose: Annotate variants with OncoKB
# ==============================================================================

message("[00] Loading project setup...")
source("scripts/00_setup.R")

message(
  "-------------------------------------------------------------------------\n",
  "Task 02: oncoKB Annotations\n",
  "-------------------------------------------------------------------------\n"
)

## ---- Setup -----------------------------------------------------------------
vep_annotated <- read_csv(file.path(variants_dir, "Annotated_Variants.csv"))
vep_annotated <- vep_annotated %>% select(-oncogenicity, -mutation_effect)

message("Requesting OncoKB API token...")
# c20c2a89-bf2e-469d-b26a-42cca4cff954
# token <- getPass::getPass("Enter your OncoKB API token: ", forcemask = TRUE)
token <- "c20c2a89-bf2e-469d-b26a-42cca4cff954"

## ---- Function --------------------------------------------------------------
annotate_oncokb <- function(gene, chr, pos, alt, ref) {
  if (anyNA(c(chr, pos, alt, ref))) {return(NULL)}
  chr <- sub("^chr", "", as.character(chr), ignore.case = TRUE)
  pos <- suppressWarnings(as.numeric(as.character(pos)))
  ref <- toupper(trimws(as.character(ref)))
  alt <- toupper(trimws(as.character(alt)))
  
  if (length(pos) != 1L || is.na(pos) ||
      !is.finite(pos) || pos < 1 || pos != floor(pos)) {
    stop("pos must be a positive whole number.")
  }
  
  genomic_location <- paste(
    chr,
    format(pos, scientific = FALSE, trim = TRUE),
    format(pos, scientific = FALSE, trim = TRUE),
    ref, alt, sep = ","
  )
  
  response <- httr2::request(
    "https://www.oncokb.org/api/v1/annotate/mutations/byGenomicChange"
  ) |>
    httr2::req_headers(Authorization = paste("Bearer", token), Accept = "application/json") |>
    httr2::req_url_query(genomicLocation = genomic_location, referenceGenome = "GRCh37") |>
    httr2::req_retry(max_tries = 5) |> httr2::req_perform()
  result <- httr2::resp_body_json(response, simplifyVector = FALSE)
  
  # Prevent absent response fields from producing zero-length columns
  value_or_na <- function(x) {if (is.null(x) || length(x) == 0L) NA else x[[1]]}
  
  data.frame(
    gene = gene, chr = chr, pos = pos, ref = ref, alt = alt,
    genome_build = "GRCh37",
    oncokb_gene = value_or_na(result$query$hugoSymbol),
    oncokb_protein_change = value_or_na(result$query$alteration),
    oncokb_consequence = value_or_na(result$query$consequence),
    gene_in_oncokb = value_or_na(result$geneExist),
    variant_in_oncokb = value_or_na(result$variantExist),
    oncogenicity = value_or_na(result$oncogenic),
    mutation_effect = value_or_na(result$mutationEffect$knownEffect),
    mutation_effect_description =
      value_or_na(result$mutationEffect$description),
    stringsAsFactors = FALSE
  )
}

## ---- Running annotate_oncokb function --------------------------------------
message("Running annotate_oncokb function...")
oncokb_results <- vep_annotated %>%
  distinct(gene, chr, pos, alt, ref) %>%
  purrr::pmap_dfr(annotate_oncokb, .progress = TRUE)

onco_annotated <- vep_annotated %>%
  mutate(chr = as.character(chr)) %>%
  left_join(
    oncokb_results %>%
      select(gene, chr, pos, ref, alt, oncogenicity, mutation_effect) %>% distinct(),
    by = c("gene", "chr", "pos", "ref", "alt"),
    na_matches = "never", relationship = "many-to-one"
  )


## ---- Updating Annotated_Variants.csv ---------------------------------------
message("Updating Annotated_Variants.csv with OncoKB annotations...")
write_csv(onco_annotated, file.path(variants_dir, "Annotated_Variants.csv"))
