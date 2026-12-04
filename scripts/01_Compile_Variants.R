# ==============================================================================
# Ewing Sarcoma nsSNV Pipeline | 01 | Compile variants
# Purpose: Harmonize missense SNVs from the three source studies.
# ==============================================================================

message("[00] Loading project setup...")
source("scripts/00_setup.R")

# ==============================================================================
message(
  "-------------------------------------------------------------------------\n",
  "Task 01: processing nsSNVs from Tirtei et al., 2026\n",
  "-------------------------------------------------------------------------\n"
)
# ==============================================================================

somatic_mutations <- readRDS(file.path(tirtei_input_dir, "somatic_mutations_all.rds"))
pathway_snv <- read_csv(file.path(tirtei_input_dir, "pathway_snvs_results.csv"))

common_cols <- intersect(colnames(pathway_snv), colnames(somatic_mutations))
somatic_mutations_merged <- pathway_snv %>% left_join(somatic_mutations, by = common_cols) 

# Keep each ANNOVAR gene:transcript:exon:coding:protein record together.
nm_accession <- "NM_[0-9]+(?:\\.[0-9]+)?"
tirtei_annotation_pattern <- paste0(
  "(?:^|(?<=[,;]))\\s*([^:;,\\s]+):(", nm_accession,
  "):[^:;,]+:(c\\.[^:;,\\s]+):(p\\.[^:;,\\s]+)"
)

tirtei <- somatic_mutations_merged %>%
  filter(
    # EwS nsSNVs
    disease == "Ewing's Sarcoma",
    ExonicFunc.refGene == "nonsynonymous SNV"
  ) %>% 
  mutate(
    # source_event_id = chr#_pos_ref_alt
    source_event_id = str_replace(id, ":([0-9]+)-[0-9]+", "_\\1"),
    sample = sub("\\..*", "", sample),
    # Both source columns contain transcript-specific ANNOVAR records.
    selected_refseq = if_else(
      coalesce(str_detect(hgnc_canonical_refseq, tirtei_annotation_pattern), FALSE),
      hgnc_canonical_refseq,
      alternative_refseq
    ),
    annotation = str_extract_all(selected_refseq, tirtei_annotation_pattern)
  ) %>%
  tidyr::unnest_longer(annotation, keep_empty = TRUE) %>%
  mutate(
    annotation_fields = str_match(annotation, tirtei_annotation_pattern),
    gene = coalesce(annotation_fields[, 2], Gene.refGene),
    nm_transcript = annotation_fields[, 3],
    coding_change = annotation_fields[, 4],
    protein_change = annotation_fields[, 5]
  ) %>%
  rename(
    sample_id = sample,
    chr = Chr,
    pos = Start,
    ref = Ref, 
    alt = Alt
  ) %>%
  select(
    sample_id, gene, source_event_id, chr, pos, ref, alt,
    nm_transcript, coding_change, protein_change
  )

write_csv(tirtei, file.path(variants_dir, "tirtei_mutations.csv"))


# ==============================================================================
message(
  "-------------------------------------------------------------------------\n",
  "Task 02: processing nsSNVs from Crompton et al., 2014\n",
  "-------------------------------------------------------------------------\n"
)
# ==============================================================================

mutations <- read_tsv(
  file.path(crompton_input_dir, "data_mutations.txt"),
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
) %>% select(where(~ !all(is.na(.))))

crompton <- mutations %>%
  filter(
    Variant_Classification == "Missense_Mutation",
    Variant_Type == "SNP",
    Sequence_Source == "WXS",
    str_detect(RefSeq, paste0("^", nm_accession, "$"))
  ) %>%
  rename(
    gene = Hugo_Symbol,
    chr = Chromosome,
    pos = Start_Position,
    ref = Reference_Allele,
    alt = Tumor_Seq_Allele2,
    sample_id = Tumor_Sample_Barcode,
    nm_transcript = RefSeq,
    protein_change = HGVSp
  ) %>%
  mutate(
    source_event_id = paste0("chr", chr, "_", pos, "_", ref, "_", alt),
    coding_change = str_remove(HGVSc, "^ENST[0-9]+(?:\\.[0-9]+)?:")
  ) %>%
  select(
    sample_id,
    gene, 
    source_event_id, 
    chr, pos, ref, alt, nm_transcript, coding_change, protein_change
  ) %>% distinct()

write_csv(crompton, file.path(variants_dir, "crompton_mutations.csv"))


# ==============================================================================
message(
  "-------------------------------------------------------------------------\n",
  "Task 03: processing nsSNVs from Agelopoulos et al., 2015\n",
  "-------------------------------------------------------------------------\n"
)
# ==============================================================================

st4 <- read_excel(file.path(agelopoulos_input_dir, "supplementary_table_S4.xlsx"))
st3 <- read_excel(file.path(agelopoulos_input_dir, "supplementary_table_S3.xlsx"))

st3 <- st3 %>%
  rename(
    exome = Patient,
    genesymbol = Genesymbol,
    type = Type,
    `genomic level` = `Genomic position`,
    transcript = Transcript,
    `protein level` = `Protein level`,
  ) %>%
  select(-idsnv) %>%
  select(all_of(colnames(st4)))

agelopoulos <- bind_rows(st3, st4) %>% 
  filter(type %in% c('missense')) %>% 
  rename(
    sample_id = exome,
    gene = genesymbol,
    coding_change = `cDNA level`,
    protein_change = `protein level`
  ) %>%
  mutate(
    nm_transcript = str_extract(transcript, paste0("^", nm_accession, "$")),
    # Parse genome_change: chr17:g.36829628A>T
    chr = str_match(`genomic level`, "^chr([^:]+):")[, 2],
    pos = as.numeric(str_match(`genomic level`, ":g\\.(\\d+)")[, 2]),
    ref = str_match(`genomic level`, "\\d+([ACGT]+)>([ACGT]+)$")[, 2],
    alt = str_match(`genomic level`, "\\d+([ACGT]+)>([ACGT]+)$")[, 3],
    
    # Construct source_event_id
    source_event_id = paste(chr, pos, ref, alt, sep = "_") %>%
      str_replace("^", "chr")
  ) %>%
  select(
    sample_id, gene, source_event_id, chr, pos, ref, alt,
    nm_transcript, coding_change, protein_change
  ) %>% distinct()

write_csv(agelopoulos, file.path(variants_dir, "agelopoulos_mutations.csv"))

# ==============================================================================
message(
  "-------------------------------------------------------------------------\n",
  "Task 04: Combine all three studies\n",
  "-------------------------------------------------------------------------\n"
)
# ==============================================================================

combined_variants <- rbind(tirtei, crompton, agelopoulos)

combined_variants <- combined_variants %>% mutate(chr = sub("^chr", "", chr))

write_csv(combined_variants, file.path(variants_dir, "Unannotated_variants.csv"))
