# ==============================================================================
# Ewing Sarcoma nsSNV Pipeline | 03 | Narrow variants
# Purpose: Apply the variant selection criteria and draw the evidence matrix.
# ==============================================================================

message("[00] Loading project setup...")
source("scripts/00_setup.R")

# ---- Read annotations -------------------------------------------------------
variants <- read_csv(
  file.path(variants_dir, "Annotated_Variants.csv"),
  show_col_types = FALSE
) 

variants <- variants %>%
  mutate(
    protein_change = paste0(
      "p.",
      str_replace(amino_acids, "/", as.character(protein_start))
    ), 
    
    # Preserve original annotations
    onco_annotation = case_when(
      oncogenicity %in% c("Oncogenic", "Likely Oncogenic") ~ oncogenicity,
      TRUE ~ "No positive OncoKB annotation"
    ),
    
    effect_annotation = case_when(
      mutation_effect %in% c(
        "Gain-of-function", "Likely Gain-of-function",
        "Loss-of-function", "Likely Loss-of-function"
      ) ~ mutation_effect,
      TRUE ~ "Effect unknown / missing"
    ),
    
    # Missing or unrecognized predictions remain separate
    sift_annotation = case_when(
      SIFT %in% c("deleterious", "deleterious_low_confidence") ~ "Damaging",
      SIFT %in% c("tolerated", "tolerated_low_confidence") ~ "Not damaging",
      TRUE ~ "Prediction unknown / missing"
    ),
    
    polyphen_annotation = case_when(
      PolyPhen %in% c("probably_damaging", "possibly_damaging") ~ "Damaging",
      PolyPhen == "benign" ~ "Not damaging",
      TRUE ~ "Prediction unknown / missing"
    ),
    
    alphamissense_annotation = case_when(
      AlphaMissense == "pathogenic" ~ "Pathogenic",
      AlphaMissense == "benign" ~ "Benign",
      AlphaMissense == "ambiguous" ~ "Ambiguous",
      TRUE ~ "Prediction unknown / missing"
    ),
    
    onco_pos = onco_annotation %in% c("Oncogenic", "Likely Oncogenic"),
    functional_pos = sift_annotation == "Damaging" & polyphen_annotation == "Damaging",
    pathogenicity_pos = alphamissense_annotation == "Pathogenic",
    retained = onco_pos & functional_pos & pathogenicity_pos
  )

# ---- Colors -----------------------------------------------------------------
annotation_colors <- c(
  "Oncogenic"                       = "#B2182B",
  "Likely Oncogenic"                = "#EF8A62",
  
  "Gain-of-function"               = "#6A3D9A",
  "Likely Gain-of-function"        = "#B99AD6", # lighter purple
  "Loss-of-function"               = "#1F78B4",
  "Likely Loss-of-function"        = "#92C5DE", # lighter blue
  
  "Damaging"                       = "#333333",
  "Not damaging"                   = "#CCCCCC",
  "Pathogenic"                     = "#00796B",
  "Benign"                         = "#B2DFDB",
  "Ambiguous"                      = "#F2D675",
  
  "No positive OncoKB annotation"  = "#EEEEEE",
  "Effect unknown / missing"       = "#EEEEEE",
  "Prediction unknown / missing"  = "#EEEEEE"
)

# ---- Matrix plotting function -----------------------------------------------
legend_order <- c(
  "Oncogenic", "Likely Oncogenic",
  "Pathogenic", "Benign",
  "Damaging", "Not damaging",
  "Gain-of-function", "Likely Gain-of-function",
  "Loss-of-function", "Likely Loss-of-function"
)

make_evidence_matrix <- function(dat) {
  
  if (nrow(dat) == 0L) {
    stop("No variants pass this criterion.")
  }
  
  dat <- dat %>%
    distinct(
      gene, source_event_id, protein_change,
      onco_annotation, effect_annotation,
      sift_annotation, polyphen_annotation, alphamissense_annotation,
      .keep_all = TRUE
    ) %>%
    arrange(variant_order)
  
  row_order <- unique(dat$variant_label)
  
  plot_data <- dat %>%
    select(
      variant_label,
      OncoKB = onco_annotation,
      AlphaMissense = alphamissense_annotation,
      SIFT = sift_annotation,
      `PolyPhen-2` = polyphen_annotation,
      Effect = effect_annotation
    ) %>%
    pivot_longer(
      cols = -variant_label,
      names_to = "evidence",
      values_to = "annotation"
    ) %>%
    mutate(
      variant_label = factor(variant_label, levels = rev(row_order)),
      evidence = factor(
        evidence,
        levels = c(
          "OncoKB", "AlphaMissense", "SIFT", "PolyPhen-2", "Effect"
        )
      )
    )
  
  ggplot(
    plot_data,
    aes(x = evidence, y = variant_label, fill = annotation)
  ) +
    geom_tile(color = "white", linewidth = 0.7, show.legend = TRUE) +
    scale_x_discrete(position = "top", expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    scale_fill_manual(
      values = annotation_colors,
      limits = names(annotation_colors),
      breaks = legend_order,
      name = NULL
    ) +
    labs(x = NULL, y = NULL) +
    guides(fill = guide_legend(nrow = 2, ncol = 5, byrow = FALSE)) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_text(face = "bold"),
      axis.text.y = element_text(size = 9),
      legend.position = "bottom",
      legend.text = element_text(size = 9)
    )
}

# ---- Retain variants satisfying the selection criteria --------------------------
combined_variants <- variants %>%
  filter(retained) %>%
  select(-sample_id) %>%
  distinct() %>%
  arrange(gene, source_event_id) %>%
  mutate(
    variant_label = paste(gene, protein_change),
    variant_order = match(variant_label, unique(variant_label))
  ) %>%
  arrange(variant_order)

clean_narrowed_variants <- combined_variants %>%
  select(
    gene, source_event_id, chr, pos, ref, alt,
    transcript_id, codon_change,
    protein_id, protein_change,
    oncogenicity, AlphaMissense, SIFT, PolyPhen, mutation_effect
  )
write_csv(clean_narrowed_variants, file.path(variants_dir, "evidence_matrix.csv"))
message("Saved evidence_matrix.csv...")

p_combined <- make_evidence_matrix(combined_variants)

print(p_combined)

ggsave(
  filename = file.path(variants_dir, "evidence_matrix.png"),
  plot = p_combined,
  width = 8,
  height = max(6, 0.2 * nrow(combined_variants)),
  dpi = 300,
  bg = "white"
)
message("Saved evidence_matrix.png...")
