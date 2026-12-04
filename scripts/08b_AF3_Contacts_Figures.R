# ==============================================================================
# Ewing Sarcoma nsSNV Pipeline | 08b | AF3 Contacts and SASA Figures
# ==============================================================================

message("[00] Loading project setup...")
source("scripts/00_setup.R")

input_file <- paste0(
  "processed_data/E_Structure_Based_Prediction/",
  "folds_2026_10_31_04_27/per_position_contacts_burial_summary.csv"
)
if (!file.exists(input_file)) {
  input_file <- basename(input_file)
}
source_to_plot <- "AF3"
output_dir <- paste0(
  "processed_data/E_Structure_Based_Prediction/",
  "Figures-Tables/AF3_Contacts"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

d <- readr::read_csv(input_file, show_col_types = FALSE) |>
  dplyr::mutate(dplyr::across(c(is_anchor, is_mutated_site),
                              ~ toupper(as.character(.x)) == "TRUE"),
                peptide_type = factor(peptide_type, levels = c("WT", "MUT"))) |>
  dplyr::filter(.data$source == .env$source_to_plot)
ranks <- sort(unique(d$rank))
if (length(ranks) == 0L) {
  stop("No ranks found for source: ", source_to_plot)
}
colours <- c(WT = "darkgreen", MUT = "cornflowerblue")

make_figures <- function(r) {
  x <- dplyr::filter(d, .data$rank == .env$r)
  L <- unique(x$peptide_length)
  stopifnot(length(L) == 1, nrow(x) == 2 * L,
            !anyDuplicated(x[c("peptide_type", "pos")]))
  anchors <- x |> dplyr::filter(is_anchor) |> dplyr::distinct(pos)
  labels <- x |> dplyr::select(pos, peptide_type, aa) |>
    tidyr::pivot_wider(names_from = peptide_type, values_from = aa) |>
    dplyr::arrange(pos) |>
    dplyr::mutate(label = paste0(dplyr::if_else(WT == MUT, WT, paste0(WT, "/", MUT)),
                                 "\nP", pos))
  mutated <- x |> dplyr::filter(is_mutated_site) |> dplyr::distinct(pos) |> dplyr::pull(pos)
  sample_label <- paste(sort(unique(x$n_models)), collapse = "/")
  title <- paste0("Rank ", r, " | ", unique(x$mutation), " | ", L, "-mer")
  common_theme <- theme_classic(base_size = 11) +
    theme(legend.position = "top", legend.title = element_blank(),
          plot.title = element_text(face = "bold"),
          axis.title.x = element_blank())
  
  # Numeric offsets give consistent bar/error-bar positions.
  x <- x |> dplyr::mutate(bar_x = pos + dplyr::if_else(peptide_type == "WT", -0.19, 0.19))
  contacts <- ggplot(x) +
    geom_rect(data = anchors,
              aes(xmin = pos - 0.5, xmax = pos + 0.5,
                  ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "#D6EFD4", alpha = 0.85) +
    geom_col(aes(bar_x, contacts_mean, fill = peptide_type), width = 0.36) +
    geom_errorbar(aes(bar_x,
                      ymin = pmax(0, contacts_mean - contacts_sd),
                      ymax = contacts_mean + contacts_sd), width = 0.12) +
    scale_fill_manual(values = colours, drop = FALSE) +
    scale_x_continuous(breaks = labels$pos, labels = labels$label,
                       limits = c(0.4, L + 0.6)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
    labs(title = paste0("Contacts per peptide position (", source_to_plot, ")"),
         subtitle = title,
         y = "Peptide–HLA heavy-atom contacts (≤4.5 Å)") +
    common_theme
  
  exposure <- ggplot(x, aes(pos, rel_sasa_mean,
                            colour = peptide_type, group = peptide_type)) +
    annotate("rect", xmin = 3.5, xmax = L - 0.5,
             ymin = -Inf, ymax = Inf, fill = "#EDE5BF", alpha = 0.65) +
    geom_errorbar(aes(ymin = pmax(0, rel_sasa_mean - rel_sasa_sd),
                      ymax = rel_sasa_mean + rel_sasa_sd), width = 0.12) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 2.3) +
    geom_point(data = dplyr::filter(x, peptide_type == "MUT", .data$pos %in% .env$mutated),
               shape = 8, size = 4, colour = "#D0007F") +
    scale_colour_manual(values = colours, drop = FALSE) +
    scale_x_continuous(breaks = seq_len(L), labels = paste0("P", seq_len(L)),
                       limits = c(0.4, L + 0.6)) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.06))) +
    coord_cartesian(ylim = c(0, max(1, x$rel_sasa_mean + x$rel_sasa_sd,
                                    na.rm = TRUE))) +
    labs(title = "Relative solvent exposure per position", subtitle = title,
         y = "Relative SASA in complex (low = buried)") +
    common_theme
  list(contacts = contacts, exposure = exposure)
}

# Separate contact and exposure PNGs per peptide.
# Multipage PDFs contain one peptide per page.
all_plots <- lapply(ranks, make_figures)
for (i in seq_along(ranks)) {
  r <- ranks[[i]]
  p <- all_plots[[i]]
  prefix <- file.path(output_dir, sprintf("rank%02d_%s", r, source_to_plot))
  ggsave(paste0(prefix, "_contacts.png"), p$contacts,
         width = 7, height = 4.8, dpi = 300, bg = "white")
  ggsave(paste0(prefix, "_exposure.png"), p$exposure,
         width = 7, height = 4.8, dpi = 300, bg = "white")
}
for (kind in c("contacts", "exposure")) {
  pdf(file.path(output_dir, sprintf("all_%d_%s.pdf", length(ranks), kind)),
      width = 7, height = 4.8, useDingbats = FALSE)
  for (p in all_plots) print(p[[kind]])
  dev.off()
}
message("Figures saved in: ", normalizePath(output_dir))
