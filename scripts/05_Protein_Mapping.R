# ==============================================================================
# Ewing Sarcoma nsSNV Pipeline | 05 | Map protein features
# Purpose: Map prioritized variants to UniProt protein features.
# ==============================================================================

message("[00] Loading project setup...")
source("scripts/00_setup.R")

# ------------------------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------------------------

variants_file <- file.path(protein_dir, "protein_sequences.csv")
evidence_file <- file.path(variants_dir, "evidence_matrix.csv")
for (input_file in c(variants_file, evidence_file)) {
  if (!file.exists(input_file)) stop("Input not found: ", input_file)
}
cache_dir     <- file.path(protein_dir, "uniprot_cache")

dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

# Changes relative to the canonical UniProt sequence (1-based, inclusive).
# Only residues explicitly shared with the replacement get a one-to-one map.
isoform_edits <- list(
  "Q15910-2" = list(start = 297L, end = 298L, reference = "HP", replacement = "HRKCNYS"),
  "P11362-2" = list(start = 428L, end = 429L, reference = NULL, replacement = ""),
  "P63000-2" = list(start = 75L, end = 75L, reference = "T", replacement = "TVGETYGKDITSRGKDKPIA")
)

# UniProt feature types drawn on the maps, with drawing priority (1 = highest).
# Higher-priority features hide overlapping lower-priority ones.
type_priority <- c(
  "Domain" = 1, "DNA binding" = 1, "Zinc finger" = 1, "Transmembrane" = 1,
  "Repeat" = 2, "Motif" = 4,
  "Region" = 3, "Coiled coil" = 3
)
feature_types <- names(type_priority)

# Single-residue/short functional sites, reported in the annotation table only.
site_types <- c("Active site", "Binding site", "Site", "Modified residue",
                "Metal binding")

# UniProt "Region" features that describe interactions or disorder are not
# domains, so they are left off the maps (they stay in the annotation table
# unless they are "Disordered").
region_exclude <- "^Disordered|nteraction|^Required|^Mediates|^Linker|^Important|^Sufficient|^Necessary|^Targeting|^Phosphorylation"

collapse_min       <- 6     # repeats of one family (e.g., 36 EGF-like) -> one block
max_features       <- 12    # most features drawn per protein
label_min_fraction <- 0.04  # features >= 4% of protein length are always labelled inside the bar
# (narrower ones are labelled inside only if the text fits)
collapse_always    <- c("LNR")  # repeat families merged into one block even if < collapse_min
# (e.g., NOTCH1 LNR 1-3 -> "LNR (x3)")

# Colours: mutation effect
effect_levels  <- c("Gain-of-function",
                    "Loss-of-function",
                    "Unknown")
effect_colours <- c("Gain-of-function"         = "#6A3D9A",
                    "Loss-of-function"         = "#1F78B4",
                    "Unknown"                  = "#7F7F7F")
effect_shapes  <- c("Gain-of-function"         = 17,
                    "Loss-of-function"         = 16,
                    "Unknown"                  = 18)

pal <- c(
  "#F6D6AD", # pastel peach
  "#FFF0B3", # pastel yellow
  "#DCE8B5", # pastel lime
  "#BFE3C0", # pastel green
  "#C9E8DE", # pastel mint
  "#F3C4C4", # pastel rose
  "#E8D8C3", # pastel beige
  "#D9DDD2"  # pastel sage grey
)

`%||%` <- function(a, b) if (is.null(a)) b else a

require_columns <- function(df, cols, label) {
  absent <- setdiff(cols, names(df))
  if (length(absent)) stop(label, " is missing: ", paste(absent, collapse = ", "))
}


# ------------------------------------------------------------------------------
# 2. Load and Check Variants
# ------------------------------------------------------------------------------

classify_effect <- function(x) {
  x <- str_to_lower(coalesce(as.character(x), "unknown"))
  case_when(
    str_detect(x, "gain")   ~ "Gain-of-function",
    str_detect(x, "loss")   ~ "Loss-of-function",
    TRUE                    ~ "Unknown"
  )
}

load_protein_mapping <- function(file, evidence_file) {
  v  <- read_csv(file, show_col_types = FALSE)
  ev <- read_csv(evidence_file, show_col_types = FALSE)
  
  require_columns(v, c("gene", "source_event_id", "transcript_id", "uniprot_id",
                       "protein_id", "protein_position", "protein_length", "WT_AA", "Mut_AA",
                       "protein_sequence"), "Variants")
  
  require_columns(ev, c("gene", "source_event_id", "transcript_id",
                        "protein_id", "protein_change", "mutation_effect",
                        "oncogenicity",
                        "SIFT", "PolyPhen", "AlphaMissense"),
                  "Evidence matrix")
  
  # Evidence supplies functional annotations; parse its protein_change column
  # for agreement checks against the sequence CSV's explicit residue columns.
  ev <- ev %>%
    mutate(across(c(gene, source_event_id, protein_id, protein_change), str_trim))
  v <- v %>% mutate(across(c(source_event_id, uniprot_id), str_trim),
                    uniprot_id = str_to_upper(uniprot_id))
  no_seq <- setdiff(ev$source_event_id, v$source_event_id)
  if (length(no_seq)) {
    message("Skipping ", length(no_seq), " variant(s) without a row in protein_sequences.csv: ",
            paste(no_seq, collapse = ", "))
    ev <- ev %>% filter(!source_event_id %in% no_seq)
  }
  if (!nrow(ev))
    stop("No variants are shared by evidence_matrix.csv and protein_sequences.csv.")
  
  changes <- str_match(ev$protein_change, "^p\\.([A-Z])([0-9]+)([A-Z])$")
  if (any(is.na(changes[, 1]))) {
    stop("Unsupported or missing protein_change for: ",
         paste(ev$source_event_id[is.na(changes[, 1])], collapse = ", "))
  }
  ev$WT_AA <- changes[, 2]
  ev$protein_position <- as.integer(changes[, 3])
  ev$Mut_AA <- changes[, 4]
  # Repeated samples/transcript aliases may describe the same protein change.
  # Collapse them only when the mapping and functional annotations agree.
  evidence_fields <- c("gene", "protein_id", "protein_position", "WT_AA", "Mut_AA",
                       "mutation_effect", "oncogenicity",
                       "SIFT", "PolyPhen", "AlphaMissense")
  conflicts <- ev %>% group_by(source_event_id) %>%
    summarise(across(all_of(evidence_fields), ~ n_distinct(.x, na.rm = TRUE)),
              .groups = "drop") %>%
    filter(if_any(all_of(evidence_fields), ~ .x > 1L))
  if (nrow(conflicts))
    stop("Conflicting evidence annotations for: ",
         paste(conflicts$source_event_id, collapse = ", "))
  ev <- ev %>% group_by(source_event_id) %>%
    summarise(
      transcript_id = paste(sort(unique(na.omit(transcript_id))), collapse = "; "),
      across(all_of(evidence_fields), ~ {
        valid <- .x[!is.na(.x)]
        if (length(valid)) valid[1] else .x[1]
      }), .groups = "drop")
  
  sequence_fields <- c("gene", "protein_id", "uniprot_id", "protein_position", "WT_AA", "Mut_AA",
                       "protein_sequence", "protein_length")
  conflicts <- v %>% group_by(source_event_id) %>%
    summarise(across(all_of(sequence_fields), ~ n_distinct(.x)),
              .groups = "drop") %>%
    filter(if_any(all_of(sequence_fields), ~ .x > 1L))
  if (nrow(conflicts))
    stop("Conflicting protein mappings for: ",
         paste(conflicts$source_event_id, collapse = ", "))
  v <- v %>% distinct(source_event_id, .keep_all = TRUE)
  # Different transcript IDs can encode the exact same protein sequence.
  # Use one representative ID per gene for that shared sequence.
  v <- v %>% group_by(gene) %>%
    mutate(transcript_id = if (n_distinct(protein_sequence) == 1L)
      first(transcript_id) else transcript_id) %>% ungroup()
  
  not_in_ev <- setdiff(v$source_event_id, ev$source_event_id)
  if (length(not_in_ev))
    message("Dropping ", length(not_in_ev), " variant(s) that are not in the evidence matrix: ",
            paste(not_in_ev, collapse = ", "))
  
  # Both files must describe the same variant
  same <- ev %>%
    select(source_event_id, ev_gene = gene, ev_protein = protein_id, ev_pos = protein_position,
           ev_wt = WT_AA, ev_mut = Mut_AA) %>%
    inner_join(v %>% transmute(source_event_id, gene = str_trim(gene),
                               protein_id = str_trim(protein_id),
                               pos = as.integer(protein_position),
                               wt = str_trim(WT_AA), mut = str_trim(Mut_AA)),
               by = "source_event_id") %>%
    filter(is.na(gene) | is.na(protein_id) | is.na(pos) | is.na(wt) | is.na(mut) |
             gene != ev_gene | protein_id != ev_protein |
             pos != ev_pos | wt != ev_wt | mut != ev_mut)
  if (nrow(same))
    stop("Variants file and evidence matrix disagree (gene/protein_id/position/WT/Mut) for: ",
         paste(same$source_event_id, collapse = ", "))
  
  ev_keep <- ev %>%
    transmute(
      source_event_id,
      RefSeq_transcript_id = transcript_id,
      mutation_effect,
      oncogenicity,
      SIFT, PolyPhen, AlphaMissense
    )
  
  v <- v %>%
    semi_join(ev_keep, by = "source_event_id") %>%
    left_join(ev_keep, by = "source_event_id") %>%
    mutate(
      across(c(gene, transcript_id, WT_AA, Mut_AA, protein_sequence), str_trim),
      protein_position = as.integer(protein_position),
      protein_length   = as.integer(protein_length),
      transcript       = transcript_id,
      HGVSp_short      = paste0(WT_AA, protein_position, Mut_AA),
      # marker colour/shape: mutation effect from the evidence matrix
      # ("Likely gain-of-function" is grouped with "Gain-of-function", etc.)
      OncoKB_Mutation_effect = mutation_effect,
      effect           = factor(classify_effect(mutation_effect), levels = effect_levels)
    )
  
  if (any(is.na(v$uniprot_id) | !str_detect(v$uniprot_id, "^[A-Z0-9]+(-[0-9]+)?$")))
    stop("Missing or invalid uniprot_id in protein_sequences.csv.")
  if (any(is.na(v$protein_sequence) | is.na(v$protein_length) |
          is.na(v$protein_position) | is.na(v$WT_AA) | is.na(v$Mut_AA)))
    stop("Missing protein sequence, length, position, or amino acid in protein_sequences.csv.")
  if (any(nchar(v$protein_sequence) != v$protein_length))
    stop("protein_length does not match protein_sequence for some variants.")
  if (any(v$protein_position < 1 | v$protein_position > v$protein_length))
    stop("Variant position outside the protein.")
  if (any(str_sub(v$protein_sequence, v$protein_position, v$protein_position) != v$WT_AA))
    stop("WT amino acid does not match the protein sequence at the variant position.")
  
  per_gene <- v %>% group_by(gene) %>%
    summarise(n_tx = n_distinct(transcript), n_seq = n_distinct(protein_sequence),
              n_acc = n_distinct(uniprot_id),
              .groups = "drop")
  if (any(per_gene$n_tx != 1L | per_gene$n_seq != 1L | per_gene$n_acc != 1L))
    stop("Each gene must have one transcript, one protein sequence, and one UniProt ID.")
  
  message("Evidence matrix: ", nrow(ev), " variants; ", nrow(v), " joined to a protein sequence.")
  list(variants = v)
}


# ------------------------------------------------------------------------------
# 3. UniProt: Download, Parse, and Map Coordinates
# ------------------------------------------------------------------------------

fetch_uniprot_entry <- function(accession) {
  json_file <- file.path(cache_dir, paste0(accession, ".json"))
  meta_file <- file.path(cache_dir, paste0(accession, ".release.txt"))
  
  if (!file.exists(json_file)) {
    message("Downloading UniProt ", accession, " ...")
    resp <- request(paste0("https://rest.uniprot.org/uniprotkb/", accession, ".json")) %>%
      req_retry(max_tries = 3) %>%
      req_perform()
    writeLines(resp_body_string(resp), json_file)
    writeLines(paste0("UniProt release ", resp_header(resp, "x-uniprot-release") %||% "unknown",
                      "; downloaded ", Sys.Date()), meta_file)
    Sys.sleep(0.5)
  }
  release <- if (file.exists(meta_file)) readLines(meta_file, n = 1) else "unknown"
  list(entry = jsonlite::read_json(json_file), release = release)
}

parse_uniprot_entry <- function(entry) {
  tbl <- map_dfr(entry$features %||% list(), function(f) {
    tibble(
      type        = f$type %||% NA_character_,
      description = f$description %||% (f$ligand$name %||% ""),
      start       = suppressWarnings(as.numeric(f$location$start$value %||% NA)),
      end         = suppressWarnings(as.numeric(f$location$end$value %||% NA))
    )
  })
  if (!nrow(tbl)) tbl <- tibble(type = character(), description = character(),
                                start = numeric(), end = numeric())
  list(
    accession = entry$primaryAccession,
    gene      = entry$genes[[1]]$geneName$value %||% NA_character_,
    reviewed  = identical(entry$entryType, "UniProtKB reviewed (Swiss-Prot)"),
    sequence  = entry$sequence$value,
    features  = tbl %>%
      filter(type %in% c(feature_types, site_types), is.finite(start), is.finite(end))
  )
}

# If the transcript protein equals the UniProt sequence, coordinates transfer
# directly. If it is a different isoform, anchor on 8-mers that occur exactly
# once in both sequences and shift coordinates by the nearest preceding anchor.
make_coord_map <- function(uni_seq, tx_seq, k = 8L) {
  if (identical(uni_seq, tx_seq))
    return(list(status = "identical", map = function(p) p, inverse = function(q) q))
  
  kmers <- function(s) {
    n <- nchar(s) - k + 1L
    if (n < 1L) return(character())
    str_sub(s, seq_len(n), seq_len(n) + k - 1L)
  }
  ku <- kmers(uni_seq); kt <- kmers(tx_seq)
  uniq <- function(x) x[!(duplicated(x) | duplicated(x, fromLast = TRUE))]
  shared <- intersect(uniq(ku), uniq(kt))
  if (!length(shared)) return(NULL)
  
  i <- which(ku %in% shared)
  anchors <- tibble(i = i, j = match(ku[i], kt)) %>% arrange(i)
  anchors <- anchors[anchors$j > cummax(c(0, head(anchors$j, -1))), ]
  offsets <- anchors$j - anchors$i
  
  list(
    status = "different isoform: mapped by shared 8-mer anchors",
    map = function(p) {
      idx <- findInterval(p, anchors$i)
      idx[idx == 0L] <- 1L
      p + offsets[idx]
    },
    inverse = function(q) {
      idx <- findInterval(q, anchors$j)
      idx[idx == 0L] <- 1L
      q - offsets[idx]
    }
  )
}

make_edited_coord_map <- function(uni_seq, tx_seq, isoform_id, edit) {
  start <- edit$start
  end <- edit$end
  reference <- substr(uni_seq, start, end)
  if (end > nchar(uni_seq) ||
      (!is.null(edit$reference) && !identical(reference, edit$reference)))
    stop("Canonical sequence does not match the reference edit for ", isoform_id)
  
  reconstructed <- paste0(substr(uni_seq, 1L, start - 1L), edit$replacement,
                          substr(uni_seq, end + 1L, nchar(uni_seq)))
  if (!identical(reconstructed, tx_seq))
    stop("Reconstructed ", isoform_id, " does not match protein_sequences.csv.")
  
  canonical_positions <- seq_len(nchar(uni_seq))
  canonical_to_isoform <- canonical_positions
  after <- canonical_positions > end
  canonical_to_isoform[after] <- canonical_positions[after] +
    nchar(edit$replacement) - nchar(reference)
  
  # In these edits, the first H (EZH2) and T (RAC1) are retained.
  edited_positions <- seq.int(start, end)
  canonical_to_isoform[edited_positions] <- NA_integer_
  if (nzchar(edit$replacement) &&
      substr(reference, 1L, 1L) == substr(edit$replacement, 1L, 1L))
    canonical_to_isoform[start] <- start
  
  list(
    status = paste("canonical features remapped to", isoform_id),
    map = function(p) canonical_to_isoform[p],
    inverse = function(q) match(q, canonical_to_isoform),
    edited = TRUE
  )
}

map_features_to_transcript <- function(feats, uni_seq, tx_seq, cm) {
  empty <- feats[0, ] %>% mutate(tx_start = numeric(), tx_end = numeric())
  if (is.null(cm)) return(list(status = "no shared sequence", features = empty, n_dropped = nrow(feats)))
  
  if (isTRUE(cm$edited)) {
    # Clip an interval to the surviving residues if an endpoint was deleted.
    # A feature spanning an insertion includes that insertion in the plot.
    bounds <- map2(feats$start, feats$end, function(start, end) {
      if (start < 1L || end > nchar(uni_seq) || start > end)
        return(c(NA_real_, NA_real_))
      positions <- cm$map(seq.int(start, end))
      positions <- positions[!is.na(positions)]
      if (length(positions)) range(positions) else c(NA_real_, NA_real_)
    })
    f <- feats %>% mutate(tx_start = map_dbl(bounds, 1L), tx_end = map_dbl(bounds, 2L))
    ok <- !is.na(f$tx_start)
    return(list(status = cm$status, features = f[ok, ], n_dropped = sum(!ok)))
  }
  
  L <- nchar(tx_seq)
  f <- feats %>% mutate(tx_start = cm$map(start), tx_end = cm$map(end))
  ok <- f$tx_start >= 1 & f$tx_end <= L & f$tx_start <= f$tx_end &
    str_sub(tx_seq, f$tx_start, f$tx_start) == str_sub(uni_seq, f$start, f$start) &
    str_sub(tx_seq, f$tx_end, f$tx_end)     == str_sub(uni_seq, f$end, f$end)
  ok[is.na(ok)] <- FALSE
  
  list(status = cm$status, features = f[ok, ], n_dropped = sum(!ok))
}


# ------------------------------------------------------------------------------
# 4. Choose Which Features to Draw
# ------------------------------------------------------------------------------

feature_label <- function(type, description) {
  case_when(
    type == "Transmembrane"                   ~ "TM",
    is.na(description) | description == ""    ~ type,
    str_detect(description, "^\\d+$")          ~ paste(type, description),
    TRUE                                      ~ str_remove(description, ";.*$")
  )
}

family_name <- function(label) {
  b <- str_trim(str_remove(label, "\\s+\\d+(-\\d+)?[A-Za-z]?$"))
  if_else(b == "", label, b)
}

# Wrap a domain label to `width` characters. Long slash-joined words that have
# no spaces to break on (e.g., "Phorbol-ester/DAG-type") are split after the
# slash so they fit on two lines.
wrap_label <- function(x, width = 14) {
  w <- str_wrap(x, width)
  str_replace_all(w, "(\\S{7,}/)(\\S{7,})", "\\1\n\\2")
}

# Two-line version of a label, split at the space closest to the middle.
balanced_wrap <- function(x) {
  vapply(x, function(s) {
    sp <- str_locate_all(s, " ")[[1]][, "start"]
    if (!length(sp)) return(s)
    k <- sp[which.min(abs(sp - nchar(s) / 2))]
    paste0(str_sub(s, 1, k - 1), "\n", str_sub(s, k + 1))
  }, character(1), USE.NAMES = FALSE)
}

# Approximate width (inches) of a label drawn at the map's label font size;
# capitals and digits are wider than lowercase letters. Uses the widest line.
label_width_in <- function(x) {
  vapply(x, function(lab) {
    lines <- strsplit(lab, "\n", fixed = TRUE)[[1]]
    if (!length(lines)) return(0)
    max(vapply(lines, function(l) {
      ch <- strsplit(l, "")[[1]]
      sum(ifelse(grepl("[A-Z]", ch), 0.07,
                 ifelse(grepl("[0-9]", ch), 0.057,
                        ifelse(ch == " ", 0.029, 0.05))))
    }, numeric(1)))
  }, numeric(1), USE.NAMES = FALSE)
}

# Place labels that sit below the bar on staggered levels (1 = closest to the
# bar) so that no two labels overlap and no leader line runs through a label.
#   lab_x = label centre, lead_x = x where the leader line leaves the bar,
#   half_w = half the label width (all in data units)
assign_label_levels <- function(lab_x, lead_x, half_w, pad, max_level = 8L) {
  n <- length(lab_x)
  lvl <- integer(n)
  for (i in seq_len(n)) {
    chosen <- max_level
    for (L in seq_len(max_level)) {
      ok <- TRUE
      for (j in seq_len(i - 1L)) {
        if (lvl[j] == L && abs(lab_x[i] - lab_x[j]) < half_w[i] + half_w[j] + pad) ok <- FALSE
        if (lvl[j] <  L && abs(lead_x[i] - lab_x[j]) < half_w[j] + pad)            ok <- FALSE
        if (lvl[j] >  L && abs(lead_x[j] - lab_x[i]) < half_w[i] + pad)            ok <- FALSE
        if (!ok) break
      }
      if (ok) { chosen <- L; break }
    }
    lvl[i] <- chosen
  }
  lvl
}

# Merge large repeat families (EGF-like, ANK, ...) into one block
collapse_families <- function(f) {
  f <- f %>% mutate(family = family_name(name))
  big <- f %>% count(type, family) %>% filter(n >= collapse_min | (family %in% collapse_always & n >= 2))
  if (!nrow(big)) return(f %>% select(-family))
  merged <- f %>% inner_join(big, by = c("type", "family")) %>%
    group_by(type, family) %>%
    summarise(start = min(start), end = max(end), priority = min(priority),
              n = first(n), .groups = "drop") %>%
    mutate(name = paste0(family, " (x", n, ")")) %>%
    select(type, name, start, end, priority)
  rest <- f %>% anti_join(big, by = c("type", "family")) %>%
    select(type, name, start, end, priority)
  bind_rows(rest, merged)
}

# Keep motifs last, and only when they do not overlap any displayed feature.
# Other features retain the existing <50% overlap rule.
resolve_overlaps <- function(f, L, max_overlap = 0.5) {
  f <- f %>% arrange(priority, desc(end - start), start)
  covered <- rep(FALSE, L)
  keep <- rep(FALSE, nrow(f))
  for (i in seq_len(nrow(f))) {
    idx <- f$start[i]:f$end[i]
    keep[i] <- if (f$type[i] == "Motif") !any(covered[idx]) else
      mean(covered[idx]) < max_overlap
    if (keep[i]) covered[idx] <- TRUE
  }
  f[keep, ]
}

build_plot_features <- function(feats, L) {
  empty <- tibble(name = character(), start = numeric(), end = numeric(),
                  fill = character(), type = character(), track = character())
  f <- feats %>%
    filter(type %in% feature_types) %>%
    mutate(name = feature_label(type, description),
           start = tx_start, end = tx_end) %>%
    filter(!(type == "Region" & str_detect(description, region_exclude))) %>%
    mutate(priority = unname(type_priority[type])) %>%
    select(type, name, start, end, priority) %>%
    distinct()
  if (!nrow(f)) return(empty)
  
  f <- f %>% collapse_families()
  # Resolve non-motifs first; motifs are checked against the final displayed set.
  non_motifs <- f %>% filter(type != "Motif") %>% resolve_overlaps(L)
  if (nrow(non_motifs) > max_features)
    non_motifs <- non_motifs %>% arrange(priority, desc(end - start)) %>%
    slice_head(n = max_features)
  motifs <- f %>% filter(type == "Motif")
  f <- bind_rows(non_motifs, motifs) %>% resolve_overlaps(L) %>% mutate(track = "main")
  if (nrow(f) > max_features) {
    message("  ", nrow(f), " features; keeping the ", max_features, " highest priority.")
    f <- f %>% arrange(priority, desc(end - start)) %>% slice_head(n = max_features)
  }
  f %>% arrange(track, start) %>%
    group_by(track) %>% mutate(fill = rep_len(pal, n())) %>% ungroup() %>%
    select(name, start, end, fill, type, track)
}

# Annotation set: every feature containing the variant, including ones hidden on
# the map (excludes "Disordered" regions).
annotation_features <- function(feats) {
  feats %>%
    filter(!(type == "Region" & str_detect(description, "^Disordered"))) %>%
    mutate(name = feature_label(type, description))
}


# ------------------------------------------------------------------------------
# 5. Plot Functions
# ------------------------------------------------------------------------------

select_isoform <- function(dat, gene, transcript = NULL) {
  v <- dat$variants %>% filter(.data$gene == .env$gene)
  if (!is.null(transcript)) v <- v %>% filter(.data$transcript == .env$transcript)
  if (!nrow(v)) stop("No variants for ", gene, " / ", transcript)
  if (n_distinct(v$transcript) != 1L) stop("Multiple transcripts for ", gene)
  if (n_distinct(v$protein_length) != 1L) stop("Inconsistent length for selected transcript.")
  v
}

# Ordered spacing with an exact minimum gap, including single-variant input.
spread_x <- function(x, min_gap) {
  if (length(x) < 2L) return(x)
  offsets <- (seq_along(x) - 1) * min_gap
  as.numeric(stats::isoreg(seq_along(x), x - offsets)$yf) + offsets
}

map_protein <- function(dat, gene, transcript = NULL, domains,
                        x_step = NULL, x_max = NULL,
                        min_gap_fraction = 0.03, show_labels = TRUE,
                        plot_width_in = 11.5,   # approx. panel width (in), used to size labels
                        level_gap = 0.5) {      # vertical spacing of below-bar label levels
  v <- select_isoform(dat, gene, transcript) %>%
    distinct(transcript, uniprot_id, protein_length, protein_position, HGVSp_short, plot_label, effect) %>%
    arrange(protein_position, HGVSp_short)
  L <- v$protein_length[1]
  if (is.null(x_max)) x_max <- L
  if (!is.finite(x_max) || x_max < L) stop("x_max must cover the full protein length.")
  if (is.null(x_step)) x_step <- if (L <= 800) 50 else if (L <= 1800) 100 else if (L <= 3000) 250 else 500
  v$marker_x <- spread_x(v$protein_position, min_gap_fraction * L)
  
  require_columns(domains, c("name", "start", "end", "fill"), "Domains")
  if (any(domains$start < 1 | domains$end < domains$start | domains$end > L))
    stop("Domain coordinates exceed this protein for ", gene)
  
  pad <- max(5, 0.015 * L)
  lim <- c(min(-pad, min(v$marker_x) - pad), max(x_max + pad, max(v$marker_x) + pad))
  upi <- diff(lim) / plot_width_in   # data units per inch
  
  # Every domain gets a label. Inside the bar if it is wide (>= 4% of the protein)
  # or if the text fits (one line, or split over two lines); otherwise below the
  # bar (two lines, staggered, with a short leader line).
  domains <- domains %>%
    mutate(n_aa   = end - start + 1,
           feat_w = n_aa / upi,                       # bar width in inches
           lab14  = wrap_label(name, 14),
           lab2   = balanced_wrap(name),
           wide   = n_aa >= label_min_fraction * L,
           fit14  = label_width_in(lab14) <= 0.95 * feat_w,
           fit2   = label_width_in(lab2)  <= 0.95 * feat_w,
           inside = wide | fit14 | fit2,
           label  = if_else(wide | fit14, lab14, lab2))
  inside_dom <- domains %>% filter(inside)
  below_dom  <- domains %>% filter(!inside) %>% arrange(start) %>%
    mutate(lead_x = (start + end) / 2,
           half_w = label_width_in(label) * upi / 2,
           lab_x  = pmin(pmax(lead_x, lim[1] + half_w), lim[2] - half_w))
  n_levels <- 0L
  if (nrow(below_dom)) {
    below_dom$level <- assign_label_levels(below_dom$lab_x, below_dom$lead_x,
                                           below_dom$half_w, pad = 0.12 * upi)
    below_dom$y_lab <- -0.2 - (below_dom$level - 1) * level_gap
    n_levels <- max(below_dom$level)
  } else {
    below_dom$level <- integer(0)
    below_dom$y_lab <- numeric(0)
  }
  y_bottom <- if (n_levels > 0) -0.2 - n_levels * level_gap - 0.1 else -0.2
  
  p <- ggplot() +
    annotate("rect", xmin = 0.5, xmax = L + 0.5, ymin = 0, ymax = 1,
             fill = "#EEEEEE", colour = "black", linewidth = 0.3) +
    geom_rect(data = domains, aes(xmin = start, xmax = end, ymin = 0, ymax = 1, fill = fill),
              colour = "black", linewidth = 0.3) + scale_fill_identity() +
    geom_text(data = inside_dom, aes(x = (start + end) / 2, y = 0.5, label = label),
              size = 2.6, lineheight = 0.85, check_overlap = TRUE) +
    geom_segment(data = below_dom, aes(x = lead_x, xend = lead_x, y = 0, yend = y_lab),
                 colour = "grey40", linewidth = 0.25) +
    geom_text(data = below_dom, aes(x = lab_x, y = y_lab - 0.03, label = label),
              size = 2.5, lineheight = 0.85, vjust = 1) +
    geom_segment(data = v, aes(x = protein_position, xend = protein_position, y = 1, yend = 1.3), linewidth = 0.4) +
    geom_segment(data = v, aes(x = protein_position, xend = marker_x, y = 1.3, yend = 1.55), linewidth = 0.4) +
    geom_point(data = v, aes(x = marker_x, y = 1.7, shape = effect, colour = effect), size = 3.5) +
    # Invisible layer holding all three effect levels, so the legend always
    # has all three entries even if a protein has no variant of that effect.
    geom_point(data = tibble(effect = factor(effect_levels, levels = effect_levels)),
               aes(x = NA_real_, y = NA_real_, shape = effect, colour = effect),
               inherit.aes = FALSE, na.rm = TRUE, show.legend = TRUE) +
    scale_shape_manual(values = effect_shapes, limits = effect_levels, drop = FALSE,
                       name = "Mutation Effect") +
    scale_colour_manual(values = effect_colours, limits = effect_levels, drop = FALSE,
                        name = "Mutation Effect") +
    # override.aes forces every legend symbol to be drawn, regardless of data
    guides(shape  = guide_legend(title = "Mutation Effect", override.aes = list(
      shape = unname(effect_shapes[effect_levels]),
      colour = unname(effect_colours[effect_levels]), size = 3.5)),
      colour = guide_legend(title = "Mutation Effect", override.aes = list(
        shape = unname(effect_shapes[effect_levels]),
        colour = unname(effect_colours[effect_levels]), size = 3.5))) +
    scale_x_continuous(breaks = seq(0, x_max, by = x_step), expand = c(0, 0)) +
    labs(title = paste0(gene, " (", v$uniprot_id[1], "; ", L, " aa)"),
         x = "Amino acid position") +
    theme_classic(base_size = 12) +
    theme(axis.line.y = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(), axis.title.y = element_blank(),
          legend.position = "bottom", plot.title = element_text(face = "bold"),
          plot.caption = element_text(size = 7, colour = "grey30", hjust = 0))
  if (show_labels) p <- p + geom_text(data = v,
                                      aes(x = marker_x, y = 1.93, label = plot_label),
                                      size = 2.7, angle = 45, hjust = 0)
  p <- p +
    coord_cartesian(xlim = lim, ylim = c(y_bottom, if (show_labels) 3.4 else 2), clip = "off") +
    theme(plot.margin = margin(t = 30, r = 80, b = 15, l = 15))
  attr(p, "map_key") <- paste(gene, v$transcript[1], sep = "_")
  attr(p, "protein_length") <- L
  p
}

save_protein_map <- function(p, protein_dir, width = 12, height = 3.8,
                             formats = "png", dpi = 300) {
  dir.create(protein_dir, recursive = TRUE, showWarnings = FALSE)
  key <- gsub("[^A-Za-z0-9_.-]", "_", attr(p, "map_key"))
  paths <- character()
  for (fmt in formats) {
    path <- file.path(protein_dir, paste0(key, "_tree_map.", fmt))
    ggsave(path, p, width = width, height = height, dpi = dpi, bg = "white", limitsize = FALSE)
    paths <- c(paths, path)
  }
  invisible(paths)
}


# ------------------------------------------------------------------------------
# 6. Build Features for Every Gene
# ------------------------------------------------------------------------------

dat <- load_protein_mapping(variants_file, evidence_file)
genes <- sort(unique(dat$variants$gene))
message("Variants: ", nrow(dat$variants), " in ", length(genes), " genes")

gene_info <- dat$variants %>% distinct(gene, transcript, uniprot_id, protein_sequence, protein_length)

all_feats    <- list()   # every feature in transcript coordinates (annotation)
plot_feats   <- list()   # features drawn on the maps
seq_check    <- list()
coord_maps   <- list()
uni_seqs     <- list()

for (g in genes) {
  gi  <- gene_info %>% filter(gene == g)
  isoform_id <- gi$uniprot_id
  acc <- sub("-[0-9]+$", "", isoform_id)
  edit <- isoform_edits[[isoform_id]]
  
  fetched <- fetch_uniprot_entry(acc)
  parsed  <- parse_uniprot_entry(fetched$entry)
  
  if (!identical(parsed$gene, g))
    stop("UniProt entry ", acc, " is gene ", parsed$gene, ", expected ", g)
  if (!parsed$reviewed)
    warning(acc, " is not a reviewed (Swiss-Prot) entry.")
  
  cm <- if (is.null(edit)) {
    make_coord_map(parsed$sequence, gi$protein_sequence)
  } else {
    make_edited_coord_map(parsed$sequence, gi$protein_sequence, isoform_id, edit)
  }
  coord_maps[g] <- list(cm)
  uni_seqs[[g]] <- parsed$sequence
  mapped <- map_features_to_transcript(parsed$features, parsed$sequence,
                                       gi$protein_sequence, cm)
  
  all_feats[[g]]  <- mapped$features %>% mutate(gene = g, accession = acc)
  plot_feats[[g]] <- build_plot_features(mapped$features, gi$protein_length)
  
  seq_check[[g]] <- tibble(
    gene = g, transcript = gi$transcript, uniprot_id = isoform_id, uniprot_accession = acc,
    uniprot_length = nchar(parsed$sequence), transcript_length = gi$protein_length,
    sequence_status = mapped$status, features_dropped = mapped$n_dropped,
    features_drawn = nrow(plot_feats[[g]]), uniprot_release = fetched$release
  )
  
  if (nrow(plot_feats[[g]]) == 0)
    message("  NOTE: no UniProt domain/region features drawn for ", g)
}

seq_check <- bind_rows(seq_check)
message("\nSequence check (UniProt vs transcript):")
print(seq_check %>% select(gene, uniprot_length, transcript_length, sequence_status,
                           features_dropped, features_drawn), n = Inf)

write_csv(seq_check, file.path(protein_dir, "05_uniprot_sequence_check.csv"))
write_csv(
  bind_rows(plot_feats, .id = "gene") %>%
    left_join(seq_check %>% select(gene, transcript, uniprot_id, uniprot_accession), by = "gene") %>%
    select(gene, transcript, uniprot_id, uniprot_accession, type, name, start, end),
  file.path(protein_dir, "05_protein_features_used.csv")
)


# ------------------------------------------------------------------------------
# 6b. Variant numbering in UniProt (canonical) protein coordinates
# ------------------------------------------------------------------------------
# The transcript protein can be a different isoform from the UniProt canonical
# sequence, which shifts residue numbers (e.g., a hotspot known as Y641H in the
# literature can be Y646H in a longer isoform). Report both.

canon <- dat$variants %>%
  distinct(source_event_id, gene, protein_position, WT_AA, Mut_AA) %>%
  mutate(
    uniprot_position = map2_dbl(gene, protein_position, function(g, p) {
      cm <- coord_maps[[g]]
      if (is.null(cm)) NA_real_ else as.numeric(cm$inverse(p))
    }),
    residue_ok = pmap_lgl(list(gene, uniprot_position, WT_AA), function(g, q, wt)
      !is.na(q) && q >= 1 && q <= nchar(uni_seqs[[g]]) &&
        str_sub(uni_seqs[[g]], q, q) == wt),
    uniprot_position = if_else(residue_ok, uniprot_position, NA_real_)
  ) %>%
  mutate(
    uniprot_change   = if_else(residue_ok, paste0(WT_AA, uniprot_position, Mut_AA), NA_character_),
    numbering_differs = residue_ok & uniprot_position != protein_position
  ) %>%
  select(source_event_id, uniprot_position, uniprot_change, numbering_differs)

dat$variants <- dat$variants %>%
  left_join(canon, by = "source_event_id") %>%
  mutate(plot_label = if_else(coalesce(numbering_differs, FALSE),
                              paste0(HGVSp_short, " (", uniprot_change, ")"), HGVSp_short))

if (any(is.na(dat$variants$uniprot_change)))
  warning("Could not confirm UniProt numbering for: ",
          paste(dat$variants$gene[is.na(dat$variants$uniprot_change)], collapse = ", "))
message("\nVariants whose numbering differs from UniProt canonical:")
print(dat$variants %>% filter(coalesce(numbering_differs, FALSE)) %>%
        select(gene, transcript, HGVSp_short, uniprot_change), n = Inf)


# ------------------------------------------------------------------------------
# 7. Which Domain/Region/Site Does Each Variant Fall In?
# ------------------------------------------------------------------------------

annotate_variant <- function(gene, pos) {
  f <- all_feats[[gene]]
  hit <- function(types) {
    h <- f %>% filter(type %in% types, tx_start <= pos, tx_end >= pos) %>%
      mutate(name = feature_label(type, description))
    if (!nrow(h)) return(NA_character_)
    label  <- if_else(h$name == h$type, h$type, paste0(h$type, ": ", h$name))
    coords <- if_else(h$tx_start == h$tx_end, as.character(h$tx_start),
                      paste0(h$tx_start, "-", h$tx_end))
    paste0(label, " (", coords, ")", collapse = "; ")
  }
  tibble(features_hit = hit(feature_types), sites_hit = hit(site_types))
}

variant_annotation <- dat$variants %>%
  select(source_event_id, gene, transcript, RefSeq_transcript_id, protein_id, uniprot_id,
         protein_position, HGVSp_short,
         uniprot_position, uniprot_change, numbering_differs,
         mutation_effect, oncogenicity,
         SIFT, PolyPhen, AlphaMissense) %>%
  mutate(res = map2(gene, protein_position, annotate_variant)) %>%
  unnest(res) %>%
  mutate(location_class = if_else(is.na(features_hit),
                                  "Outside annotated features",
                                  "Within annotated feature")) %>%
  arrange(gene, protein_position)

write_csv(variant_annotation, file.path(protein_dir, "05_variant_domain_annotation.csv"))

message("\nVariants within an annotated UniProt feature: ",
        sum(variant_annotation$location_class == "Within annotated feature"),
        " of ", nrow(variant_annotation))
print(variant_annotation %>% select(gene, HGVSp_short, features_hit, sites_hit), n = Inf)


# ------------------------------------------------------------------------------
# 8. Draw and Save the Maps
# ------------------------------------------------------------------------------

# Per-gene overrides, e.g. list(NOTCH1 = list(x_step = 250), TP53 = list(x_max = 400))
overrides <- list()

plots <- list()
for (g in genes) {
  tx <- gene_info$transcript[gene_info$gene == g]
  args <- utils::modifyList(
    list(dat = dat, gene = g, transcript = tx, domains = plot_feats[[g]]),
    overrides[[g]] %||% list()
  )
  p <- do.call(map_protein, args)
  save_protein_map(p, protein_dir, width = 13, height = 3.8)
  plots[[g]] <- p
}

ncol_grid <- 2
combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect") &
  theme(legend.position = "bottom")
ggsave(file.path(protein_dir, "all_proteins_tree_maps.pdf"), combined,
       width = 10 * ncol_grid, height = 4.5 * ceiling(length(plots) / ncol_grid),
       dpi = 300, bg = "white", limitsize = FALSE)

grDevices::pdf(file.path(protein_dir, "all_proteins_one_per_page.pdf"), width = 14, height = 4.5)
tryCatch(for (p in plots) print(p), finally = grDevices::dev.off())

message("\nSaved maps and tables to: ", protein_dir)