# ==============================================================================
# Ewing Sarcoma nsSNV Project - Setup
# ==============================================================================
# This script:
#   1. Installs any missing R packages
#   2. Loads all required libraries
#   3. Sets the project working directory
#   4. Defines commonly used project paths
#
# Run at the beginning of each analysis script with:
# source("00_setup.R")
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Load and Install Packages
# ------------------------------------------------------------------------------

# Required packages
packages <- c("tidyverse", "scales", "readxl", "httr2",
              "jsonlite", "patchwork", "xml2", "ggplot2", "pwalign")

# Identify packages that are not currently installed.
new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]

# Install only missing packages.
if (length(new_packages) > 0) {
  message("Installing missing packages: ", paste(new_packages, collapse = ", "))
  install.packages(new_packages)
} else {message("All required packages are already installed.")}

# Load all packages into the current R session.
invisible(lapply(packages, library, character.only = TRUE))
message("All required libraries loaded successfully.")


# ------------------------------------------------------------------------------
# 2. Define Input Project Paths
# ------------------------------------------------------------------------------

source_dir <- "source_data"

tirtei_input_dir <- file.path(source_dir, "tirtei")
crompton_input_dir <- file.path(source_dir, "crompton")
agelopoulos_input_dir <- file.path(source_dir, "agelopoulos")


# ------------------------------------------------------------------------------
# 3. Define Output Project Paths
# ------------------------------------------------------------------------------

processed_dir <- "processed_data"

variants_dir <- file.path(processed_dir, "A_Variants")
protein_dir <- file.path(processed_dir, "B_Proteins")
peptide_dir <- file.path(processed_dir, "C_Peptides")
seq_pred_dir <- file.path(processed_dir, "D_Sequence_Based_Prediction")


# ------------------------------------------------------------------------------
# 4. Create Project Folders
# ------------------------------------------------------------------------------

project_dirs <- c(
  source_dir, tirtei_input_dir, crompton_input_dir, agelopoulos_input_dir,
  processed_dir, variants_dir, protein_dir, peptide_dir, seq_pred_dir
)

for (folder in project_dirs) {
  if (!dir.exists(folder)) {
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    
    if (!dir.exists(folder)) {
      stop("Could not create folder: ", folder)
    }
    
    message("Created folder: ", folder)
  } else {
    message("Folder already exists: ", folder)
  }
}


# ------------------------------------------------------------------------------
# Setup Complete
# ------------------------------------------------------------------------------

message(
  "========================================\n",
  " Ewing Sarcoma Project Setup Complete\n",
  "========================================\n"
)

