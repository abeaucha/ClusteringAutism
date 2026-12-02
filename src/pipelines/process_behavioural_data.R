#!/usr/bin/env Rscript
# ----------------------------------------------------------------------------
# process_behavioural_data.R
# Author: Antoine Beauchamp
# Created: December 2nd, 2026
#
#
#
# Description
# -----------

# Packages -------------------------------------------------------------------

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(tidyverse))


# Command line arguments -----------------------------------------------------

option_list <- list(
  make_option(
    "--pipeline-dir",
    type = "character",
    default = "data/human/derivatives/v3/"
  ),
  make_option(
    "--params-id",
    type = "character"
  ),
  make_option(
    "--input-dir",
    type = "character",
    default = "data/human/registration/v3/subject_info/"
  )
)


# Environment variables ------------------------------------------------------

SRCPATH <- Sys.getenv("SRCPATH")
PROJECTPATH <- Sys.getenv("PROJECTPATH")


# Functions ------------------------------------------------------------------

source(file.path(SRCPATH, "utils.R"))
source(file.path(SRCPATH, "processing.R"))


# Main -----------------------------------------------------------------------

# Parse command line args
args <- parse_args(OptionParser(option_list = option_list))

# args <- list(
#   "pipeline-dir" = "data/human/derivatives/v3/",
#   # "params-id" = "700",
#   "params-id" = "013",
#   "input-dir" = "data/human/registration/v3/subject_info/"
# )

pipeline_dir <- args[["pipeline-dir"]]

if (is.null(args[["params-id"]])) {
  stop("Specify the parameter set ID for the pipeline outputs.")
}

# Get pipeline parameters
metadata <- file.path(pipeline_dir, "metadata.csv")
params <- fetch_params_metadata(
  metadata = metadata,
  params = list(id = args[["params-id"]])
)

# Complete pipeline directory path with parameter set id
pipeline_dir <- file.path(pipeline_dir, args[["params-id"]])

# Process behavioural data for the given dataset
input_dir <- args[["input-dir"]]
if (params[["dataset"]] == "POND-SickKids") {
  input_dir <- file.path(input_dir, "POND")
  file <- file.path(input_dir, "POND_database_export_20251210.csv")
  df_behaviour <- process_POND_behavioural_data(file = file)
} else if (params[["dataset"]] == "HBN") {
  input_dir <- file.path(input_dir, "HBN", "assessment_data")
  df_behaviour <- process_HBN_behavioural_data(
    behaviour_dir = input_dir,
    demographics_file <- file.path(pipeline_dir, "demographics.csv")
  )
}

# Export behavioural data to pipeline directory
outfile <- "behaviour.csv"
outfile <- file.path(pipeline_dir, outfile)
write_csv(df_behaviour, file = outfile)


