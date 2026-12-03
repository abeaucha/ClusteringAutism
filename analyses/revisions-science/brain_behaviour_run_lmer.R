# Packages
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(RMINC))

# Environment variables
SRCPATH <- Sys.getenv("SRCPATH")
PROJECTPATH <- Sys.getenv("PROJECTPATH")

# Functions
summary_with_singularity <- function(model) {
  c(
    RMINC:::fixef_summary(model),
    singular = as.numeric(lme4::isSingular(model, tol = 1e-4))
  )
}

fit_lmer_model <- function(x, nk, measure, model, mask, nproc, scale = TRUE) {
  x <- x |>
    select(
      filenames,
      behaviour = all_of(measure),
      k = all_of(paste0("nk", nk))
    ) |>
    filter(!is.na(behaviour)) |>
    mutate(k = factor(k))

  if (scale) {
    x <- mutate(x, behaviour = scale(behaviour))
  }

  withCallingHandlers(
    mincLmer(
      as.formula(model),
      data = x,
      mask = mask,
      parallel = c("snowfall", nproc),
      summary_type = summary_with_singularity
    ),
    message = function(m) {
      if (grepl("singular", conditionMessage(m), ignore.case = TRUE)) {
        invokeRestart("muffleMessage")
      }
    }
  )
}


# Pipeline directory
pipeline_dir <- file.path(PROJECTPATH, "data/human/derivatives/v3/700/")

# Import behavioural data
behaviour_file <- file.path(pipeline_dir, "behaviour.csv")
df_behaviour <- read_csv(behaviour_file, show_col_types = FALSE) |>
  select(-redcap_id)


# Effect sizes directory
es_dir <- file.path(pipeline_dir, "effect_sizes", "resolution_3.0", "relative")

# Make a data frame of effect size file names
df_es_files <- tibble(filenames = list.files(es_dir, pattern = "*.mnc")) |>
  filter(str_detect(filenames, "sub-[0-9]+")) |>
  mutate(subject_id = str_extract(filenames, "sub-[0-9]+"))

# Join effect size file names to behaviour
df_behaviour_es <- df_es_files |>
  inner_join(df_behaviour, by = "subject_id")

# Import clusters data
clusters_file <- file.path(
  pipeline_dir,
  "clusters",
  "resolution_3.0",
  "clusters.csv"
)
df_clusters <- read_csv(clusters_file, show_col_types = FALSE)

# Join behavioural data to clusters
df <- df_behaviour_es |>
  left_join(df_clusters, by = c("filenames" = "ID"))

# Prepend path to filenames
df <- df |>
  mutate(filenames = file.path(es_dir, filenames))


# Mask file for effect size images
mask_file <- file.path(
  pipeline_dir,
  "effect_sizes",
  "resolution_3.0",
  "mask_0.8mm_autocrop_3.0mm.mnc"
)
mask_vol <- mincGetVolume(mask_file)


# Behavioural measures to analyze
measures <- c(
  "cbcl_ep_ts",
  "cbcl_ip_ts",
  "abas_gccs",
  "rbsallt",
  "fsiq",
  "scqtot",
  "tpocs_tot",
  "adhd_hi_sub",
  "adhd_i_sub"
)

# Cluster range to analyze
nk_range <- 2:10

ti <- Sys.time()
# Iterate over behavioural measures and cluster solutions
list_models <- vector(mode = "list", length = length(measures))
names(list_models) <- measures
for (l in seq_along(list_models)) {
  list_models[[l]] <- vector(mode = "list", length = length(nk_range))
  names(list_models[[l]]) <- nk_range
  for (ll in seq_along(nk_range)) {
    message(paste0(
      "Running mincLmer for measure = ",
      measures[l],
      " and nk = ",
      nk_range[ll]
    ))

    # Fit LMER model
    fit <- fit_lmer_model(
      x = df,
      nk = nk_range[ll],
      measure = measures[l],
      model = "filenames ~ behaviour + (1|k)",
      mask = mask_file,
      nproc = 32
    )

    # Evaluate FDR for the fitted model
    fit_fdr <- suppressWarnings(
      withCallingHandlers(
        mincFDR(mincLmerEstimateDF(fit)),
        message = function(m) {
          if (grepl("singular", conditionMessage(m), ignore.case = TRUE)) {
            invokeRestart("muffleMessage")
          }
        }
      )
    )

    list_models[[l]][[ll]] <- list(
      model = fit,
      fit_fdr = fit_fdr
    )
  }
}
tf <- Sys.time()
message(paste0(
  "Total time taken: ",
  round(difftime(tf, ti, units = "mins"), 2),
  " minutes"
))

# Export results
output_dir <- file.path(
  PROJECTPATH,
  "analyses",
  "revisions-science",
  "output",
  "brain_behaviour_analysis"
)
outfile <- "lmer_results.rds"
outfile <- file.path(output_dir, outfile)
saveRDS(list_models, outfile)
