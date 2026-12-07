

# Packages --------------------------------------------------------------------

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(doParallel))
suppressPackageStartupMessages(library(foreach))

# Environment -----------------------------------------------------------------

SRCPATH <- Sys.getenv("SRCPATH")
PROJECTPATH <- Sys.getenv("PROJECTPATH")


# Functions -------------------------------------------------------------------

source(file.path(SRCPATH, "enrichment.R"))

#' Compute empirical p-values
#'
#' @param x An array-like object of rank p (e.g. vector or matrix)
#' @param samples An array-like object of rank p+1, with the added dimension
#' containing null samples of x
#' @param normalize Option to normalize tail sums for p-values
#'
#' @returns An array-like object of the same size as x containing p-values
compute_empirical_pvalues <- function(x, samples, normalize = TRUE) {
  
  if (is.null(dim(samples))) {
    n_dims <- 1
    n_samples <- length(samples)
    x_rep <- rep(x, n_samples)
    pvals <- sum(samples >= x_rep)
  } else {
    n_dims <- length(dim(samples))
    n_samples <- dim(samples)[n_dims]
    x_rep <- array(rep(as.vector(x), times = n_samples),
                   dim = dim(samples))
    pvals <- rowSums(samples >= x_rep, dims = n_dims-1)
  }
  
  if (normalize) {
    pvals <- (pvals + 1)/(n_samples + 1)
  }
  
  return(pvals)
}


#' Compute empirical p-values from batches of samples
#'
#' @param x An array-like object of rank p
#' @param batch_files (character vector) Files (RDS) containing permutation samples
#' of the same size as x
#' @param transform (function) Optional function to transform x and batch samples
#' @param ... Optional arguments to transform function
#'
#' @returns An array of p-values of the same size as x
compute_batched_pvalues <- function(x, batch_files, transform = identity, ...) {
  
  x <- transform(x, ...)
  
  B <- 0
  if (is.null(dim(x))) {
    tail_sum <- numeric(length(x))
  } else {
    tail_sum <- matrix(data = 0, nrow = nrow(x), ncol = ncol(x))
  }
  for (i in 1:length(batch_files)) {
    
    message(paste("On batch", i, "of", length(batch_files), "..."))
    
    # Import permutations enrichment values
    samples_batch <- simplify2array(
      map(.x = readRDS(file = batch_files[i]), 
          .f = function(x){x$result$enrichment})
    )
    gc()
    
    B_batch <- dim(samples_batch)[length(dim(samples_batch))]
    
    samples_batch <- apply(X = samples_batch, MARGIN = 3, FUN = transform, ...)
    
    # Compute tail sum for batch
    tail_sum_batch <- compute_empirical_pvalues(x = x, samples = samples_batch, 
                                                normalize = FALSE)
    
    # Update tail sum and number of samples
    tail_sum <- tail_sum + tail_sum_batch
    B <- B + B_batch
    
  }
  
  # Compute p-values  
  pvals <- (tail_sum + 1)/(B + 1)
  rownames(pvals) <- rownames(x)
  colnames(pvals) <- colnames(x)
  
  gc()
  
  return(pvals)
  
}

#' Fetch initial cluster IDs from a set of new IDs
#'
#' @param cluster_ids (character vector) Cluster IDs
#' @param mapping (tibble) Data frame mapping new and old IDs
#'
#' @returns (character vector) Initial cluster IDs
fetch_initial_cluster_ids <- function(cluster_ids, mapping) {
  mapping |> 
    filter(cluster_id_new %in% cluster_ids) |> 
    pull(cluster_id)
}


#' Integrate a curve
#'
#' @param y (numeric vector) Function values to integrate
#' @param x (optional, numeric vector) 
#'
#' @returns
integrate <- function(y, x = NULL) {
  
  if(is.null(x)) {
    delta_x <- rep(1, length(y)-1)
  } else {
    delta_x <- diff(x)
  }
  
  I <- sum(delta_x * (head(y, -1) + tail(y, -1)) / 2)
  
  return(I)
  
}


#' Subset a matrix for clusters
#'
#' @param cluster_stream_ids (character vector) Cluster IDs to extract
#' @param x (matrix) Matrix of values with clusters in columns. Colnames must
#' be cluster IDs.
#'
#' @returns (matrix) Matrix subset for the clusters specified.
extract_clusters <- function(cluster_ids, x) {
  x[,colnames(x) %in% cluster_ids]
}


normalize_stream_enrichment <- function(x) {
  x - matrix(rep(x[,1], ncol(x)), nrow = nrow(x))
}

#' Integrate enrichment curves for a cluster stream
#'
#' @param x (matrix) Matrix of enrichment values (rows) across clusters (columns)
#' @param cluster_stream (character vector) Cluster IDs for cluster stream
#' @param normalize (logical scalar) Normalize enrichment curves before integrating
#'
#' @returns
integrate_enrichment_curves <- function(x, cluster_stream, normalize = TRUE) {
  
  # x <- x[, colnames(x) %in% cluster_stream]
  x <- extract_clusters(cluster_stream, x)
  
  # If normalize, subtract nk = 2 value  
  if (normalize) {
    # x0 <- matrix(rep(x[,1], ncol(x)), nrow = nrow(x))
    # x <- x - x0
    x <- normalize_stream_enrichment(x)
  }
  
  I <- apply(x, MARGIN = 1,  FUN = integrate)
  
  return(I)
  
}

#' Compute enrichment curve AUC statistics
#'
#' @param cluster_stream (character vector) Cluster IDs in stream
#' @param enrichment (matrix) Pathway-by-cluster enrichment matrix
#' @param permutation_files (character vector) Files (RDS) containing permutation samples
#' of the same size as x
#' @param normalize (logical scalar) Normalize enrichment curves before integrating
#'
#' @returns (tibble) Data frame of AUC values and associated p-values
compute_enrichment_auc_stats <- function(cluster_stream, enrichment, 
                                         permutation_files, normalize = TRUE) {
  
  auc <-  integrate_enrichment_curves(x = enrichment, 
                                      cluster_stream = cluster_stream,
                                      normalize = normalize)
  
  auc_pvals <- compute_batched_pvalues(
    x = enrichment, 
    batch_files = permutation_files, 
    transform = integrate_enrichment_curves, 
    cluster_stream = cluster_stream,
    normalize = normalize
  )
  
  # Join enrichment integrals and p-values data
  df_auc <- inner_join(enframe(auc, name = "ID", value = "AUC"),
                       enframe(auc_pvals, name = "ID", value = "p.value"),
                       by = "ID")
  
  return(df_auc)
}



# Main ------------------------------------------------------------------------

# Path to Reactome hierarchy file
reactome_hierarchy <- file.path(PROJECTPATH,  "data/enrichment/reactome_hierarchy.csv")

# Import Reactome hierarchy
df_reactome_hierarchy <- read_csv(reactome_hierarchy, show_col_types = FALSE)

# Initialize tree levels for root pathways
df_reactome_hierarchy <- df_reactome_hierarchy %>% 
  mutate(level = ifelse(is.na(ParentID), 0, NA))

# Iterate lvl down the tree
nmissing <- sum(is.na(df_reactome_hierarchy$level))
lvl <- 0
while (nmissing > 0) {
  
  df_reactome_lvl <- df_reactome_hierarchy %>% 
    filter(level == lvl)
  
  # Iterate over nodes at given level
  for (i in 1:nrow(df_reactome_lvl)){
    
    node <- df_reactome_lvl[[i, "Name"]]
    
    df_reactome_hierarchy <- df_reactome_hierarchy %>% 
      mutate(level = ifelse(is.na(Parent), 0, 
                            ifelse(Parent == node, lvl+1, level)))
    
  }
  
  nmissing <- sum(is.na(df_reactome_hierarchy$level))
  lvl <- lvl + 1
  
}

# Clean up names
df_reactome_hierarchy <- df_reactome_hierarchy %>% 
  mutate(Name = str_replace_all(Name, "  ", " "),
         Name = str_replace_all(Name, "/", " "))


# Bader Reactome gene sets
module_file <- file.path(PROJECTPATH,  "data/enrichment/Human_Reactome_June_01_2025_symbol.gmt")

# Import Bader sets
df_modules <- get_module_sizes(modules = module_file)

# Clean up IDs
df_modules <- df_modules %>% 
  rename(IDBader = ID) %>% 
  mutate(ID = IDBader %>% 
           str_split_i("%", i = -1) %>% 
           str_remove("R-HSA-") %>% 
           str_remove("\\.[0-9]+"),
         ID = paste0("R-HSA-", ID)) %>% 
  mutate(Title = str_replace_all(Title, "  ", " "))

# Include hierarchy information
df_reactome <- inner_join(df_reactome_hierarchy,
                          df_modules,
                          by = "ID")

# Some pathways have multiple parents. Clean those
ids_multiple <- df_reactome |> 
  group_by(ID) |> 
  count() |> 
  filter(n > 1) |> 
  pull(ID)

df_reactome_unique <- df_reactome |> 
  filter(!(ID %in% ids_multiple))

df_reactome_multiple <- df_reactome |> 
  filter(ID %in% ids_multiple)

df_reactome_multiple <- df_reactome_multiple |> 
  filter(!(Root %in% c("Cell Cycle", "Signal Transduction",
                       "Metabolism of proteins", "Sensory Perception")))

df_reactome <- bind_rows(df_reactome_unique, df_reactome_multiple)

# Pathways to keep
pathway_ids_keep <- df_reactome %>% 
  filter(Root != "Disease") |> 
  filter(B > 10) %>% 
  pull(IDBader)

rm(list = c("df_reactome", "df_reactome_multiple", "df_reactome_unique", 
            "ids_multiple", "df_modules", "df_reactome_hierarchy"))
gc()

file <- file.path(PROJECTPATH, "figures/v3/resources", "MICe_cluster_labels_colours.xlsx")
df_mouse_cluster_labels <- readxl::read_excel(file)

# List of stream cluster IDs based on "new" labels
list_cluster_streams_new_ids <- list(
  "springgreen4" = c("2-1", "3-1", "4-1", "5-1", "6-1", "7-1", "8-1", "9-1", "10-1"),
  "green2" = c("2-1", "3-1", "4-1", "5-1", "6-2", "7-2", "8-2", "9-2", "10-2"),
  "darkslategrey" = c("2-1", "3-1", "4-1", "5-1", "6-2", "7-3", "8-3", "9-3", "10-3"),
  "seagreen2" = c("2-1", "3-3", "4-1", "5-2", "6-3", "7-4", "8-4", "9-4", "10-4"),
  "sienna2" = c("2-1", "3-1", "4-2", "5-3", "6-4", "7-5", "8-5", "9-5", "10-5"),
  "deeppink4" = c("2-2", "3-2", "4-3", "5-4", "6-5", "7-6", "8-7", "9-8", "10-9"),
  "darkorchid1" = c("2-2", "3-3", "4-4", "5-5", "6-6", "7-7", "8-8", "9-9", "10-10")
)

# Fetch the initial cluster labels for the streams
list_cluster_streams_ids <- map(.x = list_cluster_streams_new_ids,
                                .f = fetch_initial_cluster_ids,
                                mapping = df_mouse_cluster_labels)

enrichment_dir <- file.path(PROJECTPATH, "data/mouse/derivatives/v3/107/enrichment/StringDB_12.0_Bader_2025/950")

# Import enrichment data
enrichment_file <- "cluster_pathway_enrichment.csv"
enrichment_file <- file.path(enrichment_dir, enrichment_file)
df_enrichment <- read_csv(enrichment_file, show_col_types = FALSE)

# Build matrix of enrichment values
mat_E_all <- df_enrichment |> 
  select(ID, cluster_id, E) |> 
  pivot_wider(id_cols = "ID", names_from = "cluster_id", values_from = "E") |> 
  arrange(ID) |> 
  column_to_rownames("ID") |> 
  as.matrix()

# Create a pathway filter based on complete cases and pathways to keep
idx_complete <- complete.cases(mat_E_all)
idx_pathways_keep <- rownames(mat_E_all) %in% pathway_ids_keep
idx_pathways <- idx_complete & idx_pathways_keep


# Get permutation files
permutations_dir <- file.path(enrichment_dir, "permutations")
df_permutation_files <- tibble(file = list.files(permutations_dir)) |> 
  mutate(seed_start = file |> 
           str_remove("cluster_pathway_enrichment_permutations_") |> 
           str_remove("_[0-9]+.rds") |> 
           as.integer(),
         seed_end = file |> 
           str_remove("cluster_pathway_enrichment_permutations_[0-9]+_") |> 
           str_remove(".rds") |> 
           as.integer()) |> 
  mutate(file = file.path(permutations_dir, file)) |> 
  mutate(B = seed_end - seed_start + 1) |> 
  arrange(seed_start)


batch_file <- df_permutation_files$file[1]

# Import permutations enrichment values
samples_batch <- simplify2array(
  map(.x = readRDS(file = batch_file), 
      .f = function(x){x$result$enrichment})
)
gc()



# Compute each permutation independently and retain results in slice order.
compute_null_auc_stats <- function(samples_batch, cluster_streams,
                                   permutation_files, idx_pathways,
                                   n_workers = 4L) {
  stopifnot(
    length(dim(samples_batch)) == 3L,
    dim(samples_batch)[3L] > 0L,
    length(n_workers) == 1L,
    is.finite(n_workers),
    n_workers >= 1L,
    n_workers == floor(n_workers)
  )

  cl <- parallel::makeCluster(min(n_workers, dim(samples_batch)[3L]))
  on.exit({
    parallel::stopCluster(cl)
    foreach::registerDoSEQ()
  }, add = TRUE)
  doParallel::registerDoParallel(cl)
  parallel::clusterCall(cl, setwd, getwd())

  # Helpers called indirectly must also be available in each worker.
  # All calculations are deterministic; the input permutations already exist.
  foreach::foreach(
    b = seq_len(dim(samples_batch)[3L]),
    .inorder = TRUE,
    .packages = "tidyverse",
    .export = c("compute_enrichment_auc_stats", "compute_batched_pvalues",
                "compute_empirical_pvalues", "integrate_enrichment_curves",
                "extract_clusters", "normalize_stream_enrichment", "integrate")
  ) %dopar% {
    mat_sample_b <- samples_batch[,,b]

    list_auc_stats_b <- map(.x = cluster_streams,
                            .f = compute_enrichment_auc_stats,
                            enrichment = mat_sample_b,
                            permutation_files = permutation_files,
                            normalize = FALSE)

    map(.x = list_auc_stats_b, .f = function(x) {x[idx_pathways,]})
  }
}

# Outer list: permutation slices; inner named lists: cluster-stream statistics.
list_auc_stats_nulls <- compute_null_auc_stats(
  samples_batch = samples_batch,
  cluster_streams = list_cluster_streams_ids,
  permutation_files = df_permutation_files$file[1],
  idx_pathways = idx_pathways,
  n_workers = 4L
)

gc()
