# script to read the counts, and metadata, create seurat objects for each sample
# create a combined Seurat object
#input: The counts and metadata in non-h5ad format
#input: Directory structure: 
#input (CWD) > samples1.. sample n > filtered_feature_bc | spatial| .csv files

#output: one seurat object in .RDS format 

suppressPackageStartupMessages({
  library(Seurat)
  library(readr)
  library(tibble)
  library(dplyr)
})

# ---- helpers ----

read_meta_csv_as_rownames <- function(path) {
  if (!file.exists(path)) return(NULL)
  df <- read_csv(path, show_col_types = FALSE)
  df <- column_to_rownames(df, var = colnames(df)[1])
  return(df)
}

make_visium_seurat <- function(sample_dir, sample_id = basename(sample_dir)) {
  # Expect: sample_dir/filtered_feature_bc_matrix, sample_dir/spatial, sample_dir/*.csv
  
  # 10x counts
  counts_dir <- file.path(sample_dir, "filtered_feature_bc_matrix")
  if (!dir.exists(counts_dir)) {
    stop("Missing filtered_feature_bc_matrix for sample: ", sample_id,
         "\n  Looked in: ", counts_dir)
  }
  counts <- Read10X(data.dir = counts_dir)
  
  # Metadata CSVs (optional)
  histopath_annotation_overlap <- read_meta_csv_as_rownames(file.path(sample_dir, "histopath_annotation_overlap.csv"))
  cell_metadata               <- read_meta_csv_as_rownames(file.path(sample_dir, "cell_metadata.csv"))
  spatial_niche_abundances    <- read_meta_csv_as_rownames(file.path(sample_dir, "spatial_niche_abundances.csv"))
  cell_state_abundances       <- read_meta_csv_as_rownames(file.path(sample_dir, "cell_state_abundances.csv"))
  
  # Create object
  visium <- CreateSeuratObject(counts = counts, project = sample_id)
  
  # Your template: rename + default assay
  visium <- RenameAssays(visium, RNA = "Spatial")
  DefaultAssay(visium) <- "Spatial"
  
  # Attach spatial info + image (optional)
  spatial_img_dir <- file.path(sample_dir, "spatial")
  if (dir.exists(spatial_img_dir)) {
    # Use sample_id as the image key so merges don't collide
    visium[[sample_id]] <- Read10X_Image(image.dir = spatial_img_dir)
  } else {
    message("No spatial image folder for sample ", sample_id,
            " (expected: ", spatial_img_dir, ")")
  }
  
  # Track sample
  visium$sample_id <- sample_id
  
  # Add metadata (only if present)
  if (!is.null(cell_state_abundances))         visium <- AddMetaData(visium, metadata = cell_state_abundances)
  if (!is.null(spatial_niche_abundances))      visium <- AddMetaData(visium, metadata = spatial_niche_abundances)
  if (!is.null(cell_metadata))                 visium <- AddMetaData(visium, metadata = cell_metadata)
  if (!is.null(histopath_annotation_overlap))  visium <- AddMetaData(visium, metadata = histopath_annotation_overlap)
  
  return(visium)
}

# ---- main ----

input_dir <- "input"

# Each immediate subfolder is a sample
sample_dirs <- list.dirs(input_dir, full.names = TRUE, recursive = FALSE)

# Keep only folders that look like 10x sample dirs
sample_dirs <- sample_dirs[
  vapply(sample_dirs, function(d) dir.exists(file.path(d, "filtered_feature_bc_matrix")), logical(1))
]

if (length(sample_dirs) == 0) {
  stop("No valid samples found in ", input_dir,
       " (expected input/<sample>/filtered_feature_bc_matrix).")
}

seurat_list <- setNames(
  lapply(sample_dirs, function(d) make_visium_seurat(d, sample_id = basename(d))),
  nm = basename(sample_dirs)
)

# Merge all into one object; prefix cell barcodes with sample ID to avoid collisions
ids <- names(seurat_list)
combined <- merge(seurat_list[[1]], y = seurat_list[-1], add.cell.ids = ids)

DefaultAssay(combined) <- "Spatial"

combined
saveRDS(combined, file="combined.rds")
