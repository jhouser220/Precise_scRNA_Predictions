# Build data/raw/GSE235063/AML_int.h5ad: the annotated AML reference used to transfer cell-type
# and malignant/normal labels onto GSE235923 (notebook 03).
#
# GSE235063 (Lambo et al. 2023) provides, per sample, processed and raw 10x matrices and a
# processed metadata file with each cell's Classified_Celltype, Malignant flag, molecular
# subgroup and outcome. This keeps the diagnosis ("DX") samples, attaches the metadata and
# normalises with the same Seurat steps as scripts/preprocess_GSE235923.R so the two objects
# are on the same scale.
#
# This is the Seurat code originally used, trimmed and with configurable paths. It has not
# been re-run since the clean-up; check the output (about 153,000 cells, 27 patients).
#
# Requirements: Seurat (v5), harmony, glmGamPoi, scCustomize, readr

library(readr)
library(Seurat)
library(scCustomize)

RAW_DIR <- "data/raw/GSE235063/GSE235063_RAW"   # extracted GSE235063_RAW.tar
OUT_DIR <- "data/raw/GSE235063"

files <- list.files(RAW_DIR)
dx_meta <- files[grepl("DX", files) & grepl("processed_metadata", files)]

seurat_list <- list()
for (meta_file in dx_meta) {
  prefix <- sub("_processed_metadata.tsv.gz$", "", meta_file)   # e.g. GSM7494257_AML16_DX
  counts_mtx <- ReadMtx(
    mtx = file.path(RAW_DIR, paste0(prefix, "_raw_matrix.mtx.gz")),
    features = file.path(RAW_DIR, paste0(prefix, "_raw_genes.tsv.gz")),
    cells = file.path(RAW_DIR, paste0(prefix, "_raw_barcodes.tsv.gz"))
  )
  obj <- CreateSeuratObject(counts = counts_mtx, min.cells = 3, min.features = 200,
                            project = substr(prefix, 1, 10))
  metadata <- read_tsv(file.path(RAW_DIR, meta_file), show_col_types = FALSE)
  rownames(metadata) <- metadata$Cell_Barcode
  obj <- subset(obj, cells = intersect(colnames(obj), rownames(metadata)))   # authors' QC-passed cells
  obj <- AddMetaData(obj, metadata = metadata[match(colnames(obj), rownames(metadata)), ])
  seurat_list[[paste0("seurat_obj_", substr(prefix, 1, 10))]] <- obj
}

merged_obj <- merge(x = seurat_list[[1]], y = seurat_list[-1], add.cell.ids = names(seurat_list))
merged_obj[["percent.mt"]] <- PercentageFeatureSet(merged_obj, pattern = "^MT-")

merged_obj <- SCTransform(merged_obj, vars.to.regress = "percent.mt", verbose = FALSE)
merged_obj <- RunPCA(merged_obj, verbose = FALSE)
merged_obj <- IntegrateLayers(object = merged_obj, method = HarmonyIntegration,
                              orig.reduction = "pca", new.reduction = "harmony",
                              assay = "SCT", verbose = FALSE)

as.anndata(x = merged_obj, file_path = OUT_DIR, file_name = "AML_int.h5ad")
