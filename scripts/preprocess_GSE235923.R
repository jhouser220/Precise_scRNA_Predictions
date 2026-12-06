# Build data/raw/GSE235923/AML_int.h5ad from the GEO GSE235923 processed files.
#
# This is the Seurat code originally used to make AML_int.h5ad, trimmed to the relevant steps
# and with configurable paths. The logic is unchanged; it has not been re-run since the
# clean-up, so check the output matches (57,520 cells x 22,381 genes, 19 samples).
#
# Requirements: Seurat (v5), harmony, glmGamPoi, scCustomize
#   install.packages(c("Seurat", "harmony", "BiocManager", "scCustomize"))
#   BiocManager::install("glmGamPoi")
#
# Input: the per-sample MTX/TSV files from GSE235923_RAW.tar, extracted into RAW_DIR.

library(Seurat)
library(scCustomize)

RAW_DIR <- "data/raw/GSE235923/GSE235923_RAW"
OUT_DIR <- "data/raw/GSE235923"

# Diagnosis samples only: file names contain "D" (e.g. Sample1D, Sample18Dx). End-of-induction
# ("E") and relapse ("R") samples are excluded. Patient 15 has no diagnosis sample, leaving 19.
files <- list.files(RAW_DIR)
dx_prefixes <- unique(substr(files[grepl("D", files) & grepl("matrix", files)], 1, 10))

seurat_list <- list()
for (gsm in dx_prefixes) {
  f <- files[startsWith(files, gsm)]
  counts_mtx <- ReadMtx(
    mtx = file.path(RAW_DIR, f[grepl("matrix", f)]),
    features = file.path(RAW_DIR, f[grepl("features", f)]),
    cells = file.path(RAW_DIR, f[grepl("barcodes", f)])
  )
  seurat_list[[paste0("seurat_obj_", gsm)]] <- CreateSeuratObject(
    counts = counts_mtx, min.cells = 3, min.features = 200, project = gsm
  )
}

merged_obj <- merge(x = seurat_list[[1]], y = seurat_list[-1], add.cell.ids = names(seurat_list))

# QC
merged_obj[["percent.mt"]] <- PercentageFeatureSet(merged_obj, pattern = "^MT-")
merged_filt <- subset(merged_obj, subset = percent.mt < 25 & nFeature_RNA > 200)

# Normalisation (SCTransform, regressing out percent.mt) and Harmony integration.
# Harmony changes only the embeddings; the expression matrix used by PRECISE is the SCT data.
merged_filt <- SCTransform(merged_filt, vars.to.regress = "percent.mt", verbose = FALSE)
merged_filt <- RunPCA(merged_filt, verbose = FALSE)
merged_filt <- IntegrateLayers(object = merged_filt, method = HarmonyIntegration,
                               orig.reduction = "pca", new.reduction = "harmony",
                               assay = "SCT", verbose = FALSE)
merged_filt <- FindNeighbors(merged_filt, reduction = "harmony", dims = 1:30)
merged_filt <- FindClusters(merged_filt, resolution = 1, cluster.name = "harmony_clusters")
merged_filt <- RunUMAP(merged_filt, reduction = "harmony", dims = 1:30, reduction.name = "harmony_umap")

# Outcome labels (relapse vs continuous complete remission), from the GEO sample annotations.
relapse_samples <- c("GSM7511998", "GSM7511999", "GSM7512000", "GSM7512002", "GSM7512003", "GSM7512006")
merged_filt$treatment_response <- ifelse(merged_filt$orig.ident %in% relapse_samples, "Relapse", "CCR")

# Export to AnnData
as.anndata(x = merged_filt, file_path = OUT_DIR, file_name = "AML_int.h5ad")
