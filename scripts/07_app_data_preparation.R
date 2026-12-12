## ----setup, include=FALSE-------------------------------------
knitr::opts_chunk$set(
  echo = TRUE,
  warning = FALSE,
  message = FALSE,
  fig.align = "center",
  fig.width = 10,
  fig.height = 6
)

# Format tabel PDF tanpa mengubah objek analisis
pdf_table <- function(x, ...) {
  tab <- knitr::kable(
    as.data.frame(x),
    format = "latex",
    booktabs = TRUE,
    row.names = FALSE,
    ...
  )

  # Batasi lebar tabular tanpa package R tambahan
  tab[] <- sub(
    "\\begin{tabular}",
    "\\begin{adjustbox}{max width=\\linewidth}\n\\begin{tabular}",
    tab, fixed = TRUE
  )
  tab[] <- sub(
    "\\end{tabular}",
    "\\end{tabular}\n\\end{adjustbox}",
    tab, fixed = TRUE
  )
  tab
}


## -------------------------------------------------------------
# Step 1 - Pemeriksaan lingkungan kerja

basename(getwd())
R.version.string

stopifnot(dir.exists("processed_data"))
stopifnot(dir.exists("results"))
stopifnot(dir.exists("figures"))


## -------------------------------------------------------------
# Step 2 - Membuat direktori aplikasi

folders <- c(
  "app",
  "app/data",
  "app/www",
  "reports",
  "presentation",
  "docs",
  "docs/screenshots"
)

for (folder in folders) {
  dir.create(
    folder,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

directory_validation <- data.frame(
  Directory = folders,
  Status = ifelse(
    dir.exists(folders),
    "Available",
    "Missing"
  )
)

pdf_table(directory_validation)

stopifnot(all(dir.exists(folders)))


## -------------------------------------------------------------
# Step 3 - Memeriksa kelengkapan file input

required_files <- c(
  "processed_data/deseq2_results.rds",
  "processed_data/gene_annotation_filtered.rds",
  "processed_data/vst_matrix.rds",
  "processed_data/pca_results.rds",
  "processed_data/pca_variance.rds",
  "processed_data/sample_metadata_preprocessed.rds",
  "processed_data/sample_qc.rds",
  "processed_data/significant_DEGs.rds",
  "processed_data/top20_genes.rds",
  "processed_data/ml_results.rds",
  "processed_data/model_metadata.rds"
)

file_validation <- data.frame(
  File = required_files,
  Available = file.exists(required_files),
  Size_MB = round(
    file.info(required_files)$size / 1024^2,
    3
  )
)

pdf_table(file_validation)

stopifnot(all(file_validation$Available))


## -------------------------------------------------------------
# Step 4 - Memuat hasil analisis sebelumnya

dge_results <- readRDS(
  "processed_data/deseq2_results.rds"
)

gene_annotation <- readRDS(
  "processed_data/gene_annotation_filtered.rds"
)

vst_matrix <- readRDS(
  "processed_data/vst_matrix.rds"
)

pca_results <- readRDS(
  "processed_data/pca_results.rds"
)

pca_variance <- readRDS(
  "processed_data/pca_variance.rds"
)

sample_metadata <- readRDS(
  "processed_data/sample_metadata_preprocessed.rds"
)

sample_qc <- readRDS(
  "processed_data/sample_qc.rds"
)

significant_degs <- readRDS(
  "processed_data/significant_DEGs.rds"
)

top20_genes <- readRDS(
  "processed_data/top20_genes.rds"
)

ml_results <- readRDS(
  "processed_data/ml_results.rds"
)

model_metadata <- readRDS(
  "processed_data/model_metadata.rds"
)

cat("All analysis results loaded successfully.")


## -------------------------------------------------------------
# Step 5 - Validasi konsistensi gen dan sampel

data_validation <- data.frame(
  Check = c(
    "Unique DGE gene IDs",
    "Unique annotation gene IDs",
    "Unique VST gene IDs",
    "Unique VST sample IDs",
    "Unique metadata sample IDs",
    "DGE and VST gene matching",
    "Annotation and VST gene matching",
    "Metadata and VST sample matching",
    "PCA and metadata sample matching",
    "QC and metadata sample matching",
    "ML and metadata sample matching",
    "Significant DEG membership",
    "Top 20 DEG membership",
    "Finite VST expression values"
  ),
  Valid = c(
    !anyDuplicated(dge_results$gene_id),
    !anyDuplicated(gene_annotation$gene_id),
    !is.null(rownames(vst_matrix)) &&
      !anyDuplicated(rownames(vst_matrix)),
    !is.null(colnames(vst_matrix)) &&
      !anyDuplicated(colnames(vst_matrix)),
    !anyDuplicated(sample_metadata$sample_id),
    setequal(
      dge_results$gene_id,
      rownames(vst_matrix)
    ),
    setequal(
      gene_annotation$gene_id,
      rownames(vst_matrix)
    ),
    setequal(
      sample_metadata$sample_id,
      colnames(vst_matrix)
    ),
    setequal(
      pca_results$sample_id,
      sample_metadata$sample_id
    ),
    setequal(
      sample_qc$sample_id,
      sample_metadata$sample_id
    ),
    setequal(
      model_metadata$sample_id,
      sample_metadata$sample_id
    ),
    all(
      significant_degs$gene_id %in%
        dge_results$gene_id
    ),
    all(
      top20_genes$gene_id %in%
        significant_degs$gene_id
    ),
    all(is.finite(vst_matrix))
  )
)

data_validation$Status <- ifelse(
  data_validation$Valid,
  "PASS",
  "FAIL"
)

pdf_table(data_validation)

stopifnot(all(data_validation$Valid))


## -------------------------------------------------------------
# Step 6 - Menyelaraskan urutan gen dan sampel

gene_ids <- dge_results$gene_id
sample_ids <- sample_metadata$sample_id

gene_annotation <- gene_annotation[
  match(gene_ids, gene_annotation$gene_id),
  ,
  drop = FALSE
]

vst_matrix <- vst_matrix[
  gene_ids,
  sample_ids,
  drop = FALSE
]

pca_results <- pca_results[
  match(sample_ids, pca_results$sample_id),
  ,
  drop = FALSE
]

sample_qc <- sample_qc[
  match(sample_ids, sample_qc$sample_id),
  ,
  drop = FALSE
]

model_metadata <- model_metadata[
  match(sample_ids, model_metadata$sample_id),
  ,
  drop = FALSE
]

alignment_validation <- data.frame(
  Check = c(
    "DGE and annotation gene order",
    "DGE and VST gene order",
    "Metadata and VST sample order",
    "Metadata and PCA sample order",
    "Metadata and QC sample order",
    "Metadata and ML sample order"
  ),
  Valid = c(
    identical(gene_ids, gene_annotation$gene_id),
    identical(gene_ids, rownames(vst_matrix)),
    identical(sample_ids, colnames(vst_matrix)),
    identical(sample_ids, pca_results$sample_id),
    identical(sample_ids, sample_qc$sample_id),
    identical(sample_ids, model_metadata$sample_id)
  )
)

alignment_validation$Status <- ifelse(
  alignment_validation$Valid,
  "PASS",
  "FAIL"
)

pdf_table(alignment_validation)

stopifnot(all(alignment_validation$Valid))


## -------------------------------------------------------------
# Step 7 - Memvalidasi label kondisi sampel

condition_levels <- c("Normal", "TNBC")

condition_validation <- data.frame(
  Check = c(
    "Valid condition labels",
    "Metadata and PCA condition",
    "Metadata and QC condition",
    "Metadata and ML condition",
    "PCA and ML workflow group",
    "Unique patient IDs"
  ),
  Valid = c(
    !anyNA(sample_metadata$condition) &&
      setequal(
        unique(as.character(sample_metadata$condition)),
        condition_levels
      ),
    identical(
      as.character(sample_metadata$condition),
      as.character(pca_results$condition)
    ),
    identical(
      as.character(sample_metadata$condition),
      as.character(sample_qc$condition)
    ),
    identical(
      as.character(sample_metadata$condition),
      as.character(model_metadata$condition)
    ),
    identical(
      as.character(pca_results$workflow_group),
      as.character(model_metadata$workflow_group)
    ),
    !anyNA(sample_metadata$patient_id) &&
      !anyDuplicated(sample_metadata$patient_id)
  )
)

condition_validation$Status <- ifelse(
  condition_validation$Valid,
  "PASS",
  "FAIL"
)

pdf_table(condition_validation)

stopifnot(all(condition_validation$Valid))

table(sample_metadata$condition)


## -------------------------------------------------------------
# Step 8 - Memvalidasi hasil differential expression

default_log2fc <- 1
default_padj <- 0.05

valid_statistics <- (
  !is.na(dge_results$padj) &
  is.finite(dge_results$log2FoldChange)
)

upregulated_index <- (
  valid_statistics &
  dge_results$padj < default_padj &
  dge_results$log2FoldChange >= default_log2fc
)

downregulated_index <- (
  valid_statistics &
  dge_results$padj < default_padj &
  dge_results$log2FoldChange <= -default_log2fc
)

significant_index <- (
  upregulated_index | downregulated_index
)

dge_summary <- data.frame(
  Metric = c(
    "Total genes",
    "Significant DEGs",
    "Upregulated",
    "Downregulated",
    "Not significant",
    "Adjusted p-value NA"
  ),
  Count = c(
    nrow(dge_results),
    sum(significant_index),
    sum(upregulated_index),
    sum(downregulated_index),
    sum(valid_statistics & !significant_index),
    sum(is.na(dge_results$padj))
  )
)

pdf_table(dge_summary)

dge_validation <- data.frame(
  Check = c(
    "Valid adjusted p-value range",
    "Significant DEG count matching",
    "Significant DEG IDs matching",
    "Top 20 genes available in VST"
  ),
  Valid = c(
    all(
      dge_results$padj >= 0 &
      dge_results$padj <= 1,
      na.rm = TRUE
    ),
    sum(significant_index) == nrow(significant_degs),
    setequal(
      dge_results$gene_id[significant_index],
      significant_degs$gene_id
    ),
    all(top20_genes$gene_id %in% rownames(vst_matrix))
  )
)

dge_validation$Status <- ifelse(
  dge_validation$Valid,
  "PASS",
  "FAIL"
)

pdf_table(dge_validation)

stopifnot(all(dge_validation$Valid))


## -------------------------------------------------------------
# Step 9 - Menyiapkan ringkasan dataset

sample_distribution <- as.data.frame(
  table(sample_metadata$condition)
)

colnames(sample_distribution) <- c(
  "Condition",
  "Count"
)

sample_distribution$Percentage <- round(
  sample_distribution$Count /
    sum(sample_distribution$Count) * 100,
  2
)

workflow_distribution <- as.data.frame(
  table(model_metadata$workflow_group)
)

colnames(workflow_distribution) <- c(
  "Workflow",
  "Count"
)

dataset_summary <- list(
  dataset = "TCGA-BRCA",
  classification = "TNBC vs Normal",
  total_samples = nrow(sample_metadata),
  total_genes = nrow(dge_results),
  total_normal = sum(
    sample_metadata$condition == "Normal"
  ),
  total_tnbc = sum(
    sample_metadata$condition == "TNBC"
  ),
  sample_distribution = sample_distribution,
  workflow_distribution = workflow_distribution,
  dge_summary = dge_summary
)

preprocessing_summary <- read.csv(
  "results/preprocessing/preprocessing_summary.csv"
)

dataset_summary$preprocessing <- preprocessing_summary

pdf_table(sample_distribution)

pdf_table(workflow_distribution)

pdf_table(preprocessing_summary)


## -------------------------------------------------------------
# Step 10 - Menyiapkan data PCA

pca_data <- data.frame(
  Sample = sprintf(
    "Sample_%03d",
    seq_len(nrow(pca_results))
  ),
  Condition = pca_results$condition,
  Workflow = pca_results$workflow_group,
  PC1 = pca_results$PC1,
  PC2 = pca_results$PC2,
  QC_Flagged = pca_results$qc_flagged
)

pca_variance_data <- data.frame(
  Component = paste0(
    "PC",
    seq_along(pca_variance)
  ),
  Variance = as.numeric(pca_variance)
)

pca_variance_data$Cumulative <- cumsum(
  pca_variance_data$Variance
)

stopifnot(
  nrow(pca_data) == nrow(sample_metadata),
  all(is.finite(pca_data$PC1)),
  all(is.finite(pca_data$PC2))
)

pdf_table(head(pca_data))

pdf_table(head(pca_variance_data))


## -------------------------------------------------------------
# Step 11 - Menyiapkan data Volcano Plot

volcano_data <- dge_results[
  ,
  c(
    "gene_id",
    "gene_name",
    "gene_type",
    "baseMean",
    "log2FoldChange",
    "pvalue",
    "padj",
    "regulation"
  )
]

volcano_data$neg_log10_padj <- -log10(
  pmax(
    volcano_data$padj,
    .Machine$double.xmin
  )
)

volcano_data$regulation <- as.character(
  volcano_data$regulation
)

volcano_validation <- data.frame(
  Total_Genes = nrow(volcano_data),
  Available_Padj = sum(
    !is.na(volcano_data$padj)
  ),
  Missing_Padj = sum(
    is.na(volcano_data$padj)
  ),
  Plot_Ready = sum(
    is.finite(volcano_data$log2FoldChange) &
    is.finite(volcano_data$neg_log10_padj)
  )
)

pdf_table(volcano_validation)

# Pisahkan identitas gen dan statistik agar tabel mudah dibaca
volcano_preview <- head(volcano_data)

pdf_table(
  volcano_preview[, c("gene_id", "gene_name", "gene_type", "baseMean")],
  col.names = c("Ensembl ID", "Gene", "Type", "Base mean"),
  caption = "Volcano plot: identitas gen"
)

volcano_stats <- volcano_preview[, c(
  "gene_name", "log2FoldChange", "pvalue", "padj",
  "regulation", "neg_log10_padj"
)]
volcano_stats$pvalue <- formatC(volcano_stats$pvalue, format = "e", digits = 3)
volcano_stats$padj <- formatC(volcano_stats$padj, format = "e", digits = 3)

pdf_table(
  volcano_stats,
  col.names = c("Gene", "log2FC", "p-value", "padj", "Regulation", "-log10(padj)"),
  digits = 4,
  caption = "Volcano plot: statistik ekspresi gen"
)


## -------------------------------------------------------------
# Step 12 - Menyiapkan data dynamic heatmap

heatmap_matrix <- vst_matrix

sample_alias <- sprintf(
  "Sample_%03d",
  seq_len(ncol(heatmap_matrix))
)

colnames(heatmap_matrix) <- sample_alias

heatmap_annotation <- data.frame(
  Condition = factor(
    sample_metadata$condition,
    levels = c("Normal", "TNBC")
  ),
  Workflow = model_metadata$workflow_group
)

rownames(heatmap_annotation) <- sample_alias

heatmap_gene_annotation <- gene_annotation

default_heatmap_genes <- top20_genes$gene_id

default_heatmap_matrix <- heatmap_matrix[
  default_heatmap_genes,
  ,
  drop = FALSE
]

heatmap_validation <- data.frame(
  Check = c(
    "Heatmap gene order",
    "Heatmap sample annotation order",
    "Default top 20 genes available",
    "Default heatmap dimension",
    "Finite expression values"
  ),
  Valid = c(
    identical(
      rownames(heatmap_matrix),
      heatmap_gene_annotation$gene_id
    ),
    identical(
      colnames(heatmap_matrix),
      rownames(heatmap_annotation)
    ),
    all(
      default_heatmap_genes %in%
        rownames(heatmap_matrix)
    ),
    nrow(default_heatmap_matrix) == 20 &&
      ncol(default_heatmap_matrix) ==
        nrow(sample_metadata),
    all(is.finite(default_heatmap_matrix))
  )
)

heatmap_validation$Status <- ifelse(
  heatmap_validation$Valid,
  "PASS",
  "FAIL"
)

pdf_table(heatmap_validation)

stopifnot(all(heatmap_validation$Valid))

dim(heatmap_matrix)

dim(default_heatmap_matrix)


## -------------------------------------------------------------
# Step 13 - Menyiapkan hasil machine learning

required_ml_components <- c(
  "dataset",
  "classification",
  "model_metrics",
  "model_metrics_percent",
  "confusion_summary",
  "roc_points",
  "confusion_matrix_data",
  "metrics_plot_data",
  "auc_ci_summary",
  "delong_summary",
  "feature_importance",
  "biomarker_table",
  "priority_biomarkers",
  "gene_stability",
  "gene_overlap_summary",
  "gene_overlap_percent",
  "workflow_comparison",
  "workflow_difference_percent"
)

ml_validation <- data.frame(
  Component = required_ml_components,
  Available = required_ml_components %in%
    names(ml_results)
)

ml_validation$Status <- ifelse(
  ml_validation$Available,
  "PASS",
  "FAIL"
)

pdf_table(ml_validation)

stopifnot(all(ml_validation$Available))

ml_data <- ml_results[required_ml_components]

pdf_table(
  ml_data$model_metrics_percent
)

# AUC dan confidence interval
pdf_table(
  ml_data$auc_ci_summary[, c(
    "Model", "AUC", "CI_Lower",
    "CI_Upper", "Confidence_Level"
  )],
  digits = 6
)

# Informasi tambahan confidence interval
pdf_table(
  ml_data$auc_ci_summary[, c(
    "Model", "Method", "CI_Width",
    "Degenerate_CI"
  )],
  digits = 6
)

pdf_table(
  ml_data$auc_ci_summary[, c(
    "Model", "Catatan"
  )]
)

# Hasil statistik DeLong Test
pdf_table(
  ml_data$delong_summary[, c(
    "Perbandingan", "AUC_RF", "AUC_SVM",
    "Selisih_AUC", "Z_Statistic", "P_Value"
  )],
  digits = 6
)

# Confidence interval dan keputusan DeLong Test
pdf_table(
  ml_data$delong_summary[, c(
    "Alpha", "CI_Lower_Difference",
    "CI_Upper_Difference", "Keputusan"
  )],
  digits = 6
)

pdf_table(
  ml_data$delong_summary[, c(
    "Metode", "Catatan"
  )]
)


## -------------------------------------------------------------
# Step 14 - Menyiapkan kandidat biomarker

biomarker_data <- list(
  all_candidates = ml_data$biomarker_table,
  priority_candidates = ml_data$priority_biomarkers,
  feature_importance = ml_data$feature_importance,
  gene_stability = ml_data$gene_stability
)

biomarker_summary <- data.frame(
  Metric = c(
    "Total biomarker candidates",
    "Priority biomarker candidates",
    "Feature importance records",
    "Gene stability records"
  ),
  Count = c(
    nrow(biomarker_data$all_candidates),
    nrow(biomarker_data$priority_candidates),
    nrow(biomarker_data$feature_importance),
    nrow(biomarker_data$gene_stability)
  )
)

pdf_table(biomarker_summary)



## ----results="asis"-------------------------------------------
# Bagi tabel lebar menjadi beberapa bagian
priority_preview <- as.data.frame(
  biomarker_data$priority_candidates
)

# Format adjusted p-value dalam notasi ilmiah
priority_preview$padj <- formatC(
  priority_preview$padj,
  format = "e",
  digits = 3
)

priority_preview <- cbind(
  No = seq_len(nrow(priority_preview)),
  priority_preview
)

priority_columns <- seq.int(2L, ncol(priority_preview))

priority_groups <- split(
  priority_columns,
  ceiling(seq_along(priority_columns) / 4)
)

for (i in seq_along(priority_groups)) {
  priority_part <- priority_preview[
    , c(1L, priority_groups[[i]]),
    drop = FALSE
  ]

  print(pdf_table(
    priority_part,
    caption = paste(
      "Kandidat biomarker prioritas - bagian", i
    )
  ))

  cat("\n\n")
}


## -------------------------------------------------------------
stopifnot(
  nrow(biomarker_data$all_candidates) == 20,
  nrow(biomarker_data$priority_candidates) == 5
)


## -------------------------------------------------------------
# Step 15 - Mengintegrasikan data aplikasi

qc_data <- data.frame(
  Sample = sample_alias,
  Condition = sample_qc$condition,
  Workflow = sample_qc$workflow_group,
  Library_Size = sample_qc$library_size,
  Detected_Genes = sample_qc$detected_genes,
  Percentage_Detected = sample_qc$percentage_detected,
  Library_Size_Outlier = sample_qc$library_size_outlier,
  Detected_Genes_Outlier = sample_qc$detected_genes_outlier
)

app_data <- list(
  project = list(
    name = "TNBC Biomarker Explorer",
    dataset = "TCGA-BRCA",
    classification = "TNBC vs Normal",
    purpose = "Research and educational exploration",
    clinical_validation = FALSE
  ),

  settings = list(
    default_log2fc = default_log2fc,
    default_padj = default_padj,
    default_top_n = 20,
    condition_levels = condition_levels
  ),

  overview = dataset_summary,

  quality_control = qc_data,

  pca = list(
    scores = pca_data,
    variance = pca_variance_data
  ),

  differential_expression = list(
    results = volcano_data,
    summary = dge_summary
  ),

  heatmap = list(
    expression = heatmap_matrix,
    sample_annotation = heatmap_annotation,
    gene_annotation = heatmap_gene_annotation,
    default_gene_ids = default_heatmap_genes
  ),

  machine_learning = ml_data,

  biomarkers = biomarker_data
)

app_components <- data.frame(
  Component = names(app_data),
  Size_MB = sapply(
    app_data,
    function(x) {
      round(
        as.numeric(object.size(x)) / 1024^2,
        3
      )
    }
  )
)

pdf_table(app_components)

cat(
  "Total object size:",
  format(object.size(app_data), units = "MB")
)


## -------------------------------------------------------------
# Step 16 - Menyimpan data aplikasi

app_data_path <- file.path(
  "app",
  "data",
  "app_data.rds"
)

saveRDS(
  app_data,
  file = app_data_path,
  compress = "gzip"
)

save_validation <- data.frame(
  File = app_data_path,
  Available = file.exists(app_data_path),
  Size_MB = round(
    file.info(app_data_path)$size / 1024^2,
    3
  )
)

pdf_table(save_validation)

stopifnot(
  file.exists(app_data_path),
  file.info(app_data_path)$size > 0
)


## -------------------------------------------------------------
# Step 17 - Validasi akhir data aplikasi

app_check <- readRDS(app_data_path)

required_components <- c(
  "project",
  "settings",
  "overview",
  "quality_control",
  "pca",
  "differential_expression",
  "heatmap",
  "machine_learning",
  "biomarkers"
)

final_validation <- data.frame(
  Check = c(
    "Application data exists",
    "Required components available",
    "Saved object matches original",
    "Sample count consistency",
    "Gene count consistency",
    "PCA sample consistency",
    "QC sample consistency",
    "Heatmap gene alignment",
    "Heatmap sample alignment",
    "PCA and heatmap sample alignment",
    "QC and heatmap sample alignment",
    "ML results preserved",
    "Priority biomarkers available"
  ),

  Valid = c(
    file.exists(app_data_path),

    all(
      required_components %in%
        names(app_check)
    ),

    identical(app_data, app_check),

    ncol(app_check$heatmap$expression) ==
      app_check$overview$total_samples,

    nrow(app_check$differential_expression$results) ==
      app_check$overview$total_genes,

    nrow(app_check$pca$scores) ==
      app_check$overview$total_samples,

    nrow(app_check$quality_control) ==
      app_check$overview$total_samples,

    identical(
      rownames(app_check$heatmap$expression),
      app_check$differential_expression$results$gene_id
    ),

    identical(
      colnames(app_check$heatmap$expression),
      rownames(app_check$heatmap$sample_annotation)
    ),

    identical(
      app_check$pca$scores$Sample,
      colnames(app_check$heatmap$expression)
    ),

    identical(
      app_check$quality_control$Sample,
      colnames(app_check$heatmap$expression)
    ),

    identical(
      app_check$machine_learning,
      ml_results[required_ml_components]
    ),

    nrow(
      app_check$biomarkers$priority_candidates
    ) == 5
  )
)

final_validation$Status <- ifelse(
  final_validation$Valid,
  "PASS",
  "FAIL"
)

pdf_table(final_validation)

table(final_validation$Status)

stopifnot(all(final_validation$Valid))

cat(
  "Application data preparation completed successfully."
)


## -------------------------------------------------------------
# Menyimpan dokumentasi validasi

dir.create(
  "results/application",
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  file_validation,
  "results/application/file_validation.csv",
  row.names = FALSE
)

write.csv(
  data_validation,
  "results/application/data_consistency.csv",
  row.names = FALSE
)

write.csv(
  alignment_validation,
  "results/application/alignment_validation.csv",
  row.names = FALSE
)

write.csv(
  condition_validation,
  "results/application/condition_validation.csv",
  row.names = FALSE
)

write.csv(
  dge_validation,
  "results/application/dge_validation.csv",
  row.names = FALSE
)

write.csv(
  heatmap_validation,
  "results/application/heatmap_validation.csv",
  row.names = FALSE
)

write.csv(
  ml_validation,
  "results/application/ml_validation.csv",
  row.names = FALSE
)

write.csv(
  app_components,
  "results/application/app_components.csv",
  row.names = FALSE
)

write.csv(
  final_validation,
  "results/application/final_validation.csv",
  row.names = FALSE
)


## -------------------------------------------------------------
# Step 18 - Dokumentasi lingkungan pengerjaan

sessionInfo()

writeLines(
  capture.output(sessionInfo()),
  "results/application/session_info.txt"
)

