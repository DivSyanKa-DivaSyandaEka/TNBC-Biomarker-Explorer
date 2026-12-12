## ----setup, include=FALSE-------------------------------------
knitr::opts_chunk$set(
  echo = TRUE,
  message = FALSE,
  warning = TRUE,
  error = FALSE,
  fig.width = 9,
  fig.height = 6
)


## -------------------------------------------------------------
# Memeriksa ketersediaan BiocManager
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Memeriksa ketersediaan DESeq2
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  BiocManager::install(
    "DESeq2",
    ask = FALSE,
    update = FALSE
  )
}

# Memanggil package
library(DESeq2)

# Memeriksa versi package
packageVersion("DESeq2")

## -------------------------------------------------------------
# Memeriksa working directory
getwd()

# Menentukan file yang diperlukan
input_files <- c(
  "processed_data/counts_filtered.rds",
  "processed_data/sample_metadata_preprocessed.rds",
  "processed_data/gene_annotation_filtered.rds",
  "processed_data/sample_qc.rds"
)

# Memeriksa ketersediaan file
input_file_check <- data.frame(
  Nama_File = basename(input_files),
  Tersedia = file.exists(input_files),
  Ukuran_KB = round(
    file.info(input_files)$size / 1024,
    2
  )
)

print(input_file_check)

# Memastikan seluruh file tersedia
stopifnot(
  all(input_file_check$Tersedia)
)

## -------------------------------------------------------------
# Memanggil count matrix
counts_filtered <- readRDS(
  "processed_data/counts_filtered.rds"
)

# Memanggil metadata sampel
metadata <- readRDS(
  "processed_data/sample_metadata_preprocessed.rds"
)

# Memanggil anotasi gen
gene_annotation_filtered <- readRDS(
  "processed_data/gene_annotation_filtered.rds"
)

# Memanggil informasi quality control
sample_qc <- readRDS(
  "processed_data/sample_qc.rds"
)

cat(
  "Seluruh dataset hasil preprocessing berhasil dimuat.\n"
)

## -------------------------------------------------------------
# Membuat ringkasan dimensi dataset
dataset_summary <- data.frame(
  Komponen = c(
    "Filtered Count Matrix",
    "Metadata Sampel",
    "Anotasi Gen",
    "Sample Quality Control"
  ),

  Jumlah_Baris = c(
    nrow(counts_filtered),
    nrow(metadata),
    nrow(gene_annotation_filtered),
    nrow(sample_qc)
  ),

  Jumlah_Kolom = c(
    ncol(counts_filtered),
    ncol(metadata),
    ncol(gene_annotation_filtered),
    ncol(sample_qc)
  )
)

print(dataset_summary)

## -------------------------------------------------------------
# Menampilkan contoh count matrix
counts_filtered[1:6, 1:6]

# Memeriksa tipe data count matrix
typeof(counts_filtered)

# Menampilkan contoh metadata
head(metadata)

# Menampilkan contoh anotasi gen
head(gene_annotation_filtered)

# Menampilkan nama kolom tabel QC
colnames(sample_qc)

# Menampilkan contoh informasi QC
head(sample_qc)

## -------------------------------------------------------------
# Memeriksa jumlah sampel setiap kondisi
table(metadata$condition)

# Memeriksa urutan level kondisi
levels(metadata$condition)

# Memeriksa jumlah sampel setiap workflow
table(sample_qc$workflow_group)

# Memeriksa hubungan kondisi dengan workflow
table(
  sample_qc$condition,
  sample_qc$workflow_group
)

## -------------------------------------------------------------
# Memanggil kembali daftar sampel yang ditandai
qc_flagged_samples <- sample_qc[
  sample_qc$library_size_outlier |
    sample_qc$detected_genes_outlier,
]

# Menampilkan informasi utama
print(
  qc_flagged_samples[
    , c(
      "sample_id",
      "condition",
      "library_size",
      "detected_genes",
      "workflow_group",
      "library_size_outlier",
      "detected_genes_outlier"
    )
  ]
)

# Menghitung jumlah sampel yang ditandai
nrow(qc_flagged_samples)

## -------------------------------------------------------------
# Validasi kesiapan dataset
stopifnot(

  # Count matrix berbentuk matriks integer
  is.matrix(counts_filtered),
  is.integer(counts_filtered),

  # Dimensi dataset sesuai
  identical(
    dim(counts_filtered),
    c(52511L, 241L)
  ),

  # Tidak ada missing value dan count negatif
  !anyNA(counts_filtered),
  all(counts_filtered >= 0),

  # Semua gen memenuhi kriteria pre-filtering
  all(rowSums(counts_filtered) >= 10),

  # Identitas sampel sesuai dengan metadata
  identical(
    colnames(counts_filtered),
    rownames(metadata)
  ),

  # Identitas gen sesuai dengan anotasi
  identical(
    rownames(counts_filtered),
    gene_annotation_filtered$gene_id
  ),

  # Identitas sampel sesuai dengan informasi QC
  identical(
    colnames(counts_filtered),
    as.character(sample_qc$sample_id)
  ),

  # Kondisi sampel sesuai dengan informasi QC
  identical(
    as.character(metadata$condition),
    as.character(sample_qc$condition)
  ),

  # Normal sebagai kelompok referensi
  identical(
    levels(metadata$condition),
    c("Normal", "TNBC")
  ),

  # Informasi workflow tersedia
  !anyNA(sample_qc$workflow_group),

  # Tidak ada duplikasi pasien
  !anyDuplicated(metadata$patient_id)
)

cat("Seluruh validasi awal dataset terpenuhi.\n")

cat(
  "Jumlah gen:",
  nrow(counts_filtered), "\n"
)

cat(
  "Jumlah sampel:",
  ncol(counts_filtered), "\n"
)

cat(
  "Kelompok referensi:",
  levels(metadata$condition)[1], "\n"
)

cat(
  "Dataset siap digunakan untuk pemodelan DESeq2.\n"
)


## -------------------------------------------------------------
# Membuat salinan metadata sampel
model_metadata <- metadata

# Memastikan urutan sampel sesuai
stopifnot(
  identical(
    as.character(metadata$sample_id),
    as.character(sample_qc$sample_id)
  )
)

# Menambahkan informasi workflow
model_metadata$workflow_group <- factor(
  sample_qc$workflow_group,
  levels = c("Workflow_1", "Workflow_2")
)

# Mengatur kelompok referensi kondisi
model_metadata$condition <- factor(
  model_metadata$condition,
  levels = c("Normal", "TNBC")
)

# Menampilkan contoh metadata model
print(head(model_metadata))

# Memeriksa dimensi metadata
dim(model_metadata)

# Memeriksa struktur metadata
str(model_metadata)

## -------------------------------------------------------------
# Memeriksa level kondisi
levels(model_metadata$condition)

# Memeriksa level workflow
levels(model_metadata$workflow_group)

# Memeriksa distribusi kombinasi variabel
table(
  model_metadata$condition,
  model_metadata$workflow_group
)

## -------------------------------------------------------------
# Formula model utama
design_formula <- ~ workflow_group + condition

# Membentuk design matrix
design_matrix <- model.matrix(
  design_formula,
  data = model_metadata
)

# Menampilkan contoh design matrix
print(head(design_matrix, 10))

# Memeriksa dimensi
dim(design_matrix)

# Memeriksa nama koefisien
colnames(design_matrix)

## -------------------------------------------------------------
# Menampilkan kombinasi unik design matrix
print(
  unique(
    as.data.frame(design_matrix)
  )
)

## -------------------------------------------------------------
# Menghitung rank design matrix
design_rank <- qr(design_matrix)$rank

# Menghitung jumlah kolom
design_columns <- ncol(design_matrix)

# Memeriksa full rank
design_full_rank <- design_rank == design_columns

# Membuat ringkasan pemeriksaan
design_validation <- data.frame(
  Jumlah_Sampel = nrow(design_matrix),
  Jumlah_Koefisien = design_columns,
  Rank = design_rank,
  Full_Rank = design_full_rank
)

print(design_validation)

## -------------------------------------------------------------
# Model tanpa kovariat
matrix_condition <- model.matrix(
  ~ condition,
  data = model_metadata
)

# Model dengan kovariat workflow
matrix_adjusted <- model.matrix(
  ~ workflow_group + condition,
  data = model_metadata
)

# Model dengan interaksi workflow dan kondisi
matrix_interaction <- model.matrix(
  ~ workflow_group * condition,
  data = model_metadata
)

# Membuat tabel perbandingan desain
design_comparison <- data.frame(
  Model = c(
    "Tanpa kovariat",
    "Dengan kovariat workflow",
    "Dengan interaksi"
  ),

  Formula = c(
    "~ condition",
    "~ workflow_group + condition",
    "~ workflow_group * condition"
  ),

  Jumlah_Kolom = c(
    ncol(matrix_condition),
    ncol(matrix_adjusted),
    ncol(matrix_interaction)
  ),

  Rank = c(
    qr(matrix_condition)$rank,
    qr(matrix_adjusted)$rank,
    qr(matrix_interaction)$rank
  )
)

# Memeriksa kelayakan setiap desain
design_comparison$Full_Rank <-
  design_comparison$Jumlah_Kolom ==
  design_comparison$Rank

print(design_comparison)

## -------------------------------------------------------------
# Memeriksa hubungan workflow dengan data release
workflow_release_table <- table(
  sample_qc$workflow_group,
  sample_qc$data_release
)

print(workflow_release_table)

## -------------------------------------------------------------
# Menetapkan formula model utama
design_formula <- ~ workflow_group + condition

# Menetapkan arah perbandingan
contrast_condition <- c(
  "condition",
  "TNBC",
  "Normal"
)

# Menetapkan batas signifikansi
alpha_threshold <- 0.05

# Menetapkan batas log2 fold change
lfc_threshold <- 1

# Menampilkan pengaturan analisis
print(design_formula)

print(contrast_condition)

cat(
  "Ambang adjusted p-value:",
  alpha_threshold, "\n"
)

cat(
  "Ambang absolut log2FoldChange:",
  lfc_threshold, "\n"
)

## -------------------------------------------------------------
# Memastikan desain model memenuhi persyaratan
stopifnot(

  # Jumlah sampel tetap sama
  nrow(model_metadata) == 241,

  # Tidak ada missing value
  !anyNA(model_metadata),

  # Identitas sampel sesuai
  identical(
    rownames(model_metadata),
    colnames(counts_filtered)
  ),

  # Kelompok referensi kondisi sesuai
  identical(
    levels(model_metadata$condition),
    c("Normal", "TNBC")
  ),

  # Kelompok referensi workflow sesuai
  identical(
    levels(model_metadata$workflow_group),
    c("Workflow_1", "Workflow_2")
  ),

  # Model utama memenuhi full rank
  design_full_rank,

  # Jumlah koefisien sesuai
  design_rank == 3
)

cat("Seluruh validasi desain model berhasil.\n")

cat(
  "Jumlah sampel:",
  nrow(model_metadata), "\n"
)

cat(
  "Formula model utama:",
  deparse(design_formula), "\n"
)

cat(
  "Arah perbandingan:",
  "TNBC terhadap Normal\n"
)

cat(
  "Design matrix full rank:",
  design_full_rank, "\n"
)

cat("Desain model siap digunakan pada DESeq2.\n")


## -------------------------------------------------------------
# Membentuk objek DESeqDataSet
dds <- DESeqDataSetFromMatrix(
  countData = counts_filtered,
  colData = model_metadata,
  design = design_formula
)

# Menampilkan informasi objek
print(dds)

## -------------------------------------------------------------
# Memeriksa kelas objek
class(dds)

# Memeriksa dimensi
dim(dds)

# Memeriksa jumlah gen
nrow(dds)

# Memeriksa jumlah sampel
ncol(dds)

# Memeriksa nama komponen assay
assayNames(dds)

# Memeriksa formula desain
design(dds)

## -------------------------------------------------------------
# Menampilkan contoh raw counts
counts(dds)[1:6, 1:6]

# Memeriksa dimensi count matrix
dim(counts(dds))

# Memeriksa tipe data
typeof(counts(dds))

# Memastikan raw counts tidak berubah
counts_integrity <- identical(
  counts(dds),
  counts_filtered
)

print(counts_integrity)

## -------------------------------------------------------------
# Menampilkan contoh metadata
print(
  head(
    as.data.frame(colData(dds))
  )
)

# Memeriksa dimensi metadata
dim(colData(dds))

# Memeriksa nama kolom metadata
colnames(colData(dds))

# Memeriksa distribusi kondisi sampel
table(dds$condition)

# Memeriksa distribusi workflow
table(dds$workflow_group)

# Memeriksa kombinasi kondisi dan workflow
table(
  dds$condition,
  dds$workflow_group
)

# Memeriksa kelompok referensi
levels(dds$condition)
levels(dds$workflow_group)

## -------------------------------------------------------------
# Memastikan urutan anotasi gen sudah sesuai
stopifnot(
  identical(
    rownames(dds),
    gene_annotation_filtered$gene_id
  )
)

# Menambahkan ID gen
rowData(dds)$gene_id <-
  gene_annotation_filtered$gene_id

# Menambahkan nama gen
rowData(dds)$gene_name <-
  gene_annotation_filtered$gene_name

# Menambahkan jenis gen
rowData(dds)$gene_type <-
  gene_annotation_filtered$gene_type

# Menampilkan contoh anotasi gen
print(
  head(
    as.data.frame(rowData(dds))
  )
)

# Memeriksa dimensi anotasi gen
dim(rowData(dds))

# Memeriksa nama kolom anotasi
colnames(rowData(dds))

## -------------------------------------------------------------
# Menampilkan kembali objek DESeqDataSet
print(dds)

# Memeriksa komponen metadata sampel
colnames(colData(dds))

# Memeriksa komponen metadata gen
colnames(rowData(dds))

# Memeriksa komponen assay
assayNames(dds)

## -------------------------------------------------------------
# Memeriksa size factor
sizeFactors(dds)

# Memeriksa nilai dispersi
dispersions(dds)

# Memeriksa apakah size factor sudah tersedia
is.null(sizeFactors(dds))

# Memeriksa apakah dispersi sudah tersedia
is.null(dispersions(dds))

## -------------------------------------------------------------
# Membuat tabel validasi objek
dds_validation <- data.frame(
  Pemeriksaan = c(
    "Kelas objek DESeqDataSet",
    "Dimensi objek sesuai",
    "Raw counts tidak berubah",
    "Tipe data count integer",
    "Identitas dan urutan sampel sesuai",
    "Identitas dan urutan gen sesuai",
    "Metadata sampel sesuai",
    "Anotasi ID gen sesuai",
    "Anotasi nama gen sesuai",
    "Anotasi jenis gen sesuai",
    "Formula desain sesuai",
    "Normal sebagai kelompok referensi",
    "Workflow_1 sebagai kelompok referensi",
    "Size factor belum dihitung",
    "Dispersi belum dihitung"
  ),

  Hasil = c(
    inherits(dds, "DESeqDataSet"),

    identical(
      dim(dds),
      dim(counts_filtered)
    ),

    identical(
      counts(dds),
      counts_filtered
    ),

    is.integer(counts(dds)),

    identical(
      colnames(dds),
      rownames(model_metadata)
    ),

    identical(
      rownames(dds),
      rownames(counts_filtered)
    ),

    identical(
      as.data.frame(colData(dds)),
      model_metadata
    ),

    identical(
      rowData(dds)$gene_id,
      gene_annotation_filtered$gene_id
    ),

    identical(
      rowData(dds)$gene_name,
      gene_annotation_filtered$gene_name
    ),

    identical(
      rowData(dds)$gene_type,
      gene_annotation_filtered$gene_type
    ),

    identical(
      design(dds),
      design_formula
    ),

    identical(
      levels(dds$condition),
      c("Normal", "TNBC")
    ),

    identical(
      levels(dds$workflow_group),
      c("Workflow_1", "Workflow_2")
    ),

    is.null(sizeFactors(dds)),

    is.null(dispersions(dds))
  )
)

# Menambahkan status validasi
dds_validation$Status <- ifelse(
  dds_validation$Hasil,
  "Valid",
  "Tidak Valid"
)

# Menampilkan hasil validasi
print(dds_validation)

# Menghitung jumlah pemeriksaan
table(dds_validation$Status)

# Memastikan seluruh validasi berhasil
stopifnot(
  all(dds_validation$Hasil)
)

## -------------------------------------------------------------
cat("=====================================\n")
cat("KONSTRUKSI OBJEK DESEQDATASET\n")
cat("=====================================\n")

cat(
  "Jumlah gen:",
  nrow(dds), "\n"
)

cat(
  "Jumlah sampel:",
  ncol(dds), "\n"
)

cat(
  "Jumlah sampel Normal:",
  sum(dds$condition == "Normal"), "\n"
)

cat(
  "Jumlah sampel TNBC:",
  sum(dds$condition == "TNBC"), "\n"
)

cat(
  "Formula desain:",
  deparse(design(dds)), "\n"
)

cat(
  "Jumlah validasi berhasil:",
  sum(dds_validation$Hasil),
  "dari",
  nrow(dds_validation), "\n"
)

cat("=====================================\n")
cat("Objek DESeqDataSet berhasil dibentuk.\n")
cat("Objek siap memasuki tahap normalisasi.\n")
cat("=====================================\n")


## -------------------------------------------------------------
# Menghitung jumlah nilai nol pada setiap gen
zero_per_gene <- rowSums(
  counts(dds) == 0
)

# Menentukan gen dengan count positif
# pada seluruh sampel
genes_for_size_factor <- zero_per_gene == 0

# Membuat ringkasan gen
size_factor_gene_summary <- data.frame(
  Kategori = c(
    "Total gen",
    "Gen dengan count positif pada seluruh sampel",
    "Gen dengan minimal satu count nol"
  ),

  Jumlah = c(
    nrow(dds),
    sum(genes_for_size_factor),
    sum(!genes_for_size_factor)
  )
)

# Menghitung persentase
size_factor_gene_summary$Persentase <- round(
  size_factor_gene_summary$Jumlah /
    nrow(dds) * 100,
  2
)

print(size_factor_gene_summary)

# Memastikan metode ratio dapat digunakan
stopifnot(
  sum(genes_for_size_factor) > 0
)

## -------------------------------------------------------------
# Menghitung size factor dengan Median-of-Ratios
dds <- estimateSizeFactors(
  dds,
  type = "ratio"
)

# Mengambil nilai size factor
size_factors <- sizeFactors(dds)

# Menampilkan 10 size factor pertama
print(
  head(size_factors, 10)
)

# Memeriksa jumlah size factor
length(size_factors)

# Menampilkan statistik deskriptif
summary(size_factors)

# Menghitung standar deviasi
sd(size_factors)

# Menghitung rasio maksimum terhadap minimum
max(size_factors) / min(size_factors)

## -------------------------------------------------------------
# Membuat tabel informasi normalisasi
size_factor_df <- data.frame(
  sample_id = colnames(dds),
  patient_id = dds$patient_id,
  condition = dds$condition,
  workflow_group = dds$workflow_group,

  library_size = as.numeric(
    colSums(counts(dds))
  ),

  size_factor = as.numeric(size_factors),

  library_size_outlier =
    sample_qc$library_size_outlier,

  detected_genes_outlier =
    sample_qc$detected_genes_outlier
)

# Menampilkan contoh tabel
print(head(size_factor_df))

# Memeriksa dimensi tabel
dim(size_factor_df)

# Menghitung jumlah size factor
# berdasarkan kategori
data.frame(
  Kategori = c(
    "Size factor kurang dari 1",
    "Size factor sama dengan 1",
    "Size factor lebih dari 1"
  ),

  Jumlah_Sampel = c(
    sum(size_factors < 1),
    sum(size_factors == 1),
    sum(size_factors > 1)
  )
)

## -------------------------------------------------------------
# Ringkasan size factor setiap kondisi
by(
  size_factor_df$size_factor,
  size_factor_df$condition,
  summary
)

## -------------------------------------------------------------
# Ringkasan size factor setiap workflow
by(
  size_factor_df$size_factor,
  size_factor_df$workflow_group,
  summary
)

## -------------------------------------------------------------
# Boxplot size factor berdasarkan kondisi
boxplot(
  size_factor ~ condition,
  data = size_factor_df,

  main = "Distribusi Size Factor Berdasarkan Kondisi",
  xlab = "Kondisi Sampel",
  ylab = "Size Factor",

  col = c("#4E79A7", "#E15759"),
  border = "gray30"
)

# Menambahkan garis referensi size factor = 1
abline(
  h = 1,
  col = "gray40",
  lty = 2,
  lwd = 2
)

## -------------------------------------------------------------
# Boxplot berdasarkan versi workflow
boxplot(
  size_factor ~ workflow_group,
  data = size_factor_df,

  main = "Distribusi Size Factor Berdasarkan Workflow",
  xlab = "Versi Workflow",
  ylab = "Size Factor",

  col = c("#59A14F", "#F28E2B"),
  border = "gray30",
  outline = FALSE
)

# Menambahkan titik setiap sampel
set.seed(123)

stripchart(
  size_factor ~ workflow_group,
  data = size_factor_df,

  vertical = TRUE,
  method = "jitter",
  jitter = 0.12,
  pch = 16,

  col = adjustcolor(
    "black",
    alpha.f = 0.35
  ),

  add = TRUE
)

# Menambahkan garis referensi
abline(
  h = 1,
  col = "gray40",
  lty = 2,
  lwd = 2
)

## -------------------------------------------------------------
# Menghitung korelasi Spearman
library_sf_correlation <- cor(
  size_factor_df$library_size,
  size_factor_df$size_factor,
  method = "spearman"
)

print(library_sf_correlation)

## -------------------------------------------------------------
# Menentukan warna berdasarkan kondisi
condition_colors <- c(
  Normal = "#4E79A7",
  TNBC = "#E15759"
)

# Menentukan simbol berdasarkan workflow
workflow_symbols <- c(
  Workflow_1 = 16,
  Workflow_2 = 17
)

# Membuat scatter plot
plot(
  size_factor_df$library_size / 1000000,
  size_factor_df$size_factor,

  main = "Hubungan Library Size dan Size Factor",
  xlab = "Library Size (Juta Count)",
  ylab = "Size Factor",

  col = condition_colors[
    as.character(size_factor_df$condition)
  ],

  pch = workflow_symbols[
    as.character(size_factor_df$workflow_group)
  ],

  cex = 0.9
)

# Menambahkan garis referensi
abline(
  h = 1,
  col = "gray50",
  lty = 2
)

# Legenda kondisi
legend(
  "topleft",
  legend = names(condition_colors),
  col = condition_colors,
  pch = 16,
  title = "Kondisi",
  bty = "n"
)

# Legenda workflow
legend(
  "bottomright",
  legend = names(workflow_symbols),
  pch = workflow_symbols,
  col = "gray30",
  title = "Workflow",
  bty = "n"
)

## -------------------------------------------------------------
# Mengambil gen yang dapat digunakan
# dalam perhitungan Median-of-Ratios
eligible_counts <- counts(dds)[
  genes_for_size_factor,
  ,
  drop = FALSE
]

# Menghitung geometric mean setiap gen
geometric_means <- exp(
  rowMeans(log(eligible_counts))
)

# Menentukan sampel pertama
sample_example <- colnames(dds)[1]

# Menghitung log ratio
log_ratios_example <-
  log(eligible_counts[, 1]) -
  log(geometric_means)

# Menghitung size factor secara manual
manual_size_factor <- exp(
  median(log_ratios_example)
)

# Membandingkan hasil manual dengan DESeq2
manual_sf_comparison <- data.frame(
  Sample_ID = sample_example,

  Size_Factor_Manual =
    manual_size_factor,

  Size_Factor_DESeq2 =
    as.numeric(size_factors[1]),

  Selisih = abs(
    manual_size_factor -
      size_factors[1]
  )
)

print(manual_sf_comparison)

# Memeriksa kesesuaian hasil
manual_sf_valid <- isTRUE(
  all.equal(
    manual_size_factor,
    as.numeric(size_factors[1]),
    tolerance = 1e-8
  )
)

print(manual_sf_valid)

# Menghapus matriks sementara
# yang tidak diperlukan lagi
rm(eligible_counts)

## -------------------------------------------------------------
# Mengambil normalized counts
normalized_counts <- counts(
  dds,
  normalized = TRUE
)

# Memeriksa dimensi
dim(normalized_counts)

# Memeriksa tipe data
typeof(normalized_counts)

# Menampilkan contoh normalized counts
print(
  round(
    normalized_counts[1:6, 1:6],
    2
  )
)

# Menampilkan ringkasan normalized counts
summary(
  as.vector(normalized_counts)
)

## -------------------------------------------------------------
# Membandingkan raw dan normalized counts
count_normalization_example <- data.frame(
  Gene_ID = rownames(dds)[1:6],

  Gene_Name = rowData(dds)$gene_name[1:6],

  Raw_Count = as.numeric(
    counts(dds)[1:6, 1]
  ),

  Size_Factor = rep(
    as.numeric(size_factors[1]),
    6
  ),

  Normalized_Count = as.numeric(
    normalized_counts[1:6, 1]
  )
)

# Menampilkan tabel perbandingan
print(count_normalization_example)

## -------------------------------------------------------------
# Menghitung total raw counts setiap sampel
library_before_normalization <- colSums(
  counts(dds)
)

# Menghitung total normalized counts
library_after_normalization <- colSums(
  normalized_counts
)

# Menambahkan informasi ke tabel
size_factor_df$normalized_library_size <-
  as.numeric(library_after_normalization)

# Membuat tabel perbandingan
normalization_summary <- data.frame(
  Statistik = c(
    "Minimum",
    "Median",
    "Rata-rata",
    "Maksimum",
    "Standar deviasi",
    "Coefficient of Variation (%)",
    "Rasio maksimum/minimum"
  ),

  Sebelum = c(
    min(library_before_normalization),
    median(library_before_normalization),
    mean(library_before_normalization),
    max(library_before_normalization),
    sd(library_before_normalization),

    sd(library_before_normalization) /
      mean(library_before_normalization) * 100,

    max(library_before_normalization) /
      min(library_before_normalization)
  ),

  Sesudah = c(
    min(library_after_normalization),
    median(library_after_normalization),
    mean(library_after_normalization),
    max(library_after_normalization),
    sd(library_after_normalization),

    sd(library_after_normalization) /
      mean(library_after_normalization) * 100,

    max(library_after_normalization) /
      min(library_after_normalization)
  )
)

print(normalization_summary)

## -------------------------------------------------------------
# Membandingkan total count per sampel
boxplot(
  list(
    "Sebelum" =
      library_before_normalization / 1000000,

    "Sesudah" =
      library_after_normalization / 1000000
  ),

  main = "Perbandingan Total Count Sebelum dan Sesudah Normalisasi",
  xlab = "Tahapan Normalisasi",
  ylab = "Total Count per Sampel (Juta)",

  col = c("#A0A0A0", "#4E79A7"),
  border = "gray30"
)

## -------------------------------------------------------------
# Mengambil lima sampel yang ditandai
flagged_normalization <- size_factor_df[
  size_factor_df$library_size_outlier |
    size_factor_df$detected_genes_outlier,
]

# Menampilkan informasi normalisasi
print(
  flagged_normalization[
    , c(
      "sample_id",
      "condition",
      "workflow_group",
      "library_size",
      "size_factor",
      "normalized_library_size"
    )
  ]
)

# Memeriksa jumlah sampel
nrow(flagged_normalization)

## -------------------------------------------------------------
# Mengidentifikasi nilai outlier total normalized count
normalized_outlier_values <- boxplot.stats(
  size_factor_df$normalized_library_size,
  coef = 1.5
)$out

# Menandai sampel berdasarkan hasil boxplot
size_factor_df$normalized_library_outlier <-
  size_factor_df$normalized_library_size %in%
  normalized_outlier_values

# Mengambil sampel yang ditandai
normalized_library_outliers <- size_factor_df[
  size_factor_df$normalized_library_outlier,
]

# Mengurutkan berdasarkan total normalized count
normalized_library_outliers <-
  normalized_library_outliers[
    order(
      normalized_library_outliers$normalized_library_size,
      decreasing = TRUE
    ),
  ]

# Menampilkan jumlah sampel outlier
table(size_factor_df$normalized_library_outlier)

# Menampilkan informasi sampel
print(
  normalized_library_outliers[
    , c(
      "sample_id",
      "condition",
      "workflow_group",
      "library_size",
      "size_factor",
      "normalized_library_size",
      "library_size_outlier",
      "detected_genes_outlier"
    )
  ]
)

## -------------------------------------------------------------
# Menentukan sampel dengan total normalized count terbesar
max_normalized_index <- which.max(
  size_factor_df$normalized_library_size
)

# Menampilkan informasi sampel
max_normalized_sample <- size_factor_df[
  max_normalized_index,
]

print(max_normalized_sample)

## -------------------------------------------------------------
# Mengambil raw counts sampel tersebut
sample_counts <- counts(dds)[
  , max_normalized_index
]

# Mengurutkan gen berdasarkan raw count
top_gene_index <- head(
  order(sample_counts, decreasing = TRUE),
  10
)

# Membuat tabel 10 gen dengan count tertinggi
top_count_genes <- data.frame(
  Gene_ID = rownames(dds)[top_gene_index],

  Gene_Name =
    rowData(dds)$gene_name[top_gene_index],

  Gene_Type =
    rowData(dds)$gene_type[top_gene_index],

  Raw_Count =
    as.numeric(sample_counts[top_gene_index]),

  Normalized_Count =
    as.numeric(
      normalized_counts[
        top_gene_index,
        max_normalized_index
      ]
    ),

  Persentase_Total_Count = round(
    sample_counts[top_gene_index] /
      sum(sample_counts) * 100,
    2
  )
)

print(top_count_genes)

# Menghitung kontribusi 10 gen teratas
top10_count_percentage <-
  sum(sample_counts[top_gene_index]) /
  sum(sample_counts) * 100

cat(
  "Persentase kontribusi 10 gen teratas:",
  round(top10_count_percentage, 2),
  "%\n"
)

## -------------------------------------------------------------
# Menghitung persentase kontribusi 10 gen teratas
# untuk seluruh sampel
top10_percentage_all <- apply(
  counts(dds),
  2,
  function(x) {
    sum(
      head(sort(x, decreasing = TRUE), 10)
    ) / sum(x) * 100
  }
)

# Menampilkan ringkasan
summary(top10_percentage_all)

# Membandingkan dengan sampel lainnya
data.frame(
  Sampel = max_normalized_sample$sample_id,

  Persentase_Top10 = top10_count_percentage,

  Median_Seluruh_Sampel =
    median(top10_percentage_all)
)

## -------------------------------------------------------------
# Membuat tabel validasi
normalization_validation <- data.frame(
  Pemeriksaan = c(
    "Jumlah size factor sesuai jumlah sampel",
    "Size factor tidak memiliki missing value",
    "Size factor bernilai finite",
    "Seluruh size factor positif",
    "Identitas size factor sesuai sampel",
    "Perhitungan manual sesuai DESeq2",
    "Dimensi normalized counts sesuai",
    "Identitas gen normalized counts sesuai",
    "Identitas sampel normalized counts sesuai",
    "Normalized counts tidak memiliki missing value",
    "Normalized counts bernilai finite",
    "Normalized counts tidak negatif",
    "Raw counts tidak berubah",
    "Posisi count nol tetap sama",
    "Formula desain tidak berubah",
    "Dispersi belum dihitung"
  ),

  Hasil = c(
    length(size_factors) == ncol(dds),

    !anyNA(size_factors),

    all(is.finite(size_factors)),

    all(size_factors > 0),

    identical(
      names(size_factors),
      colnames(dds)
    ),

    manual_sf_valid,

    identical(
      dim(normalized_counts),
      dim(counts_filtered)
    ),

    identical(
      rownames(normalized_counts),
      rownames(counts_filtered)
    ),

    identical(
      colnames(normalized_counts),
      colnames(counts_filtered)
    ),

    !anyNA(normalized_counts),

    all(is.finite(normalized_counts)),

    all(normalized_counts >= 0),

    identical(
      counts(dds),
      counts_filtered
    ),

    identical(
      normalized_counts == 0,
      counts_filtered == 0
    ),

    identical(
      design(dds),
      design_formula
    ),

    is.null(dispersions(dds))
  )
)

# Menambahkan status validasi
normalization_validation$Status <- ifelse(
  normalization_validation$Hasil,
  "Valid",
  "Tidak Valid"
)

print(normalization_validation)

# Menghitung jumlah validasi
table(normalization_validation$Status)

# Memastikan seluruh pemeriksaan berhasil
stopifnot(
  all(normalization_validation$Hasil)
)

## -------------------------------------------------------------
cat("=====================================\n")
cat("NORMALISASI SIZE FACTOR\n")
cat("=====================================\n")

cat(
  "Metode:",
  "Median-of-Ratios\n"
)

cat(
  "Jumlah gen:",
  nrow(dds), "\n"
)

cat(
  "Gen yang digunakan menghitung size factor:",
  sum(genes_for_size_factor), "\n"
)

cat(
  "Jumlah sampel:",
  ncol(dds), "\n"
)

cat(
  "Jumlah size factor:",
  length(size_factors), "\n"
)

cat(
  "Size factor minimum:",
  round(min(size_factors), 4), "\n"
)

cat(
  "Size factor median:",
  round(median(size_factors), 4), "\n"
)

cat(
  "Size factor maksimum:",
  round(max(size_factors), 4), "\n"
)

cat(
  "Korelasi library size dan size factor:",
  round(library_sf_correlation, 4), "\n"
)

cat(
  "Jumlah validasi berhasil:",
  sum(normalization_validation$Hasil),
  "dari",
  nrow(normalization_validation), "\n"
)

cat("=====================================\n")
cat("Normalisasi size factor berhasil.\n")
cat("=====================================\n")


## -------------------------------------------------------------
# Memastikan size factor sudah tersedia
stopifnot(
  !is.null(sizeFactors(dds)),
  all(is.finite(sizeFactors(dds))),
  all(sizeFactors(dds) > 0)
)

# Melakukan transformasi VST
vsd <- vst(
  dds,
  blind = TRUE,
  nsub = 1000
)

# Menampilkan informasi objek
print(vsd)

# Memeriksa kelas objek
class(vsd)

# Memeriksa dimensi
dim(vsd)

## -------------------------------------------------------------
# Mengambil matriks hasil transformasi
vst_matrix <- assay(vsd)

# Memeriksa dimensi
dim(vst_matrix)

# Memeriksa tipe data
typeof(vst_matrix)

# Menampilkan contoh nilai ekspresi
print(
  round(
    vst_matrix[1:6, 1:6],
    4
  )
)

# Menampilkan statistik deskriptif
summary(
  as.vector(vst_matrix)
)

# Memeriksa missing value
sum(is.na(vst_matrix))

# Memeriksa nilai non-finite
sum(!is.finite(vst_matrix))

## -------------------------------------------------------------
# Menghitung mean dan standar deviasi
# normalized counts
normalized_gene_mean <- rowMeans(
  normalized_counts
)

normalized_gene_sd <- apply(
  normalized_counts,
  1,
  sd
)

# Menghitung mean dan standar deviasi
# hasil VST
vst_gene_mean <- rowMeans(
  vst_matrix
)

vst_gene_sd <- apply(
  vst_matrix,
  1,
  sd
)

# Membuat tabel perbandingan
vst_comparison <- data.frame(
  gene_id = rownames(dds),

  normalized_mean = normalized_gene_mean,
  normalized_sd = normalized_gene_sd,

  vst_mean = vst_gene_mean,
  vst_sd = vst_gene_sd
)

# Menampilkan contoh hasil
print(head(vst_comparison))

# Memeriksa dimensi
dim(vst_comparison)

## -------------------------------------------------------------
# Korelasi sebelum VST
cor_before_vst <- cor(
  normalized_gene_mean,
  normalized_gene_sd,
  method = "spearman"
)

# Korelasi sesudah VST
cor_after_vst <- cor(
  vst_gene_mean,
  vst_gene_sd,
  method = "spearman"
)

# Membandingkan hasil korelasi
vst_correlation_summary <- data.frame(
  Tahapan = c(
    "Sebelum VST",
    "Sesudah VST"
  ),

  Korelasi_Spearman = c(
    cor_before_vst,
    cor_after_vst
  )
)

print(vst_correlation_summary)

## -------------------------------------------------------------
# Mengatur dua grafik berdampingan
old_par <- par(
  mfrow = c(1, 2),
  mar = c(5, 5, 4, 2)
)

# Grafik sebelum VST
plot(
  log10(normalized_gene_mean + 1),
  log10(normalized_gene_sd + 1),

  main = "Sebelum VST",

  xlab = "Log10 (Mean + 1)",
  ylab = "Log10 (Standar Deviasi + 1)",

  pch = 16,
  cex = 0.4,

  col = adjustcolor(
    "#4E79A7",
    alpha.f = 0.15
  )
)

# Menambahkan garis tren
lines(
  lowess(
    log10(normalized_gene_mean + 1),
    log10(normalized_gene_sd + 1)
  ),
  col = "#D62728",
  lwd = 2
)

# Grafik sesudah VST
plot(
  vst_gene_mean,
  vst_gene_sd,

  main = "Sesudah VST",

  xlab = "Mean Ekspresi VST",
  ylab = "Standar Deviasi VST",

  pch = 16,
  cex = 0.4,

  col = adjustcolor(
    "#59A14F",
    alpha.f = 0.15
  )
)

# Menambahkan garis tren
lines(
  lowess(
    vst_gene_mean,
    vst_gene_sd
  ),
  col = "#D62728",
  lwd = 2
)

# Mengembalikan pengaturan grafik
par(old_par)

## -------------------------------------------------------------
# Menghitung variansi setiap gen
vst_gene_variance <- apply(
  vst_matrix,
  1,
  var
)

# Menentukan jumlah gen untuk PCA
ntop <- 500

# Mengurutkan gen berdasarkan variansi
top_variable_index <- head(
  order(
    vst_gene_variance,
    decreasing = TRUE
  ),
  ntop
)

# Mengambil 500 gen dengan variansi tertinggi
pca_matrix <- vst_matrix[
  top_variable_index,
  ,
  drop = FALSE
]

# Memeriksa dimensi
dim(pca_matrix)

# Membuat tabel informasi gen terpilih
top_variable_genes <- data.frame(
  gene_id = rownames(dds)[top_variable_index],

  gene_name =
    rowData(dds)$gene_name[top_variable_index],

  gene_type =
    rowData(dds)$gene_type[top_variable_index],

  variance =
    vst_gene_variance[top_variable_index]
)

# Menampilkan 10 gen dengan variansi tertinggi
print(
  head(top_variable_genes, 10)
)

# Menampilkan ringkasan variansi
summary(top_variable_genes$variance)

## -------------------------------------------------------------
# Melakukan transpose matriks
pca_input <- t(pca_matrix)

# Memeriksa dimensi input PCA
dim(pca_input)

# Menjalankan PCA
pca_res <- prcomp(
  pca_input,
  center = TRUE,
  scale. = FALSE
)

# Menampilkan dimensi skor PCA
dim(pca_res$x)

# Menampilkan skor lima komponen pertama
print(
  head(
    pca_res$x[, 1:5]
  )
)

## -------------------------------------------------------------
# Menghitung proporsi variansi setiap PC
pca_variance <- pca_res$sdev^2

pca_variance_percentage <-
  pca_variance /
  sum(pca_variance) * 100

# Membuat tabel 10 komponen pertama
pca_variance_summary <- data.frame(
  Komponen = paste0("PC", 1:10),

  Variansi_Persen = round(
    pca_variance_percentage[1:10],
    2
  ),

  Variansi_Kumulatif = round(
    cumsum(pca_variance_percentage)[1:10],
    2
  )
)

print(pca_variance_summary)

# Mengambil persentase PC1 dan PC2
pc1_variance <- pca_variance_percentage[1]
pc2_variance <- pca_variance_percentage[2]

# Menghitung total variansi PC1 dan PC2
cat(
  "Variansi PC1:",
  round(pc1_variance, 2),
  "%\n"
)

cat(
  "Variansi PC2:",
  round(pc2_variance, 2),
  "%\n"
)

cat(
  "Total variansi PC1 dan PC2:",
  round(pc1_variance + pc2_variance, 2),
  "%\n"
)

## -------------------------------------------------------------
# Menampilkan 10 komponen utama pertama
plot(
  1:10,
  pca_variance_percentage[1:10],

  type = "b",
  pch = 19,
  lwd = 2,
  col = "#4E79A7",

  xaxt = "n",

  main = "Scree Plot Principal Component Analysis",
  xlab = "Komponen Utama",
  ylab = "Variansi Terjelaskan (%)"
)

# Memberikan label sumbu X
axis(
  1,
  at = 1:10,
  labels = paste0("PC", 1:10)
)

grid()

## -------------------------------------------------------------
# Memastikan urutan sampel sesuai
stopifnot(
  identical(
    rownames(pca_res$x),
    size_factor_df$sample_id
  )
)

# Membuat tabel hasil PCA
pca_df <- data.frame(
  sample_id = rownames(pca_res$x),

  patient_id = size_factor_df$patient_id,

  condition = size_factor_df$condition,

  workflow_group = size_factor_df$workflow_group,

  PC1 = as.numeric(pca_res$x[, 1]),

  PC2 = as.numeric(pca_res$x[, 2]),

  library_size = size_factor_df$library_size,

  size_factor = size_factor_df$size_factor,

  normalized_library_size =
    size_factor_df$normalized_library_size,

  library_size_outlier =
    size_factor_df$library_size_outlier,

  detected_genes_outlier =
    size_factor_df$detected_genes_outlier,

  normalized_library_outlier =
    size_factor_df$normalized_library_outlier
)

# Menggabungkan seluruh status QC
pca_df$qc_flagged <-
  pca_df$library_size_outlier |
  pca_df$detected_genes_outlier |
  pca_df$normalized_library_outlier

# Menampilkan contoh data
print(head(pca_df))

# Memeriksa dimensi
dim(pca_df)

# Menghitung sampel yang ditandai
table(pca_df$qc_flagged)

## -------------------------------------------------------------
# Menentukan warna kelompok
condition_colors <- c(
  Normal = "#4E79A7",
  TNBC = "#E15759"
)

# Membuat PCA plot berdasarkan kondisi
plot(
  pca_df$PC1,
  pca_df$PC2,

  pch = 19,
  cex = 1.2,

  col = adjustcolor(
    condition_colors[
      as.character(pca_df$condition)
    ],
    alpha.f = 0.7
  ),

  xlab = paste0(
    "PC1 (",
    round(pc1_variance, 2),
    "%)"
  ),

  ylab = paste0(
    "PC2 (",
    round(pc2_variance, 2),
    "%)"
  ),

  main = "PCA Sampel TNBC dan Normal"
)

# Menambahkan garis referensi
abline(
  h = 0,
  v = 0,
  lty = 3,
  col = "gray70"
)

# Menambahkan legenda
legend(
  "bottomleft",
  legend = c(
    "Normal (n = 101)",
    "TNBC (n = 140)"
  ),
  col = condition_colors,
  pch = 19,
  bty = "n"
)

## -------------------------------------------------------------
# Menentukan simbol setiap workflow
workflow_symbols <- c(
  Workflow_1 = 16,
  Workflow_2 = 17
)

# Membuat PCA plot
plot(
  pca_df$PC1,
  pca_df$PC2,

  col = adjustcolor(
    condition_colors[
      as.character(pca_df$condition)
    ],
    alpha.f = 0.7
  ),

  pch = workflow_symbols[
    as.character(pca_df$workflow_group)
  ],

  cex = 1.2,

  xlab = paste0(
    "PC1 (",
    round(pc1_variance, 2),
    "%)"
  ),

  ylab = paste0(
    "PC2 (",
    round(pc2_variance, 2),
    "%)"
  ),

  main = "PCA Berdasarkan Kondisi dan Workflow"
)

# Mengambil indeks Workflow_2
workflow2_index <- which(
  pca_df$workflow_group == "Workflow_2"
)

# Menonjolkan tiga sampel Workflow_2
points(
  pca_df$PC1[workflow2_index],
  pca_df$PC2[workflow2_index],
  pch = 24,
  bg = "#E15759",
  col = "black",
  cex = 1.8,
  lwd = 1.5
)

# Legenda gabungan kondisi dan workflow
legend(
  "bottomleft",

  legend = c(
    "Normal - Workflow_1 (n = 101)",
    "TNBC - Workflow_1 (n = 137)",
    "TNBC - Workflow_2 (n = 3)"
  ),

  pch = c(16, 16, 24),

  col = c(
    "#4E79A7",
    "#E15759",
    "black"
  ),

  pt.bg = c(
    NA,
    NA,
    "#E15759"
  ),

  pt.cex = 1.2,
  cex = 0.85,
  bty = "n"
)

## -------------------------------------------------------------
# Mengambil sampel yang ditandai
pca_flagged_samples <- pca_df[
  pca_df$qc_flagged,
]

# Memberikan nomor untuk label grafik
pca_flagged_samples$Label <-
  seq_len(nrow(pca_flagged_samples))

# Menampilkan posisi sampel pada PCA
print(
  pca_flagged_samples[
    , c(
      "Label",
      "sample_id",
      "condition",
      "workflow_group",
      "PC1",
      "PC2",
      "library_size_outlier",
      "detected_genes_outlier",
      "normalized_library_outlier"
    )
  ]
)

## -------------------------------------------------------------
# Membuat grafik dasar
plot(
  pca_df$PC1,
  pca_df$PC2,

  col = adjustcolor(
    condition_colors[
      as.character(pca_df$condition)
    ],
    alpha.f = 0.4
  ),

  pch = 16,
  cex = 1,

  xlim = extendrange(pca_df$PC1, f = 0.08),
  ylim = extendrange(pca_df$PC2, f = 0.12),

  xlab = paste0(
    "PC1 (",
    round(pc1_variance, 2),
    "%)"
  ),

  ylab = paste0(
    "PC2 (",
    round(pc2_variance, 2),
    "%)"
  ),

  main = "PCA dengan Penanda Sampel Hasil Quality Control"
)

# Menambahkan penanda sampel hasil QC
points(
  pca_flagged_samples$PC1,
  pca_flagged_samples$PC2,

  pch = 21,

  bg = condition_colors[
    as.character(
      pca_flagged_samples$condition
    )
  ],

  col = "black",
  cex = 1.8,
  lwd = 1.5
)

# Memberikan label nomor
text(
  pca_flagged_samples$PC1,
  pca_flagged_samples$PC2,

  labels = pca_flagged_samples$Label,

  pos = 3,
  cex = 0.85,
  font = 2
)

# Menambahkan legenda
legend(
  "topright",
  legend = c(
    "Normal",
    "TNBC",
    "Sampel ditandai QC"
  ),

  pch = c(16, 16, 21),

  col = c(
    "#4E79A7",
    "#E15759",
    "black"
  ),

  pt.bg = c(
    NA,
    NA,
    "white"
  ),

  bty = "n"
)

## -------------------------------------------------------------
# Menentukan sampel yang diperiksa
target_sample <- "TCGA-GI-A2C8-11A"

# Mengambil informasi sampel
target_pca <- pca_df[
  pca_df$sample_id == target_sample,
]

# Menampilkan posisi sampel
print(target_pca)

# Menampilkan nomor label pada grafik QC
print(
  pca_flagged_samples[
    pca_flagged_samples$sample_id == target_sample,
    c(
      "Label",
      "sample_id",
      "PC1",
      "PC2"
    )
  ]
)

## -------------------------------------------------------------
# Membuat tabel validasi
pca_validation <- data.frame(
  Pemeriksaan = c(
    "Objek DESeqTransform berhasil dibentuk",
    "Dimensi matriks VST sesuai",
    "Identitas gen VST sesuai",
    "Identitas sampel VST sesuai",
    "Matriks VST tidak memiliki missing value",
    "Matriks VST bernilai finite",
    "Jumlah gen untuk PCA sesuai",
    "Gen terpilih memiliki variansi positif",
    "Dimensi input PCA sesuai",
    "Jumlah sampel hasil PCA sesuai",
    "Identitas sampel PCA sesuai",
    "Skor PC1 dan PC2 bernilai finite",
    "Total proporsi variansi sesuai",
    "Jumlah sampel QC sesuai",
    "Raw counts tidak berubah",
    "Size factor tidak berubah",
    "Formula desain utama tidak berubah",
    "Dispersi model utama belum dihitung"
  ),

  Hasil = c(
    inherits(vsd, "DESeqTransform"),

    identical(
      dim(vst_matrix),
      dim(counts_filtered)
    ),

    identical(
      rownames(vst_matrix),
      rownames(counts_filtered)
    ),

    identical(
      colnames(vst_matrix),
      colnames(counts_filtered)
    ),

    !anyNA(vst_matrix),

    all(is.finite(vst_matrix)),

    nrow(pca_matrix) == ntop,

    all(
      vst_gene_variance[top_variable_index] > 0
    ),

    identical(
      dim(pca_input),
      c(241L, 500L)
    ),

    nrow(pca_df) == ncol(dds),

    identical(
      pca_df$sample_id,
      colnames(dds)
    ),

    all(is.finite(pca_df$PC1)) &
      all(is.finite(pca_df$PC2)),

    isTRUE(
      all.equal(
        sum(pca_variance_percentage),
        100
      )
    ),

    sum(pca_df$qc_flagged) == 11,

    identical(
      counts(dds),
      counts_filtered
    ),

    identical(
      sizeFactors(dds),
      size_factors
    ),

    identical(
      design(dds),
      design_formula
    ),

    is.null(dispersions(dds))
  )
)

# Menambahkan status validasi
pca_validation$Status <- ifelse(
  pca_validation$Hasil,
  "Valid",
  "Tidak Valid"
)

# Menampilkan hasil
print(pca_validation)

# Menghitung jumlah pemeriksaan
table(pca_validation$Status)

# Memastikan seluruh validasi berhasil
stopifnot(
  all(pca_validation$Hasil)
)

## -------------------------------------------------------------
cat("=====================================\n")
cat("TRANSFORMASI VST DAN PEMERIKSAAN PCA\n")
cat("=====================================\n")

cat(
  "Jumlah gen hasil VST:",
  nrow(vst_matrix), "\n"
)

cat(
  "Jumlah sampel hasil VST:",
  ncol(vst_matrix), "\n"
)

cat(
  "Jumlah gen untuk PCA:",
  nrow(pca_matrix), "\n"
)

cat(
  "Jumlah sampel PCA:",
  nrow(pca_df), "\n"
)

cat(
  "Variansi PC1:",
  round(pc1_variance, 2), "%\n"
)

cat(
  "Variansi PC2:",
  round(pc2_variance, 2), "%\n"
)

cat(
  "Total variansi PC1 dan PC2:",
  round(pc1_variance + pc2_variance, 2),
  "%\n"
)

cat(
  "Jumlah sampel ditandai QC:",
  sum(pca_df$qc_flagged), "\n"
)

cat(
  "Jumlah sampel dipertahankan:",
  ncol(dds), "\n"
)

cat(
  "Jumlah validasi berhasil:",
  sum(pca_validation$Hasil),
  "dari",
  nrow(pca_validation), "\n"
)

cat("=====================================\n")
cat("Transformasi VST dan PCA berhasil.\n")
cat("=====================================\n")


## -------------------------------------------------------------
# Memeriksa dimensi objek
dim(dds)

# Memeriksa formula desain
design(dds)

# Memeriksa ketersediaan size factor
summary(sizeFactors(dds))

# Memeriksa status dispersi
is.null(dispersions(dds))

# Validasi kesiapan objek
stopifnot(
  inherits(dds, "DESeqDataSet"),

  identical(
    counts(dds),
    counts_filtered
  ),

  identical(
    design(dds),
    design_formula
  ),

  identical(
    sizeFactors(dds),
    size_factors
  ),

  all(is.finite(sizeFactors(dds))),

  all(sizeFactors(dds) > 0)
)

cat("Objek DESeqDataSet siap untuk estimasi dispersi.\n")

## ----estimasi-dispersi, message=TRUE--------------------------
# Mencatat waktu mulai estimasi
dispersion_start <- Sys.time()

# Melakukan estimasi dispersi
dds <- estimateDispersions(
  dds,
  fitType = "parametric",
  quiet = FALSE
)

# Mencatat waktu selesai
dispersion_end <- Sys.time()

# Menghitung durasi pengerjaan
dispersion_duration <- difftime(
  dispersion_end,
  dispersion_start,
  units = "mins"
)

print(dispersion_duration)

# Menampilkan objek setelah estimasi
print(dds)

## -------------------------------------------------------------
# Mengambil fungsi tren dispersi
dispersion_function <- dispersionFunction(dds)

# Memeriksa metode fitting aktual
actual_fit_type <- attr(
  dispersion_function,
  "fitType"
)

print(actual_fit_type)

# Menampilkan koefisien jika menggunakan parametric
if (identical(actual_fit_type, "parametric")) {

  dispersion_coefficients <- attr(
    dispersion_function,
    "coefficients"
  )

  print(dispersion_coefficients)

} else {

  cat(
    "Metode fitting aktual:",
    actual_fit_type,
    "\n"
  )
}

## -------------------------------------------------------------
# Mengambil estimasi dispersi akhir
final_dispersions <- dispersions(dds)

# Memeriksa jumlah nilai dispersi
length(final_dispersions)

# Menampilkan 10 nilai dispersi pertama
print(
  head(final_dispersions, 10)
)

# Menampilkan statistik deskriptif
summary(final_dispersions)

# Menghitung jumlah missing value
sum(is.na(final_dispersions))

# Menghitung jumlah nilai non-finite
sum(!is.finite(final_dispersions))

# Memeriksa nama kolom metadata gen
colnames(mcols(dds))

## -------------------------------------------------------------
# Membuat tabel estimasi dispersi
dispersion_df <- data.frame(
  gene_id = rownames(dds),

  gene_name = rowData(dds)$gene_name,

  gene_type = rowData(dds)$gene_type,

  base_mean = mcols(dds)$baseMean,

  gene_wise_dispersion =
    mcols(dds)$dispGeneEst,

  fitted_dispersion =
    mcols(dds)$dispFit,

  final_dispersion =
    dispersions(dds),

  dispersion_outlier =
    mcols(dds)$dispOutlier
)

# Menampilkan contoh hasil
print(
  head(dispersion_df, 10)
)

# Memeriksa dimensi
dim(dispersion_df)

# Memeriksa struktur tabel
str(dispersion_df)

## -------------------------------------------------------------
# Menentukan kolom dispersi
dispersion_columns <- c(
  "gene_wise_dispersion",
  "fitted_dispersion",
  "final_dispersion"
)

# Membuat ringkasan statistik
dispersion_summary <- sapply(
  dispersion_df[, dispersion_columns],
  summary
)

print(dispersion_summary)

# Membandingkan median setiap jenis dispersi
dispersion_medians <- data.frame(
  Tahapan = c(
    "Gene-wise dispersion",
    "Fitted dispersion",
    "Final dispersion"
  ),

  Median = c(
    median(
      dispersion_df$gene_wise_dispersion,
      na.rm = TRUE
    ),

    median(
      dispersion_df$fitted_dispersion,
      na.rm = TRUE
    ),

    median(
      dispersion_df$final_dispersion,
      na.rm = TRUE
    )
  )
)

print(dispersion_medians)

## -------------------------------------------------------------
# Menampilkan dispersion plot
plotDispEsts(
  dds,

  main = "Estimasi Dispersi DESeq2",

  genecol = "black",

  fitcol = "#E15759",

  finalcol = "#4E79A7"
)

## -------------------------------------------------------------
# Menentukan gen yang dapat dibandingkan
valid_shrinkage <- with(
  dispersion_df,

  is.finite(gene_wise_dispersion) &
    is.finite(fitted_dispersion) &
    is.finite(final_dispersion) &

    gene_wise_dispersion > 0 &
    fitted_dispersion > 0 &
    final_dispersion > 0 &

    !is.na(dispersion_outlier) &
    !dispersion_outlier
)

# Menghitung jarak sebelum shrinkage
distance_before <- abs(

  log(
    dispersion_df$gene_wise_dispersion[
      valid_shrinkage
    ]
  ) -

  log(
    dispersion_df$fitted_dispersion[
      valid_shrinkage
    ]
  )
)

# Menghitung jarak setelah shrinkage
distance_after <- abs(

  log(
    dispersion_df$final_dispersion[
      valid_shrinkage
    ]
  ) -

  log(
    dispersion_df$fitted_dispersion[
      valid_shrinkage
    ]
  )
)

# Membandingkan jarak terhadap tren
shrinkage_summary <- data.frame(
  Tahapan = c(
    "Sebelum shrinkage",
    "Sesudah shrinkage"
  ),

  Jumlah_Gen = sum(valid_shrinkage),

  Rata_Rata_Jarak = c(
    mean(distance_before),
    mean(distance_after)
  ),

  Median_Jarak = c(
    median(distance_before),
    median(distance_after)
  )
)

print(shrinkage_summary)

## -------------------------------------------------------------
# Menghitung distribusi status dispersion outlier
print(
  table(
    dispersion_df$dispersion_outlier,
    useNA = "ifany"
  )
)

# Menghitung jumlah gen outlier
n_dispersion_outliers <- sum(
  dispersion_df$dispersion_outlier,
  na.rm = TRUE
)

# Membuat ringkasan
dispersion_outlier_summary <- data.frame(
  Kategori = c(
    "Bukan dispersion outlier",
    "Dispersion outlier",
    "Status tidak tersedia"
  ),

  Jumlah = c(
    sum(
      !dispersion_df$dispersion_outlier,
      na.rm = TRUE
    ),

    n_dispersion_outliers,

    sum(
      is.na(dispersion_df$dispersion_outlier)
    )
  )
)

# Menghitung persentase
dispersion_outlier_summary$Persentase <- round(
  dispersion_outlier_summary$Jumlah /
    nrow(dds) * 100,
  2
)

print(dispersion_outlier_summary)

## -------------------------------------------------------------
# Mengambil dispersion outlier
dispersion_outlier_genes <- dispersion_df[
  which(
    dispersion_df$dispersion_outlier
  ),
]

# Mengurutkan berdasarkan dispersi akhir
dispersion_outlier_genes <-
  dispersion_outlier_genes[
    order(
      dispersion_outlier_genes$final_dispersion,
      decreasing = TRUE
    ),
  ]

# Menampilkan 10 gen teratas
print(
  head(dispersion_outlier_genes, 10)
)

## -------------------------------------------------------------
# Mengurutkan gen berdasarkan dispersi akhir
dispersion_ordered <- dispersion_df[
  order(
    dispersion_df$final_dispersion,
    decreasing = TRUE,
    na.last = NA
  ),
]

# Menampilkan 10 gen dengan dispersi tertinggi
top10_high_dispersion <- head(
  dispersion_ordered,
  10
)

print(top10_high_dispersion)

# Mengurutkan dari dispersi terendah
dispersion_ordered_low <- dispersion_df[
  order(
    dispersion_df$final_dispersion,
    decreasing = FALSE,
    na.last = NA
  ),
]

# Menampilkan 10 gen dengan dispersi terendah
top10_low_dispersion <- head(
  dispersion_ordered_low,
  10
)

print(top10_low_dispersion)

## -------------------------------------------------------------
# Membuat tabel validasi estimasi dispersi
dispersion_validation <- data.frame(
  Pemeriksaan = c(
    "Dimensi objek tidak berubah",
    "Jumlah dispersi sesuai jumlah gen",
    "Dispersi tidak memiliki missing value",
    "Dispersi bernilai finite",
    "Seluruh dispersi bernilai positif",
    "Estimasi dispersi individual tersedia",
    "Estimasi tren dispersi tersedia",
    "Metode fitting teridentifikasi",
    "Dimensi tabel dispersi sesuai",
    "Identitas dan urutan gen sesuai",
    "Raw counts tidak berubah",
    "Size factor tidak berubah",
    "Formula desain tidak berubah",
    "Identitas sampel tidak berubah",
    "Jumlah sampel yang dipertahankan sesuai"
  ),

  Hasil = c(
    identical(
      dim(dds),
      dim(counts_filtered)
    ),

    length(final_dispersions) == nrow(dds),

    !anyNA(final_dispersions),

    all(is.finite(final_dispersions)),

    all(final_dispersions > 0),

    length(mcols(dds)$dispGeneEst) ==
      nrow(dds),

    length(mcols(dds)$dispFit) ==
      nrow(dds),

    length(actual_fit_type) == 1 &&
      actual_fit_type %in% c(
        "parametric", "local", "mean"
      ),

    identical(
      dim(dispersion_df),
      c(52511L, 8L)
    ),

    identical(
      dispersion_df$gene_id,
      rownames(dds)
    ),

    identical(
      counts(dds),
      counts_filtered
    ),

    identical(
      sizeFactors(dds),
      size_factors
    ),

    identical(
      design(dds),
      design_formula
    ),

    identical(
      colnames(dds),
      rownames(model_metadata)
    ),

    ncol(dds) == 241
  )
)

# Menambahkan status validasi
dispersion_validation$Status <- ifelse(
  dispersion_validation$Hasil,
  "Valid",
  "Tidak Valid"
)

# Menampilkan hasil validasi
print(dispersion_validation)

# Menghitung jumlah pemeriksaan
print(
  table(dispersion_validation$Status)
)

# Memastikan seluruh pemeriksaan berhasil
stopifnot(
  all(dispersion_validation$Hasil)
)

## -------------------------------------------------------------
cat("=====================================\n")
cat("ESTIMASI DISPERSI DESEQ2\n")
cat("=====================================\n")

cat(
  "Metode estimasi:",
  "Empirical Bayes\n"
)

cat(
  "Metode fitting:",
  actual_fit_type, "\n"
)

cat(
  "Jumlah gen:",
  nrow(dds), "\n"
)

cat(
  "Jumlah sampel:",
  ncol(dds), "\n"
)

cat(
  "Jumlah estimasi dispersi:",
  length(final_dispersions), "\n"
)

cat(
  "Dispersi minimum:",
  format(
    min(final_dispersions),
    scientific = TRUE
  ),
  "\n"
)

cat(
  "Dispersi median:",
  round(median(final_dispersions), 6),
  "\n"
)

cat(
  "Dispersi maksimum:",
  round(max(final_dispersions), 6),
  "\n"
)

cat(
  "Jumlah dispersion outlier:",
  n_dispersion_outliers, "\n"
)

cat(
  "Jumlah validasi berhasil:",
  sum(dispersion_validation$Hasil),
  "dari",
  nrow(dispersion_validation), "\n"
)

cat("=====================================\n")
cat("Estimasi dispersi berhasil dilakukan.\n")
cat("Objek siap untuk pemodelan GLM dan uji Wald.\n")
cat("=====================================\n")


## -------------------------------------------------------------
# Memeriksa dimensi objek
dim(dds)

# Memeriksa formula desain
design(dds)

# Memeriksa size factor
summary(sizeFactors(dds))

# Memeriksa estimasi dispersi
summary(dispersions(dds))

# Validasi kesiapan objek
stopifnot(
  identical(counts(dds), counts_filtered),

  identical(design(dds), design_formula),

  identical(sizeFactors(dds), size_factors),

  identical(dispersions(dds), final_dispersions),

  length(dispersions(dds)) == nrow(dds),

  all(is.finite(dispersions(dds))),

  all(dispersions(dds) > 0),

  design_full_rank
)

cat("Objek DESeqDataSet siap untuk pemodelan GLM.\n")

## ----pemodelan-glm-wald, message=TRUE-------------------------
# Mencatat waktu mulai pemodelan
wald_start <- Sys.time()

# Menjalankan pemodelan GLM dan uji Wald
dds <- nbinomWaldTest(
  dds,

  betaPrior = FALSE,

  maxit = 100,

  useOptim = TRUE,

  useT = FALSE,

  quiet = FALSE
)

# Mencatat waktu selesai
wald_end <- Sys.time()

# Menghitung durasi pemodelan
wald_duration <- difftime(
  wald_end,
  wald_start,
  units = "mins"
)

print(wald_duration)

# Menampilkan objek hasil pemodelan
print(dds)

## -------------------------------------------------------------
# Memeriksa dimensi objek
dim(dds)

# Memeriksa komponen assay
assayNames(dds)

# Memeriksa formula desain
design(dds)

# Memeriksa nama kolom hasil pemodelan
colnames(mcols(dds))

# Memeriksa jenis pengujian statistik
attr(dds, "test")

## -------------------------------------------------------------
# Mengambil nama koefisien
coefficient_names <- resultsNames(dds)

print(coefficient_names)

# Menghitung jumlah koefisien
length(coefficient_names)

## -------------------------------------------------------------
# Mengambil seluruh koefisien regresi
model_coefficients <- coef(dds)

# Memeriksa dimensi matriks
dim(model_coefficients)

# Memeriksa nama kolom
colnames(model_coefficients)

# Menampilkan enam gen pertama
print(
  head(model_coefficients)
)

# Menampilkan ringkasan setiap koefisien
print(
  summary(model_coefficients)
)

## -------------------------------------------------------------
# Mengambil status konvergensi
beta_convergence <- mcols(dds)$betaConv

# Mengambil informasi iterasi
beta_iterations <- mcols(dds)$betaIter

# Menampilkan distribusi status konvergensi
print(
  table(
    beta_convergence,
    useNA = "ifany"
  )
)

# Membuat ringkasan konvergensi
convergence_summary <- data.frame(
  Kategori = c(
    "Model mencapai konvergensi",
    "Model tidak mencapai konvergensi",
    "Status tidak tersedia"
  ),

  Jumlah_Gen = c(
    sum(beta_convergence == TRUE, na.rm = TRUE),

    sum(beta_convergence == FALSE, na.rm = TRUE),

    sum(is.na(beta_convergence))
  )
)

# Menghitung persentase
convergence_summary$Persentase <- round(
  convergence_summary$Jumlah_Gen /
    nrow(dds) * 100,
  2
)

print(convergence_summary)

# Menampilkan ringkasan jumlah iterasi
summary(beta_iterations)

## -------------------------------------------------------------
# Membuat tabel informasi konvergensi
convergence_df <- data.frame(
  gene_id = rownames(dds),

  gene_name = rowData(dds)$gene_name,

  gene_type = rowData(dds)$gene_type,

  base_mean = mcols(dds)$baseMean,

  dispersion = dispersions(dds),

  beta_convergence = beta_convergence,

  beta_iterations = beta_iterations
)

# Mengambil gen dengan masalah konvergensi
nonconverged_genes <- convergence_df[
  is.na(convergence_df$beta_convergence) |
    !convergence_df$beta_convergence,
]

# Menghitung jumlah gen
nrow(nonconverged_genes)

# Menampilkan contoh gen
print(
  head(nonconverged_genes, 10)
)

## -------------------------------------------------------------
# Menentukan koefisien utama
condition_coefficient <- "condition_TNBC_vs_Normal"

# Memastikan koefisien tersedia
required_wald_columns <- c(
  condition_coefficient,

  paste0("SE_", condition_coefficient),

  paste0("WaldStatistic_", condition_coefficient),

  paste0("WaldPvalue_", condition_coefficient)
)

stopifnot(
  condition_coefficient %in% resultsNames(dds),

  all(
    required_wald_columns %in%
      colnames(mcols(dds))
  )
)

# Membuat tabel awal hasil uji Wald
wald_df <- data.frame(
  gene_id = rownames(dds),

  gene_name = rowData(dds)$gene_name,

  gene_type = rowData(dds)$gene_type,

  baseMean = mcols(dds)$baseMean,

  log2FoldChange =
    mcols(dds)[[condition_coefficient]],

  lfcSE =
    mcols(dds)[[
      paste0("SE_", condition_coefficient)
    ]],

  stat =
    mcols(dds)[[
      paste0("WaldStatistic_", condition_coefficient)
    ]],

  pvalue =
    mcols(dds)[[
      paste0("WaldPvalue_", condition_coefficient)
    ]],

  beta_convergence = beta_convergence
)

# Menampilkan 10 gen pertama
print(
  head(wald_df, 10)
)

# Memeriksa dimensi tabel
dim(wald_df)

# Memeriksa struktur data
str(wald_df)

## -------------------------------------------------------------
# Menentukan kolom statistik
wald_stat_columns <- c(
  "baseMean",
  "log2FoldChange",
  "lfcSE",
  "stat",
  "pvalue"
)

# Menampilkan statistik deskriptif
print(
  summary(
    wald_df[, wald_stat_columns]
  )
)

# Menghitung missing value setiap kolom
print(
  colSums(
    is.na(
      wald_df[, wald_stat_columns]
    )
  )
)

# Menghitung jumlah p-value yang tersedia
cat(
  "Jumlah p-value tersedia:",
  sum(!is.na(wald_df$pvalue)),
  "\n"
)

# Menghitung jumlah p-value kurang dari 0.05
cat(
  "Jumlah p-value kurang dari 0.05:",
  sum(wald_df$pvalue < alpha_threshold,
      na.rm = TRUE),
  "\n"
)

## -------------------------------------------------------------
# Menentukan gen dengan hasil statistik yang valid
valid_wald <- with(
  wald_df,

  !is.na(beta_convergence) &
    beta_convergence &

    is.finite(log2FoldChange) &

    is.finite(lfcSE) &
    lfcSE > 0 &

    is.finite(stat) &

    is.finite(pvalue)
)

# Memastikan terdapat gen yang dapat diperiksa
stopifnot(
  any(valid_wald)
)

# Mengambil gen pertama yang memenuhi kriteria
wald_example_index <- which(valid_wald)[1]

wald_example <- wald_df[
  wald_example_index,
]

# Menghitung statistik Wald secara manual
manual_wald_stat <-
  wald_example$log2FoldChange /
  wald_example$lfcSE

# Menghitung p-value dua arah secara manual
manual_wald_pvalue <- 2 * pnorm(
  abs(manual_wald_stat),
  lower.tail = FALSE
)

# Membuat tabel perbandingan
manual_wald_comparison <- data.frame(
  Gene_ID = wald_example$gene_id,

  Gene_Name = wald_example$gene_name,

  Log2FoldChange = wald_example$log2FoldChange,

  Standard_Error = wald_example$lfcSE,

  Wald_Manual = manual_wald_stat,

  Wald_DESeq2 = wald_example$stat,

  Pvalue_Manual = manual_wald_pvalue,

  Pvalue_DESeq2 = wald_example$pvalue
)

print(manual_wald_comparison)

# Memvalidasi statistik Wald
manual_stat_valid <- isTRUE(
  all.equal(
    manual_wald_stat,
    wald_example$stat,
    tolerance = 1e-8
  )
)

# Memvalidasi p-value
manual_pvalue_valid <- isTRUE(
  all.equal(
    manual_wald_pvalue,
    wald_example$pvalue,
    tolerance = 1e-8
  )
)

print(manual_stat_valid)
print(manual_pvalue_valid)

## -------------------------------------------------------------
# Mengambil jumlah sampel
m <- ncol(dds)

# Mengambil jumlah koefisien model
p <- ncol(design_matrix)

# Menghitung batas Cook's distance
cooks_cutoff <- qf(
  0.99,

  df1 = p,

  df2 = m - p
)

# Menampilkan informasi batas
cooks_cutoff_summary <- data.frame(
  Jumlah_Sampel = m,

  Jumlah_Koefisien = p,

  DF1 = p,

  DF2 = m - p,

  Cooks_Cutoff = cooks_cutoff
)

print(cooks_cutoff_summary)

## -------------------------------------------------------------
# Mengambil matriks Cook's distance
cooks_matrix <- assays(dds)[["cooks"]]

# Memeriksa dimensi
dim(cooks_matrix)

# Menampilkan contoh isi matriks
print(
  round(
    cooks_matrix[1:6, 1:6],
    4
  )
)

# Menampilkan statistik deskriptif
summary(
  as.vector(cooks_matrix)
)

# Memeriksa missing value
sum(is.na(cooks_matrix))

# Memeriksa nilai non-finite
sum(!is.finite(cooks_matrix))

## -------------------------------------------------------------
# Mengambil maximum Cook's distance dari DESeq2
max_cooks <- mcols(dds)$maxCooks

# Menandai gen yang melebihi batas
cooks_gene_flag <- !is.na(max_cooks) &
  max_cooks > cooks_cutoff

# Membuat ringkasan
cooks_gene_summary <- data.frame(
  Kategori = c(
    "Tidak melebihi batas",
    "Melebihi batas Cook's distance",
    "Status tidak tersedia"
  ),

  Jumlah_Gen = c(
    sum(
      max_cooks <= cooks_cutoff,
      na.rm = TRUE
    ),

    sum(cooks_gene_flag),

    sum(is.na(max_cooks))
  )
)

cooks_gene_summary$Persentase <- round(
  cooks_gene_summary$Jumlah_Gen /
    nrow(dds) * 100,
  2
)

print(cooks_gene_summary)

# Membuat tabel Cook's distance per gen
cooks_gene_df <- data.frame(
  gene_id = rownames(dds),

  gene_name = rowData(dds)$gene_name,

  baseMean = mcols(dds)$baseMean,

  max_cooks = max_cooks,

  cooks_flag = cooks_gene_flag
)

# Mengambil gen yang ditandai
cooks_flagged_genes <- cooks_gene_df[
  cooks_gene_df$cooks_flag,
]

# Mengurutkan berdasarkan Cook's distance
cooks_flagged_genes <- cooks_flagged_genes[
  order(
    cooks_flagged_genes$max_cooks,
    decreasing = TRUE
  ),
]

# Menampilkan 10 gen teratas
print(
  head(cooks_flagged_genes, 10)
)

## -------------------------------------------------------------
# Menghitung jumlah nilai Cook's distance
# yang melebihi batas pada setiap sampel
cooks_count_per_sample <- colSums(
  cooks_matrix > cooks_cutoff,
  na.rm = TRUE
)

# Menghitung median Cook's distance setiap sampel
cooks_median_per_sample <- apply(
  cooks_matrix,
  2,
  median,
  na.rm = TRUE
)

# Memastikan urutan sampel sesuai
stopifnot(
  identical(
    colnames(cooks_matrix),
    pca_df$sample_id
  )
)

# Membuat tabel evaluasi per sampel
cooks_sample_df <- data.frame(
  sample_id = colnames(dds),

  condition = dds$condition,

  workflow_group = dds$workflow_group,

  median_cooks =
    as.numeric(cooks_median_per_sample),

  n_high_cooks =
    as.integer(cooks_count_per_sample),

  qc_flagged = pca_df$qc_flagged
)

# Menampilkan contoh tabel
print(
  head(cooks_sample_df)
)

# Menampilkan ringkasan jumlah high Cook's distance
summary(cooks_sample_df$n_high_cooks)

# Mengurutkan sampel
cooks_sample_ordered <- cooks_sample_df[
  order(
    cooks_sample_df$n_high_cooks,
    decreasing = TRUE
  ),
]

# Menampilkan 15 sampel dengan jumlah tertinggi
print(
  head(cooks_sample_ordered, 15)
)

## -------------------------------------------------------------
# Membuat salinan data untuk visualisasi
cooks_plot_df <- cooks_sample_df

# Menggunakan transformasi log10
# Penambahan konstanta kecil untuk mengantisipasi nilai nol
cooks_plot_df$log_median_cooks <- log10(
  cooks_plot_df$median_cooks + 1e-8
)

# Mengatur warna kondisi
condition_colors <- c(
  Normal = "#4E79A7",
  TNBC = "#E15759"
)

# Membuat boxplot
boxplot(
  log_median_cooks ~ condition,
  data = cooks_plot_df,

  main = "Distribusi Median Cook's Distance per Sampel",

  xlab = "Kondisi Sampel",
  ylab = "Median Cook's Distance (Skala Log10)",

  col = condition_colors,
  border = "gray30",
  
  ylim = extendrange(
    cooks_plot_df$log_median_cooks,
    f = 0.08
  ),
  
  outline = FALSE,
  yaxt = "n"
)

# Menambahkan label sumbu Y dalam nilai asli
axis_values <- c(
  0, 0.00001, 0.0001, 0.0005,
  0.001, 0.005, 0.01, 0.05, 0.1
)

axis(
  side = 2,
  at = log10(axis_values + 1e-8),
  labels = format(
    axis_values,
    scientific = FALSE,
    trim = TRUE
  ),
  las = 1
)

# Menampilkan titik setiap sampel
set.seed(123)

stripchart(
  log_median_cooks ~ condition,
  data = cooks_plot_df,

  vertical = TRUE,
  method = "jitter",
  jitter = 0.12,

  pch = 16,
  cex = 0.75,
  col = adjustcolor("gray25", alpha.f = 0.35),

  add = TRUE
)

# Menandai sampel Workflow_2
workflow2_cooks <- cooks_plot_df[
  cooks_plot_df$workflow_group == "Workflow_2",
]

points(
  x = rep(2, nrow(workflow2_cooks)),
  y = workflow2_cooks$log_median_cooks,

  pch = 24,
  bg = "#F28E2B",
  col = "black",

  cex = 1.5,
  lwd = 1.2
)

# Menambahkan legenda
legend(
  "topleft",
  legend = "Workflow_2",
  pch = 24,
  pt.bg = "#F28E2B",
  col = "black",
  pt.cex = 1.5,
  bty = "n"
)

## -------------------------------------------------------------
# Mengambil 15 sampel dengan jumlah tertinggi
top_cooks_samples <- head(
  cooks_sample_ordered,
  15
)

# Membalik urutan untuk horizontal barplot
top_cooks_plot <- top_cooks_samples[
  nrow(top_cooks_samples):1,
]

# Menentukan warna berdasarkan kondisi
condition_colors <- c(
  Normal = "#4E79A7",
  TNBC = "#E15759"
)

# Menambahkan simbol pada sampel hasil QC
plot_labels <- ifelse(
  top_cooks_plot$qc_flagged,

  paste0(
    top_cooks_plot$sample_id,
    " *"
  ),

  top_cooks_plot$sample_id
)

# Menyesuaikan margin grafik
old_par <- par(
  mar = c(5, 12, 5, 3)
)

# Membuat horizontal barplot
bar_positions <- barplot(
  top_cooks_plot$n_high_cooks,

  names.arg = plot_labels,

  horiz = TRUE,

  las = 1,

  col = condition_colors[
    as.character(
      top_cooks_plot$condition
    )
  ],

  border = NA,

  xlim = c(
    0,
    max(1, max(top_cooks_plot$n_high_cooks) * 1.25)
  ),

  main = "15 Sampel dengan High Cook's Distance Terbanyak",

  xlab = "Jumlah Gen Melebihi Batas Cook's Distance",

  cex.names = 0.85
)

# Menambahkan label jumlah
text(
  x = top_cooks_plot$n_high_cooks,

  y = bar_positions,

  labels = top_cooks_plot$n_high_cooks,

  pos = 4,

  cex = 0.85
)

# Menambahkan legenda
legend(
  "topright",

  legend = c("Normal", "TNBC"),

  fill = condition_colors,

  border = NA,

  bty = "n"
)

# Menambahkan keterangan simbol QC
mtext(
  "* Sampel yang sebelumnya ditandai dalam QC",

  side = 3,

  line = 0.4,

  cex = 0.8
)

# Mengembalikan pengaturan grafik
par(old_par)

## -------------------------------------------------------------
# Mengambil sampel yang sebelumnya ditandai
cooks_qc_samples <- cooks_sample_df[
  cooks_sample_df$qc_flagged,
]

# Mengurutkan berdasarkan jumlah high Cook's distance
cooks_qc_samples <- cooks_qc_samples[
  order(
    cooks_qc_samples$n_high_cooks,
    decreasing = TRUE
  ),
]

# Menampilkan hasil pemeriksaan
print(cooks_qc_samples)

# Memastikan jumlah sampel
nrow(cooks_qc_samples)

## -------------------------------------------------------------
# Memeriksa sampel dengan normalized count tertinggi
print(
  cooks_sample_df[
    cooks_sample_df$sample_id ==
      "TCGA-GI-A2C8-11A",
  ]
)

# Memeriksa tiga sampel Workflow_2
print(
  cooks_sample_df[
    cooks_sample_df$workflow_group ==
      "Workflow_2",
  ]
)

## -------------------------------------------------------------
# Membuat tabel validasi
wald_validation <- data.frame(
  Pemeriksaan = c(
    "Dimensi objek tidak berubah",

    "Jumlah koefisien sesuai desain",

    "Koefisien utama tersedia",

    "Dimensi matriks koefisien sesuai",

    "Dimensi tabel Wald sesuai",

    "Status konvergensi tersedia",

    "Terdapat hasil Wald yang valid",

    "P-value tersedia berada pada rentang 0 sampai 1",

    "Standard error pada hasil valid positif",

    "Perhitungan manual statistik Wald sesuai",

    "Perhitungan manual p-value sesuai",

    "Dimensi matriks Cook's distance sesuai",

    "Identitas gen Cook's distance sesuai",

    "Identitas sampel Cook's distance sesuai",

    "Maximum Cook's distance tersedia per gen",

    "Raw counts tidak berubah",

    "Size factor tidak berubah",

    "Dispersi tidak berubah",

    "Formula desain tidak berubah",

    "Jumlah sampel tetap 241"
  ),

  Hasil = c(
    identical(
      dim(dds),
      dim(counts_filtered)
    ),

    length(coefficient_names) ==
      ncol(design_matrix),

    condition_coefficient %in%
      coefficient_names,

    identical(
      dim(model_coefficients),
      c(52511L, 3L)
    ),

    identical(
      dim(wald_df),
      c(52511L, 9L)
    ),

    length(beta_convergence) == nrow(dds),

    any(valid_wald),

    all(
      is.finite(
        wald_df$pvalue[!is.na(wald_df$pvalue)]
      ) &
      wald_df$pvalue[!is.na(wald_df$pvalue)] >= 0 &
      wald_df$pvalue[!is.na(wald_df$pvalue)] <= 1
    ),

    all(wald_df$lfcSE[valid_wald] > 0),

    manual_stat_valid,

    manual_pvalue_valid,

    identical(
      dim(cooks_matrix),
      dim(counts_filtered)
    ),

    identical(
      rownames(cooks_matrix),
      rownames(counts_filtered)
    ),

    identical(
      colnames(cooks_matrix),
      colnames(counts_filtered)
    ),

    length(max_cooks) == nrow(dds),

    identical(
      counts(dds),
      counts_filtered
    ),

    identical(
      sizeFactors(dds),
      size_factors
    ),

    identical(
      dispersions(dds),
      final_dispersions
    ),

    identical(
      design(dds),
      design_formula
    ),

    ncol(dds) == 241
  )
)

# Menambahkan status validasi
wald_validation$Status <- ifelse(
  wald_validation$Hasil,
  "Valid",
  "Tidak Valid"
)

# Menampilkan hasil
print(wald_validation)

# Menghitung jumlah validasi
print(
  table(wald_validation$Status)
)

# Memastikan validasi dasar terpenuhi
stopifnot(
  all(wald_validation$Hasil)
)

## -------------------------------------------------------------
cat("=====================================\n")
cat("PEMODELAN GLM DAN UJI WALD\n")
cat("=====================================\n")

cat(
  "Formula desain:",
  deparse(design(dds)), "\n"
)

cat(
  "Jumlah gen:",
  nrow(dds), "\n"
)

cat(
  "Jumlah sampel:",
  ncol(dds), "\n"
)

cat(
  "Jumlah koefisien:",
  length(coefficient_names), "\n"
)

cat(
  "Gen mencapai konvergensi:",
  sum(beta_convergence == TRUE,
      na.rm = TRUE), "\n"
)

cat(
  "Gen tidak mencapai konvergensi:",
  sum(beta_convergence == FALSE,
      na.rm = TRUE), "\n"
)

cat(
  "Gen dengan status konvergensi NA:",
  sum(is.na(beta_convergence)), "\n"
)

cat(
  "Jumlah hasil Wald valid:",
  sum(valid_wald), "\n"
)

cat(
  "Jumlah p-value tersedia:",
  sum(!is.na(wald_df$pvalue)), "\n"
)

cat(
  "Batas Cook's distance:",
  round(cooks_cutoff, 4), "\n"
)

cat(
  "Jumlah gen ditandai Cook's distance:",
  sum(cooks_gene_flag), "\n"
)

cat(
  "Jumlah validasi berhasil:",
  sum(wald_validation$Hasil),
  "dari",
  nrow(wald_validation), "\n"
)

cat("=====================================\n")
cat("Pemodelan GLM dan uji Wald selesai.\n")
cat("Evaluasi diagnostik diperlukan sebelum ekstraksi hasil.\n")
cat("=====================================\n")


## -------------------------------------------------------------
# Memeriksa koefisien yang tersedia
resultsNames(dds)

# Memeriksa jenis pengujian
attr(dds, "test")

# Memeriksa arah perbandingan
print(contrast_condition)

# Memeriksa kesiapan hasil pemodelan
stopifnot(
  all(wald_validation$Hasil),

  all(mcols(dds)$betaConv),

  identical(
    attr(dds, "test"),
    "Wald"
  ),

  condition_coefficient %in%
    resultsNames(dds),

  identical(
    design(dds),
    design_formula
  ),

  identical(
    counts(dds),
    counts_filtered
  )
)

cat("Hasil pemodelan siap untuk ekstraksi DESeq2.\n")

## -------------------------------------------------------------
# Mengekstrak hasil analisis utama
res <- results(
  dds,

  contrast = contrast_condition,

  alpha = alpha_threshold,

  lfcThreshold = 0,

  pAdjustMethod = "BH",

  independentFiltering = TRUE,

  cooksCutoff = cooks_cutoff
)

# Menampilkan objek hasil
print(res)

# Memeriksa kelas objek
class(res)

# Memeriksa dimensi
dim(res)

# Menampilkan nama kolom
colnames(res)

## -------------------------------------------------------------
# Menampilkan 10 gen pertama
print(
  head(res, 10)
)

# Menampilkan penjelasan kolom hasil
print(
  mcols(res)
)

# Menampilkan statistik deskriptif
print(
  summary(as.data.frame(res))
)

# Menampilkan ringkasan resmi DESeq2
summary(
  res,
  alpha = alpha_threshold
)

## -------------------------------------------------------------
# Ekstraksi hasil tanpa independent filtering
res_no_if <- results(
  dds,

  contrast = contrast_condition,

  alpha = alpha_threshold,

  lfcThreshold = 0,

  pAdjustMethod = "BH",

  independentFiltering = FALSE,

  cooksCutoff = cooks_cutoff
)

# Menampilkan ringkasan
summary(
  res_no_if,
  alpha = alpha_threshold
)

## -------------------------------------------------------------
# Ekstraksi hasil tanpa Cook's filtering
# dan independent filtering
res_no_filters <- results(
  dds,

  contrast = contrast_condition,

  alpha = alpha_threshold,

  lfcThreshold = 0,

  pAdjustMethod = "BH",

  independentFiltering = FALSE,

  cooksCutoff = FALSE
)

# Menampilkan ringkasan
summary(
  res_no_filters,
  alpha = alpha_threshold
)

## -------------------------------------------------------------
# Fungsi untuk meringkas hasil ekstraksi
summarize_results <- function(result_object) {

  c(
    Total_Gen = nrow(result_object),

    Pvalue_Tersedia =
      sum(!is.na(result_object$pvalue)),

    Pvalue_NA =
      sum(is.na(result_object$pvalue)),

    Padj_Tersedia =
      sum(!is.na(result_object$padj)),

    Padj_NA =
      sum(is.na(result_object$padj)),

    Pvalue_Kurang_005 =
      sum(
        result_object$pvalue < alpha_threshold,
        na.rm = TRUE
      ),

    Padj_Kurang_005 =
      sum(
        result_object$padj < alpha_threshold,
        na.rm = TRUE
      )
  )
}

# Membuat tabel perbandingan
filter_comparison <- data.frame(
  Parameter = names(
    summarize_results(res)
  ),

  Hasil_Utama = as.numeric(
    summarize_results(res)
  ),

  Tanpa_Independent_Filtering = as.numeric(
    summarize_results(res_no_if)
  ),

  Tanpa_Kedua_Filter = as.numeric(
    summarize_results(res_no_filters)
  )
)

print(filter_comparison)

## -------------------------------------------------------------
# Memastikan identitas dan urutan gen sama
stopifnot(
  identical(
    rownames(res),
    rownames(res_no_if)
  ),

  identical(
    rownames(res),
    rownames(res_no_filters)
  )
)

# Mengidentifikasi penyaringan Cook's distance
cooks_filtered <-
  !is.na(res_no_filters$pvalue) &
  is.na(res_no_if$pvalue)

# Mengidentifikasi independent filtering
independent_filtered <-
  !is.na(res_no_if$padj) &
  is.na(res$padj) &
  !is.na(res$pvalue)

# Mengidentifikasi gen dengan padj tersedia
adjusted_available <- !is.na(res$padj)

# Mengidentifikasi kemungkinan status lainnya
other_unavailable <-
  !adjusted_available &
  !cooks_filtered &
  !independent_filtered

# Membuat ringkasan status gen
filtering_result_summary <- data.frame(
  Kategori = c(
    "Adjusted p-value tersedia",
    "Disaring Cook's distance",
    "Disaring independent filtering",
    "Hasil tidak tersedia karena alasan lain"
  ),

  Jumlah_Gen = c(
    sum(adjusted_available),
    sum(cooks_filtered),
    sum(independent_filtered),
    sum(other_unavailable)
  )
)

# Menghitung persentase
filtering_result_summary$Persentase <- round(
  filtering_result_summary$Jumlah_Gen /
    nrow(res) * 100,
  2
)

print(filtering_result_summary)

## -------------------------------------------------------------
# Membandingkan hasil pemeriksaan Cook's distance
cooks_filter_comparison <- data.frame(
  Pemeriksaan = c(
    "Maximum Cook's distance melebihi batas",
    "P-value disaring oleh results()"
  ),

  Jumlah_Gen = c(
    sum(cooks_gene_flag),
    sum(cooks_filtered)
  )
)

print(cooks_filter_comparison)

# Memeriksa kesesuaian status gen
print(
  table(
    Maximum_Cooks_Flag = cooks_gene_flag,
    Results_Filtered = cooks_filtered
  )
)

## -------------------------------------------------------------
# Mengambil metadata hasil DESeq2
res_metadata <- metadata(res)

# Mengambil ambang independent filtering
independent_filter_threshold <- as.numeric(
  res_metadata$filterThreshold
)

# Mengambil kuantil yang digunakan
independent_filter_quantile <- as.numeric(
  res_metadata$filterTheta
)

# Membuat ringkasan
independent_filter_summary <- data.frame(
  Parameter = c(
    "Ambang baseMean",
    "Kuantil penyaringan",
    "Target FDR"
  ),

  Nilai = c(
    independent_filter_threshold,
    independent_filter_quantile,
    alpha_threshold
  )
)

print(independent_filter_summary)

# Menghitung jumlah gen di bawah ambang
sum(
  res$baseMean <
    independent_filter_threshold
)

# Menghitung jumlah gen yang benar-benar
# terkena independent filtering
sum(independent_filtered)

## -------------------------------------------------------------
# Menentukan status setiap gen
result_filter_status <- rep(
  "Alasan lainnya",
  nrow(res)
)

result_filter_status[adjusted_available] <-
  "Padj tersedia"

result_filter_status[cooks_filtered] <-
  "Cook's distance"

result_filter_status[independent_filtered] <-
  "Independent filtering"

# Membandingkan baseMean
by(
  res$baseMean,
  result_filter_status,
  summary
)

## -------------------------------------------------------------
# Mengambil data evaluasi independent filtering
filter_rejections <- res_metadata$filterNumRej

# Membuat grafik
plot(
  filter_rejections$theta * 100,
  filter_rejections$numRej,

  type = "b",
  pch = 16,
  cex = 0.7,

  col = "#4E79A7",
  lwd = 1.5,

  main = "Evaluasi Independent Filtering DESeq2",

  xlab = "Kuantil Penyaringan Base Mean (%)",

  ylab = "Jumlah Gen dengan Padj < 0,05"
)

# Menambahkan garis tren
if (!is.null(res_metadata$lo.fit)) {

  lines(
    res_metadata$lo.fit$x * 100,
    res_metadata$lo.fit$y,

    col = "#E15759",
    lwd = 2
  )
}

# Menampilkan kuantil yang dipilih
abline(
  v = independent_filter_quantile * 100,

  col = "#59A14F",
  lty = 2,
  lwd = 2
)

# Menambahkan legenda
legend(
  "bottomleft",

  legend = c(
    "Jumlah gen signifikan",
    "Garis tren",
    "Kuantil yang dipilih"
  ),

  col = c(
    "#4E79A7",
    "#E15759",
    "#59A14F"
  ),

  lty = c(1, 1, 2),

  pch = c(16, NA, NA),

  lwd = 2,

  bty = "n",
  cex = 0.85
)

## -------------------------------------------------------------
# Mengambil p-value yang tersedia
valid_pvalue_no_if <- !is.na(
  res_no_if$pvalue
)

# Membuat vektor adjusted p-value
manual_padj_no_if <- rep(
  NA_real_,
  nrow(res_no_if)
)

# Melakukan koreksi BH
manual_padj_no_if[valid_pvalue_no_if] <-
  p.adjust(
    res_no_if$pvalue[valid_pvalue_no_if],
    method = "BH"
  )

# Membandingkan dengan DESeq2
bh_no_if_valid <- isTRUE(
  all.equal(
    manual_padj_no_if,
    res_no_if$padj,
    tolerance = 1e-8
  )
)

print(bh_no_if_valid)

## -------------------------------------------------------------
# Menentukan gen yang lolos independent filtering
# dan memiliki p-value
eligible_bh <- !is.na(res$pvalue) &
  res$baseMean >= independent_filter_threshold

# Membuat vektor hasil koreksi
manual_padj <- rep(
  NA_real_,
  nrow(res)
)

# Menghitung adjusted p-value
manual_padj[eligible_bh] <- p.adjust(
  res$pvalue[eligible_bh],
  method = "BH"
)

# Membandingkan hasil dengan DESeq2
bh_main_valid <- isTRUE(
  all.equal(
    manual_padj,
    res$padj,
    tolerance = 1e-8
  )
)

print(bh_main_valid)

# Membandingkan jumlah gen dalam koreksi
bh_validation_summary <- data.frame(
  Pemeriksaan = c(
    "Jumlah gen dalam koreksi BH",
    "Jumlah gen dengan padj tersedia"
  ),

  Jumlah = c(
    sum(eligible_bh),
    sum(!is.na(res$padj))
  )
)

print(bh_validation_summary)

## -------------------------------------------------------------
# Mengambil 10 gen dengan adjusted p-value terkecil
bh_example_index <- head(
  order(
    res$padj,
    na.last = NA
  ),
  10
)

# Membuat tabel perbandingan
bh_comparison <- data.frame(
  Gene_ID = rownames(res)[bh_example_index],

  Gene_Name =
    rowData(dds)$gene_name[bh_example_index],

  Pvalue =
    res$pvalue[bh_example_index],

  Padj_Manual =
    manual_padj[bh_example_index],

  Padj_DESeq2 =
    res$padj[bh_example_index]
)

print(bh_comparison)

## -------------------------------------------------------------
# Mengurutkan hasil
res_ordered <- res[
  order(
    res$padj,
    na.last = TRUE
  ),
]

# Menampilkan 10 hasil pertama
print(
  head(res_ordered, 10)
)

# Memeriksa dimensi
dim(res_ordered)

# Mengubah hasil menjadi data.frame
res_df <- as.data.frame(res)

# Memeriksa dimensi tabel
dim(res_df)

## -------------------------------------------------------------
# Menentukan gen yang signifikan secara statistik
fdr_significant <- !is.na(res$padj) &
  res$padj < alpha_threshold

# Membuat ringkasan
fdr_summary <- data.frame(
  Kategori = c(
    "Signifikan berdasarkan FDR",
    "Tidak signifikan berdasarkan FDR",
    "Adjusted p-value tidak tersedia"
  ),

  Jumlah_Gen = c(
    sum(fdr_significant),

    sum(
      !is.na(res$padj) &
        res$padj >= alpha_threshold
    ),

    sum(is.na(res$padj))
  )
)

# Menghitung persentase
fdr_summary$Persentase <- round(
  fdr_summary$Jumlah_Gen /
    nrow(res) * 100,
  2
)

print(fdr_summary)

## -------------------------------------------------------------
# Membuat ringkasan sebelum dan sesudah FDR
significance_comparison <- data.frame(
  Tahapan = c(
    "P-value Wald sebelum penyaringan",
    "P-value setelah Cook's filtering",
    "Adjusted p-value setelah koreksi FDR"
  ),

  Jumlah_Gen = c(
    sum(
      wald_df$pvalue < alpha_threshold,
      na.rm = TRUE
    ),

    sum(
      res$pvalue < alpha_threshold,
      na.rm = TRUE
    ),

    sum(fdr_significant)
  )
)

print(significance_comparison)

## -------------------------------------------------------------
# Mengambil jumlah gen
filter_counts <- filtering_result_summary$Jumlah_Gen

# Menentukan label
filter_labels <- c(
  "Padj tersedia",
  "Cook's distance",
  "Independent filtering",
  "Alasan lainnya"
)

# Membuat barplot horizontal
old_par <- par(
  mar = c(5, 12, 4, 3)
)

bar_positions <- barplot(
  rev(filter_counts),

  names.arg = rev(filter_labels),

  horiz = TRUE,
  las = 1,

  col = rev(
    c(
      "#4E79A7",
      "#E15759",
      "#F28E2B",
      "#A0A0A0"
    )
  ),

  border = NA,

  xlim = c(
    0,
    max(filter_counts) * 1.35
  ),

  main = "Status Hasil Ekstraksi DESeq2",

  xlab = "Jumlah Gen"
)

# Menambahkan label jumlah dan persentase
text(
  x = rev(filter_counts),

  y = bar_positions,

  labels = paste0(
    format(
      rev(filter_counts),
      big.mark = ".",
      decimal.mark = ",",
      scientific = FALSE,
      trim = TRUE
    ),

    " (",

    formatC(
      rev(filtering_result_summary$Persentase),
      format = "f",
      digits = 2,
      decimal.mark = ","
    ),

    "%)"
  ),

  pos = 4,
  cex = 0.85
)

par(old_par)

## -------------------------------------------------------------
# Membuat tabel validasi
results_validation <- data.frame(
  Pemeriksaan = c(
    "Objek DESeqResults berhasil dibentuk",
    "Dimensi hasil sesuai",
    "Enam kolom hasil tersedia",
    "Identitas gen sesuai",
    "Base mean seluruh gen positif",
    "Log2FoldChange bernilai finite",
    "Standard error bernilai positif",
    "P-value tersedia berada pada rentang 0 sampai 1",
    "Padj tersedia berada pada rentang 0 sampai 1",
    "Tidak ada padj tersedia ketika p-value NA",
    "Validasi BH tanpa independent filtering",
    "Validasi BH hasil utama",
    "Jumlah status penyaringan sesuai",
    "Jumlah status signifikansi sesuai",
    "P-value tidak berubah akibat independent filtering",
    "Raw counts tidak berubah",
    "Size factor tidak berubah",
    "Dispersi tidak berubah",
    "Formula desain tidak berubah",
    "Jumlah sampel tetap 241"
  ),

  Hasil = c(
    inherits(res, "DESeqResults"),

    identical(
      dim(res),
      c(52511L, 6L)
    ),

    identical(
      colnames(res),
      c(
        "baseMean",
        "log2FoldChange",
        "lfcSE",
        "stat",
        "pvalue",
        "padj"
      )
    ),

    identical(
      rownames(res),
      rownames(dds)
    ),

    all(res$baseMean > 0),

    all(is.finite(res$log2FoldChange)),

    all(
      is.finite(res$lfcSE) &
        res$lfcSE > 0
    ),

    all(
      res$pvalue[!is.na(res$pvalue)] >= 0 &
      res$pvalue[!is.na(res$pvalue)] <= 1
    ),

    all(
      res$padj[!is.na(res$padj)] >= 0 &
      res$padj[!is.na(res$padj)] <= 1
    ),

    !any(
      is.na(res$pvalue) &
        !is.na(res$padj)
    ),

    bh_no_if_valid,

    bh_main_valid,

    sum(
      filtering_result_summary$Jumlah_Gen
    ) == nrow(res),

    sum(
      fdr_summary$Jumlah_Gen
    ) == nrow(res),

    identical(
      res$pvalue,
      res_no_if$pvalue
    ),

    identical(
      counts(dds),
      counts_filtered
    ),

    identical(
      sizeFactors(dds),
      size_factors
    ),

    identical(
      dispersions(dds),
      final_dispersions
    ),

    identical(
      design(dds),
      design_formula
    ),

    ncol(dds) == 241
  )
)

# Menambahkan status validasi
results_validation$Status <- ifelse(
  results_validation$Hasil,
  "Valid",
  "Tidak Valid"
)

# Menampilkan hasil
print(results_validation)

# Menghitung jumlah validasi
print(
  table(results_validation$Status)
)

# Memastikan seluruh validasi terpenuhi
stopifnot(
  all(results_validation$Hasil)
)

## -------------------------------------------------------------
cat("=====================================\n")
cat("EKSTRAKSI HASIL DESEQ2 DAN KOREKSI FDR\n")
cat("=====================================\n")

cat(
  "Perbandingan: TNBC terhadap Normal\n"
)

cat(
  "Formula desain:",
  deparse(design(dds)), "\n"
)

cat(
  "Metode koreksi: Benjamini-Hochberg\n"
)

cat(
  "Target FDR:",
  alpha_threshold, "\n"
)

cat(
  "Jumlah gen:",
  nrow(res), "\n"
)

cat(
  "Gen dengan p-value awal < 0.05:",
  sum(wald_df$pvalue < alpha_threshold,
      na.rm = TRUE), "\n"
)

cat(
  "Gen disaring Cook's distance:",
  sum(cooks_filtered), "\n"
)

cat(
  "Gen disaring independent filtering:",
  sum(independent_filtered), "\n"
)

cat(
  "Ambang baseMean:",
  independent_filter_threshold, "\n"
)

cat(
  "Gen dengan adjusted p-value tersedia:",
  sum(adjusted_available), "\n"
)

cat(
  "Gen dengan adjusted p-value < 0.05:",
  sum(fdr_significant), "\n"
)

cat(
  "Gen dengan adjusted p-value NA:",
  sum(is.na(res$padj)), "\n"
)

cat(
  "Jumlah validasi berhasil:",
  sum(results_validation$Hasil),
  "dari",
  nrow(results_validation), "\n"
)

cat("=====================================\n")
cat("Ekstraksi hasil dan koreksi FDR selesai.\n")
cat("=====================================\n")


## -------------------------------------------------------------
# Mengubah hasil DESeq2 menjadi data.frame
deg_results <- as.data.frame(res)

# Menambahkan ID gen
deg_results$gene_id <- rownames(deg_results)

# Menentukan kategori awal
deg_results$regulation <- "Not Significant"

# Menentukan gen upregulated
deg_results$regulation[
  !is.na(deg_results$padj) &
    deg_results$padj < alpha_threshold &
    deg_results$log2FoldChange >= lfc_threshold
] <- "Upregulated"

# Menentukan gen downregulated
deg_results$regulation[
  !is.na(deg_results$padj) &
    deg_results$padj < alpha_threshold &
    deg_results$log2FoldChange <= -lfc_threshold
] <- "Downregulated"

# Menentukan gen dengan padj tidak tersedia
deg_results$regulation[
  is.na(deg_results$padj)
] <- "Not Available"

# Mengatur urutan kategori
deg_results$regulation <- factor(
  deg_results$regulation,
  levels = c(
    "Upregulated",
    "Downregulated",
    "Not Significant",
    "Not Available"
  )
)

# Menampilkan contoh hasil
print(head(deg_results, 10))

# Memeriksa dimensi
dim(deg_results)

## -------------------------------------------------------------
# Menghitung jumlah gen berdasarkan kategori
deg_counts <- table(deg_results$regulation)

print(deg_counts)

# Membuat tabel ringkasan
deg_summary <- data.frame(
  Kategori = names(deg_counts),
  Jumlah_Gen = as.integer(deg_counts)
)

# Menghitung persentase
deg_summary$Persentase <- round(
  deg_summary$Jumlah_Gen /
    nrow(deg_results) * 100,
  2
)

print(deg_summary)

## -------------------------------------------------------------
# Mengambil seluruh gen diferensial
deg_significant <- deg_results[
  deg_results$regulation %in%
    c("Upregulated", "Downregulated"),
]

# Mengurutkan berdasarkan adjusted p-value
deg_significant <- deg_significant[
  order(deg_significant$padj),
]

# Mengambil gen upregulated
deg_up <- deg_significant[
  deg_significant$regulation == "Upregulated",
]

# Mengambil gen downregulated
deg_down <- deg_significant[
  deg_significant$regulation == "Downregulated",
]

# Menghitung jumlah gen
cat("Total DEG:", nrow(deg_significant), "\n")
cat("Upregulated:", nrow(deg_up), "\n")
cat("Downregulated:", nrow(deg_down), "\n")

# Menampilkan 10 gen diferensial teratas
print(head(deg_significant, 10))

## -------------------------------------------------------------
# Membuat ringkasan seleksi DEG
deg_selection_summary <- data.frame(
  Kategori = c(
    "Signifikan berdasarkan FDR",
    "Memenuhi kedua kriteria DEG",
    "Signifikan FDR tetapi tidak memenuhi batas log2FC"
  ),

  Jumlah_Gen = c(
    sum(fdr_significant),
    nrow(deg_significant),
    sum(fdr_significant) - nrow(deg_significant)
  )
)

print(deg_selection_summary)

## -------------------------------------------------------------
# Memastikan hasil seleksi sesuai kriteria
stopifnot(
  nrow(deg_results) == nrow(res),

  sum(deg_counts) == nrow(res),

  all(deg_significant$padj < alpha_threshold),

  all(abs(deg_significant$log2FoldChange) >=
        lfc_threshold),

  all(deg_up$log2FoldChange >= lfc_threshold),

  all(deg_down$log2FoldChange <= -lfc_threshold),

  nrow(deg_significant) ==
    nrow(deg_up) + nrow(deg_down)
)

cat("Seluruh validasi seleksi DEG berhasil.\n")

## -------------------------------------------------------------
cat("=====================================\n")
cat("IDENTIFIKASI GEN DIFERENSIAL\n")
cat("=====================================\n")

cat("Total gen:", nrow(deg_results), "\n")

cat("Kriteria padj: < 0.05\n")
cat("Kriteria absolut log2FC: >= 1\n")

cat("Total DEG:", nrow(deg_significant), "\n")
cat("Upregulated:", nrow(deg_up), "\n")
cat("Downregulated:", nrow(deg_down), "\n")

cat(
  "Persentase DEG:",
  round(
    nrow(deg_significant) /
      nrow(deg_results) * 100,
    2
  ),
  "%\n"
)

cat("=====================================\n")
cat("Identifikasi gen diferensial selesai.\n")


## -------------------------------------------------------------
# Menampilkan contoh anotasi gen
print(head(gene_annotation_filtered))

# Memeriksa dimensi
dim(gene_annotation_filtered)

# Memeriksa nama kolom
colnames(gene_annotation_filtered)

# Memastikan tidak terdapat duplikasi ID gen
sum(duplicated(gene_annotation_filtered$gene_id))

## -------------------------------------------------------------
# Mencocokkan ID gen
annotation_index <- match(
  deg_results$gene_id,
  gene_annotation_filtered$gene_id
)

# Memastikan seluruh ID gen ditemukan
stopifnot(
  !anyNA(annotation_index)
)

# Membuat salinan hasil DEG
deg_annotated <- deg_results

# Menambahkan nama gen
deg_annotated$gene_name <-
  gene_annotation_filtered$gene_name[
    annotation_index
  ]

# Menambahkan jenis gen
deg_annotated$gene_type <-
  gene_annotation_filtered$gene_type[
    annotation_index
  ]

# Mengatur urutan kolom
deg_annotated <- deg_annotated[
  , c(
    "gene_id",
    "gene_name",
    "gene_type",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj",
    "regulation"
  )
]

# Menampilkan contoh hasil
print(head(deg_annotated, 10))

# Memeriksa dimensi
dim(deg_annotated)

## -------------------------------------------------------------
# Mengambil seluruh gen diferensial
deg_significant_annotated <- deg_annotated[
  deg_annotated$regulation %in%
    c("Upregulated", "Downregulated"),
]

# Mengurutkan berdasarkan adjusted p-value
deg_significant_annotated <-
  deg_significant_annotated[
    order(deg_significant_annotated$padj),
  ]

# Mengambil gen upregulated
deg_up_annotated <- deg_significant_annotated[
  deg_significant_annotated$regulation ==
    "Upregulated",
]

# Mengambil gen downregulated
deg_down_annotated <- deg_significant_annotated[
  deg_significant_annotated$regulation ==
    "Downregulated",
]

# Memeriksa dimensi
dim(deg_significant_annotated)
dim(deg_up_annotated)
dim(deg_down_annotated)

## -------------------------------------------------------------
# Menampilkan 10 gen diferensial teratas
print(
  head(
    deg_significant_annotated[
      , c(
        "gene_id",
        "gene_name",
        "gene_type",
        "log2FoldChange",
        "padj",
        "regulation"
      )
    ],
    10
  )
)

## -------------------------------------------------------------
# Memastikan hasil integrasi sesuai
stopifnot(
  # Jumlah gen tidak berubah
  nrow(deg_annotated) == nrow(deg_results),

  # Tidak terdapat duplikasi ID gen
  !anyDuplicated(deg_annotated$gene_id),

  # Identitas dan urutan gen tidak berubah
  identical(
    deg_annotated$gene_id,
    deg_results$gene_id
  ),

  # Seluruh nama gen tersedia
  !anyNA(deg_annotated$gene_name),

  # Seluruh jenis gen tersedia
  !anyNA(deg_annotated$gene_type),

  # Hasil statistik dan kategori tidak berubah
  identical(
    deg_annotated[, names(deg_results)],
    deg_results
  ),

  # Jumlah DEG tidak berubah
  nrow(deg_significant_annotated) ==
    nrow(deg_significant),

  # Jumlah upregulated tidak berubah
  nrow(deg_up_annotated) == nrow(deg_up),

  # Jumlah downregulated tidak berubah
  nrow(deg_down_annotated) == nrow(deg_down)
)

cat("Seluruh validasi integrasi anotasi berhasil.\n")

## -------------------------------------------------------------
cat("=====================================\n")
cat("INTEGRASI ANOTASI GEN\n")
cat("=====================================\n")

cat(
  "Total gen:",
  nrow(deg_annotated), "\n"
)

cat(
  "Gen berhasil memperoleh anotasi:",
  sum(!is.na(deg_annotated$gene_name) &
        !is.na(deg_annotated$gene_type)),
  "\n"
)

cat(
  "Total DEG:",
  nrow(deg_significant_annotated), "\n"
)

cat(
  "Upregulated:",
  nrow(deg_up_annotated), "\n"
)

cat(
  "Downregulated:",
  nrow(deg_down_annotated), "\n"
)

cat("=====================================\n")
cat("Integrasi anotasi gen berhasil.\n")
cat("=====================================\n")


## -------------------------------------------------------------
# Mengurutkan gen berdasarkan adjusted p-value
deg_significant_annotated <-
  deg_significant_annotated[
    order(deg_significant_annotated$padj),
  ]

# Mengambil 20 gen teratas
top20_genes <- head(
  deg_significant_annotated,
  20
)

# Menambahkan peringkat
top20_genes$rank <- seq_len(
  nrow(top20_genes)
)

# Mengatur urutan kolom
top20_genes <- top20_genes[
  , c(
    "rank",
    "gene_id",
    "gene_name",
    "gene_type",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj",
    "regulation"
  )
]

# Memeriksa dimensi
dim(top20_genes)

# Menampilkan hasil seleksi
print(top20_genes)

## -------------------------------------------------------------
# Menampilkan ringkasan kandidat gen teratas
print(
  top20_genes[
    , c(
      "rank",
      "gene_name",
      "gene_type",
      "log2FoldChange",
      "padj",
      "regulation"
    )
  ],
  row.names = FALSE
)

# Menghitung kategori ekspresi
print(
  table(top20_genes$regulation)
)

# Menghitung jenis gen
print(
  table(top20_genes$gene_type)
)

## -------------------------------------------------------------
# Membuat folder hasil DESeq2
dir.create(
  "results/deseq2",
  recursive = TRUE,
  showWarnings = FALSE
)

# Menyimpan 20 gen diferensial teratas
write.csv(
  top20_genes,
  file = "results/deseq2/top20_TNBC_DGE.csv",
  row.names = FALSE
)

# Memeriksa keberadaan file
file.exists(
  "results/deseq2/top20_TNBC_DGE.csv"
)

## -------------------------------------------------------------
# Memastikan hasil seleksi sesuai kriteria
stopifnot(
  nrow(top20_genes) == 20,

  !anyDuplicated(top20_genes$gene_id),

  all(top20_genes$padj < alpha_threshold),

  all(abs(top20_genes$log2FoldChange) >=
        lfc_threshold),

  !is.unsorted(top20_genes$padj),

  file.exists(
    "results/deseq2/top20_TNBC_DGE.csv"
  )
)

cat("Seleksi 20 gen teratas berhasil.\n")
cat("Seluruh gen memenuhi kriteria DEG.\n")
cat("File top20_TNBC_DGE.csv berhasil disimpan.\n")


## -------------------------------------------------------------
# Membuat tabel validasi akhir
final_deseq_validation <- data.frame(
  Pemeriksaan = c(
    "Dimensi count matrix sesuai",
    "Jumlah sampel Normal sesuai",
    "Jumlah sampel TNBC sesuai",
    "Identitas sampel sesuai metadata",
    "Seluruh model mencapai konvergensi",
    "Jumlah hasil DESeq2 sesuai",
    "Jumlah gen teranotasi sesuai",
    "Tidak terdapat duplikasi ID gen",
    "Jumlah kategori gen sesuai",
    "Jumlah DEG sesuai",
    "Seluruh DEG memenuhi kriteria padj",
    "Seluruh DEG memenuhi kriteria log2FC",
    "Jumlah upregulated dan downregulated sesuai",
    "Jumlah kandidat gen teratas sesuai",
    "File top20 berhasil disimpan"
  ),

  Hasil = c(
    identical(
      dim(dds),
      dim(counts_filtered)
    ),

    sum(dds$condition == "Normal") == 101,

    sum(dds$condition == "TNBC") == 140,

    identical(
      colnames(dds),
      rownames(model_metadata)
    ),

    all(mcols(dds)$betaConv),

    nrow(res) == nrow(dds),

    nrow(deg_annotated) == nrow(dds),

    !anyDuplicated(deg_annotated$gene_id),

    sum(table(deg_annotated$regulation)) ==
      nrow(dds),

    nrow(deg_significant_annotated) == 12467,

    all(
      deg_significant_annotated$padj <
        alpha_threshold
    ),

    all(
      abs(deg_significant_annotated$log2FoldChange) >=
        lfc_threshold
    ),

    nrow(deg_up_annotated) +
      nrow(deg_down_annotated) ==
      nrow(deg_significant_annotated),

    nrow(top20_genes) == 20,

    file.exists(
      "results/deseq2/top20_TNBC_DGE.csv"
    )
  )
)

# Menambahkan status validasi
final_deseq_validation$Status <- ifelse(
  final_deseq_validation$Hasil,
  "Valid",
  "Tidak Valid"
)

# Menampilkan hasil validasi
print(final_deseq_validation)

# Menghitung jumlah validasi
print(table(final_deseq_validation$Status))

# Memastikan seluruh validasi berhasil
stopifnot(
  all(final_deseq_validation$Hasil)
)

cat("Seluruh validasi akhir DESeq2 berhasil.\n")

## -------------------------------------------------------------
# Membuat ringkasan hasil analisis
deseq_summary <- data.frame(
  Parameter = c(
    "Jumlah gen yang dianalisis",
    "Jumlah sampel",
    "Jumlah sampel Normal",
    "Jumlah sampel TNBC",
    "Gen signifikan berdasarkan FDR",
    "Total gen diferensial",
    "Gen upregulated",
    "Gen downregulated",
    "Gen tidak memenuhi kriteria DEG",
    "Gen dengan padj tidak tersedia",
    "Jumlah kandidat gen teratas"
  ),

  Jumlah = c(
    nrow(dds),
    ncol(dds),
    sum(dds$condition == "Normal"),
    sum(dds$condition == "TNBC"),
    sum(fdr_significant),
    nrow(deg_significant_annotated),
    nrow(deg_up_annotated),
    nrow(deg_down_annotated),
    sum(deg_annotated$regulation == "Not Significant"),
    sum(deg_annotated$regulation == "Not Available"),
    nrow(top20_genes)
  )
)

print(deseq_summary)

## -------------------------------------------------------------
cat("=====================================\n")
cat("VALIDASI AKHIR ANALISIS DESEQ2\n")
cat("=====================================\n")

cat("Dataset: TCGA-BRCA\n")
cat("Perbandingan: TNBC terhadap Normal\n")

cat(
  "Formula desain:",
  deparse(design(dds)), "\n"
)

cat(
  "Jumlah gen:",
  nrow(dds), "\n"
)

cat(
  "Jumlah sampel:",
  ncol(dds), "\n"
)

cat(
  "Total DEG:",
  nrow(deg_significant_annotated), "\n"
)

cat(
  "Validasi berhasil:",
  sum(final_deseq_validation$Hasil),
  "dari",
  nrow(final_deseq_validation), "\n"
)

cat("=====================================\n")
cat("Hasil analisis siap disimpan.\n")
cat("=====================================\n")


## -------------------------------------------------------------
# Membuat direktori penyimpanan
dir.create(
  "results/deseq2",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "processed_data",
  recursive = TRUE,
  showWarnings = FALSE
)

## -------------------------------------------------------------
# Menyimpan seluruh hasil DESeq2 dengan anotasi
write.csv(
  deg_annotated,
  "results/deseq2/deseq2_all_results.csv",
  row.names = FALSE
)

# Menyimpan seluruh gen diferensial
write.csv(
  deg_significant_annotated,
  "results/deseq2/significant_DEGs.csv",
  row.names = FALSE
)

# Menyimpan gen upregulated
write.csv(
  deg_up_annotated,
  "results/deseq2/upregulated_genes.csv",
  row.names = FALSE
)

# Menyimpan gen downregulated
write.csv(
  deg_down_annotated,
  "results/deseq2/downregulated_genes.csv",
  row.names = FALSE
)

# Menyimpan ringkasan hasil DESeq2
write.csv(
  deseq_summary,
  "results/deseq2/deseq2_summary.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi akhir
write.csv(
  final_deseq_validation,
  "results/deseq2/final_validation.csv",
  row.names = FALSE
)

## -------------------------------------------------------------
# Menyimpan objek DESeqDataSet hasil pemodelan
saveRDS(
  dds,
  "processed_data/dds_final.rds",
  compress = "gzip"
)

# Menyimpan seluruh hasil DESeq2 dengan anotasi
saveRDS(
  deg_annotated,
  "processed_data/deseq2_results.rds",
  compress = "gzip"
)

# Menyimpan daftar gen diferensial
saveRDS(
  deg_significant_annotated,
  "processed_data/significant_DEGs.rds",
  compress = "gzip"
)

# Menyimpan 20 kandidat gen teratas
saveRDS(
  top20_genes,
  "processed_data/top20_genes.rds",
  compress = "gzip"
)

# Menyimpan matriks hasil transformasi VST
saveRDS(
  vst_matrix,
  "processed_data/vst_matrix.rds",
  compress = "gzip"
)

# Menyimpan hasil PCA
saveRDS(
  pca_df,
  "processed_data/pca_results.rds",
  compress = "gzip"
)

# Menyimpan persentase variansi PCA
saveRDS(
  pca_variance_percentage,
  "processed_data/pca_variance.rds",
  compress = "gzip"
)

# Menyimpan metadata sesuai desain model
saveRDS(
  model_metadata,
  "processed_data/model_metadata.rds",
  compress = "gzip"
)

## -------------------------------------------------------------
# Menyimpan informasi versi R dan package
writeLines(
  capture.output(sessionInfo()),
  "results/deseq2/session_info.txt"
)

## -------------------------------------------------------------
# Mendefinisikan daftar file hasil
saved_files <- c(
  "results/deseq2/deseq2_all_results.csv",
  "results/deseq2/significant_DEGs.csv",
  "results/deseq2/upregulated_genes.csv",
  "results/deseq2/downregulated_genes.csv",
  "results/deseq2/top20_TNBC_DGE.csv",
  "results/deseq2/deseq2_summary.csv",
  "results/deseq2/final_validation.csv",
  "results/deseq2/session_info.txt",

  "processed_data/dds_final.rds",
  "processed_data/deseq2_results.rds",
  "processed_data/significant_DEGs.rds",
  "processed_data/top20_genes.rds",
  "processed_data/vst_matrix.rds",
  "processed_data/pca_results.rds",
  "processed_data/pca_variance.rds",
  "processed_data/model_metadata.rds"
)

# Membuat tabel pemeriksaan file
saved_files_summary <- data.frame(
  Nama_File = basename(saved_files),

  Folder = dirname(saved_files),

  Ukuran_MB = round(
    file.info(saved_files)$size / 1024^2,
    4
  ),

  Tersedia = file.exists(saved_files)
)

print(saved_files_summary)

# Memastikan seluruh file berhasil disimpan
stopifnot(
  all(file.exists(saved_files)),
  all(file.info(saved_files)$size > 0)
)

cat("Seluruh file berhasil disimpan.\n")

## -------------------------------------------------------------
# Memvalidasi hasil penyimpanan RDS
stopifnot(
  identical(
    readRDS("processed_data/deseq2_results.rds"),
    deg_annotated
  ),

  identical(
    readRDS("processed_data/top20_genes.rds"),
    top20_genes
  ),

  identical(
    readRDS("processed_data/vst_matrix.rds"),
    vst_matrix
  ),

  identical(
    readRDS("processed_data/pca_results.rds"),
    pca_df
  ),

  identical(
    readRDS("processed_data/pca_variance.rds"),
    pca_variance_percentage
  ),

  identical(
    readRDS("processed_data/model_metadata.rds"),
    model_metadata
  )
)

cat("Validasi penyimpanan RDS berhasil.\n")

## -------------------------------------------------------------
cat("=====================================\n")
cat("ANALISIS EKSPRESI GEN DIFERENSIAL\n")
cat("=====================================\n")

cat("Dataset: TCGA-BRCA\n")
cat("Perbandingan: TNBC terhadap Normal\n")
cat("Metode: DESeq2\n")

cat(
  "Formula desain:",
  deparse(design(dds)), "\n"
)

cat("Jumlah gen:", nrow(dds), "\n")
cat("Jumlah sampel:", ncol(dds), "\n")

cat(
  "Total DEG:",
  nrow(deg_significant_annotated), "\n"
)

cat(
  "Upregulated:",
  nrow(deg_up_annotated), "\n"
)

cat(
  "Downregulated:",
  nrow(deg_down_annotated), "\n"
)

cat(
  "Kandidat gen teratas:",
  nrow(top20_genes), "\n"
)

cat(
  "File berhasil disimpan:",
  sum(file.exists(saved_files)),
  "dari",
  length(saved_files), "\n"
)

cat("=====================================\n")
cat("TAHAP 3 SELESAI\n")
cat("Hasil siap digunakan untuk visualisasi.\n")
cat("=====================================\n")

