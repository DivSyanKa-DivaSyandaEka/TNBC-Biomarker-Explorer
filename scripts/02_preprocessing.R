## ----setup, include=FALSE-------------------------------------
knitr::opts_chunk$set(
  echo = TRUE,
  message = FALSE,
  warning = TRUE,
  error = FALSE
)


## -------------------------------------------------------------
# Memeriksa lokasi kerja
getwd()

# Memeriksa file hasil tahap 1
list.files("processed_data")

## -------------------------------------------------------------
# Menentukan file yang dibutuhkan
required_files <- c(
  "processed_data/counts_matrix.rds",
  "processed_data/sample_metadata.rds",
  "processed_data/gene_annotation.rds"
)

# Memeriksa ketersediaan file
data.frame(
  File = required_files,
  Tersedia = file.exists(required_files)
)

# Memastikan seluruh file tersedia
stopifnot(
  all(file.exists(required_files))
)

## -------------------------------------------------------------
# Membaca raw count matrix
counts_mat <- readRDS(
  "processed_data/counts_matrix.rds"
)

# Membaca metadata sampel
metadata <- readRDS(
  "processed_data/sample_metadata.rds"
)

# Membaca anotasi gen
gene_annotation <- readRDS(
  "processed_data/gene_annotation.rds"
)

## -------------------------------------------------------------
# Memeriksa dimensi raw count matrix
dim(counts_mat)

# Memeriksa dimensi metadata sampel
dim(metadata)

# Memeriksa dimensi anotasi gen
dim(gene_annotation)

## -------------------------------------------------------------
# Melihat contoh raw count matrix
counts_mat[1:6, 1:6]

# Melihat contoh metadata
head(metadata)

# Melihat contoh anotasi gen
head(gene_annotation)

# Memeriksa tipe data count matrix
typeof(counts_mat)

# Memeriksa distribusi kelas
table(metadata$condition)

# Memeriksa kelompok referensi
levels(metadata$condition)

## -------------------------------------------------------------
# Memeriksa kesesuaian identitas sampel
identical(
  colnames(counts_mat),
  rownames(metadata)
)

# Memeriksa kesesuaian identitas gen
identical(
  rownames(counts_mat),
  gene_annotation$gene_id
)

## -------------------------------------------------------------
# Validasi awal dataset
stopifnot(
  is.matrix(counts_mat),
  is.integer(counts_mat),

  nrow(counts_mat) == 60660,
  ncol(counts_mat) == 241,

  ncol(counts_mat) == nrow(metadata),
  nrow(counts_mat) == nrow(gene_annotation),

  identical(
    colnames(counts_mat),
    rownames(metadata)
  ),

  identical(
    rownames(counts_mat),
    gene_annotation$gene_id
  ),

  !anyNA(counts_mat),
  all(counts_mat >= 0),

  !anyNA(metadata$condition),
  identical(
    levels(metadata$condition),
    c("Normal", "TNBC")
  ),

  sum(metadata$condition == "TNBC") == 140,
  sum(metadata$condition == "Normal") == 101
)

cat("Dataset berhasil dimuat dan seluruh validasi awal terpenuhi.\n")


## -------------------------------------------------------------
# Menghitung jumlah sampel setiap kelompok
class_counts <- table(metadata$condition)

# Menghitung persentase setiap kelompok
class_distribution <- data.frame(
  Condition = names(class_counts),
  Jumlah = as.integer(class_counts),
  Persentase = round(
    as.numeric(prop.table(class_counts)) * 100,
    2
  )
)

print(class_distribution)

## -------------------------------------------------------------
barplot(
  class_counts,
  main = "Distribusi Sampel TNBC dan Normal",
  xlab = "Kondisi Jaringan",
  ylab = "Jumlah Sampel",
  col = c("#4E79A7", "#E15759"),
  ylim = c(0, max(class_counts) * 1.2)
)

## -------------------------------------------------------------
# Menghitung jumlah gen berdasarkan jenisnya
gene_type_counts <- sort(
  table(
    gene_annotation$gene_type,
    useNA = "ifany"
  ),
  decreasing = TRUE
)

# Membuat tabel distribusi jenis gen
gene_type_distribution <- data.frame(
  Gene_Type = names(gene_type_counts),
  Jumlah = as.integer(gene_type_counts),
  Persentase = round(
    as.numeric(prop.table(gene_type_counts)) * 100,
    2
  )
)

print(gene_type_distribution)

# Memeriksa total gen
sum(gene_type_counts)

## -------------------------------------------------------------
# Memeriksa missing value setiap atribut anotasi
colSums(is.na(gene_annotation))

# Memeriksa nama gen kosong
sum(
  trimws(gene_annotation$gene_name) == "",
  na.rm = TRUE
)

# Memeriksa jenis gen kosong
sum(
  trimws(gene_annotation$gene_type) == "",
  na.rm = TRUE
)

# Memeriksa duplikasi nama gen
sum(duplicated(gene_annotation$gene_name))

# Memeriksa duplikasi ID gen
sum(duplicated(gene_annotation$gene_id))

## -------------------------------------------------------------
# Ringkasan statistik seluruh nilai raw counts
summary(as.vector(counts_mat))

# Menghitung jumlah nilai dalam matriks
length(counts_mat)

# Memeriksa ukuran objek dalam memori
format(
  object.size(counts_mat),
  units = "MB"
)


## -------------------------------------------------------------
# Menghitung total raw counts setiap sampel
library_sizes <- colSums(counts_mat)

# Membuat tabel library size
library_size_df <- data.frame(
  sample_id = metadata$sample_id,
  patient_id = metadata$patient_id,
  condition = metadata$condition,
  library_size = as.numeric(library_sizes)
)

# Melihat enam sampel pertama
print(head(library_size_df))

# Memeriksa dimensi tabel
dim(library_size_df)

## -------------------------------------------------------------
# Ringkasan library size seluruh sampel
summary(library_sizes)

# Menghitung standar deviasi
sd(library_sizes)

# Menghitung rasio maksimum terhadap minimum
round(
  max(library_sizes) / min(library_sizes),
  2
)

## -------------------------------------------------------------
# Ringkasan library size berdasarkan kelompok
by(
  library_size_df$library_size,
  library_size_df$condition,
  summary
)

## -------------------------------------------------------------
# Mengurutkan library size dari yang terkecil
library_size_ordered <- library_size_df[
  order(library_size_df$library_size),
]

# Lima sampel dengan library size terendah
print(head(library_size_ordered, 5))

# Lima sampel dengan library size tertinggi
print(tail(library_size_ordered, 5))

## -------------------------------------------------------------
# Membuat boxplot library size
boxplot(
  library_size / 1e6 ~ condition,
  data = library_size_df,
  main = "Distribusi Library Size Berdasarkan Kondisi",
  xlab = "Kondisi Jaringan",
  ylab = "Total Counts (Juta)",
  col = c("#4E79A7", "#E15759")
)

## -------------------------------------------------------------
# Menentukan warna berdasarkan kondisi
sample_colors <- ifelse(
  library_size_ordered$condition == "TNBC",
  "#E15759",
  "#4E79A7"
)

# Membuat plot library size
plot(
  seq_len(nrow(library_size_ordered)),
  library_size_ordered$library_size / 1e6,
  col = sample_colors,
  pch = 16,
  main = "Library Size Seluruh Sampel",
  xlab = "Sampel (Diurutkan Berdasarkan Library Size)",
  ylab = "Total Counts (Juta)"
)

# Menambahkan garis median
abline(
  h = median(library_sizes) / 1e6,
  col = "gray40",
  lty = 2
)

# Menambahkan legenda
legend(
  "topleft",
  legend = c("Normal", "TNBC", "Median"),
  col = c("#4E79A7", "#E15759", "gray40"),
  pch = c(16, 16, NA),
  lty = c(NA, NA, 2),
  bty = "n"
)


## -------------------------------------------------------------
# Membuat kolom penanda potensi outlier
library_size_df$potential_outlier <- FALSE

# Memeriksa outlier pada masing-masing kelompok
for (group in levels(library_size_df$condition)) {

  # Mengambil indeks sampel berdasarkan kelompok
  idx <- which(
    library_size_df$condition == group
  )

  # Mengambil library size kelompok
  group_values <- library_size_df$library_size[idx]

  # Mengidentifikasi outlier berdasarkan IQR
  outlier_values <- boxplot.stats(
    group_values,
    coef = 1.5
  )$out

  # Memberikan penanda pada sampel outlier
  library_size_df$potential_outlier[idx] <-
    group_values %in% outlier_values
}

# Menghitung jumlah potensi outlier
table(library_size_df$potential_outlier)

# Memeriksa distribusi berdasarkan kondisi
table(
  library_size_df$condition,
  library_size_df$potential_outlier
)

# Menampilkan identitas sampel yang terindikasi
print(
  library_size_df[
    library_size_df$potential_outlier,
  ]
)


## -------------------------------------------------------------
# Menghitung jumlah gen dengan count lebih dari nol
detected_genes <- colSums(counts_mat > 0)

# Membuat tabel jumlah gen yang terdeteksi
detected_genes_df <- data.frame(
  sample_id = metadata$sample_id,
  patient_id = metadata$patient_id,
  condition = metadata$condition,
  detected_genes = as.integer(detected_genes),

  percentage_detected = round(
    detected_genes / nrow(counts_mat) * 100,
    2
  )
)

# Menampilkan enam sampel pertama
print(head(detected_genes_df))

# Memeriksa dimensi tabel
dim(detected_genes_df)

## -------------------------------------------------------------
# Ringkasan jumlah gen yang terdeteksi
summary(detected_genes)

# Ringkasan persentase gen yang terdeteksi
summary(detected_genes_df$percentage_detected)

# Menghitung standar deviasi
sd(detected_genes)

## -------------------------------------------------------------
# Ringkasan jumlah gen terdeteksi berdasarkan kondisi
by(
  detected_genes_df$detected_genes,
  detected_genes_df$condition,
  summary
)

## -------------------------------------------------------------
# Mengurutkan berdasarkan jumlah gen terdeteksi
detected_genes_ordered <- detected_genes_df[
  order(detected_genes_df$detected_genes),
]

# Lima sampel dengan jumlah gen terdeteksi terendah
print(head(detected_genes_ordered, 5))

# Lima sampel dengan jumlah gen terdeteksi tertinggi
print(tail(detected_genes_ordered, 5))

## -------------------------------------------------------------
boxplot(
  detected_genes ~ condition,
  data = detected_genes_df,
  main = "Distribusi Jumlah Gen yang Terdeteksi",
  xlab = "Kondisi Jaringan",
  ylab = "Jumlah Gen Terdeteksi",
  col = c("#4E79A7", "#E15759")
)

## -------------------------------------------------------------
# Memastikan urutan sampel sesuai
stopifnot(
  identical(
    library_size_df$sample_id,
    detected_genes_df$sample_id
  )
)

# Menggabungkan informasi QC
sample_qc <- data.frame(
  sample_id = metadata$sample_id,
  patient_id = metadata$patient_id,
  condition = metadata$condition,
  library_size = as.numeric(library_sizes),
  detected_genes = as.integer(detected_genes),
  percentage_detected =
    detected_genes_df$percentage_detected
)

# Melihat contoh hasil
print(head(sample_qc))

# Menghitung korelasi Spearman
cor(
  sample_qc$library_size,
  sample_qc$detected_genes,
  method = "spearman"
)

## -------------------------------------------------------------
# Menentukan warna berdasarkan kondisi
qc_colors <- ifelse(
  sample_qc$condition == "TNBC",
  "#E15759",
  "#4E79A7"
)

# Visualisasi hubungan library size dan gen terdeteksi
plot(
  sample_qc$library_size / 1e6,
  sample_qc$detected_genes,
  col = qc_colors,
  pch = 16,
  main = "Library Size vs Jumlah Gen Terdeteksi",
  xlab = "Library Size (Juta Counts)",
  ylab = "Jumlah Gen Terdeteksi"
)

legend(
  "topleft",
  legend = c("Normal", "TNBC"),
  col = c("#4E79A7", "#E15759"),
  pch = 16,
  bty = "n"
)

## -------------------------------------------------------------
# Membuat kolom penanda potensi outlier
detected_genes_df$potential_outlier <- FALSE

# Memeriksa outlier pada masing-masing kelompok
for (group in levels(detected_genes_df$condition)) {

  # Mengambil indeks sampel berdasarkan kelompok
  idx <- which(
    detected_genes_df$condition == group
  )

  # Mengambil jumlah gen terdeteksi pada kelompok
  group_values <-
    detected_genes_df$detected_genes[idx]

  # Mengidentifikasi outlier berdasarkan IQR
  outlier_values <- boxplot.stats(
    group_values,
    coef = 1.5
  )$out

  # Memberikan penanda pada sampel outlier
  detected_genes_df$potential_outlier[idx] <-
    group_values %in% outlier_values
}

# Menghitung jumlah potensi outlier
table(detected_genes_df$potential_outlier)

# Memeriksa distribusi berdasarkan kondisi
table(
  detected_genes_df$condition,
  detected_genes_df$potential_outlier
)

# Menampilkan identitas sampel yang terindikasi
print(
  detected_genes_df[
    detected_genes_df$potential_outlier,
  ]
)

## -------------------------------------------------------------
# Menambahkan hasil pemeriksaan outlier
sample_qc$library_size_outlier <-
  library_size_df$potential_outlier

sample_qc$detected_genes_outlier <-
  detected_genes_df$potential_outlier

# Menampilkan contoh tabel QC
print(head(sample_qc))

# Memeriksa dimensi tabel
dim(sample_qc)

# Membandingkan hasil kedua pemeriksaan
table(
  Library_Size = sample_qc$library_size_outlier,
  Detected_Genes = sample_qc$detected_genes_outlier
)

## -------------------------------------------------------------
# Menampilkan seluruh sampel yang terindikasi outlier
qc_flagged_samples <- sample_qc[
  sample_qc$library_size_outlier |
    sample_qc$detected_genes_outlier,
]

print(qc_flagged_samples)

# Menghitung jumlah sampel yang terindikasi
nrow(qc_flagged_samples)


## -------------------------------------------------------------
# Menghitung jumlah seluruh nilai count
total_counts_entries <- length(counts_mat)

# Menghitung jumlah nilai nol
zero_counts <- sum(counts_mat == 0)

# Menghitung jumlah nilai lebih dari nol
nonzero_counts <- sum(counts_mat > 0)

# Membuat tabel distribusi nilai count
count_distribution <- data.frame(
  Kategori = c("Count = 0", "Count > 0"),
  Jumlah = c(zero_counts, nonzero_counts),
  Persentase = round(
    c(zero_counts, nonzero_counts) /
      total_counts_entries * 100,
    2
  )
)

print(count_distribution)

## -------------------------------------------------------------
# Transformasi log10 untuk visualisasi
log_counts <- log10(as.vector(counts_mat) + 1)

# Membuat histogram
hist(
  log_counts,
  breaks = 50,
  main = "Distribusi Raw Counts",
  xlab = "Log10(Raw Counts + 1)",
  ylab = "Frekuensi",
  col = "#4E79A7",
  border = "white"
)

## -------------------------------------------------------------
# Menghitung total count setiap gen
gene_total_counts <- rowSums(counts_mat)

# Ringkasan total count setiap gen
summary(gene_total_counts)

# Menghitung gen yang tidak terdeteksi
# pada seluruh sampel
all_zero_genes <- sum(gene_total_counts == 0)

# Menghitung gen dengan total count 1 sampai 9
low_count_genes <- sum(
  gene_total_counts > 0 &
    gene_total_counts < 10
)

# Menghitung gen dengan total count minimal 10
sufficient_count_genes <- sum(
  gene_total_counts >= 10
)

# Membuat tabel kategori gen
gene_count_distribution <- data.frame(
  Kategori = c(
    "Total count = 0",
    "Total count 1-9",
    "Total count >= 10"
  ),
  Jumlah = c(
    all_zero_genes,
    low_count_genes,
    sufficient_count_genes
  )
)

gene_count_distribution$Persentase <- round(
  gene_count_distribution$Jumlah /
    nrow(counts_mat) * 100,
  2
)

print(gene_count_distribution)

# Memastikan jumlah seluruh gen sesuai
stopifnot(
  sum(gene_count_distribution$Jumlah) ==
    nrow(counts_mat)
)

## -------------------------------------------------------------
# Memisahkan count matrix berdasarkan kondisi
normal_counts <- counts_mat[
  , metadata$condition == "Normal",
  drop = FALSE
]

tnbc_counts <- counts_mat[
  , metadata$condition == "TNBC",
  drop = FALSE
]

# Memeriksa dimensi
dim(normal_counts)
dim(tnbc_counts)

## -------------------------------------------------------------
# Menghitung mean dan variance kelompok Normal
mean_normal <- rowMeans(normal_counts)
var_normal <- apply(normal_counts, 1, var)

# Menghitung mean dan variance kelompok TNBC
mean_tnbc <- rowMeans(tnbc_counts)
var_tnbc <- apply(tnbc_counts, 1, var)

# Membuat tabel mean dan variance
mean_variance_df <- data.frame(
  gene_id = rownames(counts_mat),
  gene_name = gene_annotation$gene_name,
  mean_normal = mean_normal,
  variance_normal = var_normal,
  mean_tnbc = mean_tnbc,
  variance_tnbc = var_tnbc
)

# Menampilkan contoh hasil
print(head(mean_variance_df))

# Memeriksa dimensi tabel
dim(mean_variance_df)

## -------------------------------------------------------------
# Mengidentifikasi gen yang memiliki mean > 0
valid_normal <- mean_normal > 0
valid_tnbc <- mean_tnbc > 0

# Menghitung gen dengan variance > mean
overdisp_normal <- sum(
  var_normal[valid_normal] >
    mean_normal[valid_normal]
)

overdisp_tnbc <- sum(
  var_tnbc[valid_tnbc] >
    mean_tnbc[valid_tnbc]
)

# Membuat tabel ringkasan
overdispersion_summary <- data.frame(
  Condition = c("Normal", "TNBC"),

  Gen_Mean_Positif = c(
    sum(valid_normal),
    sum(valid_tnbc)
  ),

  Gen_Variance_Lebih_Besar = c(
    overdisp_normal,
    overdisp_tnbc
  )
)

# Menghitung persentase
overdispersion_summary$Persentase <- round(
  overdispersion_summary$Gen_Variance_Lebih_Besar /
    overdispersion_summary$Gen_Mean_Positif * 100,
  2
)

print(overdispersion_summary)

## -------------------------------------------------------------
# Menghitung rasio variance terhadap mean
ratio_normal <-
  var_normal[valid_normal] /
  mean_normal[valid_normal]

ratio_tnbc <-
  var_tnbc[valid_tnbc] /
  mean_tnbc[valid_tnbc]

# Ringkasan rasio kelompok Normal
summary(ratio_normal)

# Ringkasan rasio kelompok TNBC
summary(ratio_tnbc)

## -------------------------------------------------------------
# Memilih nilai yang dapat ditampilkan
# pada skala logaritmik
plot_normal <- mean_normal > 0 &
  var_normal > 0

# Scatter plot mean dan variance
plot(
  mean_normal[plot_normal],
  var_normal[plot_normal],
  log = "xy",
  pch = 16,
  cex = 0.4,
  col = adjustcolor("#4E79A7", alpha.f = 0.3),
  main = "Mean vs Variance - Normal",
  xlab = "Mean Raw Counts",
  ylab = "Variance Raw Counts"
)

# Menambahkan garis variance = mean
abline(
  a = 0,
  b = 1,
  col = "red",
  lwd = 2,
  lty = 2
)

legend(
  "topleft",
  legend = "Variance = Mean (Poisson)",
  col = "red",
  lty = 2,
  lwd = 2,
  bty = "n"
)

## -------------------------------------------------------------
# Memilih nilai yang dapat ditampilkan
# pada skala logaritmik
plot_tnbc <- mean_tnbc > 0 &
  var_tnbc > 0

# Scatter plot mean dan variance
plot(
  mean_tnbc[plot_tnbc],
  var_tnbc[plot_tnbc],
  log = "xy",
  pch = 16,
  cex = 0.4,
  col = adjustcolor("#E15759", alpha.f = 0.3),
  main = "Mean vs Variance - TNBC",
  xlab = "Mean Raw Counts",
  ylab = "Variance Raw Counts"
)

# Menambahkan garis variance = mean
abline(
  a = 0,
  b = 1,
  col = "red",
  lwd = 2,
  lty = 2
)

legend(
  "topleft",
  legend = "Variance = Mean (Poisson)",
  col = "red",
  lty = 2,
  lwd = 2,
  bty = "n"
)

## -------------------------------------------------------------
# Memastikan dimensi dataset tidak berubah
stopifnot(
  nrow(counts_mat) == 60660,
  ncol(counts_mat) == 241,
  is.integer(counts_mat),
  !anyNA(counts_mat),

  identical(
    colnames(counts_mat),
    rownames(metadata)
  ),

  identical(
    rownames(counts_mat),
    gene_annotation$gene_id
  )
)

cat(
  "Pemeriksaan distribusi raw counts selesai.",
  "\n"
)

cat(
  "Dimensi dataset:",
  nrow(counts_mat), "gen dan",
  ncol(counts_mat), "sampel.\n"
)


## -------------------------------------------------------------
# Memastikan file metadata tersedia
stopifnot(
  file.exists("metadata/final_samples.rds")
)

# Membaca metadata lengkap hasil tahap 1
final_samples <- readRDS(
  "metadata/final_samples.rds"
)

# Memeriksa dimensi metadata
dim(final_samples)

# Memeriksa nama kolom
colnames(final_samples)

# Memastikan kolom yang dibutuhkan tersedia
required_workflow_columns <- c(
  "sample.submitter_id",
  "analysis_workflow_version",
  "data_release"
)

stopifnot(
  all(
    required_workflow_columns %in%
      colnames(final_samples)
  )
)

## -------------------------------------------------------------
# Memastikan tidak terdapat duplikasi ID sampel
stopifnot(
  !anyDuplicated(final_samples$sample.submitter_id),
  !anyDuplicated(sample_qc$sample_id)
)

# Mencocokkan identitas sampel
workflow_idx <- match(
  sample_qc$sample_id,
  final_samples$sample.submitter_id
)

# Memastikan seluruh sampel ditemukan
stopifnot(
  !anyNA(workflow_idx)
)

# Menyesuaikan urutan metadata
workflow_metadata <- final_samples[
  workflow_idx,
]

# Memastikan urutan sampel sesuai
identical(
  as.character(workflow_metadata$sample.submitter_id),
  as.character(sample_qc$sample_id)
)

# Validasi kesesuaian sampel
stopifnot(
  identical(
    as.character(workflow_metadata$sample.submitter_id),
    as.character(sample_qc$sample_id)
  )
)

## -------------------------------------------------------------
# Mengambil informasi versi workflow
workflow_versions <- as.character(
  workflow_metadata$analysis_workflow_version
)

# Memeriksa kelengkapan informasi workflow
stopifnot(
  !anyNA(workflow_versions),
  all(trimws(workflow_versions) != "")
)

# Menampilkan versi workflow yang tersedia
unique(workflow_versions)

# Menghitung jumlah versi workflow
length(unique(workflow_versions))

# Menghitung jumlah sampel setiap versi workflow
table(workflow_versions)

# Memeriksa distribusi berdasarkan kondisi
table(
  Condition = sample_qc$condition,
  Workflow_Version = workflow_versions
)

## -------------------------------------------------------------
# Mengurutkan versi berdasarkan jumlah sampel
workflow_counts <- sort(
  table(workflow_versions),
  decreasing = TRUE
)

# Membuat tabel referensi versi workflow
workflow_mapping <- data.frame(
  Workflow_Label = paste0(
    "Workflow_",
    seq_along(workflow_counts)
  ),
  Workflow_Version = names(workflow_counts),
  Jumlah_Sampel = as.integer(workflow_counts)
)

print(workflow_mapping)

# Menambahkan versi workflow asli ke tabel QC
sample_qc$workflow_version <- workflow_versions

# Menambahkan label versi workflow
sample_qc$workflow_group <-
  workflow_mapping$Workflow_Label[
    match(
      workflow_versions,
      workflow_mapping$Workflow_Version
    )
  ]

# Mengubah label menjadi factor
sample_qc$workflow_group <- factor(
  sample_qc$workflow_group,
  levels = workflow_mapping$Workflow_Label
)

# Menambahkan informasi data release
sample_qc$data_release <- as.character(
  workflow_metadata$data_release
)

# Memastikan seluruh label berhasil diberikan
stopifnot(
  !anyNA(sample_qc$workflow_group)
)

# Melihat contoh tabel QC terbaru
print(head(sample_qc))

# Memeriksa dimensi tabel
dim(sample_qc)

## -------------------------------------------------------------
# Distribusi versi workflow berdasarkan kondisi
table(
  Condition = sample_qc$condition,
  Workflow = sample_qc$workflow_group
)

# Distribusi data release
table(sample_qc$data_release)

# Hubungan workflow dengan data release
table(
  Workflow = sample_qc$workflow_group,
  Data_Release = sample_qc$data_release
)

## -------------------------------------------------------------
# Membuat tabel distribusi workflow
workflow_distribution <- table(
  sample_qc$workflow_group,
  sample_qc$condition
)

# Membuat barplot
barplot(
  workflow_distribution,
  beside = FALSE,
  main = "Distribusi Versi Workflow Berdasarkan Kondisi",
  xlab = "Kondisi Jaringan",
  ylab = "Jumlah Sampel",
  col = c("#59A14F", "#F28E2B"),
  ylim = c(0, 170),
  legend.text = rownames(workflow_distribution),
  args.legend = list(
    x = "topleft",
    bty = "n"
  )
)

## -------------------------------------------------------------
# Mengambil sampel dengan versi workflow minoritas
different_workflow_samples <- sample_qc[
  sample_qc$workflow_group != "Workflow_1",
]

# Menampilkan informasi sampel
print(
  different_workflow_samples[
    , c(
      "sample_id",
      "condition",
      "library_size",
      "detected_genes",
      "percentage_detected",
      "workflow_group",
      "data_release",
      "library_size_outlier",
      "detected_genes_outlier"
    )
  ]
)

# Menghitung jumlah sampel
nrow(different_workflow_samples)

## -------------------------------------------------------------
# Mengambil sampel TNBC
tnbc_qc <- sample_qc[
  sample_qc$condition == "TNBC",
]

# Memeriksa jumlah sampel setiap workflow
table(tnbc_qc$workflow_group)

# Ringkasan library size berdasarkan workflow
by(
  tnbc_qc$library_size,
  tnbc_qc$workflow_group,
  summary
)

# Ringkasan jumlah gen terdeteksi
# berdasarkan workflow
by(
  tnbc_qc$detected_genes,
  tnbc_qc$workflow_group,
  summary
)

# Ringkasan persentase gen terdeteksi
# berdasarkan workflow
by(
  tnbc_qc$percentage_detected,
  tnbc_qc$workflow_group,
  summary
)

## -------------------------------------------------------------
boxplot(
  library_size / 1e6 ~ workflow_group,
  data = tnbc_qc,
  main = "Library Size TNBC Berdasarkan Workflow",
  xlab = "Versi Workflow",
  ylab = "Total Counts (Juta)",
  col = c("#59A14F", "#F28E2B")
)

# Menampilkan nilai setiap sampel
stripchart(
  library_size / 1e6 ~ workflow_group,
  data = tnbc_qc,
  vertical = TRUE,
  method = "jitter",
  pch = 16,
  cex = 0.6,
  col = adjustcolor("black", alpha.f = 0.45),
  add = TRUE
)

## -------------------------------------------------------------
boxplot(
  detected_genes ~ workflow_group,
  data = tnbc_qc,
  main = "Gen Terdeteksi TNBC Berdasarkan Workflow",
  xlab = "Versi Workflow",
  ylab = "Jumlah Gen Terdeteksi",
  col = c("#59A14F", "#F28E2B")
)

# Menampilkan nilai setiap sampel
stripchart(
  detected_genes ~ workflow_group,
  data = tnbc_qc,
  vertical = TRUE,
  method = "jitter",
  pch = 16,
  cex = 0.6,
  col = adjustcolor("black", alpha.f = 0.45),
  add = TRUE
)

## -------------------------------------------------------------
# Memeriksa hubungan workflow dengan
# outlier library size
table(
  Workflow = sample_qc$workflow_group,
  Library_Size_Outlier =
    sample_qc$library_size_outlier
)

# Memeriksa hubungan workflow dengan
# outlier jumlah gen terdeteksi
table(
  Workflow = sample_qc$workflow_group,
  Detected_Genes_Outlier =
    sample_qc$detected_genes_outlier
)

# Memperbarui tabel sampel yang terindikasi outlier
qc_flagged_samples <- sample_qc[
  sample_qc$library_size_outlier |
    sample_qc$detected_genes_outlier,
]

# Menampilkan informasi QC beserta versi workflow
print(
  qc_flagged_samples[
    , c(
      "sample_id",
      "condition",
      "library_size",
      "detected_genes",
      "percentage_detected",
      "workflow_group",
      "library_size_outlier",
      "detected_genes_outlier"
    )
  ]
)

## -------------------------------------------------------------
# Mengambil tiga sampel TNBC dengan
# jumlah gen terdeteksi tertinggi
top_detected_samples <- head(
  tnbc_qc[
    order(
      tnbc_qc$detected_genes,
      decreasing = TRUE
    ),
  ],
  3
)

# Menampilkan informasi workflow ketiga sampel
print(
  top_detected_samples[
    , c(
      "sample_id",
      "detected_genes",
      "percentage_detected",
      "workflow_group",
      "data_release"
    )
  ]
)

# Memeriksa apakah ketiga sampel sama dengan
# sampel yang memiliki workflow berbeda
setequal(
  top_detected_samples$sample_id,
  different_workflow_samples$sample_id
)

# Menghitung jumlah identitas sampel yang sama
length(
  intersect(
    top_detected_samples$sample_id,
    different_workflow_samples$sample_id
  )
)

## -------------------------------------------------------------
# Memastikan dataset dan tabel QC tetap sesuai
stopifnot(
  nrow(counts_mat) == 60660,
  ncol(counts_mat) == 241,

  nrow(sample_qc) == 241,
  ncol(sample_qc) == 11,

  !anyNA(sample_qc$workflow_version),
  !anyNA(sample_qc$workflow_group),

  identical(
    as.character(sample_qc$sample_id),
    colnames(counts_mat)
  )
)

cat(
  "Pemeriksaan versi workflow selesai.\n"
)

cat(
  "Jumlah sampel:",
  nrow(sample_qc),
  "\n"
)

cat(
  "Jumlah versi workflow:",
  length(unique(sample_qc$workflow_version)),
  "\n"
)

cat(
  "Jumlah sampel yang terindikasi outlier:",
  nrow(qc_flagged_samples),
  "\n"
)

cat(
  "Dimensi raw count matrix:",
  nrow(counts_mat), "gen dan",
  ncol(counts_mat), "sampel.\n"
)


## -------------------------------------------------------------
# Menghitung total count setiap gen
gene_total_counts <- rowSums(counts_mat)

# Menentukan ambang batas pre-filtering
min_total_count <- 10

# Menentukan gen yang memenuhi kriteria
keep_genes <- gene_total_counts >= min_total_count

# Menghitung jumlah gen berdasarkan hasil seleksi
table(keep_genes)

# Menghitung jumlah gen yang dipertahankan
sum(keep_genes)

# Menghitung jumlah gen yang dikeluarkan
sum(!keep_genes)

## -------------------------------------------------------------
# Membentuk count matrix hasil pre-filtering
counts_filtered <- counts_mat[
  keep_genes,
  ,
  drop = FALSE
]

# Memeriksa dimensi sebelum pre-filtering
dim(counts_mat)

# Memeriksa dimensi setelah pre-filtering
dim(counts_filtered)

# Menampilkan contoh count matrix hasil pre-filtering
counts_filtered[1:6, 1:6]

# Memeriksa tipe data
typeof(counts_filtered)

## -------------------------------------------------------------
# Menyaring anotasi gen berdasarkan hasil pre-filtering
gene_annotation_filtered <- gene_annotation[
  keep_genes,
  ,
  drop = FALSE
]

# Memeriksa dimensi anotasi sebelum penyaringan
dim(gene_annotation)

# Memeriksa dimensi anotasi setelah penyaringan
dim(gene_annotation_filtered)

# Menampilkan contoh anotasi hasil penyaringan
head(gene_annotation_filtered)

# Memastikan identitas dan urutan gen sesuai
identical(
  rownames(counts_filtered),
  gene_annotation_filtered$gene_id
)

## -------------------------------------------------------------
# Membuat tabel hasil pre-filtering
gene_filter_status <- data.frame(
  gene_id = gene_annotation$gene_id,
  gene_name = gene_annotation$gene_name,
  gene_type = gene_annotation$gene_type,
  total_count = as.numeric(gene_total_counts),
  status = ifelse(
    keep_genes,
    "Dipertahankan",
    "Dikeluarkan"
  )
)

# Menambahkan alasan keputusan
gene_filter_status$reason <- ifelse(
  gene_total_counts == 0,
  "Tidak terdeteksi pada seluruh sampel",
  ifelse(
    gene_total_counts < min_total_count,
    "Total count kurang dari 10",
    "Total count minimal 10"
  )
)

# Menampilkan contoh hasil
head(gene_filter_status)

# Memeriksa dimensi tabel
dim(gene_filter_status)

# Menghitung jumlah gen berdasarkan status
table(gene_filter_status$status)

# Menghitung jumlah gen berdasarkan alasan
table(gene_filter_status$reason)

## -------------------------------------------------------------
# Menghitung jumlah gen sebelum penyaringan
genes_before <- nrow(counts_mat)

# Menghitung jumlah gen setelah penyaringan
genes_after <- nrow(counts_filtered)

# Menghitung jumlah gen yang dikeluarkan
genes_removed <- genes_before - genes_after

# Membuat tabel ringkasan
filtering_summary <- data.frame(
  Kategori = c(
    "Gen sebelum pre-filtering",
    "Gen dipertahankan",
    "Gen dikeluarkan"
  ),
  Jumlah = c(
    genes_before,
    genes_after,
    genes_removed
  )
)

# Menghitung persentase
filtering_summary$Persentase <- round(
  filtering_summary$Jumlah /
    genes_before * 100,
  2
)

print(filtering_summary)

## -------------------------------------------------------------
# Menentukan jumlah gen sebelum dan sesudah
filtering_counts <- c(
  "Sebelum" = genes_before,
  "Sesudah" = genes_after
)

# Membuat barplot
bar_positions <- barplot(
  filtering_counts,
  main = "Perbandingan Jumlah Gen Sebelum dan Sesudah Pre-filtering",
  xlab = "Tahapan",
  ylab = "Jumlah Gen",
  col = c("#4E79A7", "#59A14F"),
  ylim = c(0, max(filtering_counts) * 1.2)
)

# Menambahkan jumlah gen pada grafik
text(
  x = bar_positions,
  y = filtering_counts,
  labels = format(
    filtering_counts,
    big.mark = ".",
    decimal.mark = ",",
    scientific = FALSE
  ),
  pos = 3
)

## -------------------------------------------------------------
# Validasi count matrix hasil pre-filtering
stopifnot(
  is.matrix(counts_filtered),
  is.integer(counts_filtered),

  # Memastikan tidak ada missing value
  !anyNA(counts_filtered),

  # Memastikan tidak ada count negatif
  all(counts_filtered >= 0),

  # Memastikan seluruh gen memenuhi kriteria
  all(
    rowSums(counts_filtered) >= min_total_count
  ),

  # Memastikan seluruh gen yang memenuhi
  # kriteria telah dipertahankan
  nrow(counts_filtered) == sum(keep_genes),

  # Memastikan jumlah sampel tidak berubah
  ncol(counts_filtered) == ncol(counts_mat),

  # Memastikan setiap sampel masih memiliki count
  all(colSums(counts_filtered) > 0),

  # Memastikan identitas dan urutan sampel sesuai
  identical(
    colnames(counts_filtered),
    rownames(metadata)
  ),

  # Memastikan jumlah anotasi sesuai
  nrow(counts_filtered) ==
    nrow(gene_annotation_filtered),

  # Memastikan identitas dan urutan gen sesuai
  identical(
    rownames(counts_filtered),
    gene_annotation_filtered$gene_id
  ),

  # Memastikan tidak ada duplikasi ID gen
  !anyDuplicated(rownames(counts_filtered)),

  # Memastikan matriks asli tidak berubah
  nrow(counts_mat) == 60660,
  ncol(counts_mat) == 241
)

cat("Seluruh validasi pre-filtering terpenuhi.\n")

## -------------------------------------------------------------
cat(
  "Jumlah gen sebelum pre-filtering:",
  genes_before, "\n"
)

cat(
  "Jumlah gen setelah pre-filtering:",
  genes_after, "\n"
)

cat(
  "Jumlah gen yang dikeluarkan:",
  genes_removed, "\n"
)

cat(
  "Jumlah sampel setelah pre-filtering:",
  ncol(counts_filtered), "\n"
)

# Memeriksa distribusi kondisi sampel
table(metadata$condition)


## -------------------------------------------------------------
# Menghitung jumlah nilai nol sebelum pre-filtering
zero_before <- sum(counts_mat == 0)

# Menghitung jumlah nilai nol setelah pre-filtering
zero_after <- sum(counts_filtered == 0)

# Menghitung jumlah seluruh elemen matriks
entries_before <- length(counts_mat)
entries_after <- length(counts_filtered)

# Membuat tabel perbandingan
zero_comparison <- data.frame(
  Tahapan = c("Sebelum", "Sesudah"),
  Total_Nilai = c(
    entries_before,
    entries_after
  ),
  Count_Nol = c(
    zero_before,
    zero_after
  ),
  Count_Positif = c(
    entries_before - zero_before,
    entries_after - zero_after
  )
)

# Menghitung persentase count nol
zero_comparison$Persentase_Nol <- round(
  zero_comparison$Count_Nol /
    zero_comparison$Total_Nilai * 100,
  2
)

# Menghitung persentase count positif
zero_comparison$Persentase_Positif <- round(
  zero_comparison$Count_Positif /
    zero_comparison$Total_Nilai * 100,
  2
)

print(zero_comparison)


## ----plot-proporsi-count, fig.width=6, fig.height=4-----------
# Membentuk matriks visualisasi
zero_plot_data <- rbind(
  zero_comparison$Persentase_Nol,
  zero_comparison$Persentase_Positif
)

# Menentukan label setiap batang
stage_labels <- paste0(
  zero_comparison$Tahapan,
  "\nTotal: ",
  format(
    zero_comparison$Total_Nilai,
    big.mark = ".",
    decimal.mark = ",",
    scientific = FALSE
  )
)

# Menyimpan pengaturan grafik awal
old_par <- par(no.readonly = TRUE)

par(mar = c(6, 5, 4, 2))

# Membuat stacked barplot
bp_zero <- barplot(
  zero_plot_data,
  beside = FALSE,
  names.arg = stage_labels,
  main = "Proporsi Count Sebelum dan Sesudah Pre-filtering",
  ylab = "Persentase (%)",
  col = c("#C9C0BB", "#4E79A7"),
  border = NA,
  ylim = c(0, 105),
  axes = FALSE,
  cex.main = 1.1,
  cex.names = 0.9
)

# Menambahkan sumbu Y
axis(
  2,
  at = seq(0, 100, 20),
  las = 1
)

# Label count nol
text(
  x = bp_zero,
  y = zero_plot_data[1, ] / 2,
  labels = paste0(
    "Count = 0\n",
    zero_plot_data[1, ],
    "%"
  ),
  col = "black",
  cex = 1,
  font = 2
)

# Label count positif
text(
  x = bp_zero,
  y = zero_plot_data[1, ] +
    zero_plot_data[2, ] / 2,
  labels = paste0(
    "Count > 0\n",
    zero_plot_data[2, ],
    "%"
  ),
  col = "white",
  cex = 1,
  font = 2
)

# Mengembalikan pengaturan grafik
par(old_par)


## -------------------------------------------------------------
# Menghitung library size sebelum pre-filtering
library_before <- colSums(counts_mat)

# Menghitung library size setelah pre-filtering
library_after <- colSums(counts_filtered)

# Menghitung jumlah count yang berkurang
library_removed <- library_before - library_after

# Menghitung persentase count yang dipertahankan
library_retained_pct <-
  library_after / library_before * 100

# Membuat tabel perbandingan
library_comparison <- data.frame(
  sample_id = metadata$sample_id,
  condition = metadata$condition,
  Library_Before = as.numeric(library_before),
  Library_After = as.numeric(library_after),
  Count_Removed = as.numeric(library_removed),
  Persentase_Dipertahankan = as.numeric(
    library_retained_pct
  )
)

# Menampilkan contoh hasil
print(head(library_comparison))

# Memeriksa dimensi tabel
dim(library_comparison)

# Ringkasan jumlah count yang berkurang
summary(library_comparison$Count_Removed)

# Ringkasan persentase count yang dipertahankan
summary(
  library_comparison$Persentase_Dipertahankan
)

## -------------------------------------------------------------
# Membuat scatter plot
plot(
  library_before / 1e6,
  library_after / 1e6,
  pch = 16,
  col = ifelse(
    metadata$condition == "TNBC",
    "#E15759",
    "#4E79A7"
  ),
  main = "Library Size Sebelum vs Sesudah Pre-filtering",
  xlab = "Library Size Sebelum (Juta Counts)",
  ylab = "Library Size Sesudah (Juta Counts)",
  asp = 1
)

# Menambahkan garis kesamaan
abline(
  a = 0,
  b = 1,
  col = "gray30",
  lty = 2,
  lwd = 2
)

# Menambahkan legenda
legend(
  "topleft",
  legend = c(
    "Normal",
    "TNBC",
    "Garis Kesamaan"
  ),
  col = c(
    "#4E79A7",
    "#E15759",
    "gray30"
  ),
  pch = c(16, 16, NA),
  lty = c(NA, NA, 2),
  bty = "n"
)

## -------------------------------------------------------------
# Jumlah gen terdeteksi sebelum pre-filtering
detected_before <- colSums(counts_mat > 0)

# Jumlah gen terdeteksi setelah pre-filtering
detected_after <- colSums(counts_filtered > 0)

# Membuat tabel perbandingan
detected_comparison <- data.frame(
  sample_id = metadata$sample_id,
  condition = metadata$condition,
  Detected_Before = as.integer(detected_before),
  Detected_After = as.integer(detected_after),
  Detected_Removed = as.integer(
    detected_before - detected_after
  )
)

# Menambahkan persentase gen terdeteksi sebelum
detected_comparison$Percentage_Before <- round(
  detected_before / nrow(counts_mat) * 100,
  2
)

# Menambahkan persentase gen terdeteksi sesudah
detected_comparison$Percentage_After <- round(
  detected_after / nrow(counts_filtered) * 100,
  2
)

# Menampilkan contoh hasil
print(head(detected_comparison))

# Memeriksa dimensi tabel
dim(detected_comparison)

# Ringkasan sebelum pre-filtering
summary(detected_before)

# Ringkasan setelah pre-filtering
summary(detected_after)

# Ringkasan jumlah gen terdeteksi yang berkurang
summary(detected_comparison$Detected_Removed)

# Ringkasan persentase sebelum dan sesudah
summary(detected_comparison$Percentage_Before)
summary(detected_comparison$Percentage_After)

## -------------------------------------------------------------
boxplot(
  detected_before,
  detected_after,
  names = c("Sebelum", "Sesudah"),
  main = "Jumlah Gen Terdeteksi Sebelum dan Sesudah Pre-filtering",
  xlab = "Tahapan",
  ylab = "Jumlah Gen Terdeteksi",
  col = c("#4E79A7", "#59A14F")
)

## -------------------------------------------------------------
# Menghitung jumlah gen sebelum dan sesudah
# berdasarkan jenis gen
gene_type_comparison <- as.data.frame.matrix(
  table(
    gene_filter_status$gene_type,
    gene_filter_status$status
  )
)

# Menghitung jumlah gen sebelum penyaringan
gene_type_comparison$Sebelum <-
  gene_type_comparison$Dipertahankan +
  gene_type_comparison$Dikeluarkan

# Menghitung persentase gen yang dipertahankan
gene_type_comparison$Persentase_Dipertahankan <-
  round(
    gene_type_comparison$Dipertahankan /
      gene_type_comparison$Sebelum * 100,
    2
  )

# Menghitung persentase gen yang dikeluarkan
gene_type_comparison$Persentase_Dikeluarkan <-
  round(
    gene_type_comparison$Dikeluarkan /
      gene_type_comparison$Sebelum * 100,
    2
  )

# Menambahkan jenis gen sebagai kolom
gene_type_comparison$Gene_Type <-
  rownames(gene_type_comparison)

# Menyesuaikan urutan kolom
gene_type_comparison <- gene_type_comparison[
  , c(
    "Gene_Type",
    "Sebelum",
    "Dipertahankan",
    "Dikeluarkan",
    "Persentase_Dipertahankan",
    "Persentase_Dikeluarkan"
  )
]

# Mengurutkan berdasarkan jumlah gen awal
gene_type_comparison <- gene_type_comparison[
  order(
    gene_type_comparison$Sebelum,
    decreasing = TRUE
  ),
]

# Mengatur ulang nomor baris
rownames(gene_type_comparison) <- NULL

# Menampilkan hasil
print(gene_type_comparison)

# Memeriksa jumlah kategori jenis gen
dim(gene_type_comparison)

## -------------------------------------------------------------
# Mengurutkan berdasarkan jumlah gen yang dikeluarkan
gene_type_removed <- gene_type_comparison[
  order(
    gene_type_comparison$Dikeluarkan,
    decreasing = TRUE
  ),
]

# Menampilkan 10 kategori dengan jumlah
# gen dikeluarkan terbanyak
print(head(gene_type_removed, 10))

## ----plot-jenis-gen, fig.width=11, fig.height=5---------------
# Mengambil 10 kategori dengan jumlah gen terbesar
top_gene_types <- head(gene_type_comparison, 10)

# Membalik urutan kategori
top_gene_types <- top_gene_types[
  nrow(top_gene_types):1,
]

# Membentuk matriks persentase
gene_type_plot <- rbind(
  "Dipertahankan" =
    top_gene_types$Persentase_Dipertahankan,
  "Dikeluarkan" =
    top_gene_types$Persentase_Dikeluarkan
)

# Menyimpan pengaturan grafik awal
old_par <- par(no.readonly = TRUE)

# Mengatur margin
par(mar = c(5, 15, 4, 2))

# Menghitung posisi batang
gene_positions <- barplot(
  gene_type_plot,
  horiz = TRUE,
  beside = FALSE,
  plot = FALSE
)

# Membuat horizontal stacked barplot
bp_gene <- barplot(
  gene_type_plot,
  horiz = TRUE,
  beside = FALSE,
  names.arg = top_gene_types$Gene_Type,
  las = 1,
  cex.names = 0.8,
  cex.main = 1.1,
  main = "Hasil Pre-filtering Berdasarkan Jenis Gen",
  xlab = "Persentase Gen (%)",
  col = c("#59A14F", "#E15759"),
  border = NA,
  xlim = c(0, 165),
  ylim = c(0, max(gene_positions) + 1.6),
  axes = FALSE
)

# Membuat sumbu persentase
axis(
  1,
  at = seq(0, 100, 20),
  labels = paste0(seq(0, 100, 20), "%")
)

# Menambahkan persentase di batang hijau
text(
  x = top_gene_types$Persentase_Dipertahankan / 2,
  y = bp_gene,
  labels = paste0(
    top_gene_types$Persentase_Dipertahankan,
    "%"
  ),
  col = "white",
  font = 2,
  cex = 0.85
)

# Judul kolom jumlah gen
text(
  x = 118,
  y = max(bp_gene) + 1,
  labels = "Dipertahankan",
  font = 2,
  col = "#397D32",
  cex = 0.85
)

text(
  x = 150,
  y = max(bp_gene) + 1,
  labels = "Dikeluarkan",
  font = 2,
  col = "#C43D40",
  cex = 0.85
)

# Kolom jumlah gen dipertahankan
text(
  x = 118,
  y = bp_gene,
  labels = format(
    top_gene_types$Dipertahankan,
    big.mark = ".",
    decimal.mark = ",",
    scientific = FALSE,
    trim = TRUE
  ),
  cex = 0.85
)

# Kolom jumlah gen dikeluarkan
text(
  x = 150,
  y = bp_gene,
  labels = format(
    top_gene_types$Dikeluarkan,
    big.mark = ".",
    decimal.mark = ",",
    scientific = FALSE,
    trim = TRUE
  ),
  cex = 0.85
)

# Mengembalikan pengaturan grafik
par(old_par)

## -------------------------------------------------------------
# Menghitung total raw counts sebelum penyaringan
total_raw_before <- sum(counts_mat)

# Menghitung total raw counts setelah penyaringan
total_raw_after <- sum(counts_filtered)

# Menghitung total count yang dikeluarkan
total_raw_removed <-
  total_raw_before - total_raw_after

# Menghitung persentase total count dipertahankan
total_retained_pct <-
  total_raw_after / total_raw_before * 100

# Menghitung persentase total count dikeluarkan
total_removed_pct <-
  total_raw_removed / total_raw_before * 100

# Membuat tabel ringkasan
count_retention_summary <- data.frame(
  Kategori = c(
    "Total count sebelum pre-filtering",
    "Total count dipertahankan",
    "Total count dikeluarkan"
  ),
  Jumlah = c(
    total_raw_before,
    total_raw_after,
    total_raw_removed
  ),
  Persentase = round(
    c(
      100,
      total_retained_pct,
      total_removed_pct
    ),
    6
  )
)

print(count_retention_summary)

## -------------------------------------------------------------
# Membuat ringkasan evaluasi preprocessing
preprocessing_summary <- data.frame(
  Parameter = c(
    "Jumlah gen",
    "Jumlah sampel",
    "Jumlah sampel Normal",
    "Jumlah sampel TNBC",
    "Jumlah nilai dalam matriks",
    "Jumlah count nol",
    "Persentase count nol (%)",
    "Rata-rata library size",
    "Rata-rata gen terdeteksi",
    "Rata-rata persentase gen terdeteksi (%)",
    "Jumlah kategori jenis gen",
    "Total raw counts"
  ),

  Sebelum = c(
    nrow(counts_mat),
    ncol(counts_mat),
    sum(metadata$condition == "Normal"),
    sum(metadata$condition == "TNBC"),
    length(counts_mat),
    zero_before,
    round(zero_before / entries_before * 100, 2),
    round(mean(library_before), 2),
    round(mean(detected_before), 2),
    round(
      mean(detected_before / nrow(counts_mat) * 100),
      2
    ),
    length(unique(gene_annotation$gene_type)),
    total_raw_before
  ),

  Sesudah = c(
    nrow(counts_filtered),
    ncol(counts_filtered),
    sum(metadata$condition == "Normal"),
    sum(metadata$condition == "TNBC"),
    length(counts_filtered),
    zero_after,
    round(zero_after / entries_after * 100, 2),
    round(mean(library_after), 2),
    round(mean(detected_after), 2),
    round(
      mean(
        detected_after / nrow(counts_filtered) * 100
      ),
      2
    ),
    length(
      unique(gene_annotation_filtered$gene_type)
    ),
    total_raw_after
  )
)

# Menampilkan ringkasan
print(preprocessing_summary)

## -------------------------------------------------------------
# Memastikan hasil evaluasi konsisten
stopifnot(

  # Jumlah gen sesuai dengan hasil pre-filtering
  nrow(counts_filtered) == 52511,

  # Jumlah sampel tidak berubah
  ncol(counts_filtered) == 241,

  # Library size tidak bertambah
  all(library_after <= library_before),

  # Jumlah gen terdeteksi tidak bertambah
  all(detected_after <= detected_before),

  # Jumlah gen berdasarkan jenisnya sesuai
  sum(gene_type_comparison$Dipertahankan) ==
    nrow(counts_filtered),

  sum(gene_type_comparison$Dikeluarkan) ==
    genes_removed,

  # Total count yang dikeluarkan sesuai
  # dengan total count gen yang tidak lolos
  total_raw_removed ==
    sum(gene_total_counts[!keep_genes]),

  # Identitas dan urutan sampel tetap sesuai
  identical(
    colnames(counts_filtered),
    rownames(metadata)
  )
)

cat(
  "Seluruh validasi evaluasi preprocessing terpenuhi.\n"
)


## -------------------------------------------------------------
# Membuat tabel validasi dimensi dataset
dataset_dimensions <- data.frame(
  Komponen = c(
    "Raw Count Matrix",
    "Filtered Count Matrix",
    "Metadata Sampel",
    "Anotasi Gen Awal",
    "Anotasi Gen Hasil Pre-filtering",
    "Sample Quality Control",
    "Dokumentasi Pre-filtering"
  ),

  Jumlah_Baris = c(
    nrow(counts_mat),
    nrow(counts_filtered),
    nrow(metadata),
    nrow(gene_annotation),
    nrow(gene_annotation_filtered),
    nrow(sample_qc),
    nrow(gene_filter_status)
  ),

  Jumlah_Kolom = c(
    ncol(counts_mat),
    ncol(counts_filtered),
    ncol(metadata),
    ncol(gene_annotation),
    ncol(gene_annotation_filtered),
    ncol(sample_qc),
    ncol(gene_filter_status)
  )
)

print(dataset_dimensions)

## -------------------------------------------------------------
# Membuat tabel pemeriksaan count matrix
count_validation <- data.frame(
  Pemeriksaan = c(
    "Missing value",
    "Nilai negatif",
    "Nilai bukan bilangan bulat",
    "Gen dengan total count nol",
    "Gen dengan total count kurang dari 10",
    "Sampel dengan library size nol",
    "Duplikasi ID gen",
    "Duplikasi ID sampel"
  ),

  Sebelum = c(
    sum(is.na(counts_mat)),
    sum(counts_mat < 0),
    sum(counts_mat != floor(counts_mat)),
    sum(rowSums(counts_mat) == 0),
    sum(rowSums(counts_mat) < 10),
    sum(colSums(counts_mat) == 0),
    sum(duplicated(rownames(counts_mat))),
    sum(duplicated(colnames(counts_mat)))
  ),

  Sesudah = c(
    sum(is.na(counts_filtered)),
    sum(counts_filtered < 0),
    sum(counts_filtered != floor(counts_filtered)),
    sum(rowSums(counts_filtered) == 0),
    sum(rowSums(counts_filtered) < 10),
    sum(colSums(counts_filtered) == 0),
    sum(duplicated(rownames(counts_filtered))),
    sum(duplicated(colnames(counts_filtered)))
  )
)

print(count_validation)

## -------------------------------------------------------------
# Membuat tabel validasi kesesuaian identitas
identity_validation <- data.frame(
  Pemeriksaan = c(
    "ID sampel sesuai dengan metadata",
    "ID gen sesuai dengan anotasi",
    "ID sampel sesuai dengan tabel QC",
    "ID pasien sesuai dengan tabel QC",
    "Kondisi sampel sesuai dengan tabel QC",
    "Urutan sampel sebelum dan sesudah sama",
    "Urutan gen sesuai hasil pre-filtering"
  ),

  Hasil = c(
    identical(
      colnames(counts_filtered),
      rownames(metadata)
    ),

    identical(
      rownames(counts_filtered),
      gene_annotation_filtered$gene_id
    ),

    identical(
      colnames(counts_filtered),
      as.character(sample_qc$sample_id)
    ),

    identical(
      as.character(metadata$patient_id),
      as.character(sample_qc$patient_id)
    ),

    identical(
      as.character(metadata$condition),
      as.character(sample_qc$condition)
    ),

    identical(
      colnames(counts_mat),
      colnames(counts_filtered)
    ),

    identical(
      rownames(counts_filtered),
      rownames(counts_mat)[keep_genes]
    )
  )
)

print(identity_validation)

## -------------------------------------------------------------
# Memeriksa distribusi kelompok sampel
table(metadata$condition)

# Memeriksa kelompok referensi
levels(metadata$condition)

# Membuat tabel validasi metadata
metadata_validation <- data.frame(
  Pemeriksaan = c(
    "Jumlah sampel",
    "Jumlah pasien unik",
    "Jumlah sampel Normal",
    "Jumlah sampel TNBC",
    "Duplikasi ID sampel",
    "Duplikasi ID pasien",
    "Missing value pada metadata"
  ),

  Hasil = c(
    nrow(metadata),
    length(unique(metadata$patient_id)),
    sum(metadata$condition == "Normal"),
    sum(metadata$condition == "TNBC"),
    sum(duplicated(metadata$sample_id)),
    sum(duplicated(metadata$patient_id)),
    sum(is.na(metadata))
  )
)

print(metadata_validation)

## -------------------------------------------------------------
# Memastikan nilai raw counts tidak berubah
counts_integrity <- identical(
  counts_filtered,
  counts_mat[
    keep_genes,
    ,
    drop = FALSE
  ]
)

# Memastikan anotasi gen tidak berubah
annotation_integrity <- identical(
  gene_annotation_filtered,
  gene_annotation[
    keep_genes,
    ,
    drop = FALSE
  ]
)

# Memastikan gen yang dikeluarkan
# tidak memenuhi kriteria
removed_genes_valid <- all(
  gene_total_counts[!keep_genes] <
    min_total_count
)

# Memastikan gen yang dipertahankan
# memenuhi kriteria
retained_genes_valid <- all(
  gene_total_counts[keep_genes] >=
    min_total_count
)

# Membuat tabel hasil validasi
filtering_validation <- data.frame(
  Pemeriksaan = c(
    "Nilai raw counts tetap sama",
    "Informasi anotasi gen tetap sama",
    "Gen dikeluarkan sesuai kriteria",
    "Gen dipertahankan sesuai kriteria"
  ),

  Hasil = c(
    counts_integrity,
    annotation_integrity,
    removed_genes_valid,
    retained_genes_valid
  )
)

print(filtering_validation)

## -------------------------------------------------------------
# Memeriksa distribusi workflow berdasarkan kondisi
table(
  sample_qc$condition,
  sample_qc$workflow_group
)

# Membuat tabel validasi informasi QC
qc_validation <- data.frame(
  Pemeriksaan = c(
    "Jumlah sampel pada tabel QC",
    "Jumlah versi workflow",
    "Jumlah sampel Workflow_1",
    "Jumlah sampel Workflow_2",
    "Potensi outlier library size",
    "Potensi outlier gen terdeteksi",
    "Potensi outlier pada kedua pemeriksaan",
    "Total sampel yang memerlukan pemeriksaan",
    "Missing value pada tabel QC"
  ),

  Hasil = c(
    nrow(sample_qc),
    length(unique(sample_qc$workflow_version)),
    sum(sample_qc$workflow_group == "Workflow_1"),
    sum(sample_qc$workflow_group == "Workflow_2"),
    sum(sample_qc$library_size_outlier),
    sum(sample_qc$detected_genes_outlier),

    sum(
      sample_qc$library_size_outlier &
        sample_qc$detected_genes_outlier
    ),

    sum(
      sample_qc$library_size_outlier |
        sample_qc$detected_genes_outlier
    ),

    sum(is.na(sample_qc))
  )
)

print(qc_validation)

## -------------------------------------------------------------
# Membuat ringkasan validasi akhir
final_validation <- data.frame(
  Pemeriksaan = c(
    "Dimensi raw count matrix",
    "Dimensi filtered count matrix",
    "Dimensi metadata sampel",
    "Dimensi anotasi gen",
    "Dimensi tabel QC",
    "Dimensi dokumentasi pre-filtering",
    "Tipe data integer",
    "Karakteristik count matrix valid",
    "Kesesuaian identitas dan urutan data",
    "Metadata sampel valid",
    "Normal sebagai kelompok referensi",
    "Integritas hasil pre-filtering",
    "Informasi quality control valid"
  ),

  Hasil = c(
    identical(
      dim(counts_mat),
      c(60660L, 241L)
    ),

    identical(
      dim(counts_filtered),
      c(52511L, 241L)
    ),

    identical(
      dim(metadata),
      c(241L, 3L)
    ),

    identical(
      dim(gene_annotation_filtered),
      c(52511L, 3L)
    ),

    identical(
      dim(sample_qc),
      c(241L, 11L)
    ),

    identical(
      dim(gene_filter_status),
      c(60660L, 6L)
    ),

    is.integer(counts_filtered),

    all(count_validation$Sesudah == 0),

    all(identity_validation$Hasil),

    all(
      metadata_validation$Hasil ==
        c(241, 241, 101, 140, 0, 0, 0)
    ),

    identical(
      levels(metadata$condition),
      c("Normal", "TNBC")
    ),

    all(filtering_validation$Hasil),

    all(
      qc_validation$Hasil ==
        c(241, 2, 238, 3, 1, 4, 0, 5, 0)
    )
  )
)

# Menambahkan status setiap pemeriksaan
final_validation$Status <- ifelse(
  final_validation$Hasil,
  "Valid",
  "Tidak Valid"
)

# Menampilkan seluruh hasil validasi
print(final_validation)

# Menghitung jumlah pemeriksaan
table(final_validation$Status)

## -------------------------------------------------------------
# Memastikan seluruh pemeriksaan berhasil
stopifnot(
  all(final_validation$Hasil)
)

# Menampilkan ringkasan akhir
cat("Seluruh validasi dataset berhasil.\n")

cat(
  "Jumlah pemeriksaan valid:",
  sum(final_validation$Hasil),
  "dari",
  nrow(final_validation),
  "pemeriksaan.\n"
)

cat(
  "Dimensi dataset akhir:",
  nrow(counts_filtered), "gen dan",
  ncol(counts_filtered), "sampel.\n"
)

cat(
  "Dataset siap disimpan untuk tahap analisis DESeq2.\n"
)


## -------------------------------------------------------------
# Memastikan folder penyimpanan tersedia
dir.create(
  "processed_data",
  showWarnings = FALSE
)

dir.create(
  "results/preprocessing",
  recursive = TRUE,
  showWarnings = FALSE
)

# Memeriksa ketersediaan folder
data.frame(
  Folder = c(
    "processed_data",
    "results/preprocessing"
  ),
  Tersedia = dir.exists(
    c(
      "processed_data",
      "results/preprocessing"
    )
  )
)

## -------------------------------------------------------------
# Memastikan seluruh validasi telah berhasil
stopifnot(
  all(final_validation$Hasil)
)

# Menyimpan count matrix hasil pre-filtering
saveRDS(
  counts_filtered,
  file = "processed_data/counts_filtered.rds"
)

# Menyimpan metadata sampel
saveRDS(
  metadata,
  file = "processed_data/sample_metadata_preprocessed.rds"
)

# Menyimpan anotasi gen hasil pre-filtering
saveRDS(
  gene_annotation_filtered,
  file = "processed_data/gene_annotation_filtered.rds"
)

# Menyimpan informasi quality control
saveRDS(
  sample_qc,
  file = "processed_data/sample_qc.rds"
)

cat("Dataset hasil preprocessing berhasil disimpan.\n")

## -------------------------------------------------------------
# Menyimpan status penyaringan setiap gen
write.csv(
  gene_filter_status,
  file = "results/preprocessing/gene_filter_status.csv",
  row.names = FALSE
)

# Menyimpan perbandingan jenis gen
write.csv(
  gene_type_comparison,
  file = "results/preprocessing/gene_type_comparison.csv",
  row.names = FALSE
)

## -------------------------------------------------------------
# Menyimpan informasi QC seluruh sampel
write.csv(
  sample_qc,
  file = "results/preprocessing/sample_qc.csv",
  row.names = FALSE
)

# Menyimpan lima sampel yang perlu diperiksa
write.csv(
  qc_flagged_samples,
  file = "results/preprocessing/qc_flagged_samples.csv",
  row.names = FALSE
)

# Menyimpan informasi versi workflow
write.csv(
  workflow_mapping,
  file = "results/preprocessing/workflow_mapping.csv",
  row.names = FALSE
)

## -------------------------------------------------------------
# Menyimpan ringkasan hasil preprocessing
write.csv(
  preprocessing_summary,
  file = "results/preprocessing/preprocessing_summary.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi akhir
write.csv(
  final_validation,
  file = "results/preprocessing/final_validation.csv",
  row.names = FALSE
)

## -------------------------------------------------------------
# Menampilkan informasi environment R
sessionInfo()

# Menyimpan informasi environment R
capture.output(
  sessionInfo(),
  file = "results/preprocessing/session_info.txt"
)

## -------------------------------------------------------------
# Membuat daftar file hasil preprocessing
preprocessing_files <- c(
  "processed_data/counts_filtered.rds",
  "processed_data/sample_metadata_preprocessed.rds",
  "processed_data/gene_annotation_filtered.rds",
  "processed_data/sample_qc.rds",

  "results/preprocessing/gene_filter_status.csv",
  "results/preprocessing/sample_qc.csv",
  "results/preprocessing/qc_flagged_samples.csv",
  "results/preprocessing/workflow_mapping.csv",
  "results/preprocessing/gene_type_comparison.csv",
  "results/preprocessing/preprocessing_summary.csv",
  "results/preprocessing/final_validation.csv",
  "results/preprocessing/session_info.txt"
)

# Membuat tabel pemeriksaan file
saved_files <- data.frame(
  Nama_File = basename(preprocessing_files),

  Lokasi = dirname(preprocessing_files),

  Tersedia = file.exists(preprocessing_files),

  Ukuran_KB = round(
    file.info(preprocessing_files)$size / 1024,
    2
  )
)

print(saved_files)

# Memastikan seluruh file tersedia
stopifnot(
  all(saved_files$Tersedia),
  all(saved_files$Ukuran_KB > 0)
)

# Menghitung jumlah file yang berhasil disimpan
cat(
  "Jumlah file berhasil disimpan:",
  sum(saved_files$Tersedia),
  "dari",
  length(preprocessing_files),
  "file.\n"
)

## -------------------------------------------------------------
# Membuat tabel validasi file RDS
saved_data_validation <- data.frame(
  Komponen = c(
    "Filtered Count Matrix",
    "Metadata Sampel",
    "Anotasi Gen",
    "Sample Quality Control"
  ),

  Hasil = c(
    identical(
      readRDS("processed_data/counts_filtered.rds"),
      counts_filtered
    ),

    identical(
      readRDS(
        "processed_data/sample_metadata_preprocessed.rds"
      ),
      metadata
    ),

    identical(
      readRDS(
        "processed_data/gene_annotation_filtered.rds"
      ),
      gene_annotation_filtered
    ),

    identical(
      readRDS("processed_data/sample_qc.rds"),
      sample_qc
    )
  )
)

# Menambahkan status validasi
saved_data_validation$Status <- ifelse(
  saved_data_validation$Hasil,
  "Valid",
  "Tidak Valid"
)

print(saved_data_validation)

# Memastikan seluruh file RDS dapat dibaca
# dan memiliki isi yang sama
stopifnot(
  all(saved_data_validation$Hasil)
)

## -------------------------------------------------------------
# Daftar file dataset asli
original_files <- c(
  "processed_data/counts_matrix.rds",
  "processed_data/sample_metadata.rds",
  "processed_data/gene_annotation.rds"
)

# Memeriksa keberadaan file asli
original_file_validation <- data.frame(
  Nama_File = basename(original_files),
  Tersedia = file.exists(original_files)
)

print(original_file_validation)

stopifnot(
  all(original_file_validation$Tersedia)
)

cat("Seluruh file dataset asli tetap tersedia.\n")

## -------------------------------------------------------------
# Memastikan seluruh proses berhasil
stopifnot(
  all(final_validation$Hasil),
  all(saved_data_validation$Hasil),
  all(saved_files$Tersedia),
  all(original_file_validation$Tersedia)
)

cat("==========================================\n")
cat("TAHAP 2: PREPROCESSING DAN QUALITY CONTROL\n")
cat("==========================================\n")

cat(
  "Jumlah gen awal:",
  nrow(counts_mat), "\n"
)

cat(
  "Jumlah gen akhir:",
  nrow(counts_filtered), "\n"
)

cat(
  "Jumlah gen dikeluarkan:",
  genes_removed, "\n"
)

cat(
  "Jumlah sampel akhir:",
  ncol(counts_filtered), "\n"
)

cat(
  "Jumlah sampel Normal:",
  sum(metadata$condition == "Normal"), "\n"
)

cat(
  "Jumlah sampel TNBC:",
  sum(metadata$condition == "TNBC"), "\n"
)

cat(
  "Sampel memerlukan pemeriksaan lanjutan:",
  nrow(qc_flagged_samples), "\n"
)

cat(
  "Jumlah validasi dataset berhasil:",
  sum(final_validation$Hasil),
  "dari",
  nrow(final_validation), "\n"
)

cat(
  "Jumlah file berhasil disimpan:",
  sum(saved_files$Tersedia),
  "dari",
  length(preprocessing_files), "\n"
)

cat("==========================================\n")
cat("STATUS: TAHAP 2 BERHASIL DISELESAIKAN\n")
cat("Dataset siap digunakan pada tahap DESeq2.\n")
cat("==========================================\n")

