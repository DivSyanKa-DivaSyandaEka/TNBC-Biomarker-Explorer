## ----setup, include=FALSE-------------------------------------
knitr::opts_chunk$set(
  echo = TRUE,
  message = FALSE,
  warning = TRUE,
  error = FALSE
)


## -------------------------------------------------------------
# Membuat folder proyek
folders <- c(
  "raw_data",
  "metadata",
  "processed_data",
  "scripts",
  "results",
  "figures",
  "reports"
)

for (folder in folders) {
  dir.create(folder, showWarnings = FALSE)
}

# Memeriksa lokasi dan isi folder
getwd()
list.files()


## -------------------------------------------------------------
# Instalasi BiocManager jika belum tersedia
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Instalasi package untuk mengunduh TCGA
if (!requireNamespace("TCGAbiolinks", quietly = TRUE)) {
  BiocManager::install(
    "TCGAbiolinks",
    update = FALSE,
    ask = FALSE
  )
}

## -------------------------------------------------------------
library(TCGAbiolinks)

packageVersion("TCGAbiolinks")


## -------------------------------------------------------------
# Memeriksa ketersediaan metadata klinis lokal
if (file.exists("metadata/clinical_brca.rds")) {

  cat("Metadata klinis sudah tersedia di lokal.\n")
  cat("Pengunduhan ulang tidak diperlukan.\n")

} else {

  # Mencari data klinis TCGA-BRCA
  query_clinical <- GDCquery(
    project = "TCGA-BRCA",
    data.category = "Clinical",
    data.type = "Clinical Supplement",
    data.format = "BCR Biotab"
  )

  # Memeriksa hasil pencarian
  clinical_files <- getResults(query_clinical)

  print(dim(clinical_files))
  print(head(clinical_files))

  # Mengunduh file klinis
  GDCdownload(
    query_clinical,
    method = "api",
    directory = "raw_data"
  )
}


## -------------------------------------------------------------
# Membaca metadata klinis
if (file.exists("metadata/clinical_brca.rds")) {

  # Membaca metadata dari penyimpanan lokal
  clinical_brca <- readRDS(
    "metadata/clinical_brca.rds"
  )

  cat("Metadata klinis berhasil dimuat dari lokal.\n")

} else {

  # Membaca data klinis yang sudah diunduh
  clinical_all <- GDCprepare(
    query_clinical,
    directory = "raw_data"
  )

  # Melihat daftar tabel yang tersedia
  print(names(clinical_all))

  # Mengambil tabel klinis pasien
  clinical_brca <- clinical_all$clinical_patient_brca

  cat("Metadata klinis berhasil diproses.\n")
}

# Memastikan tabel tersedia
stopifnot(!is.null(clinical_brca))

# Melihat dimensi dataset
dim(clinical_brca)


## -------------------------------------------------------------
# Kolom yang dibutuhkan
required_cols <- c(
  "bcr_patient_barcode",
  "er_status_by_ihc",
  "pr_status_by_ihc",
  "her2_status_by_ihc",
  "her2_fish_status"
)

# Memeriksa ketersediaan kolom
required_cols %in% colnames(clinical_brca)

# Menampilkan kolom yang belum tersedia
setdiff(required_cols, colnames(clinical_brca))


## -------------------------------------------------------------
# Memeriksa distribusi ER
table(clinical_brca$er_status_by_ihc,
      useNA = "ifany")

# Memeriksa distribusi PR
table(clinical_brca$pr_status_by_ihc,
      useNA = "ifany")

# Memeriksa distribusi HER2
table(clinical_brca$her2_status_by_ihc,
      useNA = "ifany")

# Memeriksa hasil HER2 FISH
table(clinical_brca$her2_fish_status,
      useNA = "ifany")


## -------------------------------------------------------------
# Menyimpan dalam format CSV
write.csv(
  clinical_brca,
  "metadata/clinical_brca.csv",
  row.names = FALSE
)

# Menyimpan dalam format RDS
saveRDS(
  clinical_brca,
  "metadata/clinical_brca.rds"
)


## ----cleaning-clinical----------------------------------------
# Mempertahankan baris dengan ID pasien TCGA yang valid
clinical_clean <- clinical_brca[
  grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$",
        clinical_brca$bcr_patient_barcode),
]

# Membandingkan dimensi sebelum dan sesudah cleaning
dim(clinical_brca)
dim(clinical_clean)

# Memeriksa duplikasi ID pasien
sum(duplicated(clinical_clean$bcr_patient_barcode))


## ----select-clinical-columns----------------------------------
library(dplyr)

clinical_selected <- clinical_clean %>%
  select(
    bcr_patient_barcode,
    gender,
    age_at_diagnosis,
    histological_type,
    ajcc_pathologic_tumor_stage,
    er_status_by_ihc,
    pr_status_by_ihc,
    her2_status_by_ihc,
    her2_fish_status
  )

dim(clinical_selected)
head(clinical_selected)


## ----check-her2-----------------------------------------------
table(
  clinical_selected$her2_status_by_ihc,
  clinical_selected$her2_fish_status,
  useNA = "ifany"
)


## ----filter-tnbc----------------------------------------------
tnbc_patients <- clinical_selected %>%
  filter(
    er_status_by_ihc == "Negative",
    pr_status_by_ihc == "Negative",
    
    (
      her2_status_by_ihc == "Negative" &
        (
          her2_fish_status %in% c(
            "Negative",
            "[Not Available]",
            "[Not Evaluated]"
          ) | is.na(her2_fish_status)
        )
    ) |
    (
      her2_status_by_ihc == "Equivocal" &
        her2_fish_status == "Negative"
    )
  )

# Menampilkan jumlah pasien TNBC
dim(tnbc_patients)

# Melihat data pasien TNBC
head(tnbc_patients)
View(tnbc_patients)


## ----save-tnbc-patients---------------------------------------
# Mengambil ID pasien TNBC
tnbc_ids <- unique(tnbc_patients$bcr_patient_barcode)

# Menghitung jumlah pasien unik
length(tnbc_ids)

# Menampilkan 10 ID pertama
head(tnbc_ids, 10)

# Menyimpan hasil seleksi
write.csv(
  tnbc_patients,
  "metadata/tnbc_patients.csv",
  row.names = FALSE
)

saveRDS(
  tnbc_ids,
  "metadata/tnbc_ids.rds"
)


## -------------------------------------------------------------
# Memeriksa ketersediaan metadata RNA-Seq lokal
use_selected_local <- file.exists(
  "metadata/selected_samples.rds"
)

if (use_selected_local) {

  cat("Metadata sampel terpilih sudah tersedia di lokal.\n")
  cat("Query RNA-Seq ulang tidak diperlukan.\n")

} else {

  if (file.exists("metadata/rnaseq_files.rds")) {

    # Membaca hasil query dari penyimpanan lokal
    rnaseq_files <- readRDS(
      "metadata/rnaseq_files.rds"
    )

    cat("Hasil query RNA-Seq berhasil dimuat dari lokal.\n")

  } else {

    # Mencari data RNA-Seq TCGA-BRCA
    query_rnaseq <- GDCquery(
      project = "TCGA-BRCA",
      data.category = "Transcriptome Profiling",
      data.type = "Gene Expression Quantification",
      workflow.type = "STAR - Counts",
      sample.type = c(
        "Primary Tumor",
        "Solid Tissue Normal"
      ),
      access = "open"
    )

    # Mengambil hasil query
    rnaseq_files <- getResults(query_rnaseq)

    # Menyimpan hasil query untuk penggunaan berikutnya
    saveRDS(
      rnaseq_files,
      "metadata/rnaseq_files.rds"
    )
  }

  # Memeriksa metadata RNA-Seq
  print(dim(rnaseq_files))
  print(colnames(rnaseq_files))
  print(head(rnaseq_files))
}


## -------------------------------------------------------------
# Memeriksa ketersediaan metadata sampel terpilih
if (use_selected_local) {

  # Membaca metadata sampel dari lokal
  selected_samples <- readRDS(
    "metadata/selected_samples.rds"
  )

  # Memisahkan kembali kelompok TNBC dan Normal
  tnbc_samples <- selected_samples %>%
    filter(condition == "TNBC")

  normal_samples <- selected_samples %>%
    filter(condition == "Normal")

  cat("Metadata sampel terpilih berhasil dimuat dari lokal.\n")

} else {

  # Memeriksa jumlah file berdasarkan jenis jaringan
  print(table(rnaseq_files$sample_type))

  # Memeriksa informasi identitas sampel
  print(head(rnaseq_files[, c(
    "cases",
    "cases.submitter_id",
    "sample.submitter_id",
    "sample_type"
  )]))

  # Menyeleksi jaringan tumor milik pasien TNBC
  tnbc_samples <- rnaseq_files %>%
    filter(
      sample_type == "Primary Tumor",
      cases.submitter_id %in% tnbc_ids
    )

  # Menyeleksi jaringan normal
  normal_samples <- rnaseq_files %>%
    filter(sample_type == "Solid Tissue Normal")

  # Memberikan label kondisi
  tnbc_samples$condition <- "TNBC"
  normal_samples$condition <- "Normal"

  # Menggabungkan kedua kelompok
  selected_samples <- bind_rows(
    tnbc_samples,
    normal_samples
  )
}

# Memastikan label sampel sesuai
stopifnot(
  all(tnbc_samples$sample_type == "Primary Tumor"),
  all(normal_samples$sample_type == "Solid Tissue Normal"),
  all(tnbc_samples$cases.submitter_id %in% tnbc_ids)
)

# Memeriksa jumlah file TNBC
cat("\nJumlah file TNBC:", nrow(tnbc_samples), "\n")

# Memeriksa jumlah pasien TNBC unik
cat(
  "Jumlah pasien TNBC unik:",
  length(unique(tnbc_samples$cases.submitter_id)),
  "\n"
)

# Memeriksa jumlah file normal
cat("\nJumlah file Normal:", nrow(normal_samples), "\n")

# Memeriksa jumlah pasien normal unik
cat(
  "Jumlah pasien Normal unik:",
  length(unique(normal_samples$cases.submitter_id)),
  "\n"
)

# Memeriksa dimensi metadata sampel terpilih
cat("\nDimensi metadata sampel terpilih:\n")
print(dim(selected_samples))

# Memeriksa distribusi kelas
cat("\nDistribusi kelas:\n")
print(table(selected_samples$condition))


## -------------------------------------------------------------
# Duplikasi ID file
sum(duplicated(selected_samples$file_id))

# Duplikasi ID sampel
sum(duplicated(
  selected_samples$sample.submitter_id
))

# Jumlah file per pasien pada masing-masing kondisi
duplicate_patients <- selected_samples %>%
  count(cases.submitter_id, condition) %>%
  filter(n > 1)

duplicate_patients

## -------------------------------------------------------------
# Pemeriksaan FFPE
table(
  selected_samples$condition,
  selected_samples$is_ffpe,
  useNA = "ifany"
)


## -------------------------------------------------------------
# Mencari pasien yang memiliki tumor dan normal
paired_patients <- intersect(
  tnbc_samples$cases.submitter_id,
  normal_samples$cases.submitter_id
)

# Menghitung jumlah pasien berpasangan
length(paired_patients)


## -------------------------------------------------------------
# Menghitung ukuran keseluruhan file dalam MiB
total_size_mib <- sum(
  as.numeric(selected_samples$file_size),
  na.rm = TRUE
) / 1024^2

round(total_size_mib, 2)


## -------------------------------------------------------------
# Menyimpan daftar sampel
sample_metadata <- selected_samples %>%
  select(
    file_id,
    file_name,
    cases,
    cases.submitter_id,
    sample.submitter_id,
    sample_type,
    condition,
    is_ffpe,
    file_size
  )

write.csv(
  sample_metadata,
  "metadata/selected_samples.csv",
  row.names = FALSE
)

saveRDS(
  selected_samples,
  "metadata/selected_samples.rds"
)


## -------------------------------------------------------------
cat("=== RINGKASAN DATASET ===\n")

cat("Kandidat pasien TNBC:", length(tnbc_ids), "\n")
cat("File TNBC:", nrow(tnbc_samples), "\n")
cat("File Normal:", nrow(normal_samples), "\n")
cat("Total file:", nrow(selected_samples), "\n")

cat("Duplikasi file:",
    sum(duplicated(selected_samples$file_id)), "\n")

cat("Duplikasi sampel:",
    sum(duplicated(selected_samples$sample.submitter_id)),
    "\n")

cat("Pasien berpasangan:",
    length(paired_patients), "\n")

cat("Ukuran data:",
    round(total_size_mib, 2), "MiB\n")

cat("\n=== DISTRIBUSI KELAS ===\n")
print(table(selected_samples$condition))

cat("\n=== PEMERIKSAAN FFPE ===\n")
print(table(
  selected_samples$condition,
  selected_samples$is_ffpe,
  useNA = "ifany"
))

cat("\n=== DUPLIKASI PASIEN PER KONDISI ===\n")
print(duplicate_patients)


## -------------------------------------------------------------
# Memeriksa sampel dari tiga pasien
multiple_samples <- tnbc_samples %>%
  filter(
    cases.submitter_id %in%
      duplicate_patients$cases.submitter_id
  ) %>%
  select(
    cases.submitter_id,
    sample.submitter_id,
    cases,
    file_id,
    file_size
  )

print(multiple_samples)

## -------------------------------------------------------------
# Memilih satu sampel tumor per pasien
tnbc_final <- tnbc_samples %>%
  arrange(sample.submitter_id, file_id) %>%
  distinct(
    cases.submitter_id,
    .keep_all = TRUE
  )

# Memeriksa jumlah sampel
dim(tnbc_final)

# Memeriksa duplikasi pasien
sum(duplicated(tnbc_final$cases.submitter_id))


## -------------------------------------------------------------
# Mengeluarkan sampel normal dari pasien TNBC
normal_final <- normal_samples %>%
  filter(
    !cases.submitter_id %in%
      tnbc_final$cases.submitter_id
  )

# Memeriksa jumlah sampel normal
dim(normal_final)


## -------------------------------------------------------------
# Menggabungkan TNBC dan Normal
final_samples <- bind_rows(
  tnbc_final,
  normal_final
)

# Memeriksa dimensi
dim(final_samples)

# Memeriksa distribusi kelas
table(final_samples$condition)

# Memeriksa duplikasi pasien
sum(duplicated(final_samples$cases.submitter_id))

# Memeriksa duplikasi sampel
sum(duplicated(final_samples$sample.submitter_id))

# Memeriksa duplikasi file
sum(duplicated(final_samples$file_id))


## -------------------------------------------------------------
# Menyimpan metadata final
write.csv(
  final_samples,
  "metadata/final_samples.csv",
  row.names = FALSE
)

saveRDS(
  final_samples,
  "metadata/final_samples.rds"
)

# Menghitung ukuran file final dalam MiB
final_size_mib <- sum(
  as.numeric(final_samples$file_size)
) / 1024^2

round(final_size_mib, 2)


## -------------------------------------------------------------
# Mengambil barcode sampel
final_barcodes <- as.character(
  final_samples$sample.submitter_id
)

# Memeriksa jumlah barcode
length(final_barcodes)

# Menampilkan 10 barcode pertama
head(final_barcodes, 10)

# Mencari file RNA-Seq yang tersedia di lokal
local_files <- list.files(
  path = "raw_data",
  pattern = "augmented_star_gene_counts\\.tsv$",
  recursive = TRUE,
  full.names = TRUE
)

# Memeriksa file yang belum tersedia
missing_files <- setdiff(
  final_samples$file_name,
  basename(local_files)
)

# Memeriksa kelengkapan file lokal
all_files_available <- length(missing_files) == 0

cat(
  "Jumlah file yang dibutuhkan:",
  nrow(final_samples), "\n"
)

cat(
  "Jumlah file yang tersedia:",
  nrow(final_samples) - length(missing_files), "\n"
)

cat(
  "Jumlah file yang belum tersedia:",
  length(missing_files), "\n"
)

## -------------------------------------------------------------
# Memeriksa ketersediaan query final
if (file.exists("metadata/query_final.rds")) {

  # Membaca query dari penyimpanan lokal
  query_final <- readRDS(
    "metadata/query_final.rds"
  )

  cat("Query final berhasil dimuat dari lokal.\n")

} else if (!all_files_available) {

  # Melakukan query jika file belum lengkap
  query_final <- GDCquery(
    project = "TCGA-BRCA",
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts",
    sample.type = c(
      "Primary Tumor",
      "Solid Tissue Normal"
    ),
    barcode = final_barcodes,
    access = "open"
  )

  cat("Query final berhasil dilakukan melalui GDC.\n")

} else {

  query_final <- NULL

  cat("Seluruh file tersedia. Query baru tidak diperlukan.\n")
}

# Memeriksa hasil query jika tersedia
if (!is.null(query_final)) {

  final_query_files <- TCGAbiolinks::getResults(query_final)

  # Memeriksa dimensi hasil query
  print(dim(final_query_files))

  # Memeriksa jenis jaringan
  print(table(final_query_files$sample_type))

  # Memastikan ID file sesuai
  file_id_valid <- setequal(
    final_samples$file_id,
    final_query_files$file_id
  )

  print(file_id_valid)

  # Validasi keamanan
  stopifnot(
    nrow(final_query_files) == nrow(final_samples),
    !anyDuplicated(final_query_files$file_id),
    file_id_valid
  )

  # Menyimpan query yang telah divalidasi
  saveRDS(
    query_final,
    "metadata/query_final.rds"
  )
}

## -------------------------------------------------------------
# Memeriksa kebutuhan pengunduhan
if (all_files_available) {

  cat("Seluruh file RNA-Seq sudah tersedia di lokal.\n")
  cat("Pengunduhan ulang tidak diperlukan.\n")

} else {

  # Memastikan query tersedia
  stopifnot(!is.null(query_final))

  # Mengatur batas waktu koneksi
  options(timeout = 3600)

  # Mengunduh RNA-Seq STAR Counts
  GDCdownload(
    query_final,
    method = "api",
    directory = "raw_data",
    files.per.chunk = 20
  )

  cat("Proses pengunduhan selesai.\n")
}


## -------------------------------------------------------------
# Mencari seluruh file STAR Counts
downloaded_files <- list.files(
  path = "raw_data",
  pattern = "augmented_star_gene_counts\\.tsv$",
  recursive = TRUE,
  full.names = TRUE
)

# Menghitung jumlah file
length(downloaded_files)

# Menampilkan 5 lokasi file pertama
head(downloaded_files, 5)

## -------------------------------------------------------------
# Memeriksa file yang belum tersedia
missing_files <- setdiff(
  final_samples$file_name,
  basename(downloaded_files)
)

# Menghitung jumlah file yang belum tersedia
length(missing_files)

print(missing_files)

## -------------------------------------------------------------
# Menyesuaikan urutan file dengan metadata
file_paths <- downloaded_files[
  match(
    final_samples$file_name,
    basename(downloaded_files)
  )
]

stopifnot(
  !anyNA(file_paths),
  all(file.exists(file_paths))
)

# Membandingkan ukuran file
size_valid <- file.info(file_paths)$size ==
  as.numeric(final_samples$file_size)

table(size_valid)

# Memeriksa checksum MD5
md5_valid <- unname(tools::md5sum(file_paths)) ==
  as.character(final_samples$md5sum)

table(md5_valid)

stopifnot(
  all(size_valid),
  all(md5_valid)
)


## -------------------------------------------------------------
# Membaca satu file STAR Counts
first_sample <- read.delim(
  file_paths[1],
  header = TRUE,
  sep = "\t",
  comment.char = "#",
  check.names = FALSE
)

# Memeriksa dimensi file
dim(first_sample)

# Memeriksa nama kolom
colnames(first_sample)

# Melihat isi data
head(first_sample, 10)

## -------------------------------------------------------------
# Membuat fungsi pembacaan STAR Counts
read_star_counts <- function(path) {

  data <- read.delim(
    path,
    header = TRUE,
    sep = "\t",
    comment.char = "#",
    check.names = FALSE
  )

  # Memastikan kolom yang diperlukan tersedia
  stopifnot(
    all(c(
      "gene_id",
      "gene_name",
      "gene_type",
      "unstranded"
    ) %in% colnames(data))
  )

  # Mempertahankan baris dengan Ensembl Gene ID
  data <- data[
    grepl("^ENSG", data$gene_id),
    c("gene_id", "gene_name",
      "gene_type", "unstranded")
  ]

  return(data)
}

# Mencoba fungsi pada file pertama
sample_test <- read_star_counts(file_paths[1])

dim(sample_test)
head(sample_test)

## -------------------------------------------------------------
# Mengambil informasi gen dari file pertama
gene_annotation <- sample_test[, c(
  "gene_id",
  "gene_name",
  "gene_type"
)]

# Memeriksa duplikasi ID gen
sum(duplicated(gene_annotation$gene_id))

# Memeriksa dimensi anotasi
dim(gene_annotation)

# Melihat contoh anotasi
head(gene_annotation)


## -------------------------------------------------------------
# Memastikan seluruh file tersedia
stopifnot(
  length(file_paths) == nrow(final_samples),
  all(file.exists(file_paths)),
  !anyDuplicated(file_paths),
  !anyDuplicated(gene_annotation$gene_id)
)

# Memeriksa ketersediaan count matrix lokal
if (file.exists("processed_data/counts_matrix.rds")) {

  # Membaca count matrix dari penyimpanan lokal
  counts_mat <- readRDS(
    "processed_data/counts_matrix.rds"
  )

  # Memastikan count matrix sesuai dengan dataset
  stopifnot(
    is.matrix(counts_mat),
    is.integer(counts_mat),

    identical(
      rownames(counts_mat),
      gene_annotation$gene_id
    ),

    identical(
      colnames(counts_mat),
      final_samples$sample.submitter_id
    )
  )

  cat("Count matrix berhasil dimuat dari lokal.\n")
  cat("Penggabungan ulang tidak diperlukan.\n")

} else {

  # Membuat matriks kosong
  counts_mat <- matrix(
    0L,
    nrow = nrow(gene_annotation),
    ncol = nrow(final_samples)
  )

  # Menentukan nama baris dan kolom
  rownames(counts_mat) <- gene_annotation$gene_id

  colnames(counts_mat) <-
    final_samples$sample.submitter_id

  # Menggabungkan seluruh file
  for (i in seq_along(file_paths)) {

    sample_data <- read_star_counts(file_paths[i])

    # Memastikan daftar gen sama
    stopifnot(
      !anyDuplicated(sample_data$gene_id),
      setequal(
        gene_annotation$gene_id,
        sample_data$gene_id
      )
    )

    # Menyesuaikan urutan gen
    idx_gene <- match(
      gene_annotation$gene_id,
      sample_data$gene_id
    )

    # Mengambil raw counts
    values <- sample_data$unstranded[idx_gene]

    # Memastikan count valid
    stopifnot(
      all(is.finite(values)),
      all(values >= 0),
      all(values %% 1 == 0),
      all(values <= .Machine$integer.max)
    )

    counts_mat[, i] <- as.integer(values)

    # Menampilkan progress
    if (i %% 10 == 0 || i == length(file_paths)) {
      cat(
        "Memproses sampel:",
        i, "/", length(file_paths), "\n"
      )
    }
  }

  cat("Penggabungan data selesai!\n")
}


## -------------------------------------------------------------
# Memeriksa dimensi count matrix
dim(counts_mat)

# Melihat contoh isi count matrix
counts_mat[1:6, 1:6]

# Melihat ID gen
head(rownames(counts_mat))

# Melihat ID sampel
head(colnames(counts_mat))

# Memeriksa tipe data
typeof(counts_mat)

# Memeriksa ukuran objek dalam memori
format(object.size(counts_mat), units = "MB")


## -------------------------------------------------------------
# Membuat metadata sampel
metadata <- data.frame(
  sample_id = final_samples$sample.submitter_id,
  patient_id = final_samples$cases.submitter_id,
  condition = final_samples$condition
)

# Menetapkan ID sampel sebagai nama baris
rownames(metadata) <- metadata$sample_id

# Menetapkan Normal sebagai kelompok referensi
metadata$condition <- factor(
  metadata$condition,
  levels = c("Normal", "TNBC")
)

# Memeriksa hasil metadata
dim(metadata)
head(metadata)
table(metadata$condition)

# Memeriksa kesesuaian urutan
identical(
  colnames(counts_mat),
  rownames(metadata)
)


## -------------------------------------------------------------
cat("=== VALIDASI DATASET ===\n")

cat("Jumlah gen:",
    nrow(counts_mat), "\n")

cat("Jumlah sampel:",
    ncol(counts_mat), "\n")

cat("Missing value:",
    sum(is.na(counts_mat)), "\n")

cat("Count negatif:",
    sum(counts_mat < 0), "\n")

cat("Count bukan bilangan bulat:",
    sum(counts_mat %% 1 != 0), "\n")

cat("Duplikasi ID gen:",
    sum(duplicated(rownames(counts_mat))), "\n")

cat("Duplikasi ID sampel:",
    sum(duplicated(colnames(counts_mat))), "\n")

cat("Duplikasi ID pasien:",
    sum(duplicated(metadata$patient_id)), "\n")

cat("Kesesuaian metadata:",
    identical(
      colnames(counts_mat),
      rownames(metadata)
    ), "\n")

cat("\n=== DISTRIBUSI KELAS ===\n")
print(table(metadata$condition))


## -------------------------------------------------------------
# Mengambil kode jenis jaringan dari barcode sampel
sample_type_code <- substr(
  metadata$sample_id,
  14,
  15
)

# Memeriksa kesesuaian label dan jenis jaringan
table(
  Condition = metadata$condition,
  Sample_Type = sample_type_code
)


## -------------------------------------------------------------
# Memastikan label sesuai dengan jenis jaringan
stopifnot(
  all(sample_type_code[
    metadata$condition == "TNBC"
  ] == "01"),

  all(sample_type_code[
    metadata$condition == "Normal"
  ] == "11"),

  all(metadata$patient_id[
    metadata$condition == "TNBC"
  ] %in% tnbc_ids)
)

cat("Validasi label sampel berhasil.\n")


## -------------------------------------------------------------
# Validasi akhir dataset
stopifnot(
  # Memeriksa struktur dan tipe data
  is.matrix(counts_mat),
  is.integer(counts_mat),

  # Memeriksa dimensi dataset
  nrow(counts_mat) == 60660,
  ncol(counts_mat) == 241,

  # Memeriksa kesesuaian dimensi
  ncol(counts_mat) == nrow(metadata),
  nrow(counts_mat) == nrow(gene_annotation),

  # Memeriksa kesesuaian identitas sampel
  identical(
    colnames(counts_mat),
    rownames(metadata)
  ),

  identical(
    colnames(counts_mat),
    metadata$sample_id
  ),

  # Memeriksa kesesuaian identitas gen
  identical(
    rownames(counts_mat),
    gene_annotation$gene_id
  ),

  # Memeriksa validitas raw counts
  !anyNA(counts_mat),
  all(counts_mat >= 0),
  all(counts_mat %% 1 == 0),

  # Memeriksa duplikasi identitas
  !anyDuplicated(rownames(counts_mat)),
  !anyDuplicated(colnames(counts_mat)),
  !anyDuplicated(metadata$patient_id),

  # Memeriksa kelengkapan metadata
  !anyNA(metadata$sample_id),
  !anyNA(metadata$patient_id),
  !anyNA(metadata$condition),

  # Memeriksa jumlah sampel setiap kelompok
  sum(metadata$condition == "TNBC") == 140,
  sum(metadata$condition == "Normal") == 101,

  # Memastikan setiap sampel memiliki count
  all(colSums(counts_mat) > 0)
)

cat("Seluruh validasi dataset berhasil.\n")


## -------------------------------------------------------------
# Menyimpan count matrix
saveRDS(
  counts_mat,
  "processed_data/counts_matrix.rds"
)

# Menyimpan metadata
saveRDS(
  metadata,
  "processed_data/sample_metadata.rds"
)

# Menyimpan anotasi gen
saveRDS(
  gene_annotation,
  "processed_data/gene_annotation.rds"
)

# Menyimpan metadata dalam CSV
write.csv(
  metadata,
  "processed_data/sample_metadata.csv",
  row.names = FALSE
)

# Menyimpan anotasi dalam CSV
write.csv(
  gene_annotation,
  "processed_data/gene_annotation.csv",
  row.names = FALSE
)

# Memeriksa file hasil penyimpanan
list.files("processed_data")


## -------------------------------------------------------------
# Memeriksa versi rilis dataset
unique(final_samples$data_release)

# Memeriksa versi workflow RNA-Seq
unique(final_samples$analysis_workflow_version)

# Memeriksa informasi anotasi gen
readLines(file_paths[1], n = 2)

## -------------------------------------------------------------
# Memeriksa distribusi versi rilis berdasarkan kondisi
table(
  final_samples$condition,
  final_samples$data_release,
  useNA = "ifany"
)

# Memeriksa distribusi versi workflow berdasarkan kondisi
table(
  final_samples$condition,
  final_samples$analysis_workflow_version,
  useNA = "ifany"
)

# Memeriksa versi anotasi seluruh file RNA-Seq
gene_models <- vapply(
  file_paths,
  function(path) readLines(path, n = 1),
  FUN.VALUE = character(1),
  USE.NAMES = FALSE
)

table(gene_models)


## -------------------------------------------------------------
# Menampilkan informasi environment R
sessionInfo()

# Menyimpan informasi environment R
capture.output(
  sessionInfo(),
  file = "metadata/session_info.txt"
)

## -------------------------------------------------------------
# Memeriksa ketersediaan file session info
file.exists("metadata/session_info.txt")

