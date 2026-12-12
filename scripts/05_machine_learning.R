## ----setup, include=FALSE-------------------------------------
knitr::opts_chunk$set(
  echo = TRUE,
  message = FALSE,
  warning = TRUE,
  error = FALSE,
  fig.width = 10,
  fig.height = 7,
  dpi = 300
)


## -------------------------------------------------------------
# Memeriksa lokasi folder utama proyek
getwd()

# Memeriksa isi folder utama proyek
list.files()

# Memeriksa file data hasil pengolahan
list.files("processed_data")

# Memeriksa file hasil analisis
list.files("results", recursive = TRUE)


## -------------------------------------------------------------
# Menentukan folder penyimpanan hasil machine learning
folders <- c(
  "scripts",
  "reports",
  "processed_data/machine_learning",
  "results/machine_learning",
  "figures/machine_learning"
)

# Membuat folder yang diperlukan
for (folder in folders) {
  dir.create(
    folder,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# Memeriksa ketersediaan folder
folder_validation <- data.frame(
  Folder = folders,
  Tersedia = dir.exists(folders)
)

print(folder_validation)

# Memastikan seluruh folder berhasil dibuat
stopifnot(all(folder_validation$Tersedia))


## -------------------------------------------------------------
# Menentukan file input yang diperlukan
input_files <- c(
  "processed_data/counts_matrix.rds",
  "processed_data/sample_metadata.rds",
  "processed_data/gene_annotation.rds",
  "processed_data/model_metadata.rds",
  "results/preprocessing/sample_qc.csv",
  "results/deseq2/top20_TNBC_DGE.csv"
)

# Memeriksa ketersediaan file input
input_validation <- data.frame(
  File = input_files,
  Tersedia = file.exists(input_files)
)

# Menampilkan hasil pemeriksaan
print(input_validation)

# Memastikan seluruh file input tersedia
stopifnot(all(input_validation$Tersedia))

# Menampilkan ringkasan hasil validasi
cat(
  "Jumlah file input tersedia:",
  sum(input_validation$Tersedia),
  "dari",
  length(input_files),
  "file.\n"
)


## -------------------------------------------------------------
# Menentukan package yang diperlukan
required_packages <- c(
  "DESeq2",
  "randomForest",
  "e1071",
  "caret",
  "pROC",
  "ggplot2"
)

# Memeriksa ketersediaan package
package_available <- vapply(
  required_packages,
  requireNamespace,
  quietly = TRUE,
  FUN.VALUE = logical(1)
)

# Membuat tabel hasil pemeriksaan
package_validation <- data.frame(
  Package = required_packages,
  Tersedia = unname(package_available)
)

# Menampilkan hasil pemeriksaan
print(package_validation)

# Mengidentifikasi package yang belum tersedia
missing_packages <- required_packages[!package_available]

print(missing_packages)

# Menampilkan versi R yang digunakan
R.version.string


## -------------------------------------------------------------
# Memastikan seluruh package tersedia
stopifnot(all(package_available))

# Memanggil package yang diperlukan
library(DESeq2)
library(randomForest)
library(e1071)
library(caret)
library(pROC)
library(ggplot2)


## -------------------------------------------------------------
# Memeriksa versi package yang digunakan
package_versions <- data.frame(
  Package = required_packages,
  Versi = vapply(
    required_packages,
    function(pkg) as.character(packageVersion(pkg)),
    FUN.VALUE = character(1)
  ),
  row.names = NULL
)

# Menampilkan versi package
print(package_versions)


## -------------------------------------------------------------
# Menentukan random seed
random_seed <- 42

# Menetapkan seed untuk reproduksibilitas
set.seed(random_seed)

# Menampilkan seed yang digunakan
cat("Random seed:", random_seed, "\n")


## -------------------------------------------------------------
# Menyimpan informasi versi package
write.csv(
  package_versions,
  "results/machine_learning/package_versions.csv",
  row.names = FALSE
)

# Menyimpan informasi lingkungan komputasi
writeLines(
  capture.output(sessionInfo()),
  "results/machine_learning/session_info.txt"
)

# Menentukan file dokumentasi
documentation_files <- c(
  "results/machine_learning/package_versions.csv",
  "results/machine_learning/session_info.txt"
)

# Memeriksa ketersediaan file dokumentasi
documentation_validation <- data.frame(
  File = documentation_files,
  Tersedia = file.exists(documentation_files)
)

# Menampilkan hasil pemeriksaan
print(documentation_validation)

# Memastikan seluruh dokumentasi berhasil disimpan
stopifnot(all(documentation_validation$Tersedia))

cat(
  "Seluruh file dokumentasi berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Memanggil raw count matrix
counts_mat <- readRDS(
  "processed_data/counts_matrix.rds"
)

# Memanggil metadata sampel
metadata <- readRDS(
  "processed_data/sample_metadata.rds"
)

# Memanggil anotasi gen
gene_annotation <- readRDS(
  "processed_data/gene_annotation.rds"
)

# Memanggil metadata pemodelan
model_metadata <- readRDS(
  "processed_data/model_metadata.rds"
)


## -------------------------------------------------------------
# Memeriksa dimensi dataset
dim(counts_mat)
dim(metadata)
dim(gene_annotation)
dim(model_metadata)

# Memeriksa tipe objek
class(counts_mat)
class(metadata)
class(gene_annotation)
class(model_metadata)

# Memeriksa tipe penyimpanan raw counts
typeof(counts_mat)


## -------------------------------------------------------------
# Memeriksa identitas gen pada count matrix
head(rownames(counts_mat))

# Memeriksa identitas sampel pada count matrix
head(colnames(counts_mat))

# Memeriksa nama kolom metadata sampel
colnames(metadata)

# Memeriksa nama kolom anotasi gen
colnames(gene_annotation)

# Memeriksa nama kolom metadata pemodelan
colnames(model_metadata)

# Memeriksa identitas sampel pada metadata
head(rownames(metadata))
head(rownames(model_metadata))

# Menampilkan sebagian nilai raw counts
counts_mat[1:5, 1:5]


## -------------------------------------------------------------
# Memeriksa distribusi kondisi sampel
table(metadata$condition, useNA = "ifany")

# Memeriksa distribusi kondisi pada metadata pemodelan
table(model_metadata$condition, useNA = "ifany")

# Memeriksa distribusi workflow pengolahan data
table(
  model_metadata$condition,
  model_metadata$workflow_group,
  useNA = "ifany"
)


## -------------------------------------------------------------
# Memeriksa jumlah missing value
sum(is.na(counts_mat))

# Memeriksa jumlah nilai negatif
sum(counts_mat < 0, na.rm = TRUE)

# Memeriksa jumlah nilai bukan bilangan bulat
sum(
  counts_mat != floor(counts_mat),
  na.rm = TRUE
)

# Memeriksa jumlah nilai tidak finite
sum(!is.finite(counts_mat))

# Memeriksa nilai minimum dan maksimum raw counts
range(counts_mat)

# Memeriksa sampel dengan total count nol
sum(colSums(counts_mat) == 0)

# Memeriksa duplikasi ID gen
sum(duplicated(rownames(counts_mat)))

# Memeriksa duplikasi ID sampel
sum(duplicated(colnames(counts_mat)))


## -------------------------------------------------------------
# Memeriksa missing value pada setiap kolom metadata
colSums(is.na(metadata))

# Memeriksa missing value pada setiap kolom anotasi gen
colSums(is.na(gene_annotation))

# Memeriksa missing value pada metadata pemodelan
colSums(is.na(model_metadata))

# Memeriksa duplikasi ID sampel
sum(duplicated(metadata$sample_id))
sum(duplicated(model_metadata$sample_id))

# Memeriksa duplikasi ID pasien
sum(duplicated(metadata$patient_id))
sum(duplicated(model_metadata$patient_id))

# Memeriksa duplikasi ID gen pada anotasi
sum(duplicated(gene_annotation$gene_id))

# Memeriksa jumlah pasien unik
length(unique(metadata$patient_id))

# Memeriksa label kondisi sampel
unique(metadata$condition)
unique(model_metadata$condition)

# Memeriksa level faktor kondisi dan workflow
levels(model_metadata$condition)
levels(model_metadata$workflow_group)


## -------------------------------------------------------------
# Memeriksa kesesuaian sampel dengan metadata
identical(
  colnames(counts_mat),
  rownames(metadata)
)

# Memeriksa kesesuaian sampel dengan kolom sample_id
identical(
  colnames(counts_mat),
  as.character(metadata$sample_id)
)

# Memeriksa kesesuaian sampel dengan metadata pemodelan
identical(
  colnames(counts_mat),
  rownames(model_metadata)
)

# Memeriksa kesesuaian sampel dengan kolom sample_id
# pada metadata pemodelan
identical(
  colnames(counts_mat),
  as.character(model_metadata$sample_id)
)

# Memeriksa kesesuaian identitas dan urutan gen
identical(
  rownames(counts_mat),
  as.character(gene_annotation$gene_id)
)

# Memeriksa kesesuaian identitas pasien
identical(
  as.character(metadata$patient_id),
  as.character(model_metadata$patient_id)
)

# Memeriksa kesesuaian kondisi sampel
identical(
  as.character(metadata$condition),
  as.character(model_metadata$condition)
)


## -------------------------------------------------------------
# Membuat ringkasan validasi akhir dataset
dataset_validation <- data.frame(
  Pemeriksaan = c(
    "Dimensi raw count matrix",
    "Tipe data integer",
    "Tidak terdapat missing value pada counts",
    "Tidak terdapat nilai negatif",
    "Seluruh nilai counts finite",
    "Tidak terdapat sampel dengan total count nol",
    "Tidak terdapat duplikasi ID gen",
    "Tidak terdapat duplikasi ID sampel",
    "Metadata dan anotasi tanpa missing value",
    "Tidak terdapat duplikasi ID pasien",
    "Jumlah pasien unik sesuai",
    "ID gen pada anotasi unik",
    "ID sampel pada metadata unik",
    "Kesesuaian sampel dengan metadata",
    "Kesesuaian sampel dengan metadata pemodelan",
    "Kesesuaian identitas dan urutan gen",
    "Kesesuaian identitas pasien",
    "Kesesuaian kondisi sampel",
    "Distribusi kondisi sampel sesuai",
    "Distribusi workflow sesuai",
    "Level faktor kondisi dan workflow sesuai"
  ),
  Valid = c(
    identical(dim(counts_mat), c(60660L, 241L)),

    is.integer(counts_mat),

    !anyNA(counts_mat),

    all(counts_mat >= 0),

    all(is.finite(counts_mat)),

    all(colSums(counts_mat) > 0),

    anyDuplicated(rownames(counts_mat)) == 0,

    anyDuplicated(colnames(counts_mat)) == 0,

    !anyNA(metadata) &&
      !anyNA(gene_annotation) &&
      !anyNA(model_metadata),

    anyDuplicated(metadata$patient_id) == 0 &&
      anyDuplicated(model_metadata$patient_id) == 0,

    length(unique(metadata$patient_id)) == 241,

    anyDuplicated(gene_annotation$gene_id) == 0,

    anyDuplicated(metadata$sample_id) == 0 &&
      anyDuplicated(model_metadata$sample_id) == 0,

    identical(
      colnames(counts_mat),
      rownames(metadata)
    ) &&
      identical(
        colnames(counts_mat),
        as.character(metadata$sample_id)
      ),

    identical(
      colnames(counts_mat),
      rownames(model_metadata)
    ) &&
      identical(
        colnames(counts_mat),
        as.character(model_metadata$sample_id)
      ),

    identical(
      rownames(counts_mat),
      as.character(gene_annotation$gene_id)
    ),

    identical(
      as.character(metadata$patient_id),
      as.character(model_metadata$patient_id)
    ),

    identical(
      as.character(metadata$condition),
      as.character(model_metadata$condition)
    ),

    identical(
      as.integer(table(model_metadata$condition)),
      c(101L, 140L)
    ),

    identical(
      as.integer(
        table(
          model_metadata$condition,
          model_metadata$workflow_group
        )
      ),
      c(101L, 137L, 0L, 3L)
    ),

    identical(
      levels(model_metadata$condition),
      c("Normal", "TNBC")
    ) &&
      identical(
        levels(model_metadata$workflow_group),
        c("Workflow_1", "Workflow_2")
      )
  )
)

# Menampilkan hasil validasi akhir
print(dataset_validation)

# Memastikan seluruh pemeriksaan terpenuhi
stopifnot(all(dataset_validation$Valid))

# Menampilkan ringkasan hasil validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(dataset_validation$Valid),
  "dari",
  nrow(dataset_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Menyimpan hasil validasi dataset
write.csv(
  dataset_validation,
  "results/machine_learning/dataset_validation.csv",
  row.names = FALSE
)

# Memeriksa ketersediaan file hasil validasi
file.exists(
  "results/machine_learning/dataset_validation.csv"
)

# Memastikan file hasil validasi berhasil disimpan
stopifnot(
  file.exists(
    "results/machine_learning/dataset_validation.csv"
  )
)

# Menampilkan pesan hasil penyimpanan
cat(
  "Hasil validasi dataset berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Menentukan rasio pembagian dataset
train_ratio <- 0.8
test_ratio <- 0.2

# Menentukan jumlah fold cross-validation
n_folds <- 5

# Menentukan kelas positif
positive_class <- "TNBC"

# Menetapkan kembali random seed
set.seed(random_seed)

# Menampilkan konfigurasi evaluasi
evaluation_config <- data.frame(
  Parameter = c(
    "Random seed",
    "Rasio training",
    "Rasio testing",
    "Jumlah fold",
    "Kelas positif",
    "Dasar stratifikasi"
  ),
  Nilai = c(
    random_seed,
    train_ratio,
    test_ratio,
    n_folds,
    positive_class,
    "Condition dan workflow_group"
  )
)

print(evaluation_config)


## -------------------------------------------------------------
# Menentukan target pembagian setiap kelompok
split_plan <- data.frame(
  condition = c(
    "Normal",
    "TNBC",
    "TNBC"
  ),
  workflow_group = c(
    "Workflow_1",
    "Workflow_1",
    "Workflow_2"
  ),
  Total = c(101, 137, 3),
  Training = c(81, 110, 2),
  Testing = c(20, 27, 1)
)

# Menampilkan rancangan pembagian dataset
print(split_plan)

# Memeriksa konsistensi jumlah sampel
stopifnot(
  all(
    split_plan$Training + split_plan$Testing ==
      split_plan$Total
  ),
  sum(split_plan$Total) == nrow(model_metadata)
)

# Menampilkan total target pembagian
colSums(
  split_plan[, c("Total", "Training", "Testing")]
)


## -------------------------------------------------------------
# Menetapkan random seed sebelum pembagian dataset
set.seed(random_seed)

# Menyiapkan indeks data training
train_idx <- integer(0)

# Melakukan pengambilan sampel secara stratifikasi
for (i in seq_len(nrow(split_plan))) {

  # Mengidentifikasi sampel pada kelompok terkait
  group_idx <- which(
    model_metadata$condition ==
      split_plan$condition[i] &
    model_metadata$workflow_group ==
      split_plan$workflow_group[i]
  )

  # Memastikan jumlah sampel sesuai rancangan
  stopifnot(
    length(group_idx) == split_plan$Total[i]
  )

  # Mengambil sampel training secara acak
  selected_idx <- sample(
    group_idx,
    size = split_plan$Training[i],
    replace = FALSE
  )

  # Menggabungkan indeks training
  train_idx <- c(train_idx, selected_idx)
}

# Mengurutkan indeks training
train_idx <- sort(train_idx)

# Menentukan indeks testing
test_idx <- setdiff(
  seq_len(nrow(model_metadata)),
  train_idx
)

# Mengambil ID sampel training dan testing
train_ids <- model_metadata$sample_id[train_idx]
test_ids <- model_metadata$sample_id[test_idx]

# Memeriksa jumlah sampel
length(train_ids)
length(test_ids)


## -------------------------------------------------------------
# Membuat tabel pembagian dataset
split_assignment <- model_metadata[, c(
  "sample_id",
  "patient_id",
  "condition",
  "workflow_group"
)]

# Menentukan kelompok testing sebagai nilai awal
split_assignment$split <- "Testing"

# Menandai sampel training
split_assignment$split[train_idx] <- "Training"

# Menentukan urutan level pembagian dataset
split_assignment$split <- factor(
  split_assignment$split,
  levels = c("Training", "Testing")
)

# Menampilkan sebagian hasil pembagian dataset
head(split_assignment, 10)

# Memeriksa dimensi tabel pembagian dataset
dim(split_assignment)

# Memeriksa jumlah sampel training dan testing
table(split_assignment$split)

# Memeriksa distribusi kondisi
table(
  split_assignment$condition,
  split_assignment$split
)

# Memeriksa distribusi kondisi dan workflow
table(
  split_assignment$condition,
  split_assignment$workflow_group,
  split_assignment$split
)


## -------------------------------------------------------------
# Mengambil ID pasien pada data training
train_patient_ids <- model_metadata$patient_id[train_idx]

# Mengambil ID pasien pada data testing
test_patient_ids <- model_metadata$patient_id[test_idx]

# Memeriksa tumpang tindih ID sampel
overlap_samples <- intersect(
  as.character(train_ids),
  as.character(test_ids)
)

# Memeriksa tumpang tindih ID pasien
overlap_patients <- intersect(
  as.character(train_patient_ids),
  as.character(test_patient_ids)
)

# Menampilkan jumlah ID sampel yang tumpang tindih
cat(
  "Jumlah sampel yang tumpang tindih:",
  length(overlap_samples),
  "\n"
)

# Menampilkan jumlah ID pasien yang tumpang tindih
cat(
  "Jumlah pasien yang tumpang tindih:",
  length(overlap_patients),
  "\n"
)

# Memeriksa jumlah pasien unik pada setiap bagian
length(unique(train_patient_ids))
length(unique(test_patient_ids))

# Memeriksa cakupan seluruh sampel
length(unique(c(train_ids, test_ids)))


## -------------------------------------------------------------
# Membuat ringkasan validasi pembagian dataset
split_validation <- data.frame(
  Pemeriksaan = c(
    "Jumlah sampel training sesuai",
    "Jumlah sampel testing sesuai",
    "Seluruh sampel tercakup tepat satu kali",
    "Tidak terdapat tumpang tindih ID sampel",
    "Tidak terdapat tumpang tindih ID pasien",
    "ID pasien training unik",
    "ID pasien testing unik",
    "Distribusi kondisi sesuai",
    "Distribusi kondisi dan workflow sesuai",
    "Tidak terdapat missing value pada pembagian",
    "Kesesuaian penanda training dan testing",
    "Kesesuaian ID dengan raw count matrix"
  ),
  Valid = c(
    length(train_ids) == 193,

    length(test_ids) == 48,

    identical(
      sort(c(train_idx, test_idx)),
      seq_len(nrow(model_metadata))
    ),

    length(overlap_samples) == 0,

    length(overlap_patients) == 0,

    anyDuplicated(train_patient_ids) == 0,

    anyDuplicated(test_patient_ids) == 0,

    identical(
      as.integer(
        table(
          split_assignment$condition,
          split_assignment$split
        )
      ),
      c(81L, 112L, 20L, 28L)
    ),

    identical(
      as.integer(
        table(
          split_assignment$condition,
          split_assignment$workflow_group,
          split_assignment$split
        )
      ),
      c(
        81L, 110L, 0L, 2L,
        20L, 27L, 0L, 1L
      )
    ),

    !anyNA(split_assignment),

    all(split_assignment$split[train_idx] == "Training") &&
      all(split_assignment$split[test_idx] == "Testing"),

    identical(
      colnames(counts_mat)[train_idx],
      as.character(train_ids)
    ) &&
      identical(
        colnames(counts_mat)[test_idx],
        as.character(test_ids)
      )
  )
)

# Menampilkan hasil validasi
print(split_validation)

# Memastikan seluruh pemeriksaan terpenuhi
stopifnot(all(split_validation$Valid))

# Menampilkan ringkasan hasil validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(split_validation$Valid),
  "dari",
  nrow(split_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Menyimpan konfigurasi evaluasi
write.csv(
  evaluation_config,
  "results/machine_learning/evaluation_config.csv",
  row.names = FALSE
)

# Menyimpan hasil pembagian dataset
write.csv(
  split_assignment,
  "results/machine_learning/split_assignment.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi pembagian dataset
write.csv(
  split_validation,
  "results/machine_learning/split_validation.csv",
  row.names = FALSE
)

# Menentukan file hasil pembagian dataset
split_output_files <- c(
  "results/machine_learning/evaluation_config.csv",
  "results/machine_learning/split_assignment.csv",
  "results/machine_learning/split_validation.csv"
)

# Memeriksa ketersediaan file
split_output_validation <- data.frame(
  File = split_output_files,
  Tersedia = file.exists(split_output_files)
)

# Menampilkan hasil pemeriksaan
print(split_output_validation)

# Memastikan seluruh file berhasil disimpan
stopifnot(all(split_output_validation$Tersedia))

cat(
  "Seluruh hasil pembagian dataset berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Mengambil metadata khusus data training
fold_assignment <- split_assignment[
  train_idx,
  c(
    "sample_id",
    "patient_id",
    "condition",
    "workflow_group"
  ),
  drop = FALSE
]

# Menyiapkan kolom penanda fold
fold_assignment$fold <- NA_integer_

# Memeriksa dimensi metadata cross-validation
dim(fold_assignment)

# Memeriksa distribusi kondisi dan workflow
table(
  fold_assignment$condition,
  fold_assignment$workflow_group
)


## -------------------------------------------------------------
# Mengidentifikasi sampel Normal Workflow_1
normal_idx <- which(
  fold_assignment$condition == "Normal" &
  fold_assignment$workflow_group == "Workflow_1"
)

# Mengidentifikasi sampel TNBC Workflow_1
tnbc_w1_idx <- which(
  fold_assignment$condition == "TNBC" &
  fold_assignment$workflow_group == "Workflow_1"
)

# Mengidentifikasi sampel TNBC Workflow_2
tnbc_w2_idx <- which(
  fold_assignment$condition == "TNBC" &
  fold_assignment$workflow_group == "Workflow_2"
)

# Menampilkan jumlah sampel setiap kelompok
length(normal_idx)
length(tnbc_w1_idx)
length(tnbc_w2_idx)

# Memastikan jumlah sampel sesuai
stopifnot(
  length(normal_idx) == 81,
  length(tnbc_w1_idx) == 110,
  length(tnbc_w2_idx) == 2
)


## -------------------------------------------------------------
# Menetapkan random seed sebelum pembentukan fold
set.seed(random_seed)

# Menentukan urutan fold secara acak
fold_order <- sample(seq_len(n_folds))

# Membagi sampel Normal Workflow_1
fold_assignment$fold[normal_idx] <- sample(
  rep(
    fold_order,
    length.out = length(normal_idx)
  )
)

# Membagi sampel TNBC Workflow_1
fold_assignment$fold[tnbc_w1_idx] <- sample(
  rep(
    fold_order,
    length.out = length(tnbc_w1_idx)
  )
)

# Menghitung jumlah sampel Normal pada setiap fold
normal_fold_counts <- tabulate(
  fold_assignment$fold[normal_idx],
  nbins = n_folds
)

# Menentukan fold dengan jumlah sampel Normal terkecil
eligible_folds <- which(
  normal_fold_counts == min(normal_fold_counts)
)

# Menempatkan sampel TNBC Workflow_2
# pada dua fold yang berbeda
fold_assignment$fold[tnbc_w2_idx] <- sample(
  eligible_folds,
  size = length(tnbc_w2_idx),
  replace = FALSE
)

# Memeriksa seluruh sampel telah memperoleh nomor fold
stopifnot(
  !anyNA(fold_assignment$fold),
  all(fold_assignment$fold %in% seq_len(n_folds))
)

# Menampilkan jumlah sampel setiap fold
table(fold_assignment$fold)


## -------------------------------------------------------------
# Memeriksa jumlah sampel setiap fold
table(fold_assignment$fold)

# Memeriksa distribusi kondisi pada setiap fold
table(
  fold_assignment$condition,
  fold_assignment$fold
)

# Memeriksa distribusi workflow pada setiap fold
table(
  fold_assignment$workflow_group,
  fold_assignment$fold
)

# Memeriksa distribusi kondisi dan workflow
# pada setiap fold
table(
  fold_assignment$condition,
  fold_assignment$workflow_group,
  fold_assignment$fold
)

# Menampilkan pembagian sampel Workflow_2
fold_assignment[
  fold_assignment$workflow_group == "Workflow_2",
  c("condition", "workflow_group", "fold")
]


## -------------------------------------------------------------
# Memastikan urutan sampel fold sesuai data training
stopifnot(
  identical(
    as.character(fold_assignment$sample_id),
    as.character(train_ids)
  )
)

# Menyiapkan daftar pembagian cross-validation
cv_splits <- vector(
  mode = "list",
  length = n_folds
)

# Menentukan data pelatihan dan validasi setiap iterasi
for (k in seq_len(n_folds)) {

  # Menentukan indeks pelatihan
  fit_idx <- train_idx[
    fold_assignment$fold != k
  ]

  # Menentukan indeks validasi
  val_idx <- train_idx[
    fold_assignment$fold == k
  ]

  # Menyimpan indeks setiap iterasi
  cv_splits[[k]] <- list(
    train_idx = fit_idx,
    validation_idx = val_idx
  )
}

# Memberikan nama pada setiap iterasi
names(cv_splits) <- paste0(
  "Fold_",
  seq_len(n_folds)
)

# Menampilkan jumlah sampel setiap iterasi
cv_distribution <- data.frame(
  Fold = seq_len(n_folds),

  Training = sapply(
    cv_splits,
    function(x) length(x$train_idx)
  ),

  Validation = sapply(
    cv_splits,
    function(x) length(x$validation_idx)
  ),

  row.names = NULL
)

print(cv_distribution)


## -------------------------------------------------------------
# Menyiapkan daftar ringkasan setiap iterasi
cv_summary_list <- vector(
  mode = "list",
  length = n_folds
)

# Memeriksa distribusi setiap iterasi
for (k in seq_len(n_folds)) {

  # Mengambil metadata pelatihan
  fit_metadata <- model_metadata[
    cv_splits[[k]]$train_idx,
    ,
    drop = FALSE
  ]

  # Mengambil metadata validasi
  val_metadata <- model_metadata[
    cv_splits[[k]]$validation_idx,
    ,
    drop = FALSE
  ]

  # Membuat ringkasan distribusi
  cv_summary_list[[k]] <- data.frame(
    Fold = k,

    Training_Normal = sum(
      fit_metadata$condition == "Normal"
    ),

    Training_TNBC = sum(
      fit_metadata$condition == "TNBC"
    ),

    Training_Workflow_1 = sum(
      fit_metadata$workflow_group == "Workflow_1"
    ),

    Training_Workflow_2 = sum(
      fit_metadata$workflow_group == "Workflow_2"
    ),

    Validation_Normal = sum(
      val_metadata$condition == "Normal"
    ),

    Validation_TNBC = sum(
      val_metadata$condition == "TNBC"
    ),

    Validation_Workflow_1 = sum(
      val_metadata$workflow_group == "Workflow_1"
    ),

    Validation_Workflow_2 = sum(
      val_metadata$workflow_group == "Workflow_2"
    )
  )
}

# Menggabungkan ringkasan seluruh iterasi
cv_summary <- do.call(
  rbind,
  cv_summary_list
)

# Menampilkan ringkasan distribusi
print(cv_summary)


## -------------------------------------------------------------
# Menyiapkan daftar pemeriksaan desain DESeq2
design_validation_list <- vector(
  mode = "list",
  length = n_folds
)

# Memeriksa desain DESeq2 pada setiap iterasi
for (k in seq_len(n_folds)) {

  # Mengambil metadata pelatihan
  fit_metadata <- model_metadata[
    cv_splits[[k]]$train_idx,
    ,
    drop = FALSE
  ]

  # Membentuk design matrix
  design_matrix <- model.matrix(
    ~ workflow_group + condition,
    data = fit_metadata
  )

  # Menghitung rank design matrix
  design_rank <- qr(design_matrix)$rank

  # Menyimpan hasil pemeriksaan
  design_validation_list[[k]] <- data.frame(
    Fold = k,
    Jumlah_Baris = nrow(design_matrix),
    Jumlah_Kolom = ncol(design_matrix),
    Rank = design_rank,
    Full_Rank = design_rank == ncol(design_matrix)
  )
}

# Menggabungkan hasil pemeriksaan
design_validation <- do.call(
  rbind,
  design_validation_list
)

# Menampilkan hasil pemeriksaan
print(design_validation)

# Memastikan seluruh desain memiliki full rank
stopifnot(
  all(design_validation$Full_Rank)
)


## -------------------------------------------------------------
# Menyiapkan daftar pemeriksaan tumpang tindih
cv_overlap_list <- vector(
  mode = "list",
  length = n_folds
)

# Memeriksa tumpang tindih pada setiap iterasi
for (k in seq_len(n_folds)) {

  # Mengambil metadata pelatihan
  fit_metadata <- model_metadata[
    cv_splits[[k]]$train_idx,
    ,
    drop = FALSE
  ]

  # Mengambil metadata validasi
  val_metadata <- model_metadata[
    cv_splits[[k]]$validation_idx,
    ,
    drop = FALSE
  ]

  # Memeriksa tumpang tindih ID sampel
  sample_overlap <- intersect(
    fit_metadata$sample_id,
    val_metadata$sample_id
  )

  # Memeriksa tumpang tindih ID pasien
  patient_overlap <- intersect(
    fit_metadata$patient_id,
    val_metadata$patient_id
  )

  # Memeriksa keterlibatan sampel testing
  test_sample_overlap <- intersect(
    c(
      fit_metadata$sample_id,
      val_metadata$sample_id
    ),
    test_ids
  )

  # Memeriksa keterlibatan pasien testing
  test_patient_overlap <- intersect(
    c(
      fit_metadata$patient_id,
      val_metadata$patient_id
    ),
    test_patient_ids
  )

  # Menyimpan hasil pemeriksaan
  cv_overlap_list[[k]] <- data.frame(
    Fold = k,
    Overlap_Sampel = length(sample_overlap),
    Overlap_Pasien = length(patient_overlap),
    Overlap_Testing = length(test_sample_overlap),
    Overlap_Pasien_Testing = length(test_patient_overlap)
  )
}

# Menggabungkan hasil pemeriksaan
cv_overlap <- do.call(
  rbind,
  cv_overlap_list
)

# Menampilkan hasil pemeriksaan
print(cv_overlap)


## -------------------------------------------------------------
# Menggabungkan seluruh indeks validasi
all_validation_idx <- unlist(
  lapply(
    cv_splits,
    function(x) x$validation_idx
  ),
  use.names = FALSE
)

# Memeriksa cakupan sampel validasi
length(all_validation_idx)
length(unique(all_validation_idx))

# Memeriksa cakupan data training pada setiap iterasi
cv_coverage <- vapply(
  cv_splits,
  function(x) {
    identical(
      sort(c(x$train_idx, x$validation_idx)),
      sort(train_idx)
    )
  },
  FUN.VALUE = logical(1)
)

# Memeriksa frekuensi sampel sebagai data pelatihan
all_fit_idx <- unlist(
  lapply(
    cv_splits,
    function(x) x$train_idx
  ),
  use.names = FALSE
)

fit_frequency <- table(
  factor(all_fit_idx, levels = train_idx)
)

# Menampilkan distribusi frekuensi pelatihan
table(as.integer(fit_frequency))

# Membuat ringkasan validasi cross-validation
cv_validation <- data.frame(
  Pemeriksaan = c(
    "Jumlah fold sesuai",
    "Jumlah sampel training sesuai",
    "Seluruh sampel memiliki nomor fold",
    "Ukuran setiap fold relatif seimbang",
    "Distribusi kondisi setiap fold sesuai",
    "Workflow_2 tersebar pada dua fold",
    "Seluruh iterasi mencakup data training",
    "Setiap sampel menjadi validasi tepat satu kali",
    "Setiap sampel menjadi pelatihan empat kali",
    "Tidak terdapat tumpang tindih sampel",
    "Tidak terdapat tumpang tindih pasien",
    "Tidak terdapat keterlibatan sampel testing",
    "Tidak terdapat keterlibatan pasien testing",
    "Kedua kondisi tersedia pada setiap pelatihan",
    "Kedua kondisi tersedia pada setiap validasi",
    "Kedua workflow tersedia pada setiap pelatihan",
    "Seluruh desain DESeq2 memiliki full rank"
  ),

  Valid = c(
    length(unique(fold_assignment$fold)) == n_folds,

    nrow(fold_assignment) == 193,

    !anyNA(fold_assignment$fold) &&
      all(fold_assignment$fold %in% seq_len(n_folds)),

    all(table(fold_assignment$fold) %in% c(38, 39)),

    all(cv_summary$Validation_Normal %in% c(16, 17)) &&
      all(cv_summary$Validation_TNBC %in% c(22, 23)),

    length(unique(
      fold_assignment$fold[
        fold_assignment$workflow_group == "Workflow_2"
      ]
    )) == 2,

    all(cv_coverage),

    identical(
      sort(all_validation_idx),
      sort(train_idx)
    ),

    all(fit_frequency == n_folds - 1),

    all(cv_overlap$Overlap_Sampel == 0),

    all(cv_overlap$Overlap_Pasien == 0),

    all(cv_overlap$Overlap_Testing == 0),

    all(cv_overlap$Overlap_Pasien_Testing == 0),

    all(cv_summary$Training_Normal > 0) &&
      all(cv_summary$Training_TNBC > 0),

    all(cv_summary$Validation_Normal > 0) &&
      all(cv_summary$Validation_TNBC > 0),

    all(cv_summary$Training_Workflow_1 > 0) &&
      all(cv_summary$Training_Workflow_2 > 0),

    all(design_validation$Full_Rank) &&
      all(design_validation$Rank == 3)
  )
)

# Menampilkan hasil validasi
print(cv_validation)

# Memastikan seluruh pemeriksaan terpenuhi
stopifnot(all(cv_validation$Valid))

# Menampilkan ringkasan hasil validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(cv_validation$Valid),
  "dari",
  nrow(cv_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Menyimpan hasil pembentukan fold
write.csv(
  fold_assignment,
  "results/machine_learning/fold_assignment.csv",
  row.names = FALSE
)

# Menyimpan ringkasan distribusi cross-validation
write.csv(
  cv_summary,
  "results/machine_learning/cv_summary.csv",
  row.names = FALSE
)

# Menyimpan hasil pemeriksaan desain DESeq2
write.csv(
  design_validation,
  "results/machine_learning/design_validation.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi cross-validation
write.csv(
  cv_validation,
  "results/machine_learning/cv_validation.csv",
  row.names = FALSE
)

# Menentukan file hasil cross-validation
cv_output_files <- c(
  "results/machine_learning/fold_assignment.csv",
  "results/machine_learning/cv_summary.csv",
  "results/machine_learning/design_validation.csv",
  "results/machine_learning/cv_validation.csv"
)

# Memeriksa ketersediaan file
cv_output_validation <- data.frame(
  File = cv_output_files,
  Tersedia = file.exists(cv_output_files)
)

# Menampilkan hasil pemeriksaan
print(cv_output_validation)

# Memastikan seluruh file berhasil disimpan
stopifnot(all(cv_output_validation$Tersedia))

cat(
  "Seluruh hasil pembentukan fold berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Membuat fungsi pengambilan data pelatihan
# pada setiap iterasi cross-validation
get_cv_fit_data <- function(k) {

  # Memastikan nomor fold valid
  stopifnot(
    length(k) == 1,
    k %in% seq_len(n_folds)
  )

  # Mengambil indeks pelatihan dan validasi
  fit_idx <- cv_splits[[k]]$train_idx
  val_idx <- cv_splits[[k]]$validation_idx

  # Memastikan indeks pelatihan berasal dari training
  stopifnot(
    all(fit_idx %in% train_idx)
  )

  # Memastikan tidak terdapat data validasi
  # dan testing pada bagian pelatihan
  stopifnot(
    length(intersect(fit_idx, val_idx)) == 0,
    length(intersect(fit_idx, test_idx)) == 0
  )

  # Mengambil raw counts pelatihan
  fit_counts <- counts_mat[
    ,
    fit_idx,
    drop = FALSE
  ]

  # Mengambil metadata pelatihan
  fit_metadata <- model_metadata[
    fit_idx,
    ,
    drop = FALSE
  ]

  # Memastikan kesesuaian urutan sampel
  stopifnot(
    identical(
      colnames(fit_counts),
      rownames(fit_metadata)
    )
  )

  # Mengembalikan data pelatihan
  return(
    list(
      counts = fit_counts,
      metadata = fit_metadata
    )
  )
}


## -------------------------------------------------------------
# Menguji fungsi pada iterasi Fold 1
cv_fit_example <- get_cv_fit_data(1)

# Memeriksa dimensi raw counts pelatihan
dim(cv_fit_example$counts)

# Memeriksa dimensi metadata pelatihan
dim(cv_fit_example$metadata)

# Memeriksa distribusi kondisi sampel
table(
  cv_fit_example$metadata$condition
)

# Memeriksa distribusi workflow
table(
  cv_fit_example$metadata$workflow_group
)

# Memeriksa kesesuaian identitas sampel
identical(
  colnames(cv_fit_example$counts),
  rownames(cv_fit_example$metadata)
)

# Memeriksa keterlibatan sampel testing
length(
  intersect(
    colnames(cv_fit_example$counts),
    test_ids
  )
)


## -------------------------------------------------------------
# Menentukan batas minimum total count
min_total_count <- 10

# Menentukan batas signifikansi
alpha_threshold <- 0.05
lfc_threshold <- 1

# Menentukan jumlah fitur yang dipilih
n_top_genes <- 20

# Membuat ringkasan parameter seleksi fitur
feature_selection_config <- data.frame(
  Parameter = c(
    "Minimum total count",
    "Adjusted p-value",
    "Absolute log2FoldChange",
    "Jumlah maksimum fitur"
  ),
  Nilai = c(
    min_total_count,
    alpha_threshold,
    lfc_threshold,
    n_top_genes
  )
)

# Menampilkan parameter seleksi fitur
print(feature_selection_config)


## -------------------------------------------------------------
# Membuat fungsi filtering gen berdasarkan data pelatihan
filter_training_genes <- function(
    fit_counts,
    min_count = 10
) {

  # Memeriksa tipe dan kualitas raw counts
  stopifnot(
    is.matrix(fit_counts),
    !anyNA(fit_counts),
    all(fit_counts >= 0),
    all(is.finite(fit_counts))
  )

  # Menghitung total count setiap gen
  gene_total_counts <- rowSums(fit_counts)

  # Menentukan gen yang dipertahankan
  keep_genes <- gene_total_counts >= min_count

  # Melakukan filtering gen
  filtered_counts <- fit_counts[
    keep_genes,
    ,
    drop = FALSE
  ]

  # Memastikan hasil filtering valid
  stopifnot(
    nrow(filtered_counts) > 0,
    ncol(filtered_counts) == ncol(fit_counts),
    identical(
      colnames(filtered_counts),
      colnames(fit_counts)
    ),
    all(rowSums(filtered_counts) >= min_count)
  )

  # Membuat ringkasan hasil filtering
  filtering_summary <- data.frame(
    Jumlah_Gen_Awal = nrow(fit_counts),
    Jumlah_Gen_Dipertahankan = sum(keep_genes),
    Jumlah_Gen_Dikeluarkan = sum(!keep_genes),
    Jumlah_Sampel = ncol(fit_counts),
    Persentase_Dipertahankan = round(
      sum(keep_genes) / nrow(fit_counts) * 100,
      2
    )
  )

  # Mengembalikan hasil filtering
  return(
    list(
      counts = filtered_counts,
      gene_ids = rownames(filtered_counts),
      summary = filtering_summary
    )
  )
}


## -------------------------------------------------------------
# Melakukan filtering gen pada pelatihan Fold 1
cv_filter_example <- filter_training_genes(
  fit_counts = cv_fit_example$counts,
  min_count = min_total_count
)

# Menampilkan ringkasan hasil filtering
print(cv_filter_example$summary)

# Memeriksa dimensi sebelum filtering
dim(cv_fit_example$counts)

# Memeriksa dimensi setelah filtering
dim(cv_filter_example$counts)

# Memeriksa sebagian ID gen yang dipertahankan
head(cv_filter_example$gene_ids)

# Memeriksa total count minimum setelah filtering
min(
  rowSums(cv_filter_example$counts)
)

# Memeriksa jumlah gen dengan total count
# di bawah batas minimum
sum(
  rowSums(cv_filter_example$counts) <
    min_total_count
)

# Memeriksa kesesuaian urutan sampel
identical(
  colnames(cv_filter_example$counts),
  rownames(cv_fit_example$metadata)
)

# Memeriksa keterlibatan sampel testing
length(
  intersect(
    colnames(cv_filter_example$counts),
    test_ids
  )
)


## -------------------------------------------------------------
# Membuat fungsi referensi normalisasi
# berdasarkan data pelatihan
create_normalization_reference <- function(
    fit_counts
) {

  # Memeriksa kualitas count matrix
  stopifnot(
    is.matrix(fit_counts),
    !anyNA(fit_counts),
    all(is.finite(fit_counts)),
    all(fit_counts >= 0)
  )

  # Mengidentifikasi gen dengan count positif
  # pada seluruh sampel pelatihan
  positive_genes <- rowSums(
    fit_counts > 0
  ) == ncol(fit_counts)

  # Memastikan gen referensi tersedia
  stopifnot(any(positive_genes))

  # Mengambil gen yang memenuhi kriteria
  reference_counts <- fit_counts[
    positive_genes,
    ,
    drop = FALSE
  ]

  # Menghitung geometric mean setiap gen
  geometric_means <- exp(
    rowMeans(log(reference_counts))
  )

  # Memastikan geometric mean valid
  stopifnot(
    all(is.finite(geometric_means)),
    all(geometric_means > 0)
  )

  # Membuat ringkasan referensi normalisasi
  reference_summary <- data.frame(
    Jumlah_Gen_Filtered = nrow(fit_counts),
    Jumlah_Gen_Referensi = length(geometric_means),
    Jumlah_Sampel = ncol(fit_counts),
    Persentase_Gen_Referensi = round(
      length(geometric_means) /
        nrow(fit_counts) * 100,
      2
    )
  )

  # Mengembalikan referensi normalisasi
  return(
    list(
      gene_ids = rownames(reference_counts),
      geometric_means = geometric_means,
      training_sample_ids = colnames(fit_counts),
      summary = reference_summary
    )
  )
}


## -------------------------------------------------------------
# Membuat referensi normalisasi pelatihan Fold 1
cv_reference_example <- create_normalization_reference(
  fit_counts = cv_filter_example$counts
)

# Menampilkan ringkasan referensi normalisasi
print(cv_reference_example$summary)

# Memeriksa jumlah gen referensi
length(cv_reference_example$gene_ids)

# Menampilkan sebagian geometric mean
head(cv_reference_example$geometric_means)

# Memeriksa rentang geometric mean
range(cv_reference_example$geometric_means)

# Memeriksa geometric mean yang tidak valid
sum(
  !is.finite(cv_reference_example$geometric_means) |
    cv_reference_example$geometric_means <= 0
)

# Memeriksa keterlibatan sampel testing
length(
  intersect(
    cv_reference_example$training_sample_ids,
    test_ids
  )
)


## -------------------------------------------------------------
# Membuat fungsi perhitungan size factor
# menggunakan referensi data pelatihan
calculate_size_factors <- function(
    input_counts,
    normalization_reference
) {

  # Mengambil ID gen referensi
  reference_gene_ids <- normalization_reference$gene_ids

  # Mengambil geometric mean dari data pelatihan
  geometric_means <-
    normalization_reference$geometric_means

  # Memeriksa ketersediaan dan urutan gen referensi
  stopifnot(
    all(reference_gene_ids %in% rownames(input_counts)),
    identical(
      names(geometric_means),
      reference_gene_ids
    ),
    all(is.finite(geometric_means)),
    all(geometric_means > 0)
  )

  # Mengambil count berdasarkan urutan gen referensi
  reference_counts <- input_counts[
    reference_gene_ids,
    ,
    drop = FALSE
  ]

  # Menghitung size factor setiap sampel
  size_factors <- vapply(
    seq_len(ncol(reference_counts)),
    function(j) {

      # Menghitung rasio count terhadap geometric mean
      ratios <- reference_counts[, j] /
        geometric_means

      # Mengambil rasio positif dan finite
      valid_ratios <- ratios[
        is.finite(ratios) & ratios > 0
      ]

      # Memastikan rasio valid tersedia
      stopifnot(length(valid_ratios) > 0)

      # Menghitung median rasio
      median(valid_ratios)
    },
    FUN.VALUE = numeric(1)
  )

  # Memberikan nama berdasarkan ID sampel
  names(size_factors) <- colnames(input_counts)

  # Memastikan seluruh size factor valid
  stopifnot(
    length(size_factors) == ncol(input_counts),
    all(is.finite(size_factors)),
    all(size_factors > 0)
  )

  # Mengembalikan size factor
  return(size_factors)
}


## -------------------------------------------------------------
# Menghitung size factor pelatihan Fold 1
cv_size_factors_example <- calculate_size_factors(
  input_counts = cv_filter_example$counts,
  normalization_reference = cv_reference_example
)

# Memeriksa jumlah size factor
length(cv_size_factors_example)

# Menampilkan sebagian size factor
head(cv_size_factors_example, 10)

# Menampilkan ringkasan distribusi size factor
summary(cv_size_factors_example)

# Memeriksa rentang size factor
range(cv_size_factors_example)

# Memeriksa jumlah size factor tidak valid
sum(
  !is.finite(cv_size_factors_example) |
    cv_size_factors_example <= 0
)

# Memeriksa kesesuaian identitas dan urutan sampel
identical(
  names(cv_size_factors_example),
  colnames(cv_filter_example$counts)
)

# Memeriksa keterlibatan sampel testing
length(
  intersect(
    names(cv_size_factors_example),
    test_ids
  )
)


## -------------------------------------------------------------
# Membuat fungsi pembentukan objek DESeqDataSet
create_training_dds <- function(
    fit_counts,
    fit_metadata,
    size_factors
) {

  # Memeriksa kesesuaian count matrix dan metadata
  stopifnot(
    is.integer(fit_counts),
    identical(
      colnames(fit_counts),
      rownames(fit_metadata)
    ),
    identical(
      colnames(fit_counts),
      names(size_factors)
    ),
    all(is.finite(size_factors)),
    all(size_factors > 0)
  )

  # Menentukan level faktor kondisi
  fit_metadata$condition <- factor(
    fit_metadata$condition,
    levels = c("Normal", "TNBC")
  )

  # Menentukan level faktor workflow
  fit_metadata$workflow_group <- factor(
    fit_metadata$workflow_group,
    levels = c("Workflow_1", "Workflow_2")
  )

  # Memeriksa design matrix
  design_matrix <- model.matrix(
    ~ workflow_group + condition,
    data = fit_metadata
  )

  # Memastikan desain memiliki full rank
  stopifnot(
    qr(design_matrix)$rank == ncol(design_matrix),
    ncol(design_matrix) == 3
  )

  # Membentuk objek DESeqDataSet
  dds <- DESeqDataSetFromMatrix(
    countData = fit_counts,
    colData = fit_metadata,
    design = ~ workflow_group + condition
  )

  # Menetapkan size factor dari data pelatihan
  sizeFactors(dds) <- size_factors

  # Memastikan size factor telah ditetapkan
  stopifnot(
    isTRUE(
      all.equal(
        as.numeric(sizeFactors(dds)),
        as.numeric(size_factors)
      )
    )
  )

  # Mengembalikan objek DESeqDataSet
  return(dds)
}


## -------------------------------------------------------------
# Membentuk objek DESeqDataSet pelatihan Fold 1
cv_dds_example <- create_training_dds(
  fit_counts = cv_filter_example$counts,
  fit_metadata = cv_fit_example$metadata,
  size_factors = cv_size_factors_example
)

# Menampilkan informasi objek DESeqDataSet
cv_dds_example

# Memeriksa dimensi objek
dim(cv_dds_example)

# Memeriksa tipe objek
class(cv_dds_example)

# Memeriksa formula desain
design(cv_dds_example)

# Memeriksa distribusi kondisi dan workflow
table(
  cv_dds_example$condition,
  cv_dds_example$workflow_group
)

# Memeriksa size factor yang telah ditetapkan
summary(sizeFactors(cv_dds_example))

# Memeriksa kesesuaian size factor
isTRUE(
  all.equal(
    as.numeric(sizeFactors(cv_dds_example)),
    as.numeric(cv_size_factors_example)
  )
)

# Memeriksa keterlibatan sampel testing
length(
  intersect(
    colnames(cv_dds_example),
    test_ids
  )
)


## -------------------------------------------------------------
# Menjalankan analisis DESeq2 pada pelatihan Fold 1
cv_dds_example <- DESeq(
  cv_dds_example,
  test = "Wald",
  fitType = "parametric",
  parallel = FALSE
)

# Menampilkan informasi objek hasil analisis
cv_dds_example

# Memeriksa dimensi hasil analisis
dim(cv_dds_example)

# Memeriksa koefisien hasil pemodelan
resultsNames(cv_dds_example)

# Memeriksa jenis fitting dispersi yang digunakan
attr(
  dispersionFunction(cv_dds_example),
  "fitType"
)

# Memeriksa ringkasan estimasi dispersi
summary(dispersions(cv_dds_example))

# Memeriksa konvergensi model
table(
  mcols(cv_dds_example)$betaConv,
  useNA = "ifany"
)

# Memastikan size factor tidak berubah
isTRUE(
  all.equal(
    as.numeric(sizeFactors(cv_dds_example)),
    as.numeric(cv_size_factors_example)
  )
)


## -------------------------------------------------------------
# Mengambil informasi konvergensi model
beta_convergence <- mcols(cv_dds_example)$betaConv

# Mengidentifikasi gen dengan status konvergensi NA
na_convergence_idx <- which(
  is.na(beta_convergence)
)

# Memeriksa jumlah gen dengan status konvergensi NA
length(na_convergence_idx)

# Menampilkan informasi gen terkait
convergence_diagnostic <- as.data.frame(
  mcols(cv_dds_example)[
    na_convergence_idx,
    c(
      "baseMean",
      "allZero",
      "betaConv",
      "replace"
    )
  ]
)

print(convergence_diagnostic)

# Memeriksa jumlah gen dengan konvergensi FALSE
sum(
  beta_convergence == FALSE,
  na.rm = TRUE
)


## -------------------------------------------------------------
# Mengambil hasil differential expression
# antara kondisi TNBC dan Normal
cv_de_results_example <- DESeq2::results(
  cv_dds_example,
  contrast = c(
    "condition",
    "TNBC",
    "Normal"
  ),
  alpha = alpha_threshold,
  pAdjustMethod = "BH",
  independentFiltering = TRUE
)

# Menampilkan ringkasan hasil analisis
summary(cv_de_results_example)

# Memeriksa dimensi hasil analisis
dim(cv_de_results_example)

# Memeriksa nama kolom hasil analisis
colnames(cv_de_results_example)

# Menampilkan sebagian hasil analisis
head(cv_de_results_example)

# Memeriksa jumlah p-value yang tidak tersedia
sum(is.na(cv_de_results_example$pvalue))

# Memeriksa jumlah adjusted p-value
# yang tidak tersedia
sum(is.na(cv_de_results_example$padj))

# Memeriksa jumlah gen dengan p-value tersedia
# tetapi adjusted p-value tidak tersedia
sum(
  !is.na(cv_de_results_example$pvalue) &
    is.na(cv_de_results_example$padj)
)


## -------------------------------------------------------------
# Mengubah hasil DESeq2 menjadi data frame
cv_deg_example <- data.frame(
  gene_id = rownames(cv_de_results_example),
  as.data.frame(cv_de_results_example),
  row.names = NULL
)

# Memastikan urutan gen sesuai dengan objek DESeq2
stopifnot(
  identical(
    cv_deg_example$gene_id,
    rownames(cv_dds_example)
  )
)

# Menambahkan informasi konvergensi model
cv_deg_example$betaConv <- beta_convergence

# Mencocokkan ID gen dengan anotasi gen
annotation_idx <- match(
  cv_deg_example$gene_id,
  gene_annotation$gene_id
)

# Memastikan seluruh ID gen memiliki anotasi
stopifnot(!anyNA(annotation_idx))

# Menambahkan nama gen
cv_deg_example$gene_name <-
  gene_annotation$gene_name[annotation_idx]

# Menambahkan jenis gen
cv_deg_example$gene_type <-
  gene_annotation$gene_type[annotation_idx]

# Mengatur urutan kolom
cv_deg_example <- cv_deg_example[, c(
  "gene_id",
  "gene_name",
  "gene_type",
  "baseMean",
  "log2FoldChange",
  "lfcSE",
  "stat",
  "pvalue",
  "padj",
  "betaConv"
)]

# Memeriksa dimensi tabel hasil analisis
dim(cv_deg_example)

# Menampilkan sebagian hasil analisis
head(cv_deg_example)

# Memeriksa jumlah duplikasi ID gen
sum(duplicated(cv_deg_example$gene_id))

# Memeriksa jumlah gen tanpa anotasi
sum(is.na(cv_deg_example$gene_name))

# Memeriksa adjusted p-value pada gen
# dengan status konvergensi NA
cv_deg_example[
  is.na(cv_deg_example$betaConv),
  c(
    "gene_id",
    "gene_name",
    "baseMean",
    "log2FoldChange",
    "pvalue",
    "padj",
    "betaConv"
  )
]


## -------------------------------------------------------------
# Mengambil ID gen dengan konvergensi NA
na_convergence_gene_ids <- rownames(
  cv_dds_example
)[na_convergence_idx]

# Mengambil raw counts sebelum penggantian outlier
original_na_counts <- cv_filter_example$counts[
  na_convergence_gene_ids,
  ,
  drop = FALSE
]

# Mengambil counts setelah penggantian outlier
replaced_na_counts <- assays(
  cv_dds_example
)[["replaceCounts"]][
  na_convergence_gene_ids,
  ,
  drop = FALSE
]

# Membuat ringkasan pemeriksaan gen
convergence_review <- data.frame(
  gene_id = na_convergence_gene_ids,

  gene_name = cv_deg_example$gene_name[
    na_convergence_idx
  ],

  Total_Count_Awal = rowSums(
    original_na_counts
  ),

  Total_Count_Setelah_Replace = rowSums(
    replaced_na_counts
  ),

  baseMean = cv_deg_example$baseMean[
    na_convergence_idx
  ],

  padj = cv_deg_example$padj[
    na_convergence_idx
  ],

  row.names = NULL
)

# Menampilkan hasil peninjauan
print(convergence_review)

# Memeriksa apakah seluruh gen menjadi all-zero
all(
  convergence_review$Total_Count_Setelah_Replace == 0
)


## -------------------------------------------------------------
# Membuat fungsi seleksi gen diferensial
# dan pemilihan fitur machine learning
select_training_genes <- function(
    deg_results,
    alpha = 0.05,
    lfc_min = 1,
    n_top = 20
) {

  # Memeriksa ketersediaan kolom yang diperlukan
  stopifnot(
    all(
      c(
        "gene_id",
        "gene_name",
        "log2FoldChange",
        "padj",
        "betaConv"
      ) %in% colnames(deg_results)
    )
  )

  # Mengidentifikasi gen yang memenuhi
  # kriteria seleksi fitur
  significant_idx <- which(
    is.finite(deg_results$padj) &
      is.finite(deg_results$log2FoldChange) &
      deg_results$padj < alpha &
      abs(deg_results$log2FoldChange) >= lfc_min &
      deg_results$betaConv %in% TRUE
  )

  # Mengambil DEG signifikan
  significant_degs <- deg_results[
    significant_idx,
    ,
    drop = FALSE
  ]

  # Memastikan DEG signifikan tersedia
  stopifnot(nrow(significant_degs) > 0)

  # Menentukan arah perubahan ekspresi
  significant_degs$Regulation <- ifelse(
    significant_degs$log2FoldChange > 0,
    "Upregulated",
    "Downregulated"
  )

  # Mengurutkan gen berdasarkan adjusted p-value
  # dan gene_id jika terdapat nilai padj yang sama
  significant_degs <- significant_degs[
    order(
      significant_degs$padj,
      significant_degs$gene_id
    ),
    ,
    drop = FALSE
  ]

  # Mengambil gen teratas
  top_genes <- head(
    significant_degs,
    n_top
  )

  # Menambahkan peringkat gen
  top_genes$Rank <- seq_len(
    nrow(top_genes)
  )

  # Membuat ringkasan seleksi fitur
  selection_summary <- data.frame(
    Jumlah_Gen_Dianalisis = nrow(deg_results),

    Jumlah_DEG_Signifikan = nrow(
      significant_degs
    ),

    Upregulated = sum(
      significant_degs$Regulation ==
        "Upregulated"
    ),

    Downregulated = sum(
      significant_degs$Regulation ==
        "Downregulated"
    ),

    Jumlah_Fitur_Terpilih = nrow(top_genes)
  )

  # Mengembalikan hasil seleksi fitur
  return(
    list(
      significant_degs = significant_degs,
      top_genes = top_genes,
      selected_gene_ids = top_genes$gene_id,
      summary = selection_summary
    )
  )
}


## -------------------------------------------------------------
# Melakukan seleksi fitur pelatihan Fold 1
cv_selection_example <- select_training_genes(
  deg_results = cv_deg_example,
  alpha = alpha_threshold,
  lfc_min = lfc_threshold,
  n_top = n_top_genes
)

# Menampilkan ringkasan hasil seleksi fitur
print(cv_selection_example$summary)

# Memeriksa dimensi DEG signifikan
dim(cv_selection_example$significant_degs)

# Memeriksa distribusi arah perubahan ekspresi
table(
  cv_selection_example$significant_degs$Regulation
)

# Memeriksa jumlah fitur terpilih
length(
  cv_selection_example$selected_gene_ids
)

# Menampilkan 20 gen teratas
print(
  cv_selection_example$top_genes[, c(
    "Rank",
    "gene_id",
    "gene_name",
    "gene_type",
    "baseMean",
    "log2FoldChange",
    "padj",
    "Regulation"
  )],
  row.names = FALSE
)

# Memeriksa distribusi arah perubahan ekspresi
# pada gen terpilih
table(
  cv_selection_example$top_genes$Regulation
)


## -------------------------------------------------------------
# Mengambil gen teratas hasil seleksi
cv_top_genes_example <-
  cv_selection_example$top_genes

# Membuat tabel validasi fitur terpilih
feature_validation_example <- data.frame(
  Pemeriksaan = c(
    "Jumlah fitur sesuai",
    "Seluruh ID gen unik",
    "Seluruh padj memenuhi kriteria",
    "Seluruh log2FoldChange memenuhi kriteria",
    "Seluruh gen mencapai konvergensi",
    "Seluruh fitur tersedia pada raw counts pelatihan",
    "Gen diurutkan berdasarkan padj terkecil",
    "Tidak terdapat gen dengan konvergensi NA"
  ),

  Valid = c(
    nrow(cv_top_genes_example) ==
      min(
        n_top_genes,
        nrow(cv_selection_example$significant_degs)
      ),

    anyDuplicated(
      cv_top_genes_example$gene_id
    ) == 0,

    all(
      is.finite(cv_top_genes_example$padj) &
        cv_top_genes_example$padj < alpha_threshold
    ),

    all(
      is.finite(cv_top_genes_example$log2FoldChange) &
        abs(cv_top_genes_example$log2FoldChange) >=
          lfc_threshold
    ),

    all(cv_top_genes_example$betaConv %in% TRUE),

    all(
      cv_top_genes_example$gene_id %in%
        rownames(cv_filter_example$counts)
    ),

    !is.unsorted(
      cv_top_genes_example$padj
    ),

    !any(
      cv_top_genes_example$gene_id %in%
        na_convergence_gene_ids
    )
  )
)

# Menampilkan hasil validasi
print(feature_validation_example)

# Memastikan seluruh pemeriksaan terpenuhi
stopifnot(
  all(feature_validation_example$Valid)
)

# Menampilkan ringkasan hasil validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(feature_validation_example$Valid),
  "dari",
  nrow(feature_validation_example),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Membuat fungsi penyimpanan ringkasan seleksi fitur
create_feature_selection_record <- function(
    filtered_data,
    normalization_reference,
    size_factors,
    dds,
    selection
) {

  # Memeriksa kesesuaian identitas sampel
  stopifnot(
    identical(
      colnames(dds),
      normalization_reference$training_sample_ids
    ),
    identical(
      colnames(dds),
      names(size_factors)
    )
  )

  # Memastikan size factor tidak berubah
  stopifnot(
    isTRUE(
      all.equal(
        as.numeric(sizeFactors(dds)),
        as.numeric(size_factors)
      )
    )
  )

  # Memeriksa fitur terpilih
  stopifnot(
    length(selection$selected_gene_ids) > 0,
    anyDuplicated(selection$selected_gene_ids) == 0,
    all(
      selection$selected_gene_ids %in%
        filtered_data$gene_ids
    ),
    all(selection$top_genes$betaConv %in% TRUE)
  )

  # Mengambil informasi konvergensi
  beta_conv <- mcols(dds)$betaConv

  # Membuat ringkasan hasil seleksi fitur
  selection_summary <- data.frame(
    Jumlah_Sampel = ncol(dds),

    Jumlah_Gen_Awal =
      filtered_data$summary$Jumlah_Gen_Awal,

    Jumlah_Gen_Filtered = nrow(dds),

    Jumlah_Gen_Referensi = length(
      normalization_reference$gene_ids
    ),

    Konvergensi_TRUE = sum(
      beta_conv %in% TRUE
    ),

    Konvergensi_FALSE = sum(
      beta_conv %in% FALSE
    ),

    Konvergensi_NA = sum(
      is.na(beta_conv)
    ),

    Fit_Type = attr(
      dispersionFunction(dds),
      "fitType"
    ),

    Jumlah_DEG_Signifikan =
      selection$summary$Jumlah_DEG_Signifikan,

    Upregulated =
      selection$summary$Upregulated,

    Downregulated =
      selection$summary$Downregulated,

    Jumlah_Fitur_Terpilih =
      selection$summary$Jumlah_Fitur_Terpilih
  )

  # Mengembalikan hasil yang diperlukan
  return(
    list(
      training_sample_ids = colnames(dds),
      filtered_gene_ids = filtered_data$gene_ids,
      normalization_reference =
        normalization_reference,
      size_factors = size_factors,
      selected_gene_ids =
        selection$selected_gene_ids,
      top_genes = selection$top_genes,
      summary = selection_summary
    )
  )
}


## -------------------------------------------------------------
# Menyiapkan daftar hasil seleksi fitur setiap fold
cv_feature_results <- vector(
  mode = "list",
  length = n_folds
)

# Memberikan nama setiap fold
names(cv_feature_results) <- paste0(
  "Fold_",
  seq_len(n_folds)
)

# Menyimpan hasil seleksi fitur Fold 1
cv_feature_results[[1]] <-
  create_feature_selection_record(
    filtered_data = cv_filter_example,
    normalization_reference = cv_reference_example,
    size_factors = cv_size_factors_example,
    dds = cv_dds_example,
    selection = cv_selection_example
  )

# Menampilkan ringkasan seleksi fitur Fold 1
print(cv_feature_results[[1]]$summary)

# Menampilkan nama gen terpilih
cv_feature_results[[1]]$top_genes$gene_name


## -------------------------------------------------------------
# Membuat fungsi utama seleksi fitur
# berdasarkan data pelatihan
run_training_feature_selection <- function(
    fit_data,
    annotation,
    min_count = 10,
    alpha = 0.05,
    lfc_min = 1,
    n_top = 20
) {

  # Melakukan filtering gen
  filtered_data <- filter_training_genes(
    fit_counts = fit_data$counts,
    min_count = min_count
  )

  # Membentuk referensi normalisasi
  normalization_reference <-
    create_normalization_reference(
      fit_counts = filtered_data$counts
    )

  # Menghitung size factor
  size_factors <- calculate_size_factors(
    input_counts = filtered_data$counts,
    normalization_reference =
      normalization_reference
  )

  # Membentuk objek DESeqDataSet
  dds <- create_training_dds(
    fit_counts = filtered_data$counts,
    fit_metadata = fit_data$metadata,
    size_factors = size_factors
  )

  # Menjalankan analisis DESeq2
  dds <- DESeq(
    dds,
    test = "Wald",
    fitType = "parametric",
    parallel = FALSE
  )

  # Mengambil hasil ekspresi diferensial
  de_results <- DESeq2::results(
    dds,
    contrast = c(
      "condition",
      "TNBC",
      "Normal"
    ),
    alpha = alpha,
    pAdjustMethod = "BH",
    independentFiltering = TRUE
  )

  # Mengubah hasil DESeq2 menjadi data frame
  deg_results <- data.frame(
    gene_id = rownames(de_results),
    as.data.frame(de_results),
    row.names = NULL
  )

  # Memastikan kesesuaian urutan gen
  stopifnot(
    identical(
      deg_results$gene_id,
      rownames(dds)
    )
  )

  # Menambahkan informasi konvergensi
  deg_results$betaConv <- mcols(dds)$betaConv

  # Mencocokkan anotasi gen
  annotation_idx <- match(
    deg_results$gene_id,
    annotation$gene_id
  )

  # Memastikan anotasi tersedia
  stopifnot(!anyNA(annotation_idx))

  # Menambahkan nama dan jenis gen
  deg_results$gene_name <-
    annotation$gene_name[annotation_idx]

  deg_results$gene_type <-
    annotation$gene_type[annotation_idx]

  # Mengatur urutan kolom
  deg_results <- deg_results[, c(
    "gene_id",
    "gene_name",
    "gene_type",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj",
    "betaConv"
  )]

  # Melakukan seleksi fitur
  selection <- select_training_genes(
    deg_results = deg_results,
    alpha = alpha,
    lfc_min = lfc_min,
    n_top = n_top
  )

  # Menyimpan hasil seleksi fitur
  feature_result <-
    create_feature_selection_record(
      filtered_data = filtered_data,
      normalization_reference =
        normalization_reference,
      size_factors = size_factors,
      dds = dds,
      selection = selection
    )

  # Mengembalikan hasil seleksi fitur
  return(feature_result)
}


## -------------------------------------------------------------
# Melakukan seleksi fitur pada pelatihan Fold 2
cv_feature_results[[2]] <-
  run_training_feature_selection(
    fit_data = get_cv_fit_data(2),
    annotation = gene_annotation,
    min_count = min_total_count,
    alpha = alpha_threshold,
    lfc_min = lfc_threshold,
    n_top = n_top_genes
  )

# Menampilkan ringkasan hasil seleksi fitur
print(cv_feature_results[[2]]$summary)

# Menampilkan gen teratas hasil seleksi fitur
print(
  cv_feature_results[[2]]$top_genes[, c(
    "Rank",
    "gene_name",
    "log2FoldChange",
    "padj",
    "Regulation"
  )],
  row.names = FALSE
)

# Memeriksa keterlibatan sampel validasi
length(
  intersect(
    cv_feature_results[[2]]$training_sample_ids,
    colnames(counts_mat)[
      cv_splits[[2]]$validation_idx
    ]
  )
)

# Memeriksa keterlibatan sampel testing
length(
  intersect(
    cv_feature_results[[2]]$training_sample_ids,
    test_ids
  )
)

# Memeriksa kesesuaian sampel pelatihan
identical(
  cv_feature_results[[2]]$training_sample_ids,
  colnames(counts_mat)[
    cv_splits[[2]]$train_idx
  ]
)


## -------------------------------------------------------------
# Menentukan lokasi penyimpanan checkpoint
feature_checkpoint_path <-
  "processed_data/machine_learning/cv_feature_checkpoint.rds"

# Menyimpan hasil seleksi fitur sementara
saveRDS(
  cv_feature_results,
  feature_checkpoint_path
)

# Memeriksa ketersediaan file checkpoint
file.exists(feature_checkpoint_path)

# Memastikan checkpoint berhasil disimpan
stopifnot(
  file.exists(feature_checkpoint_path)
)

# Memeriksa fold yang telah selesai
completed_folds <- which(
  !vapply(
    cv_feature_results,
    is.null,
    FUN.VALUE = logical(1)
  )
)

print(completed_folds)


## -------------------------------------------------------------
# Melakukan seleksi fitur pada fold yang belum selesai
for (k in 3:n_folds) {

  # Melewati fold yang telah selesai
  if (!is.null(cv_feature_results[[k]])) {
    next
  }

  # Menampilkan informasi fold yang diproses
  cat(
    "\nMemulai seleksi fitur Fold",
    k,
    "\n"
  )

  # Menjalankan proses seleksi fitur
  cv_feature_results[[k]] <-
    run_training_feature_selection(
      fit_data = get_cv_fit_data(k),
      annotation = gene_annotation,
      min_count = min_total_count,
      alpha = alpha_threshold,
      lfc_min = lfc_threshold,
      n_top = n_top_genes
    )

  # Menampilkan ringkasan hasil seleksi fitur
  print(cv_feature_results[[k]]$summary)

  # Memeriksa kesesuaian sampel pelatihan
  stopifnot(
    identical(
      cv_feature_results[[k]]$training_sample_ids,
      colnames(counts_mat)[
        cv_splits[[k]]$train_idx
      ]
    )
  )

  # Memastikan sampel validasi tidak dilibatkan
  stopifnot(
    length(
      intersect(
        cv_feature_results[[k]]$training_sample_ids,
        colnames(counts_mat)[
          cv_splits[[k]]$validation_idx
        ]
      )
    ) == 0
  )

  # Memastikan sampel testing tidak dilibatkan
  stopifnot(
    length(
      intersect(
        cv_feature_results[[k]]$training_sample_ids,
        test_ids
      )
    ) == 0
  )

  # Menyimpan checkpoint setiap fold selesai
  saveRDS(
    cv_feature_results,
    feature_checkpoint_path
  )

  # Menampilkan informasi penyelesaian
  cat(
    "Seleksi fitur Fold",
    k,
    "berhasil diselesaikan.\n"
  )

  # Membersihkan objek yang tidak lagi digunakan
  invisible(gc())
}


## -------------------------------------------------------------
# Memastikan seluruh fold telah selesai
stopifnot(
  length(cv_feature_results) == n_folds,
  all(
    !vapply(
      cv_feature_results,
      is.null,
      FUN.VALUE = logical(1)
    )
  )
)

# Menggabungkan ringkasan seleksi fitur
# dari seluruh fold
cv_feature_summary <- do.call(
  rbind,
  lapply(
    seq_len(n_folds),
    function(k) {

      data.frame(
        Fold = k,
        cv_feature_results[[k]]$summary,
        row.names = NULL
      )
    }
  )
)

# Menampilkan ringkasan seluruh fold
print(cv_feature_summary)

# Memeriksa dimensi tabel ringkasan
dim(cv_feature_summary)

# Menampilkan jumlah fitur terpilih setiap fold
cv_feature_summary[, c(
  "Fold",
  "Jumlah_Sampel",
  "Jumlah_DEG_Signifikan",
  "Jumlah_Fitur_Terpilih"
)]


## -------------------------------------------------------------
# Menggabungkan daftar gen terpilih
# dari seluruh fold
cv_selected_genes <- do.call(
  rbind,
  lapply(
    seq_len(n_folds),
    function(k) {

      data.frame(
        Fold = k,
        cv_feature_results[[k]]$top_genes,
        row.names = NULL
      )
    }
  )
)

# Memeriksa dimensi tabel gen terpilih
dim(cv_selected_genes)

# Memeriksa jumlah fitur setiap fold
table(cv_selected_genes$Fold)

# Menampilkan daftar fitur seluruh fold
print(
  cv_selected_genes[, c(
    "Fold",
    "Rank",
    "gene_name",
    "log2FoldChange",
    "padj",
    "Regulation"
  )],
  row.names = FALSE
)

# Memeriksa distribusi arah perubahan ekspresi
table(
  cv_selected_genes$Fold,
  cv_selected_genes$Regulation
)


## -------------------------------------------------------------
# Menyiapkan daftar hasil validasi seleksi fitur
cv_feature_validation_list <- vector(
  mode = "list",
  length = n_folds
)

# Melakukan validasi pada setiap fold
for (k in seq_len(n_folds)) {

  # Mengambil hasil seleksi fitur
  feature_result <- cv_feature_results[[k]]

  # Mengambil daftar gen terpilih
  top_genes <- feature_result$top_genes

  # Mengambil ID sampel pelatihan
  fit_sample_ids <- colnames(counts_mat)[
    cv_splits[[k]]$train_idx
  ]

  # Mengambil ID sampel validasi
  val_sample_ids <- colnames(counts_mat)[
    cv_splits[[k]]$validation_idx
  ]

  # Membuat ringkasan validasi
  cv_feature_validation_list[[k]] <- data.frame(
    Fold = k,

    Pemeriksaan = c(
      "Kesesuaian sampel pelatihan",
      "Tidak melibatkan sampel validasi",
      "Tidak melibatkan sampel testing",
      "Referensi normalisasi sesuai data pelatihan",
      "Size factor valid dan sesuai sampel",
      "Jumlah fitur sesuai",
      "Seluruh ID fitur unik",
      "Seluruh fitur tersedia pada gen filtered",
      "Seluruh padj memenuhi kriteria",
      "Seluruh log2FoldChange memenuhi kriteria",
      "Seluruh fitur mencapai konvergensi",
      "Urutan gen terpilih sesuai peringkat"
    ),

    Valid = c(
      identical(
        feature_result$training_sample_ids,
        fit_sample_ids
      ),

      length(intersect(
        feature_result$training_sample_ids,
        val_sample_ids
      )) == 0,

      length(intersect(
        feature_result$training_sample_ids,
        test_ids
      )) == 0,

      identical(
        feature_result$normalization_reference$
          training_sample_ids,
        fit_sample_ids
      ),

      identical(
        names(feature_result$size_factors),
        fit_sample_ids
      ) &&
        all(is.finite(feature_result$size_factors)) &&
        all(feature_result$size_factors > 0),

      nrow(top_genes) == min(
        n_top_genes,
        feature_result$summary$Jumlah_DEG_Signifikan
      ),

      anyDuplicated(top_genes$gene_id) == 0 &&
        identical(
          top_genes$gene_id,
          feature_result$selected_gene_ids
        ),

      all(
        top_genes$gene_id %in%
          feature_result$filtered_gene_ids
      ),

      all(
        is.finite(top_genes$padj) &
          top_genes$padj < alpha_threshold
      ),

      all(
        is.finite(top_genes$log2FoldChange) &
          abs(top_genes$log2FoldChange) >=
            lfc_threshold
      ),

      all(top_genes$betaConv %in% TRUE),

      identical(
        order(
          top_genes$padj,
          top_genes$gene_id
        ),
        seq_len(nrow(top_genes))
      ) &&
        identical(
          top_genes$Rank,
          seq_len(nrow(top_genes))
        )
    )
  )
}

# Menggabungkan hasil validasi seluruh fold
cv_feature_validation <- do.call(
  rbind,
  cv_feature_validation_list
)

# Menampilkan hasil validasi
print(cv_feature_validation)

# Menampilkan ringkasan validasi setiap fold
table(
  cv_feature_validation$Fold,
  cv_feature_validation$Valid
)

# Memastikan seluruh pemeriksaan terpenuhi
stopifnot(
  all(cv_feature_validation$Valid)
)

# Menampilkan ringkasan validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(cv_feature_validation$Valid),
  "dari",
  nrow(cv_feature_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Menyimpan hasil seleksi fitur seluruh fold
saveRDS(
  cv_feature_results,
  "processed_data/machine_learning/cv_feature_results.rds"
)

# Menyimpan konfigurasi seleksi fitur
write.csv(
  feature_selection_config,
  "results/machine_learning/feature_selection_config.csv",
  row.names = FALSE
)

# Menyimpan ringkasan hasil seleksi fitur
write.csv(
  cv_feature_summary,
  "results/machine_learning/cv_feature_summary.csv",
  row.names = FALSE
)

# Menyimpan daftar gen terpilih seluruh fold
write.csv(
  cv_selected_genes,
  "results/machine_learning/cv_selected_genes.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi seleksi fitur
write.csv(
  cv_feature_validation,
  "results/machine_learning/cv_feature_validation.csv",
  row.names = FALSE
)

# Menyimpan hasil peninjauan konvergensi Fold 1
write.csv(
  convergence_review,
  "results/machine_learning/fold1_convergence_review.csv",
  row.names = FALSE
)

# Menentukan file hasil seleksi fitur
feature_output_files <- c(
  "processed_data/machine_learning/cv_feature_results.rds",
  "results/machine_learning/feature_selection_config.csv",
  "results/machine_learning/cv_feature_summary.csv",
  "results/machine_learning/cv_selected_genes.csv",
  "results/machine_learning/cv_feature_validation.csv",
  "results/machine_learning/fold1_convergence_review.csv"
)

# Memeriksa ketersediaan file
feature_output_validation <- data.frame(
  File = feature_output_files,
  Tersedia = file.exists(feature_output_files)
)

# Menampilkan hasil pemeriksaan
print(feature_output_validation)

# Memastikan seluruh file berhasil disimpan
stopifnot(
  all(feature_output_validation$Tersedia)
)

# Memeriksa kesesuaian isi file RDS
stopifnot(
  identical(
    readRDS(
      "processed_data/machine_learning/cv_feature_results.rds"
    ),
    cv_feature_results
  )
)

cat(
  "Seluruh hasil seleksi fitur berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Membuat fungsi normalisasi dan transformasi fitur
transform_expression_features <- function(
    input_counts,
    feature_result
) {

  # Mengambil daftar gen terpilih
  selected_gene_ids <-
    feature_result$selected_gene_ids

  # Mengambil referensi normalisasi data pelatihan
  normalization_reference <-
    feature_result$normalization_reference

  # Memeriksa kualitas raw counts
  stopifnot(
    is.matrix(input_counts),
    !anyNA(input_counts),
    all(is.finite(input_counts)),
    all(input_counts >= 0),
    anyDuplicated(rownames(input_counts)) == 0,
    anyDuplicated(colnames(input_counts)) == 0
  )

  # Memastikan seluruh gen terpilih tersedia
  stopifnot(
    length(selected_gene_ids) > 0,
    anyDuplicated(selected_gene_ids) == 0,
    all(
      selected_gene_ids %in%
        rownames(input_counts)
    )
  )

  # Menghitung size factor menggunakan
  # referensi normalisasi data pelatihan
  size_factors <- calculate_size_factors(
    input_counts = input_counts,
    normalization_reference =
      normalization_reference
  )

  # Memastikan urutan size factor sesuai
  stopifnot(
    identical(
      names(size_factors),
      colnames(input_counts)
    )
  )

  # Mengambil raw counts gen terpilih
  selected_counts <- input_counts[
    selected_gene_ids,
    ,
    drop = FALSE
  ]

  # Melakukan normalisasi count setiap sampel
  normalized_counts <- sweep(
    selected_counts,
    MARGIN = 2,
    STATS = size_factors,
    FUN = "/"
  )

  # Melakukan transformasi log2
  log_counts <- log2(
    normalized_counts + 1
  )

  # Melakukan transpose matriks fitur
  feature_matrix <- t(log_counts)

  # Memeriksa hasil transformasi
  stopifnot(
    nrow(feature_matrix) ==
      ncol(input_counts),

    ncol(feature_matrix) ==
      length(selected_gene_ids),

    identical(
      rownames(feature_matrix),
      colnames(input_counts)
    ),

    identical(
      colnames(feature_matrix),
      selected_gene_ids
    ),

    !anyNA(feature_matrix),

    all(is.finite(feature_matrix))
  )

  # Mengembalikan hasil transformasi
  return(
    list(
      features = feature_matrix,
      size_factors = size_factors
    )
  )
}


## -------------------------------------------------------------
# Mengambil raw counts pelatihan Fold 1
fit_counts_example <- counts_mat[
  ,
  cv_splits[[1]]$train_idx,
  drop = FALSE
]

# Mengambil raw counts validasi Fold 1
val_counts_example <- counts_mat[
  ,
  cv_splits[[1]]$validation_idx,
  drop = FALSE
]

# Melakukan transformasi data pelatihan
cv_fit_transform_example <-
  transform_expression_features(
    input_counts = fit_counts_example,
    feature_result = cv_feature_results[[1]]
  )

# Melakukan transformasi data validasi
cv_val_transform_example <-
  transform_expression_features(
    input_counts = val_counts_example,
    feature_result = cv_feature_results[[1]]
  )

# Memeriksa dimensi matriks fitur
dim(cv_fit_transform_example$features)
dim(cv_val_transform_example$features)

# Menampilkan sebagian matriks fitur pelatihan
cv_fit_transform_example$features[
  1:5,
  1:5
]

# Menampilkan sebagian matriks fitur validasi
cv_val_transform_example$features[
  1:5,
  1:5
]

# Memeriksa distribusi size factor pelatihan
summary(
  cv_fit_transform_example$size_factors
)

# Memeriksa distribusi size factor validasi
summary(
  cv_val_transform_example$size_factors
)


## -------------------------------------------------------------
# Memeriksa kesesuaian size factor pelatihan
isTRUE(
  all.equal(
    cv_fit_transform_example$size_factors,
    cv_feature_results[[1]]$size_factors
  )
)

# Memeriksa kesesuaian fitur pelatihan dan validasi
identical(
  colnames(cv_fit_transform_example$features),
  colnames(cv_val_transform_example$features)
)

# Memeriksa rentang nilai fitur pelatihan
range(cv_fit_transform_example$features)

# Memeriksa rentang nilai fitur validasi
range(cv_val_transform_example$features)

# Memeriksa missing value
sum(is.na(cv_fit_transform_example$features))
sum(is.na(cv_val_transform_example$features))

# Memeriksa nilai tidak finite
sum(!is.finite(cv_fit_transform_example$features))
sum(!is.finite(cv_val_transform_example$features))

# Memeriksa tumpang tindih sampel
length(
  intersect(
    rownames(cv_fit_transform_example$features),
    rownames(cv_val_transform_example$features)
  )
)

# Memeriksa keterlibatan sampel testing
length(
  intersect(
    c(
      rownames(cv_fit_transform_example$features),
      rownames(cv_val_transform_example$features)
    ),
    test_ids
  )
)


## -------------------------------------------------------------
# Menghitung mean setiap fitur pelatihan
feature_means_example <- colMeans(
  cv_fit_transform_example$features
)

# Menghitung standar deviasi setiap fitur pelatihan
feature_sds_example <- apply(
  cv_fit_transform_example$features,
  MARGIN = 2,
  FUN = sd
)

# Membuat ringkasan statistik setiap fitur
feature_statistics_example <- data.frame(
  gene_id = names(feature_means_example),

  gene_name = cv_feature_results[[1]]$
    top_genes$gene_name,

  Mean = as.numeric(feature_means_example),

  SD = as.numeric(feature_sds_example)
)

# Menampilkan statistik setiap fitur
print(feature_statistics_example)

# Memeriksa rentang standar deviasi
range(feature_sds_example)

# Memeriksa jumlah fitur dengan standar deviasi nol
sum(feature_sds_example == 0)

# Memeriksa jumlah standar deviasi tidak valid
sum(
  !is.finite(feature_sds_example) |
    feature_sds_example <= 0
)

# Memastikan seluruh standar deviasi valid
stopifnot(
  all(is.finite(feature_sds_example)),
  all(feature_sds_example > 0)
)


## -------------------------------------------------------------
# Membuat fungsi pembentukan parameter standardisasi
# berdasarkan matriks fitur pelatihan
fit_feature_scaler <- function(
    fit_features
) {

  # Memeriksa kualitas matriks fitur
  stopifnot(
    is.matrix(fit_features),
    nrow(fit_features) > 1,
    ncol(fit_features) > 0,
    !anyNA(fit_features),
    all(is.finite(fit_features)),
    anyDuplicated(colnames(fit_features)) == 0
  )

  # Menghitung mean setiap fitur
  feature_means <- colMeans(
    fit_features
  )

  # Menghitung standar deviasi setiap fitur
  feature_sds <- apply(
    fit_features,
    MARGIN = 2,
    FUN = sd
  )

  # Memastikan parameter standardisasi valid
  stopifnot(
    all(is.finite(feature_means)),
    all(is.finite(feature_sds)),
    all(feature_sds > 0)
  )

  # Mengembalikan parameter standardisasi
  return(
    list(
      gene_ids = colnames(fit_features),
      training_sample_ids = rownames(fit_features),
      center = feature_means,
      scale = feature_sds
    )
  )
}


## -------------------------------------------------------------
# Membuat fungsi penerapan standardisasi fitur
apply_feature_scaler <- function(
    input_features,
    scaler
) {

  # Memeriksa kesesuaian fitur dan parameter
  stopifnot(
    is.matrix(input_features),

    identical(
      colnames(input_features),
      scaler$gene_ids
    ),

    identical(
      names(scaler$center),
      scaler$gene_ids
    ),

    identical(
      names(scaler$scale),
      scaler$gene_ids
    ),

    all(is.finite(input_features)),
    all(is.finite(scaler$center)),
    all(is.finite(scaler$scale)),
    all(scaler$scale > 0)
  )

  # Mengurangi nilai fitur dengan mean pelatihan
  centered_features <- sweep(
    input_features,
    MARGIN = 2,
    STATS = scaler$center,
    FUN = "-"
  )

  # Membagi nilai fitur dengan standar deviasi
  standardized_features <- sweep(
    centered_features,
    MARGIN = 2,
    STATS = scaler$scale,
    FUN = "/"
  )

  # Memeriksa hasil standardisasi
  stopifnot(
    identical(
      dim(standardized_features),
      dim(input_features)
    ),

    identical(
      rownames(standardized_features),
      rownames(input_features)
    ),

    identical(
      colnames(standardized_features),
      colnames(input_features)
    ),

    !anyNA(standardized_features),

    all(is.finite(standardized_features))
  )

  # Mengembalikan matriks fitur terstandardisasi
  return(standardized_features)
}


## -------------------------------------------------------------
# Membentuk parameter standardisasi dari data pelatihan
cv_scaler_example <- fit_feature_scaler(
  fit_features = cv_fit_transform_example$features
)

# Melakukan standardisasi fitur pelatihan
cv_fit_svm_example <- apply_feature_scaler(
  input_features = cv_fit_transform_example$features,
  scaler = cv_scaler_example
)

# Melakukan standardisasi fitur validasi
cv_val_svm_example <- apply_feature_scaler(
  input_features = cv_val_transform_example$features,
  scaler = cv_scaler_example
)

# Memeriksa dimensi matriks fitur SVM
dim(cv_fit_svm_example)
dim(cv_val_svm_example)

# Menampilkan sebagian fitur pelatihan
cv_fit_svm_example[1:5, 1:5]

# Menampilkan sebagian fitur validasi
cv_val_svm_example[1:5, 1:5]

# Memeriksa rentang nilai fitur pelatihan
range(cv_fit_svm_example)

# Memeriksa rentang nilai fitur validasi
range(cv_val_svm_example)

# Memeriksa mean fitur pelatihan
round(
  colMeans(cv_fit_svm_example),
  8
)

# Memeriksa standar deviasi fitur pelatihan
round(
  apply(cv_fit_svm_example, 2, sd),
  8
)

# Memeriksa mean fitur validasi
round(
  colMeans(cv_val_svm_example),
  4
)

# Memeriksa standar deviasi fitur validasi
round(
  apply(cv_val_svm_example, 2, sd),
  4
)


## -------------------------------------------------------------
# Memeriksa mean fitur pelatihan mendekati nol
all(
  abs(colMeans(cv_fit_svm_example)) < 1e-8
)

# Memeriksa standar deviasi fitur pelatihan mendekati satu
all(
  abs(
    apply(cv_fit_svm_example, 2, sd) - 1
  ) < 1e-8
)

# Memeriksa kesesuaian fitur pelatihan dan validasi
identical(
  colnames(cv_fit_svm_example),
  colnames(cv_val_svm_example)
)

# Memeriksa sumber parameter standardisasi
identical(
  cv_scaler_example$training_sample_ids,
  rownames(cv_fit_transform_example$features)
)

# Memeriksa keterlibatan sampel validasi
# dalam pembentukan parameter standardisasi
length(
  intersect(
    cv_scaler_example$training_sample_ids,
    rownames(cv_val_svm_example)
  )
)

# Memeriksa keterlibatan sampel testing
length(
  intersect(
    cv_scaler_example$training_sample_ids,
    test_ids
  )
)

# Memeriksa missing value
sum(is.na(cv_fit_svm_example))
sum(is.na(cv_val_svm_example))

# Memeriksa nilai tidak finite
sum(!is.finite(cv_fit_svm_example))
sum(!is.finite(cv_val_svm_example))


## -------------------------------------------------------------
# Membuat fungsi pembentukan label klasifikasi
create_classification_labels <- function(
    feature_matrix,
    metadata
) {

  # Mengambil ID sampel pada matriks fitur
  sample_ids <- rownames(feature_matrix)

  # Memeriksa identitas sampel
  stopifnot(
    !is.null(sample_ids),
    anyDuplicated(sample_ids) == 0,
    anyDuplicated(metadata$sample_id) == 0
  )

  # Mencocokkan ID sampel dengan metadata
  metadata_idx <- match(
    sample_ids,
    metadata$sample_id
  )

  # Memastikan seluruh sampel memiliki metadata
  stopifnot(!anyNA(metadata_idx))

  # Mengambil label kondisi sampel
  labels <- factor(
    metadata$condition[metadata_idx],
    levels = c("Normal", "TNBC")
  )

  # Memberikan nama berdasarkan ID sampel
  names(labels) <- sample_ids

  # Memeriksa hasil pembentukan label
  stopifnot(
    length(labels) == nrow(feature_matrix),

    !anyNA(labels),

    identical(
      names(labels),
      rownames(feature_matrix)
    ),

    identical(
      levels(labels),
      c("Normal", "TNBC")
    )
  )

  # Mengembalikan label klasifikasi
  return(labels)
}


## -------------------------------------------------------------
# Membentuk label pelatihan Fold 1
cv_fit_labels_example <- create_classification_labels(
  feature_matrix = cv_fit_transform_example$features,
  metadata = model_metadata
)

# Membentuk label validasi Fold 1
cv_val_labels_example <- create_classification_labels(
  feature_matrix = cv_val_transform_example$features,
  metadata = model_metadata
)

# Memeriksa jumlah label
length(cv_fit_labels_example)
length(cv_val_labels_example)

# Memeriksa distribusi label pelatihan
table(cv_fit_labels_example)

# Memeriksa distribusi label validasi
table(cv_val_labels_example)

# Memeriksa level faktor label
levels(cv_fit_labels_example)
levels(cv_val_labels_example)

# Memeriksa kesesuaian label Random Forest
identical(
  names(cv_fit_labels_example),
  rownames(cv_fit_transform_example$features)
)

identical(
  names(cv_val_labels_example),
  rownames(cv_val_transform_example$features)
)

# Memeriksa kesesuaian label SVM
identical(
  names(cv_fit_labels_example),
  rownames(cv_fit_svm_example)
)

identical(
  names(cv_val_labels_example),
  rownames(cv_val_svm_example)
)

# Memeriksa missing value pada label
sum(is.na(cv_fit_labels_example))
sum(is.na(cv_val_labels_example))


## -------------------------------------------------------------
# Membuat fungsi utama persiapan fitur
# pada setiap iterasi cross-validation
prepare_cv_features <- function(k) {

  # Memastikan nomor fold valid
  stopifnot(
    length(k) == 1,
    k %in% seq_len(n_folds)
  )

  # Mengambil indeks pelatihan dan validasi
  fit_idx <- cv_splits[[k]]$train_idx
  val_idx <- cv_splits[[k]]$validation_idx

  # Memastikan tidak terdapat tumpang tindih
  stopifnot(
    all(fit_idx %in% train_idx),
    all(val_idx %in% train_idx),
    length(intersect(fit_idx, val_idx)) == 0,
    length(intersect(fit_idx, test_idx)) == 0,
    length(intersect(val_idx, test_idx)) == 0
  )

  # Mengambil hasil seleksi fitur fold terkait
  feature_result <- cv_feature_results[[k]]

  # Mengambil raw counts pelatihan
  fit_counts <- counts_mat[
    ,
    fit_idx,
    drop = FALSE
  ]

  # Mengambil raw counts validasi
  val_counts <- counts_mat[
    ,
    val_idx,
    drop = FALSE
  ]

  # Memastikan hasil seleksi fitur berasal
  # dari bagian pelatihan yang sesuai
  stopifnot(
    identical(
      feature_result$training_sample_ids,
      colnames(fit_counts)
    ),

    identical(
      feature_result$normalization_reference$
        training_sample_ids,
      colnames(fit_counts)
    )
  )

  # Melakukan transformasi fitur pelatihan
  fit_transform <- transform_expression_features(
    input_counts = fit_counts,
    feature_result = feature_result
  )

  # Melakukan transformasi fitur validasi
  val_transform <- transform_expression_features(
    input_counts = val_counts,
    feature_result = feature_result
  )

  # Memastikan size factor pelatihan sesuai
  stopifnot(
    isTRUE(
      all.equal(
        fit_transform$size_factors,
        feature_result$size_factors
      )
    )
  )

  # Membentuk matriks fitur Random Forest
  x_train_rf <- fit_transform$features
  x_val_rf <- val_transform$features

  # Membentuk parameter standardisasi
  scaler <- fit_feature_scaler(
    fit_features = x_train_rf
  )

  # Membentuk matriks fitur SVM
  x_train_svm <- apply_feature_scaler(
    input_features = x_train_rf,
    scaler = scaler
  )

  x_val_svm <- apply_feature_scaler(
    input_features = x_val_rf,
    scaler = scaler
  )

  # Membentuk label pelatihan
  y_train <- create_classification_labels(
    feature_matrix = x_train_rf,
    metadata = model_metadata
  )

  # Membentuk label validasi
  y_val <- create_classification_labels(
    feature_matrix = x_val_rf,
    metadata = model_metadata
  )

  # Memastikan kedua kondisi tersedia
  stopifnot(
    all(table(y_train) > 0),
    all(table(y_val) > 0)
  )

  # Mengembalikan hasil persiapan fitur
  return(
    list(
      fold = k,

      selected_gene_ids =
        feature_result$selected_gene_ids,

      x_train_rf = x_train_rf,
      x_val_rf = x_val_rf,

      x_train_svm = x_train_svm,
      x_val_svm = x_val_svm,

      y_train = y_train,
      y_val = y_val,

      scaler = scaler,

      train_size_factors =
        fit_transform$size_factors,

      validation_size_factors =
        val_transform$size_factors
    )
  )
}


## -------------------------------------------------------------
# Menyiapkan daftar hasil persiapan fitur
cv_model_data <- vector(
  mode = "list",
  length = n_folds
)

# Memberikan nama pada setiap fold
names(cv_model_data) <- paste0(
  "Fold_",
  seq_len(n_folds)
)

# Menguji fungsi persiapan fitur Fold 1
cv_model_data[[1]] <- prepare_cv_features(1)

# Memeriksa komponen hasil persiapan fitur
names(cv_model_data[[1]])

# Memeriksa dimensi fitur Random Forest
dim(cv_model_data[[1]]$x_train_rf)
dim(cv_model_data[[1]]$x_val_rf)

# Memeriksa dimensi fitur SVM
dim(cv_model_data[[1]]$x_train_svm)
dim(cv_model_data[[1]]$x_val_svm)

# Memeriksa distribusi label
table(cv_model_data[[1]]$y_train)
table(cv_model_data[[1]]$y_val)

# Membandingkan hasil dengan pengujian sebelumnya
integration_validation <- data.frame(
  Pemeriksaan = c(
    "Matriks pelatihan Random Forest",
    "Matriks validasi Random Forest",
    "Matriks pelatihan SVM",
    "Matriks validasi SVM",
    "Label pelatihan",
    "Label validasi",
    "Parameter standardisasi"
  ),

  Valid = c(
    identical(
      cv_model_data[[1]]$x_train_rf,
      cv_fit_transform_example$features
    ),

    identical(
      cv_model_data[[1]]$x_val_rf,
      cv_val_transform_example$features
    ),

    identical(
      cv_model_data[[1]]$x_train_svm,
      cv_fit_svm_example
    ),

    identical(
      cv_model_data[[1]]$x_val_svm,
      cv_val_svm_example
    ),

    identical(
      cv_model_data[[1]]$y_train,
      cv_fit_labels_example
    ),

    identical(
      cv_model_data[[1]]$y_val,
      cv_val_labels_example
    ),

    identical(
      cv_model_data[[1]]$scaler,
      cv_scaler_example
    )
  )
)

# Menampilkan hasil validasi integrasi fungsi
print(integration_validation)

# Memastikan seluruh pemeriksaan terpenuhi
stopifnot(
  all(integration_validation$Valid)
)

# Menampilkan ringkasan validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(integration_validation$Valid),
  "dari",
  nrow(integration_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Melakukan persiapan fitur pada fold yang belum selesai
for (k in 2:n_folds) {

  # Melewati fold yang telah selesai
  if (!is.null(cv_model_data[[k]])) {
    next
  }

  # Menampilkan informasi fold yang diproses
  cat(
    "\nMemulai persiapan fitur Fold",
    k,
    "\n"
  )

  # Melakukan persiapan fitur
  cv_model_data[[k]] <- prepare_cv_features(k)

  # Menampilkan dimensi fitur Random Forest
  cat("Dimensi pelatihan Random Forest:\n")
  print(dim(cv_model_data[[k]]$x_train_rf))

  cat("Dimensi validasi Random Forest:\n")
  print(dim(cv_model_data[[k]]$x_val_rf))

  # Menampilkan dimensi fitur SVM
  cat("Dimensi pelatihan SVM:\n")
  print(dim(cv_model_data[[k]]$x_train_svm))

  cat("Dimensi validasi SVM:\n")
  print(dim(cv_model_data[[k]]$x_val_svm))

  # Menampilkan distribusi label pelatihan
  cat("Distribusi label pelatihan:\n")
  print(table(cv_model_data[[k]]$y_train))

  # Menampilkan distribusi label validasi
  cat("Distribusi label validasi:\n")
  print(table(cv_model_data[[k]]$y_val))

  # Menampilkan informasi penyelesaian
  cat(
    "Persiapan fitur Fold",
    k,
    "berhasil diselesaikan.\n"
  )
}

# Memastikan seluruh fold telah selesai
stopifnot(
  length(cv_model_data) == n_folds,
  all(
    !vapply(
      cv_model_data,
      is.null,
      FUN.VALUE = logical(1)
    )
  )
)


## -------------------------------------------------------------
# Menyiapkan daftar ringkasan matriks fitur
cv_model_summary_list <- vector(
  mode = "list",
  length = n_folds
)

# Membuat ringkasan setiap fold
for (k in seq_len(n_folds)) {

  # Mengambil hasil persiapan fitur
  model_data <- cv_model_data[[k]]

  # Membuat ringkasan matriks fitur dan label
  cv_model_summary_list[[k]] <- data.frame(
    Fold = k,

    Jumlah_Training = nrow(
      model_data$x_train_rf
    ),

    Jumlah_Validation = nrow(
      model_data$x_val_rf
    ),

    Jumlah_Fitur_RF = ncol(
      model_data$x_train_rf
    ),

    Jumlah_Fitur_SVM = ncol(
      model_data$x_train_svm
    ),

    Training_Normal = sum(
      model_data$y_train == "Normal"
    ),

    Training_TNBC = sum(
      model_data$y_train == "TNBC"
    ),

    Validation_Normal = sum(
      model_data$y_val == "Normal"
    ),

    Validation_TNBC = sum(
      model_data$y_val == "TNBC"
    )
  )
}

# Menggabungkan ringkasan seluruh fold
cv_model_summary <- do.call(
  rbind,
  cv_model_summary_list
)

# Menampilkan ringkasan matriks fitur
print(cv_model_summary)

# Memeriksa dimensi tabel ringkasan
dim(cv_model_summary)


## -------------------------------------------------------------
# Menyiapkan daftar ringkasan standardisasi
cv_scaling_summary_list <- vector(
  mode = "list",
  length = n_folds
)

# Memeriksa hasil standardisasi setiap fold
for (k in seq_len(n_folds)) {

  # Mengambil hasil persiapan fitur
  model_data <- cv_model_data[[k]]

  # Menghitung statistik fitur pelatihan SVM
  train_means <- colMeans(
    model_data$x_train_svm
  )

  train_sds <- apply(
    model_data$x_train_svm,
    MARGIN = 2,
    FUN = sd
  )

  # Menghitung statistik fitur validasi SVM
  val_means <- colMeans(
    model_data$x_val_svm
  )

  val_sds <- apply(
    model_data$x_val_svm,
    MARGIN = 2,
    FUN = sd
  )

  # Membuat ringkasan standardisasi
  cv_scaling_summary_list[[k]] <- data.frame(
    Fold = k,

    Training_Mean_Min = min(train_means),
    Training_Mean_Max = max(train_means),

    Training_SD_Min = min(train_sds),
    Training_SD_Max = max(train_sds),

    Validation_Mean_Min = min(val_means),
    Validation_Mean_Max = max(val_means),

    Validation_SD_Min = min(val_sds),
    Validation_SD_Max = max(val_sds),

    Training_Mean_Valid = all(
      abs(train_means) < 1e-8
    ),

    Training_SD_Valid = all(
      abs(train_sds - 1) < 1e-8
    )
  )
}

# Menggabungkan ringkasan seluruh fold
cv_scaling_summary <- do.call(
  rbind,
  cv_scaling_summary_list
)

# Menampilkan ringkasan standardisasi
print(cv_scaling_summary)

# Memastikan standardisasi pelatihan berhasil
stopifnot(
  all(cv_scaling_summary$Training_Mean_Valid),
  all(cv_scaling_summary$Training_SD_Valid)
)

# Menampilkan ringkasan hasil pemeriksaan
cv_scaling_summary[, c(
  "Fold",
  "Training_Mean_Valid",
  "Training_SD_Valid"
)]


## -------------------------------------------------------------
# Menyiapkan daftar validasi matriks fitur
cv_model_validation_list <- vector(
  mode = "list",
  length = n_folds
)

# Melakukan validasi pada setiap fold
for (k in seq_len(n_folds)) {

  # Mengambil hasil persiapan fitur
  model_data <- cv_model_data[[k]]

  # Mengambil hasil seleksi fitur
  feature_result <- cv_feature_results[[k]]

  # Mengambil ID sampel pelatihan
  fit_sample_ids <- colnames(counts_mat)[
    cv_splits[[k]]$train_idx
  ]

  # Mengambil ID sampel validasi
  val_sample_ids <- colnames(counts_mat)[
    cv_splits[[k]]$validation_idx
  ]

  # Mengambil daftar gen terpilih
  selected_gene_ids <-
    feature_result$selected_gene_ids

  # Menyiapkan daftar seluruh matriks fitur
  feature_matrices <- list(
    model_data$x_train_rf,
    model_data$x_val_rf,
    model_data$x_train_svm,
    model_data$x_val_svm
  )

  # Membuat ringkasan validasi matriks fitur
  cv_model_validation_list[[k]] <- data.frame(
    Fold = k,

    Pemeriksaan = c(
      "Dimensi matriks pelatihan sesuai",
      "Dimensi matriks validasi sesuai",
      "Identitas dan urutan fitur sesuai",
      "Identitas sampel pelatihan sesuai",
      "Identitas sampel validasi sesuai",
      "Label pelatihan sesuai metadata",
      "Label validasi sesuai metadata",
      "Seluruh matriks tanpa missing value",
      "Seluruh nilai fitur finite",
      "Size factor valid dan sesuai sampel",
      "Parameter standardisasi sesuai pelatihan",
      "Penerapan standardisasi sesuai",
      "Tidak terdapat tumpang tindih sampel",
      "Tidak terdapat keterlibatan testing"
    ),

    Valid = c(

      # Validasi dimensi pelatihan
      identical(
        dim(model_data$x_train_rf),
        c(
          length(fit_sample_ids),
          length(selected_gene_ids)
        )
      ) &&
        identical(
          dim(model_data$x_train_rf),
          dim(model_data$x_train_svm)
        ),

      # Validasi dimensi data validasi
      identical(
        dim(model_data$x_val_rf),
        c(
          length(val_sample_ids),
          length(selected_gene_ids)
        )
      ) &&
        identical(
          dim(model_data$x_val_rf),
          dim(model_data$x_val_svm)
        ),

      # Validasi identitas seluruh fitur
      all(vapply(
        feature_matrices,
        function(x) {
          identical(
            colnames(x),
            selected_gene_ids
          )
        },
        FUN.VALUE = logical(1)
      )),

      # Validasi identitas sampel pelatihan
      identical(
        rownames(model_data$x_train_rf),
        fit_sample_ids
      ) &&
        identical(
          rownames(model_data$x_train_svm),
          fit_sample_ids
        ),

      # Validasi identitas sampel validasi
      identical(
        rownames(model_data$x_val_rf),
        val_sample_ids
      ) &&
        identical(
          rownames(model_data$x_val_svm),
          val_sample_ids
        ),

      # Validasi label pelatihan
      identical(
        model_data$y_train,
        create_classification_labels(
          feature_matrix = model_data$x_train_rf,
          metadata = model_metadata
        )
      ),

      # Validasi label data validasi
      identical(
        model_data$y_val,
        create_classification_labels(
          feature_matrix = model_data$x_val_rf,
          metadata = model_metadata
        )
      ),

      # Validasi missing value
      all(vapply(
        feature_matrices,
        function(x) !anyNA(x),
        FUN.VALUE = logical(1)
      )),

      # Validasi nilai finite
      all(vapply(
        feature_matrices,
        function(x) all(is.finite(x)),
        FUN.VALUE = logical(1)
      )),

      # Validasi size factor
      identical(
        names(model_data$train_size_factors),
        fit_sample_ids
      ) &&
        identical(
          names(model_data$validation_size_factors),
          val_sample_ids
        ) &&
        all(is.finite(
          model_data$train_size_factors
        )) &&
        all(is.finite(
          model_data$validation_size_factors
        )) &&
        all(model_data$train_size_factors > 0) &&
        all(model_data$validation_size_factors > 0) &&
        isTRUE(all.equal(
          model_data$train_size_factors,
          feature_result$size_factors
        )),

      # Validasi sumber parameter standardisasi
      identical(
        model_data$scaler,
        fit_feature_scaler(
          model_data$x_train_rf
        )
      ),

      # Validasi penerapan standardisasi
      isTRUE(all.equal(
        model_data$x_train_svm,
        apply_feature_scaler(
          model_data$x_train_rf,
          model_data$scaler
        )
      )) &&
        isTRUE(all.equal(
          model_data$x_val_svm,
          apply_feature_scaler(
            model_data$x_val_rf,
            model_data$scaler
          )
        )) &&
        all(
          abs(colMeans(
            model_data$x_train_svm
          )) < 1e-8
        ) &&
        all(
          abs(apply(
            model_data$x_train_svm,
            2,
            sd
          ) - 1) < 1e-8
        ),

      # Validasi tumpang tindih sampel
      length(intersect(
        fit_sample_ids,
        val_sample_ids
      )) == 0,

      # Validasi keterlibatan testing
      length(intersect(
        c(fit_sample_ids, val_sample_ids),
        test_ids
      )) == 0 &&
        length(intersect(
          model_data$scaler$training_sample_ids,
          test_ids
        )) == 0 &&
        length(intersect(
          feature_result$normalization_reference$
            training_sample_ids,
          test_ids
        )) == 0
    )
  )
}

# Menggabungkan hasil validasi seluruh fold
cv_model_validation <- do.call(
  rbind,
  cv_model_validation_list
)

# Menampilkan hasil validasi
print(cv_model_validation)

# Menampilkan ringkasan validasi setiap fold
table(
  cv_model_validation$Fold,
  cv_model_validation$Valid
)

# Memastikan seluruh pemeriksaan terpenuhi
stopifnot(
  all(cv_model_validation$Valid)
)

# Menampilkan ringkasan hasil validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(cv_model_validation$Valid),
  "dari",
  nrow(cv_model_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Menyimpan hasil persiapan fitur seluruh fold
saveRDS(
  cv_model_data,
  "processed_data/machine_learning/cv_model_data.rds"
)

# Menyimpan ringkasan matriks fitur
write.csv(
  cv_model_summary,
  "results/machine_learning/cv_model_summary.csv",
  row.names = FALSE
)

# Menyimpan ringkasan hasil standardisasi
write.csv(
  cv_scaling_summary,
  "results/machine_learning/cv_scaling_summary.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi integrasi fungsi
write.csv(
  integration_validation,
  "results/machine_learning/integration_validation.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi akhir matriks fitur
write.csv(
  cv_model_validation,
  "results/machine_learning/cv_model_validation.csv",
  row.names = FALSE
)

# Menentukan file hasil persiapan fitur
model_data_output_files <- c(
  "processed_data/machine_learning/cv_model_data.rds",
  "results/machine_learning/cv_model_summary.csv",
  "results/machine_learning/cv_scaling_summary.csv",
  "results/machine_learning/integration_validation.csv",
  "results/machine_learning/cv_model_validation.csv"
)

# Memeriksa ketersediaan file
model_data_output_validation <- data.frame(
  File = model_data_output_files,
  Tersedia = file.exists(model_data_output_files)
)

# Menampilkan hasil pemeriksaan
print(model_data_output_validation)

# Memastikan seluruh file berhasil disimpan
stopifnot(
  all(model_data_output_validation$Tersedia)
)

# Memeriksa kesesuaian isi file RDS
stopifnot(
  identical(
    readRDS(
      "processed_data/machine_learning/cv_model_data.rds"
    ),
    cv_model_data
  )
)

# Menampilkan pesan hasil penyimpanan
cat(
  "Seluruh hasil persiapan fitur berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Menentukan jumlah decision tree
rf_ntree <- 500

# Menentukan jumlah fitur awal
rf_n_features <- ncol(
  cv_model_data[[1]]$x_train_rf
)

# Menentukan nilai mtry awal
rf_initial_mtry <- floor(
  sqrt(rf_n_features)
)

# Menentukan kandidat hyperparameter mtry
rf_mtry_candidates <- c(2, 4, 8)

# Membuat ringkasan konfigurasi Random Forest
rf_config <- data.frame(
  Parameter = c(
    "Jumlah decision tree",
    "Jumlah fitur",
    "Mtry awal",
    "Kandidat mtry",
    "Feature importance",
    "Jumlah fold",
    "Random seed",
    "Kelas positif",
    "Metrik evaluasi"
  ),

  Nilai = c(
    rf_ntree,
    rf_n_features,
    rf_initial_mtry,
    paste(
      rf_mtry_candidates,
      collapse = ", "
    ),
    TRUE,
    n_folds,
    random_seed,
    positive_class,
    "AUC-ROC"
  )
)

# Menampilkan konfigurasi Random Forest
print(rf_config)

# Memastikan konfigurasi valid
stopifnot(
  rf_ntree > 0,
  rf_initial_mtry > 0,
  rf_initial_mtry <= rf_n_features,
  all(rf_mtry_candidates > 0),
  all(rf_mtry_candidates <= rf_n_features),
  positive_class == "TNBC"
)


## -------------------------------------------------------------
# Membuat fungsi pelatihan Random Forest
train_random_forest <- function(
    x_train,
    y_train,
    mtry,
    ntree = 500,
    seed = 42
) {

  # Memeriksa kualitas matriks fitur
  stopifnot(
    is.matrix(x_train),
    !anyNA(x_train),
    all(is.finite(x_train)),
    anyDuplicated(colnames(x_train)) == 0
  )

  # Memeriksa label klasifikasi
  stopifnot(
    is.factor(y_train),
    length(y_train) == nrow(x_train),
    !anyNA(y_train),

    identical(
      names(y_train),
      rownames(x_train)
    ),

    identical(
      levels(y_train),
      c("Normal", "TNBC")
    ),

    all(table(y_train) > 0)
  )

  # Memeriksa hyperparameter
  stopifnot(
    mtry >= 1,
    mtry <= ncol(x_train),
    ntree > 0
  )

  # Menetapkan random seed
  set.seed(seed)

  # Melatih model Random Forest
  rf_model <- randomForest::randomForest(
    x = x_train,
    y = y_train,
    ntree = ntree,
    mtry = mtry,
    importance = TRUE
  )

  # Memastikan model merupakan klasifikasi
  stopifnot(
    rf_model$type == "classification",
    rf_model$ntree == ntree,
    rf_model$mtry == mtry
  )

  # Mengembalikan model Random Forest
  return(rf_model)
}


## -------------------------------------------------------------
# Mengambil data pemodelan Fold 1
rf_data_example <- cv_model_data[[1]]

# Melatih model Random Forest pada Fold 1
rf_model_example <- train_random_forest(
  x_train = rf_data_example$x_train_rf,
  y_train = rf_data_example$y_train,
  mtry = rf_initial_mtry,
  ntree = rf_ntree,
  seed = random_seed
)

# Menampilkan informasi model Random Forest
print(rf_model_example)

# Memeriksa tipe objek model
class(rf_model_example)

# Memeriksa jenis pemodelan
rf_model_example$type

# Memeriksa jumlah decision tree
rf_model_example$ntree

# Memeriksa nilai mtry
rf_model_example$mtry

# Memeriksa kelas yang dipelajari
rf_model_example$classes

# Memeriksa dimensi matriks feature importance
dim(rf_model_example$importance)

# Memeriksa keterlibatan sampel testing
length(
  intersect(
    rownames(rf_data_example$x_train_rf),
    test_ids
  )
)


## -------------------------------------------------------------
# Memastikan identitas dan urutan fitur sesuai
stopifnot(
  identical(
    colnames(rf_data_example$x_train_rf),
    colnames(rf_data_example$x_val_rf)
  )
)

# Menghasilkan probabilitas kelas pada data validasi
rf_prob_matrix_example <- predict(
  rf_model_example,
  newdata = rf_data_example$x_val_rf,
  type = "prob"
)

# Menampilkan sebagian hasil prediksi
head(rf_prob_matrix_example, 10)

# Memeriksa dimensi hasil prediksi
dim(rf_prob_matrix_example)

# Memeriksa nama kolom probabilitas
colnames(rf_prob_matrix_example)

# Mengambil probabilitas kelas positif TNBC
rf_prob_example <- rf_prob_matrix_example[
  ,
  positive_class
]

# Menampilkan sebagian probabilitas TNBC
head(rf_prob_example, 10)

# Memeriksa rentang probabilitas
range(rf_prob_example)

# Memastikan probabilitas valid
stopifnot(
  length(rf_prob_example) ==
    length(rf_data_example$y_val),

  identical(
    names(rf_prob_example),
    names(rf_data_example$y_val)
  ),

  all(is.finite(rf_prob_example)),
  all(rf_prob_example >= 0),
  all(rf_prob_example <= 1),

  all(
    abs(
      rowSums(rf_prob_matrix_example) - 1
    ) < 1e-8
  )
)


## -------------------------------------------------------------
# Membentuk objek ROC berdasarkan data validasi
rf_roc_example <- pROC::roc(
  response = rf_data_example$y_val,
  predictor = rf_prob_example,
  levels = c("Normal", "TNBC"),
  direction = "<",
  quiet = TRUE
)

# Menghitung nilai AUC
rf_auc_example <- as.numeric(
  pROC::auc(rf_roc_example)
)

# Membuat ringkasan hasil pemodelan awal
rf_initial_result <- data.frame(
  Fold = 1,
  Jumlah_Training = nrow(
    rf_data_example$x_train_rf
  ),
  Jumlah_Validation = nrow(
    rf_data_example$x_val_rf
  ),
  Jumlah_Fitur = ncol(
    rf_data_example$x_train_rf
  ),
  Ntree = rf_model_example$ntree,
  Mtry = rf_model_example$mtry,
  AUC = rf_auc_example
)

# Menampilkan ringkasan hasil pemodelan
print(rf_initial_result)

# Memastikan nilai AUC valid
stopifnot(
  is.finite(rf_auc_example),
  rf_auc_example >= 0,
  rf_auc_example <= 1
)

# Menampilkan nilai AUC validasi
cat(
  "AUC Random Forest Fold 1:",
  round(rf_auc_example, 6),
  "\n"
)


## -------------------------------------------------------------
# Menentukan threshold klasifikasi
classification_threshold <- 0.5

# Membentuk prediksi kelas berdasarkan probabilitas TNBC
rf_pred_example <- factor(
  ifelse(
    rf_prob_example >= classification_threshold,
    "TNBC",
    "Normal"
  ),
  levels = c("Normal", "TNBC")
)

# Memberikan nama berdasarkan ID sampel
names(rf_pred_example) <- names(rf_prob_example)

# Membuat tabel hasil prediksi validasi
rf_prediction_review <- data.frame(
  sample_id = names(rf_prob_example),

  Actual = rf_data_example$y_val,

  Probability_Normal =
    rf_prob_matrix_example[, "Normal"],

  Probability_TNBC =
    rf_prob_example,

  Predicted = rf_pred_example,

  Correct =
    rf_pred_example == rf_data_example$y_val,

  row.names = NULL
)

# Menampilkan seluruh hasil prediksi
print(rf_prediction_review)

# Memeriksa dimensi tabel hasil prediksi
dim(rf_prediction_review)

# Memeriksa jumlah prediksi benar dan salah
table(rf_prediction_review$Correct)

# Menampilkan sampel dengan prediksi salah
rf_prediction_review[
  !rf_prediction_review$Correct,
  ,
  drop = FALSE
]


## -------------------------------------------------------------
# Mengambil probabilitas TNBC pada sampel Normal
rf_normal_prob_example <- rf_prob_example[
  rf_data_example$y_val == "Normal"
]

# Mengambil probabilitas TNBC pada sampel TNBC
rf_tnbc_prob_example <- rf_prob_example[
  rf_data_example$y_val == "TNBC"
]

# Membuat ringkasan distribusi probabilitas
rf_probability_summary <- data.frame(
  Condition = c("Normal", "TNBC"),

  Jumlah_Sampel = c(
    length(rf_normal_prob_example),
    length(rf_tnbc_prob_example)
  ),

  Minimum = c(
    min(rf_normal_prob_example),
    min(rf_tnbc_prob_example)
  ),

  Mean = c(
    mean(rf_normal_prob_example),
    mean(rf_tnbc_prob_example)
  ),

  Median = c(
    median(rf_normal_prob_example),
    median(rf_tnbc_prob_example)
  ),

  Maximum = c(
    max(rf_normal_prob_example),
    max(rf_tnbc_prob_example)
  )
)

# Menampilkan ringkasan distribusi probabilitas
print(rf_probability_summary)

# Memeriksa pemisahan skor prediksi kedua kelas
rf_perfect_separation <- (
  max(rf_normal_prob_example) <
    min(rf_tnbc_prob_example)
)

# Menampilkan hasil pemeriksaan
cat(
  "Pemisahan skor kedua kelas sempurna:",
  rf_perfect_separation,
  "\n"
)

# Memeriksa jumlah probabilitas ekstrem
cat(
  "Jumlah probabilitas TNBC bernilai 0:",
  sum(rf_prob_example == 0),
  "\n"
)

cat(
  "Jumlah probabilitas TNBC bernilai 1:",
  sum(rf_prob_example == 1),
  "\n"
)

# Menampilkan nilai AUC dengan presisi lebih tinggi
print(rf_auc_example, digits = 16)


## -------------------------------------------------------------
# Membentuk confusion matrix data validasi
rf_validation_cm_example <- caret::confusionMatrix(
  data = rf_pred_example,
  reference = rf_data_example$y_val,
  positive = positive_class,
  mode = "everything"
)

# Menampilkan confusion matrix
print(rf_validation_cm_example$table)

# Membuat ringkasan evaluasi awal
rf_validation_metrics_example <- data.frame(
  Fold = 1,

  Accuracy = unname(
    rf_validation_cm_example$overall["Accuracy"]
  ),

  Precision = unname(
    rf_validation_cm_example$byClass["Precision"]
  ),

  Recall = unname(
    rf_validation_cm_example$byClass["Recall"]
  ),

  Specificity = unname(
    rf_validation_cm_example$byClass["Specificity"]
  ),

  F1_Score = unname(
    rf_validation_cm_example$byClass["F1"]
  ),

  AUC = rf_auc_example
)

# Menampilkan ringkasan evaluasi awal
print(rf_validation_metrics_example)

# Memastikan seluruh sampel telah dievaluasi
stopifnot(
  sum(rf_validation_cm_example$table) ==
    nrow(rf_data_example$x_val_rf),

  identical(
    names(rf_pred_example),
    names(rf_data_example$y_val)
  )
)


## -------------------------------------------------------------
# Memeriksa jumlah fitur pada setiap fold
rf_features_per_fold <- vapply(
  cv_model_data,
  function(x) ncol(x$x_train_rf),
  FUN.VALUE = integer(1)
)

# Menentukan jumlah fitur minimum
rf_min_features <- min(
  rf_features_per_fold
)

# Menyesuaikan kandidat mtry dengan jumlah fitur
rf_mtry_grid <- sort(
  unique(
    pmin(
      rf_mtry_candidates,
      rf_min_features
    )
  )
)

# Membentuk kombinasi hyperparameter dan fold
rf_tuning_grid <- expand.grid(
  Fold = seq_len(n_folds),
  Mtry = rf_mtry_grid
)

# Menambahkan jumlah decision tree
rf_tuning_grid$Ntree <- rf_ntree

# Menampilkan grid hyperparameter
print(rf_tuning_grid)

# Memeriksa dimensi grid
dim(rf_tuning_grid)

# Menampilkan jumlah kombinasi
cat(
  "Jumlah kombinasi tuning:",
  nrow(rf_tuning_grid),
  "\n"
)


## -------------------------------------------------------------
# Membuat fungsi evaluasi Random Forest
# pada satu iterasi cross-validation
evaluate_rf_fold <- function(
    model_data,
    mtry,
    ntree = 500,
    seed = 42,
    fitted_model = NULL
) {

  # Memastikan fitur pelatihan dan validasi sesuai
  stopifnot(
    identical(
      colnames(model_data$x_train_rf),
      colnames(model_data$x_val_rf)
    ),

    identical(
      rownames(model_data$x_val_rf),
      names(model_data$y_val)
    ),

    all(table(model_data$y_val) > 0)
  )

  # Memastikan tidak melibatkan data testing
  stopifnot(
    length(intersect(
      c(
        rownames(model_data$x_train_rf),
        rownames(model_data$x_val_rf)
      ),
      test_ids
    )) == 0
  )

  # Melatih model jika belum tersedia
  if (is.null(fitted_model)) {

    rf_model <- train_random_forest(
      x_train = model_data$x_train_rf,
      y_train = model_data$y_train,
      mtry = mtry,
      ntree = ntree,
      seed = seed
    )

  } else {

    # Menggunakan kembali model yang telah dilatih
    rf_model <- fitted_model
  }

  # Memeriksa konfigurasi model
  stopifnot(
    rf_model$type == "classification",
    rf_model$mtry == mtry,
    rf_model$ntree == ntree
  )

  # Menghasilkan probabilitas data validasi
  prob_matrix <- predict(
    rf_model,
    newdata = model_data$x_val_rf,
    type = "prob"
  )

  # Mengambil probabilitas TNBC
  prob_tnbc <- prob_matrix[, "TNBC"]

  # Memastikan probabilitas valid
  stopifnot(
    length(prob_tnbc) ==
      length(model_data$y_val),

    identical(
      names(prob_tnbc),
      names(model_data$y_val)
    ),

    all(is.finite(prob_matrix)),
    all(prob_matrix >= 0),
    all(prob_matrix <= 1),

    all(
      abs(rowSums(prob_matrix) - 1) < 1e-8
    )
  )

  # Membentuk objek ROC data validasi
  roc_result <- pROC::roc(
    response = model_data$y_val,
    predictor = prob_tnbc,
    levels = c("Normal", "TNBC"),
    direction = "<",
    quiet = TRUE
  )

  # Menghitung nilai AUC validasi
  auc_value <- as.numeric(
    pROC::auc(roc_result)
  )

  # Memastikan nilai AUC valid
  stopifnot(
    is.finite(auc_value),
    auc_value >= 0,
    auc_value <= 1
  )

  # Membuat ringkasan hasil evaluasi
  result <- data.frame(
    Fold = model_data$fold,
    Mtry = mtry,
    Ntree = ntree,

    Jumlah_Training = nrow(
      model_data$x_train_rf
    ),

    Jumlah_Validation = nrow(
      model_data$x_val_rf
    ),

    Jumlah_Fitur = ncol(
      model_data$x_train_rf
    ),

    OOB_Error = tail(
      rf_model$err.rate[, "OOB"],
      1
    ),

    AUC = auc_value
  )

  # Menyiapkan tabel prediksi validasi
  predictions <- data.frame(
    Fold = model_data$fold,
    Mtry = mtry,
    sample_id = names(prob_tnbc),
    Actual = model_data$y_val,
    Probability_TNBC = as.numeric(prob_tnbc),
    row.names = NULL
  )

  # Mengembalikan hasil evaluasi
  return(
    list(
      result = result,
      predictions = predictions
    )
  )
}


## -------------------------------------------------------------
# Menyiapkan daftar hasil hyperparameter tuning
rf_tuning_output <- vector(
  mode = "list",
  length = nrow(rf_tuning_grid)
)

# Melakukan evaluasi setiap kombinasi
for (i in seq_len(nrow(rf_tuning_grid))) {

  # Mengambil konfigurasi yang akan diuji
  k <- rf_tuning_grid$Fold[i]
  current_mtry <- rf_tuning_grid$Mtry[i]

  # Menampilkan konfigurasi
  cat(
    "\nMemproses Fold",
    k,
    "| Mtry:",
    current_mtry,
    "\n"
  )

  # Menyiapkan model yang sudah tersedia
  existing_model <- NULL

  # Menggunakan kembali hasil pelatihan awal
  # Fold 1 dengan mtry = 4
  if (
    k == 1 &&
    current_mtry == rf_initial_mtry
  ) {

    existing_model <- rf_model_example

    cat("Menggunakan model yang sudah dilatih.\n")
  }

  # Menjalankan evaluasi Random Forest
  rf_tuning_output[[i]] <- evaluate_rf_fold(
    model_data = cv_model_data[[k]],
    mtry = current_mtry,
    ntree = rf_ntree,
    seed = random_seed,
    fitted_model = existing_model
  )

  # Menampilkan hasil evaluasi
  print(
    rf_tuning_output[[i]]$result
  )
}

# Menggabungkan ringkasan hasil tuning
rf_tuning_results <- do.call(
  rbind,
  lapply(
    rf_tuning_output,
    function(x) x$result
  )
)

# Menggabungkan hasil prediksi validasi
rf_cv_predictions <- do.call(
  rbind,
  lapply(
    rf_tuning_output,
    function(x) x$predictions
  )
)

# Menampilkan seluruh hasil tuning
print(rf_tuning_results)

# Memeriksa dimensi tabel tuning
dim(rf_tuning_results)

# Memeriksa dimensi tabel prediksi
dim(rf_cv_predictions)

# Memeriksa jumlah evaluasi setiap mtry
table(rf_tuning_results$Mtry)

# Memeriksa jumlah evaluasi setiap fold
table(rf_tuning_results$Fold)

# Memastikan seluruh kombinasi berhasil dievaluasi
stopifnot(
  nrow(rf_tuning_results) ==
    nrow(rf_tuning_grid),

  anyDuplicated(
    rf_tuning_results[, c("Fold", "Mtry")]
  ) == 0,

  all(is.finite(rf_tuning_results$AUC)),
  all(rf_tuning_results$AUC >= 0),
  all(rf_tuning_results$AUC <= 1),

  length(intersect(
    rf_cv_predictions$sample_id,
    test_ids
  )) == 0
)


## -------------------------------------------------------------
# Membuat tabel perbandingan AUC
rf_auc_comparison <- with(
  rf_tuning_results,
  tapply(
    AUC,
    list(Fold, Mtry),
    identity
  )
)

# Menampilkan tabel perbandingan AUC
print(
  round(rf_auc_comparison, 6)
)

# Memeriksa dimensi tabel perbandingan
dim(rf_auc_comparison)

# Memastikan seluruh kombinasi memiliki nilai AUC
stopifnot(
  !anyNA(rf_auc_comparison),
  all(is.finite(rf_auc_comparison))
)

# Memastikan hasil Fold 1 dengan mtry awal
# sesuai dengan hasil pengujian sebelumnya
stopifnot(
  isTRUE(
    all.equal(
      unname(
        rf_auc_comparison[
          "1",
          as.character(rf_initial_mtry)
        ]
      ),
      rf_auc_example
    )
  )
)


## -------------------------------------------------------------
# Membuat ringkasan hasil tuning setiap mtry
rf_tuning_summary <- do.call(
  rbind,
  lapply(
    rf_mtry_grid,
    function(m) {

      # Mengambil hasil evaluasi kandidat mtry
      current_results <- rf_tuning_results[
        rf_tuning_results$Mtry == m,
        ,
        drop = FALSE
      ]

      # Membuat ringkasan statistik AUC
      data.frame(
        Mtry = m,
        Ntree = rf_ntree,
        Jumlah_Fold = nrow(current_results),

        Mean_AUC = mean(
          current_results$AUC
        ),

        SD_AUC = sd(
          current_results$AUC
        ),

        Min_AUC = min(
          current_results$AUC
        ),

        Max_AUC = max(
          current_results$AUC
        ),

        Mean_OOB_Error = mean(
          current_results$OOB_Error
        )
      )
    }
  )
)

# Mengurutkan berdasarkan mean AUC tertinggi
# Jika sama, pilih mtry yang lebih kecil
rf_tuning_summary <- rf_tuning_summary[
  order(
    -rf_tuning_summary$Mean_AUC,
    rf_tuning_summary$Mtry
  ),
  ,
  drop = FALSE
]

# Mengatur ulang nomor baris
rownames(rf_tuning_summary) <- NULL

# Menambahkan peringkat hyperparameter
rf_tuning_summary$Rank <- seq_len(
  nrow(rf_tuning_summary)
)

# Menampilkan ringkasan dengan presisi tinggi
print(
  rf_tuning_summary,
  digits = 12
)

# Memeriksa dimensi tabel ringkasan
dim(rf_tuning_summary)

# Memastikan ringkasan hasil tuning valid
stopifnot(
  nrow(rf_tuning_summary) ==
    length(rf_mtry_grid),

  all(
    rf_tuning_summary$Jumlah_Fold ==
      n_folds
  ),

  all(is.finite(
    rf_tuning_summary$Mean_AUC
  )),

  all(is.finite(
    rf_tuning_summary$SD_AUC
  ))
)


## -------------------------------------------------------------
# Mengambil konfigurasi peringkat pertama
rf_best_config <- rf_tuning_summary[
  1,
  ,
  drop = FALSE
]

# Menyimpan hyperparameter terbaik
rf_best_mtry <- rf_best_config$Mtry
rf_best_ntree <- rf_best_config$Ntree

# Menampilkan konfigurasi terbaik
print(
  rf_best_config,
  digits = 12
)

# Menampilkan hyperparameter terpilih
cat(
  "Mtry terbaik:",
  rf_best_mtry,
  "\n"
)

cat(
  "Jumlah decision tree:",
  rf_best_ntree,
  "\n"
)

cat(
  "Mean AUC terbaik:",
  format(
    rf_best_config$Mean_AUC,
    digits = 12
  ),
  "\n"
)

cat(
  "Standar deviasi AUC:",
  format(
    rf_best_config$SD_AUC,
    digits = 12
  ),
  "\n"
)

# Menghitung selisih mean AUC
# antara peringkat pertama dan kedua
rf_auc_difference <-
  rf_tuning_summary$Mean_AUC[1] -
  rf_tuning_summary$Mean_AUC[2]

cat(
  "Selisih mean AUC peringkat 1 dan 2:",
  format(
    rf_auc_difference,
    digits = 12
  ),
  "\n"
)

# Memastikan konfigurasi terpilih memiliki
# mean AUC tertinggi
stopifnot(
  rf_best_mtry %in% rf_mtry_grid,

  rf_best_ntree == rf_ntree,

  rf_best_config$Mean_AUC ==
    max(rf_tuning_summary$Mean_AUC)
)


## -------------------------------------------------------------
# Mengambil hasil evaluasi konfigurasi terbaik
rf_best_cv_results <- rf_tuning_results[
  rf_tuning_results$Mtry == rf_best_mtry,
  ,
  drop = FALSE
]

# Mengambil hasil prediksi konfigurasi terbaik
rf_best_cv_predictions <- rf_cv_predictions[
  rf_cv_predictions$Mtry == rf_best_mtry,
  ,
  drop = FALSE
]

# Mengatur ulang nomor baris
rownames(rf_best_cv_predictions) <- NULL

# Menampilkan hasil evaluasi setiap fold
print(rf_best_cv_results)

# Menampilkan sebagian hasil prediksi
head(rf_best_cv_predictions, 10)

# Memeriksa dimensi tabel prediksi
dim(rf_best_cv_predictions)

# Memeriksa distribusi kelas aktual
table(rf_best_cv_predictions$Actual)

# Memeriksa jumlah prediksi setiap fold
table(rf_best_cv_predictions$Fold)

# Membuat ringkasan validasi konfigurasi terbaik
rf_selection_validation <- data.frame(
  Pemeriksaan = c(
    "Seluruh fold tersedia",
    "Jumlah prediksi sesuai data training",
    "Setiap sampel diprediksi satu kali",
    "Seluruh ID training tersedia",
    "Tidak terdapat sampel testing",
    "Seluruh label sesuai metadata",
    "Seluruh probabilitas valid"
  ),

  Valid = c(
    identical(
      as.numeric(sort(rf_best_cv_results$Fold)),
      as.numeric(seq_len(n_folds))
    ),

    nrow(rf_best_cv_predictions) ==
      length(train_ids),

    anyDuplicated(
      rf_best_cv_predictions$sample_id
    ) == 0,

    setequal(
      rf_best_cv_predictions$sample_id,
      train_ids
    ),

    length(intersect(
      rf_best_cv_predictions$sample_id,
      test_ids
    )) == 0,

    identical(
      as.character(
        rf_best_cv_predictions$Actual
      ),

      as.character(
        model_metadata$condition[
          match(
            rf_best_cv_predictions$sample_id,
            model_metadata$sample_id
          )
        ]
      )
    ),

    all(is.finite(
      rf_best_cv_predictions$Probability_TNBC
    )) &&
      all(
        rf_best_cv_predictions$Probability_TNBC >= 0
      ) &&
      all(
        rf_best_cv_predictions$Probability_TNBC <= 1
      )
  )
)

# Menampilkan hasil validasi
print(rf_selection_validation)

# Memastikan seluruh pemeriksaan terpenuhi
stopifnot(
  all(rf_selection_validation$Valid)
)


## -------------------------------------------------------------
# Menyiapkan data visualisasi
rf_plot_data <- rf_tuning_summary

# Menambahkan penanda hyperparameter terbaik
rf_plot_data$Status <- ifelse(
  rf_plot_data$Mtry == rf_best_mtry,
  "Terpilih",
  "Kandidat"
)

# Membuat grafik perbandingan mean AUC
rf_tuning_plot <- ggplot2::ggplot(
  rf_plot_data,
  ggplot2::aes(
    x = factor(Mtry),
    y = Mean_AUC,
    color = Status
  )
) +

  ggplot2::geom_errorbar(
    ggplot2::aes(
      ymin = Mean_AUC - SD_AUC,
      ymax = Mean_AUC + SD_AUC
    ),
    width = 0.15,
    linewidth = 0.8
  ) +

  ggplot2::geom_point(
    size = 4
  ) +

  ggplot2::geom_text(
    ggplot2::aes(
      label = sprintf(
        "%.6f",
        Mean_AUC
      )
    ),
    nudge_x = 0.18,
    size = 4,
    show.legend = FALSE
  ) +

  ggplot2::scale_color_manual(
    values = c(
      "Terpilih" = "#2166AC",
      "Kandidat" = "#969696"
    )
  ) +

  ggplot2::labs(
    title = "Hyperparameter Tuning Random Forest",
    subtitle = "Stratified 5-Fold Cross-Validation",
    x = "Nilai mtry",
    y = "Mean AUC",
    color = "Konfigurasi",
    caption = paste(
      "Error bar menunjukkan",
      "mean AUC ± standar deviasi."
    )
  ) +

  ggplot2::theme_minimal(
    base_size = 12
  ) +

  ggplot2::theme(
    plot.title = ggplot2::element_text(
      face = "bold"
    ),
    legend.position = "bottom"
  )

# Menampilkan grafik
print(rf_tuning_plot)

# Menyimpan grafik
ggplot2::ggsave(
  filename = paste0(
    "figures/machine_learning/",
    "rf_hyperparameter_tuning.png"
  ),
  plot = rf_tuning_plot,
  width = 9,
  height = 5,
  dpi = 300
)


## -------------------------------------------------------------
# Memastikan validasi konfigurasi terbaik berhasil
stopifnot(
  all(rf_selection_validation$Valid)
)

# Menyimpan konfigurasi awal Random Forest
write.csv(
  rf_config,
  "results/machine_learning/rf_config.csv",
  row.names = FALSE
)

# Menyimpan grid hyperparameter
write.csv(
  rf_tuning_grid,
  "results/machine_learning/rf_tuning_grid.csv",
  row.names = FALSE
)

# Menyimpan seluruh hasil tuning Random Forest
write.csv(
  rf_tuning_results,
  "results/machine_learning/rf_tuning_results.csv",
  row.names = FALSE
)

# Menyimpan ringkasan hasil tuning
write.csv(
  rf_tuning_summary,
  "results/machine_learning/rf_tuning_summary.csv",
  row.names = FALSE
)

# Menyimpan konfigurasi terbaik
write.csv(
  rf_best_config,
  "results/machine_learning/rf_best_config.csv",
  row.names = FALSE
)

# Menyimpan seluruh hasil prediksi cross-validation
write.csv(
  rf_cv_predictions,
  "results/machine_learning/rf_cv_predictions.csv",
  row.names = FALSE
)

# Menyimpan hasil prediksi konfigurasi terbaik
write.csv(
  rf_best_cv_predictions,
  "results/machine_learning/rf_best_cv_predictions.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi pemilihan hyperparameter
write.csv(
  rf_selection_validation,
  "results/machine_learning/rf_selection_validation.csv",
  row.names = FALSE
)

# Menggabungkan hasil tuning dalam satu objek
rf_tuning_bundle <- list(
  config = rf_config,
  tuning_grid = rf_tuning_grid,
  tuning_results = rf_tuning_results,
  tuning_summary = rf_tuning_summary,
  best_config = rf_best_config,
  best_cv_results = rf_best_cv_results,
  cv_predictions = rf_cv_predictions,
  best_cv_predictions = rf_best_cv_predictions,
  selection_validation = rf_selection_validation,
  classification_threshold = classification_threshold,
  positive_class = positive_class,
  random_seed = random_seed
)

# Menyimpan objek hasil tuning Random Forest
saveRDS(
  rf_tuning_bundle,
  "processed_data/machine_learning/rf_tuning_bundle.rds"
)


## -------------------------------------------------------------
# Menentukan file hasil tuning Random Forest
rf_tuning_output_files <- c(
  "results/machine_learning/rf_config.csv",
  "results/machine_learning/rf_tuning_grid.csv",
  "results/machine_learning/rf_tuning_results.csv",
  "results/machine_learning/rf_tuning_summary.csv",
  "results/machine_learning/rf_best_config.csv",
  "results/machine_learning/rf_cv_predictions.csv",
  "results/machine_learning/rf_best_cv_predictions.csv",
  "results/machine_learning/rf_selection_validation.csv",
  "processed_data/machine_learning/rf_tuning_bundle.rds",
  "figures/machine_learning/rf_hyperparameter_tuning.png"
)

# Memeriksa ketersediaan file
rf_tuning_output_validation <- data.frame(
  File = rf_tuning_output_files,
  Tersedia = file.exists(rf_tuning_output_files)
)

# Menampilkan hasil pemeriksaan
print(rf_tuning_output_validation)

# Memastikan seluruh file tersedia
stopifnot(
  all(rf_tuning_output_validation$Tersedia)
)

# Memeriksa kesesuaian isi file RDS
stopifnot(
  identical(
    readRDS(
      "processed_data/machine_learning/rf_tuning_bundle.rds"
    ),
    rf_tuning_bundle
  )
)

# Menampilkan hasil penyimpanan
cat(
  "Jumlah file yang tersedia:",
  sum(rf_tuning_output_validation$Tersedia),
  "dari",
  nrow(rf_tuning_output_validation),
  "file.\n"
)

cat(
  "Seluruh hasil tuning Random Forest berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Menentukan jumlah fitur SVM
svm_n_features <- ncol(
  cv_model_data[[1]]$x_train_svm
)

# Menentukan kernel SVM
svm_kernel <- "radial"

# Menentukan nilai cost awal
svm_initial_cost <- 1

# Menentukan nilai gamma awal
svm_initial_gamma <- 1 / svm_n_features

# Menentukan kandidat hyperparameter
svm_cost_candidates <- c(0.1, 1, 10)
svm_gamma_candidates <- c(0.01, 0.05, 0.1)

# Membuat ringkasan konfigurasi SVM
svm_config <- data.frame(
  Parameter = c(
    "Tipe klasifikasi",
    "Kernel",
    "Jumlah fitur",
    "Cost awal",
    "Gamma awal",
    "Kandidat cost",
    "Kandidat gamma",
    "Probability",
    "Scale",
    "Jumlah fold",
    "Random seed",
    "Kelas positif",
    "Metrik evaluasi"
  ),

  Nilai = c(
    "C-classification",
    svm_kernel,
    svm_n_features,
    svm_initial_cost,
    svm_initial_gamma,
    paste(svm_cost_candidates, collapse = ", "),
    paste(svm_gamma_candidates, collapse = ", "),
    TRUE,
    FALSE,
    n_folds,
    random_seed,
    positive_class,
    "AUC-ROC"
  )
)

# Menampilkan konfigurasi SVM
print(svm_config)

# Memastikan konfigurasi valid
stopifnot(
  svm_n_features > 0,
  svm_initial_cost > 0,
  svm_initial_gamma > 0,
  all(svm_cost_candidates > 0),
  all(svm_gamma_candidates > 0),
  svm_initial_cost %in% svm_cost_candidates,
  svm_initial_gamma %in% svm_gamma_candidates,
  positive_class == "TNBC"
)


## -------------------------------------------------------------
# Membuat fungsi pelatihan SVM
train_svm <- function(
    x_train,
    y_train,
    cost,
    gamma,
    seed = 42
) {

  # Memeriksa kualitas matriks fitur
  stopifnot(
    is.matrix(x_train),
    !anyNA(x_train),
    all(is.finite(x_train)),
    anyDuplicated(colnames(x_train)) == 0
  )

  # Memeriksa label klasifikasi
  stopifnot(
    is.factor(y_train),
    length(y_train) == nrow(x_train),
    !anyNA(y_train),

    identical(
      names(y_train),
      rownames(x_train)
    ),

    identical(
      levels(y_train),
      c("Normal", "TNBC")
    ),

    all(table(y_train) > 0)
  )

  # Memeriksa hyperparameter
  stopifnot(
    length(cost) == 1,
    length(gamma) == 1,
    is.finite(cost),
    is.finite(gamma),
    cost > 0,
    gamma > 0
  )

  # Menetapkan random seed
  set.seed(seed)

  # Melatih model Support Vector Machine
  svm_model <- e1071::svm(
    x = x_train,
    y = y_train,
    type = "C-classification",
    kernel = "radial",
    cost = cost,
    gamma = gamma,
    probability = TRUE,
    scale = FALSE
  )

  # Memastikan konfigurasi model sesuai
  stopifnot(
    inherits(svm_model, "svm"),

    isTRUE(
      all.equal(svm_model$cost, cost)
    ),

    isTRUE(
      all.equal(svm_model$gamma, gamma)
    ),

    identical(
      svm_model$levels,
      c("Normal", "TNBC")
    ),

    !any(svm_model$scaled),

    svm_model$tot.nSV > 0,
    svm_model$tot.nSV <= nrow(x_train)
  )

  # Mengembalikan model SVM
  return(svm_model)
}


## -------------------------------------------------------------
# Mengambil data pemodelan Fold 1
svm_data_example <- cv_model_data[[1]]

# Melatih model SVM pada Fold 1
svm_model_example <- train_svm(
  x_train = svm_data_example$x_train_svm,
  y_train = svm_data_example$y_train,
  cost = svm_initial_cost,
  gamma = svm_initial_gamma,
  seed = random_seed
)

# Menampilkan informasi model SVM
print(svm_model_example)

# Memeriksa tipe objek model
class(svm_model_example)

# Memeriksa nilai cost
svm_model_example$cost

# Memeriksa nilai gamma
svm_model_example$gamma

# Memeriksa kelas yang dipelajari
svm_model_example$levels

# Memeriksa jumlah support vector
svm_model_example$tot.nSV

# Memeriksa jumlah support vector setiap kelas
svm_model_example$nSV

# Memeriksa dimensi matriks support vector
dim(svm_model_example$SV)

# Memeriksa apakah scaling internal aktif
any(svm_model_example$scaled)

# Memeriksa keterlibatan sampel testing
length(
  intersect(
    rownames(svm_data_example$x_train_svm),
    test_ids
  )
)


## -------------------------------------------------------------
# Memastikan identitas dan urutan fitur sesuai
stopifnot(
  identical(
    colnames(svm_data_example$x_train_svm),
    colnames(svm_data_example$x_val_svm)
  ),

  identical(
    rownames(svm_data_example$x_val_svm),
    names(svm_data_example$y_val)
  )
)

# Menghasilkan prediksi SVM
svm_prediction_example <- predict(
  svm_model_example,
  newdata = svm_data_example$x_val_svm,
  probability = TRUE
)

# Mengambil matriks probabilitas
svm_prob_matrix_example <- attr(
  svm_prediction_example,
  "probabilities"
)

# Menampilkan sebagian hasil probabilitas
head(svm_prob_matrix_example, 10)

# Memeriksa dimensi matriks probabilitas
dim(svm_prob_matrix_example)

# Memeriksa nama kolom probabilitas
colnames(svm_prob_matrix_example)

# Memastikan identitas sampel dan kelas sesuai
stopifnot(
  is.matrix(svm_prob_matrix_example),

  identical(
    rownames(svm_prob_matrix_example),
    names(svm_data_example$y_val)
  ),

  setequal(
    colnames(svm_prob_matrix_example),
    c("Normal", "TNBC")
  )
)

# Mengambil probabilitas kelas TNBC
svm_prob_example <- svm_prob_matrix_example[
  ,
  positive_class
]

# Menampilkan sebagian probabilitas TNBC
head(svm_prob_example, 10)

# Memeriksa rentang probabilitas
range(svm_prob_example)

# Memastikan seluruh probabilitas valid
stopifnot(
  length(svm_prob_example) ==
    length(svm_data_example$y_val),

  all(is.finite(svm_prob_matrix_example)),
  all(svm_prob_matrix_example >= 0),
  all(svm_prob_matrix_example <= 1),

  all(
    abs(
      rowSums(svm_prob_matrix_example) - 1
    ) < 1e-8
  )
)


## -------------------------------------------------------------
# Membentuk objek ROC pada data validasi
svm_roc_example <- pROC::roc(
  response = svm_data_example$y_val,
  predictor = svm_prob_example,
  levels = c("Normal", "TNBC"),
  direction = "<",
  quiet = TRUE
)

# Menghitung nilai AUC
svm_auc_example <- as.numeric(
  pROC::auc(svm_roc_example)
)

# Membuat ringkasan hasil pemodelan awal
svm_initial_result <- data.frame(
  Fold = 1,

  Jumlah_Training = nrow(
    svm_data_example$x_train_svm
  ),

  Jumlah_Validation = nrow(
    svm_data_example$x_val_svm
  ),

  Jumlah_Fitur = ncol(
    svm_data_example$x_train_svm
  ),

  Cost = svm_model_example$cost,
  Gamma = svm_model_example$gamma,

  Jumlah_Support_Vector =
    svm_model_example$tot.nSV,

  AUC = svm_auc_example
)

# Menampilkan ringkasan hasil pemodelan
print(svm_initial_result)

# Memastikan nilai AUC valid
stopifnot(
  is.finite(svm_auc_example),
  svm_auc_example >= 0,
  svm_auc_example <= 1
)

# Menampilkan nilai AUC validasi
cat(
  "AUC SVM Fold 1:",
  round(svm_auc_example, 6),
  "\n"
)


## -------------------------------------------------------------
# Membentuk kombinasi hyperparameter dan fold
svm_tuning_grid <- expand.grid(
  Fold = seq_len(n_folds),
  Cost = svm_cost_candidates,
  Gamma = svm_gamma_candidates
)

# Menampilkan grid hyperparameter
print(svm_tuning_grid)

# Memeriksa dimensi grid
dim(svm_tuning_grid)

# Memeriksa jumlah kombinasi
cat(
  "Jumlah kombinasi tuning:",
  nrow(svm_tuning_grid),
  "\n"
)

# Memastikan seluruh kombinasi tersedia
stopifnot(
  nrow(svm_tuning_grid) ==
    n_folds *
    length(svm_cost_candidates) *
    length(svm_gamma_candidates),

  anyDuplicated(svm_tuning_grid) == 0
)


## -------------------------------------------------------------
# Membuat fungsi evaluasi SVM
# pada satu iterasi cross-validation
evaluate_svm_fold <- function(
    model_data,
    cost,
    gamma,
    seed = 42,
    fitted_model = NULL
) {

  # Memastikan fitur dan label sesuai
  stopifnot(
    identical(
      colnames(model_data$x_train_svm),
      colnames(model_data$x_val_svm)
    ),

    identical(
      rownames(model_data$x_val_svm),
      names(model_data$y_val)
    ),

    all(table(model_data$y_val) > 0)
  )

  # Memastikan tidak melibatkan data testing
  stopifnot(
    length(intersect(
      c(
        rownames(model_data$x_train_svm),
        rownames(model_data$x_val_svm)
      ),
      test_ids
    )) == 0
  )

  # Melatih model jika belum tersedia
  if (is.null(fitted_model)) {

    svm_model <- train_svm(
      x_train = model_data$x_train_svm,
      y_train = model_data$y_train,
      cost = cost,
      gamma = gamma,
      seed = seed
    )

  } else {

    # Menggunakan kembali model yang sudah dilatih
    svm_model <- fitted_model
  }

  # Memeriksa konfigurasi model
  stopifnot(
    inherits(svm_model, "svm"),

    isTRUE(all.equal(
      svm_model$cost,
      cost
    )),

    isTRUE(all.equal(
      svm_model$gamma,
      gamma
    )),

    !any(svm_model$scaled)
  )

  # Menghasilkan prediksi data validasi
  svm_prediction <- predict(
    svm_model,
    newdata = model_data$x_val_svm,
    probability = TRUE
  )

  # Mengambil matriks probabilitas
  prob_matrix <- attr(
    svm_prediction,
    "probabilities"
  )

  # Memastikan matriks probabilitas sesuai
  stopifnot(
    is.matrix(prob_matrix),

    setequal(
      colnames(prob_matrix),
      c("Normal", "TNBC")
    ),

    identical(
      rownames(prob_matrix),
      names(model_data$y_val)
    ),

    all(is.finite(prob_matrix)),
    all(prob_matrix >= 0),
    all(prob_matrix <= 1),

    all(
      abs(rowSums(prob_matrix) - 1) < 1e-8
    )
  )

  # Mengambil probabilitas TNBC
  prob_tnbc <- prob_matrix[, "TNBC"]

  # Membentuk objek ROC data validasi
  roc_result <- pROC::roc(
    response = model_data$y_val,
    predictor = prob_tnbc,
    levels = c("Normal", "TNBC"),
    direction = "<",
    quiet = TRUE
  )

  # Menghitung nilai AUC validasi
  auc_value <- as.numeric(
    pROC::auc(roc_result)
  )

  # Memastikan nilai AUC valid
  stopifnot(
    is.finite(auc_value),
    auc_value >= 0,
    auc_value <= 1
  )

  # Membuat ringkasan hasil evaluasi
  result <- data.frame(
    Fold = model_data$fold,
    Cost = cost,
    Gamma = gamma,

    Jumlah_Training = nrow(
      model_data$x_train_svm
    ),

    Jumlah_Validation = nrow(
      model_data$x_val_svm
    ),

    Jumlah_Fitur = ncol(
      model_data$x_train_svm
    ),

    Jumlah_Support_Vector =
      svm_model$tot.nSV,

    AUC = auc_value
  )

  # Membuat tabel prediksi validasi
  predictions <- data.frame(
    Fold = model_data$fold,
    Cost = cost,
    Gamma = gamma,
    sample_id = names(prob_tnbc),
    Actual = model_data$y_val,
    Probability_TNBC = as.numeric(prob_tnbc),
    row.names = NULL
  )

  # Mengembalikan hasil evaluasi
  return(
    list(
      result = result,
      predictions = predictions
    )
  )
}


## -------------------------------------------------------------
# Menyiapkan daftar hasil hyperparameter tuning
svm_tuning_output <- vector(
  mode = "list",
  length = nrow(svm_tuning_grid)
)

# Melakukan evaluasi setiap kombinasi
for (i in seq_len(nrow(svm_tuning_grid))) {

  # Mengambil konfigurasi yang akan diuji
  k <- svm_tuning_grid$Fold[i]
  current_cost <- svm_tuning_grid$Cost[i]
  current_gamma <- svm_tuning_grid$Gamma[i]

  # Menampilkan konfigurasi
  cat(
    "\nKombinasi", i,
    "dari", nrow(svm_tuning_grid),
    "| Fold:", k,
    "| Cost:", current_cost,
    "| Gamma:", current_gamma,
    "\n"
  )

  # Menyiapkan model yang sudah tersedia
  existing_model <- NULL

  # Menggunakan kembali model awal Fold 1
  if (
    k == 1 &&
    isTRUE(all.equal(
      current_cost,
      svm_initial_cost
    )) &&
    isTRUE(all.equal(
      current_gamma,
      svm_initial_gamma
    ))
  ) {

    existing_model <- svm_model_example

    cat("Menggunakan model yang sudah dilatih.\n")
  }

  # Menjalankan evaluasi SVM
  svm_tuning_output[[i]] <- evaluate_svm_fold(
    model_data = cv_model_data[[k]],
    cost = current_cost,
    gamma = current_gamma,
    seed = random_seed,
    fitted_model = existing_model
  )

  # Menampilkan hasil evaluasi
  print(
    svm_tuning_output[[i]]$result
  )
}

# Menggabungkan ringkasan hasil tuning
svm_tuning_results <- do.call(
  rbind,
  lapply(
    svm_tuning_output,
    function(x) x$result
  )
)

# Menggabungkan hasil prediksi validasi
svm_cv_predictions <- do.call(
  rbind,
  lapply(
    svm_tuning_output,
    function(x) x$predictions
  )
)

# Menampilkan seluruh hasil tuning
print(svm_tuning_results)

# Memeriksa dimensi tabel tuning
dim(svm_tuning_results)

# Memeriksa dimensi tabel prediksi
dim(svm_cv_predictions)

# Memeriksa jumlah evaluasi setiap kombinasi
table(
  svm_tuning_results$Cost,
  svm_tuning_results$Gamma
)

# Memeriksa jumlah evaluasi setiap fold
table(svm_tuning_results$Fold)

# Memastikan seluruh kombinasi berhasil dievaluasi
stopifnot(
  nrow(svm_tuning_results) ==
    nrow(svm_tuning_grid),

  anyDuplicated(
    svm_tuning_results[
      , c("Fold", "Cost", "Gamma")
    ]
  ) == 0,

  all(is.finite(svm_tuning_results$AUC)),
  all(svm_tuning_results$AUC >= 0),
  all(svm_tuning_results$AUC <= 1),

  length(intersect(
    svm_cv_predictions$sample_id,
    test_ids
  )) == 0
)


## -------------------------------------------------------------
# Membuat tabel perbandingan AUC SVM
svm_auc_comparison <- with(
  svm_tuning_results,
  tapply(
    AUC,
    list(
      Fold,
      paste0(
        "C=", Cost,
        "; Gamma=", Gamma
      )
    ),
    identity
  )
)

# Menampilkan tabel perbandingan AUC
print(
  round(svm_auc_comparison, 6)
)

# Memeriksa dimensi tabel perbandingan
dim(svm_auc_comparison)

# Memastikan seluruh kombinasi memiliki nilai AUC
stopifnot(
  !anyNA(svm_auc_comparison),
  all(is.finite(svm_auc_comparison))
)

# Mengambil hasil tuning konfigurasi awal
svm_initial_tuning_result <- subset(
  svm_tuning_results,
  Fold == 1 &
    Cost == svm_initial_cost &
    Gamma == svm_initial_gamma
)

# Memastikan hasil awal konsisten
stopifnot(
  nrow(svm_initial_tuning_result) == 1,

  isTRUE(all.equal(
    svm_initial_tuning_result$AUC,
    svm_auc_example
  ))
)

# Memeriksa kelengkapan prediksi tiap kombinasi
svm_prediction_groups <- split(
  svm_cv_predictions,
  list(
    svm_cv_predictions$Cost,
    svm_cv_predictions$Gamma
  ),
  drop = TRUE
)

# Memastikan setiap kombinasi memiliki
# satu prediksi untuk setiap sampel training
stopifnot(
  length(svm_prediction_groups) ==
    length(svm_cost_candidates) *
    length(svm_gamma_candidates),

  all(vapply(
    svm_prediction_groups,
    function(x) {
      nrow(x) == length(train_ids) &&
        anyDuplicated(x$sample_id) == 0 &&
        setequal(x$sample_id, train_ids)
    },
    FUN.VALUE = logical(1)
  ))
)

cat(
  "Seluruh kombinasi tuning SVM berhasil dievaluasi.\n"
)


## -------------------------------------------------------------
# Membentuk daftar kombinasi cost dan gamma
svm_parameter_grid <- expand.grid(
  Cost = svm_cost_candidates,
  Gamma = svm_gamma_candidates
)

# Membuat ringkasan hasil tuning setiap kombinasi
svm_tuning_summary <- do.call(
  rbind,
  lapply(
    seq_len(nrow(svm_parameter_grid)),
    function(i) {

      # Mengambil kombinasi hyperparameter
      current_cost <- svm_parameter_grid$Cost[i]
      current_gamma <- svm_parameter_grid$Gamma[i]

      # Mengambil hasil evaluasi kombinasi terkait
      current_results <- svm_tuning_results[
        svm_tuning_results$Cost == current_cost &
          svm_tuning_results$Gamma == current_gamma,
        ,
        drop = FALSE
      ]

      # Membuat ringkasan statistik AUC
      data.frame(
        Cost = current_cost,
        Gamma = current_gamma,
        Jumlah_Fold = nrow(current_results),

        Mean_AUC = mean(
          current_results$AUC
        ),

        SD_AUC = sd(
          current_results$AUC
        ),

        Min_AUC = min(
          current_results$AUC
        ),

        Max_AUC = max(
          current_results$AUC
        ),

        Mean_Support_Vector = mean(
          current_results$Jumlah_Support_Vector
        )
      )
    }
  )
)

# Mengurutkan berdasarkan mean AUC tertinggi
# Jika sama, memilih cost dan gamma lebih kecil
svm_tuning_summary <- svm_tuning_summary[
  order(
    -svm_tuning_summary$Mean_AUC,
    svm_tuning_summary$Cost,
    svm_tuning_summary$Gamma
  ),
  ,
  drop = FALSE
]

# Mengatur ulang nomor baris
rownames(svm_tuning_summary) <- NULL

# Menambahkan peringkat hyperparameter
svm_tuning_summary$Rank <- seq_len(
  nrow(svm_tuning_summary)
)

# Menampilkan ringkasan dengan presisi tinggi
print(
  svm_tuning_summary,
  digits = 12
)

# Memeriksa dimensi tabel ringkasan
dim(svm_tuning_summary)

# Memastikan ringkasan hasil tuning valid
stopifnot(
  nrow(svm_tuning_summary) ==
    nrow(svm_parameter_grid),

  all(
    svm_tuning_summary$Jumlah_Fold ==
      n_folds
  ),

  all(is.finite(
    svm_tuning_summary$Mean_AUC
  )),

  all(is.finite(
    svm_tuning_summary$SD_AUC
  ))
)


## -------------------------------------------------------------
# Mengambil konfigurasi peringkat pertama
svm_best_config <- svm_tuning_summary[
  1,
  ,
  drop = FALSE
]

# Menyimpan hyperparameter terbaik
svm_best_cost <- svm_best_config$Cost
svm_best_gamma <- svm_best_config$Gamma

# Menampilkan konfigurasi terbaik
print(
  svm_best_config,
  digits = 12
)

# Menampilkan hyperparameter terpilih
cat(
  "Cost terbaik:",
  svm_best_cost,
  "\n"
)

cat(
  "Gamma terbaik:",
  svm_best_gamma,
  "\n"
)

cat(
  "Mean AUC terbaik:",
  format(
    svm_best_config$Mean_AUC,
    digits = 12
  ),
  "\n"
)

cat(
  "Standar deviasi AUC:",
  format(
    svm_best_config$SD_AUC,
    digits = 12
  ),
  "\n"
)

# Mengambil kombinasi dengan mean AUC tertinggi
svm_top_configs <- svm_tuning_summary[
  svm_tuning_summary$Mean_AUC ==
    max(svm_tuning_summary$Mean_AUC),
  ,
  drop = FALSE
]

# Menampilkan kombinasi dengan mean AUC tertinggi
print(
  svm_top_configs,
  digits = 12
)

# Memeriksa jumlah kombinasi dengan mean AUC sama
cat(
  "Jumlah konfigurasi dengan mean AUC tertinggi:",
  nrow(svm_top_configs),
  "\n"
)

# Menghitung selisih mean AUC peringkat pertama
# dan peringkat kedua
svm_auc_difference <-
  svm_tuning_summary$Mean_AUC[1] -
  svm_tuning_summary$Mean_AUC[2]

cat(
  "Selisih mean AUC peringkat 1 dan 2:",
  format(
    svm_auc_difference,
    digits = 12
  ),
  "\n"
)

# Memastikan konfigurasi terpilih sesuai kriteria
stopifnot(
  svm_best_cost %in% svm_cost_candidates,

  svm_best_gamma %in% svm_gamma_candidates,

  svm_best_config$Mean_AUC ==
    max(svm_tuning_summary$Mean_AUC),

  svm_best_cost ==
    min(svm_top_configs$Cost),

  svm_best_gamma ==
    min(
      svm_top_configs$Gamma[
        svm_top_configs$Cost == svm_best_cost
      ]
    )
)


## -------------------------------------------------------------
# Mengambil hasil evaluasi konfigurasi terbaik
svm_best_cv_results <- svm_tuning_results[
  svm_tuning_results$Cost == svm_best_cost &
    svm_tuning_results$Gamma == svm_best_gamma,
  ,
  drop = FALSE
]

# Mengambil hasil prediksi konfigurasi terbaik
svm_best_cv_predictions <- svm_cv_predictions[
  svm_cv_predictions$Cost == svm_best_cost &
    svm_cv_predictions$Gamma == svm_best_gamma,
  ,
  drop = FALSE
]

# Mengatur ulang nomor baris
rownames(svm_best_cv_predictions) <- NULL

# Menampilkan hasil evaluasi setiap fold
print(svm_best_cv_results)

# Menampilkan sebagian hasil prediksi
head(svm_best_cv_predictions, 10)

# Memeriksa dimensi tabel prediksi
dim(svm_best_cv_predictions)

# Memeriksa distribusi kelas aktual
table(svm_best_cv_predictions$Actual)

# Memeriksa jumlah prediksi setiap fold
table(svm_best_cv_predictions$Fold)

# Membuat ringkasan validasi konfigurasi terbaik
svm_selection_validation <- data.frame(
  Pemeriksaan = c(
    "Seluruh fold tersedia",
    "Jumlah prediksi sesuai data training",
    "Setiap sampel diprediksi satu kali",
    "Seluruh ID training tersedia",
    "Tidak terdapat sampel testing",
    "Seluruh label sesuai metadata",
    "Seluruh probabilitas valid"
  ),

  Valid = c(
    identical(
      as.numeric(
        sort(svm_best_cv_results$Fold)
      ),
      as.numeric(seq_len(n_folds))
    ),

    nrow(svm_best_cv_predictions) ==
      length(train_ids),

    anyDuplicated(
      svm_best_cv_predictions$sample_id
    ) == 0,

    setequal(
      svm_best_cv_predictions$sample_id,
      train_ids
    ),

    length(intersect(
      svm_best_cv_predictions$sample_id,
      test_ids
    )) == 0,

    identical(
      as.character(
        svm_best_cv_predictions$Actual
      ),

      as.character(
        model_metadata$condition[
          match(
            svm_best_cv_predictions$sample_id,
            model_metadata$sample_id
          )
        ]
      )
    ),

    all(is.finite(
      svm_best_cv_predictions$Probability_TNBC
    )) &&
      all(
        svm_best_cv_predictions$Probability_TNBC >= 0
      ) &&
      all(
        svm_best_cv_predictions$Probability_TNBC <= 1
      )
  )
)

# Menampilkan hasil validasi
print(svm_selection_validation)

# Memastikan seluruh pemeriksaan terpenuhi
stopifnot(
  all(svm_selection_validation$Valid)
)

# Menampilkan ringkasan validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(svm_selection_validation$Valid),
  "dari",
  nrow(svm_selection_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Menyiapkan data visualisasi
svm_plot_data <- svm_tuning_summary

# Menandai konfigurasi terbaik
svm_plot_data$Status <- ifelse(
  svm_plot_data$Cost == svm_best_cost &
    svm_plot_data$Gamma == svm_best_gamma,
  "Terpilih",
  "Kandidat"
)

# Membuat grafik heatmap hasil tuning
svm_tuning_plot <- ggplot2::ggplot(
  svm_plot_data,
  ggplot2::aes(
    x = factor(Gamma),
    y = factor(Cost),
    fill = Mean_AUC
  )
) +

  ggplot2::geom_tile(
    color = "white",
    linewidth = 1
  ) +

  # Memberikan garis tepi pada konfigurasi terpilih
  ggplot2::geom_tile(
    data = subset(
      svm_plot_data,
      Status == "Terpilih"
    ),
    fill = NA,
    color = "#D73027",
    linewidth = 1.5
  ) +

  # Menampilkan nilai mean AUC
  ggplot2::geom_text(
    ggplot2::aes(
      label = sprintf(
        "%.6f",
        Mean_AUC
      )
    ),
    size = 4.5,
    color = "black"
  ) +

  # Mengatur skala warna
  ggplot2::scale_fill_gradient(
    low = "#F7FBFF",
    high = "#6BAED6",
    name = "Mean AUC"
  ) +

  # Menambahkan judul dan keterangan
  ggplot2::labs(
    title = "Hyperparameter Tuning Support Vector Machine",
    subtitle = "Stratified 5-Fold Cross-Validation",
    x = "Nilai Gamma",
    y = "Nilai Cost",
    caption = paste(
      "Garis merah menunjukkan",
      "konfigurasi hyperparameter terpilih."
    )
  ) +

  ggplot2::theme_minimal(
    base_size = 12
  ) +

  ggplot2::theme(
    plot.title = ggplot2::element_text(
      face = "bold"
    ),
    panel.grid = ggplot2::element_blank(),
    legend.position = "right"
  )

# Menampilkan grafik
print(svm_tuning_plot)

# Menyimpan grafik
ggplot2::ggsave(
  filename = paste0(
    "figures/machine_learning/",
    "svm_hyperparameter_tuning.png"
  ),
  plot = svm_tuning_plot,
  width = 9,
  height = 5,
  dpi = 300
)


## -------------------------------------------------------------
# Memastikan validasi konfigurasi terbaik berhasil
stopifnot(
  all(svm_selection_validation$Valid)
)

# Menyimpan konfigurasi awal SVM
write.csv(
  svm_config,
  "results/machine_learning/svm_config.csv",
  row.names = FALSE
)

# Menyimpan grid hyperparameter
write.csv(
  svm_tuning_grid,
  "results/machine_learning/svm_tuning_grid.csv",
  row.names = FALSE
)

# Menyimpan seluruh hasil tuning SVM
write.csv(
  svm_tuning_results,
  "results/machine_learning/svm_tuning_results.csv",
  row.names = FALSE
)

# Menyimpan ringkasan hasil tuning
write.csv(
  svm_tuning_summary,
  "results/machine_learning/svm_tuning_summary.csv",
  row.names = FALSE
)

# Menyimpan konfigurasi terbaik
write.csv(
  svm_best_config,
  "results/machine_learning/svm_best_config.csv",
  row.names = FALSE
)

# Menyimpan konfigurasi dengan mean AUC tertinggi
write.csv(
  svm_top_configs,
  "results/machine_learning/svm_top_configs.csv",
  row.names = FALSE
)

# Menyimpan seluruh prediksi cross-validation
write.csv(
  svm_cv_predictions,
  "results/machine_learning/svm_cv_predictions.csv",
  row.names = FALSE
)

# Menyimpan prediksi konfigurasi terbaik
write.csv(
  svm_best_cv_predictions,
  "results/machine_learning/svm_best_cv_predictions.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi pemilihan hyperparameter
write.csv(
  svm_selection_validation,
  "results/machine_learning/svm_selection_validation.csv",
  row.names = FALSE
)

# Menggabungkan hasil tuning dalam satu objek
svm_tuning_bundle <- list(
  config = svm_config,
  tuning_grid = svm_tuning_grid,
  tuning_results = svm_tuning_results,
  tuning_summary = svm_tuning_summary,
  best_config = svm_best_config,
  top_configs = svm_top_configs,
  best_cv_results = svm_best_cv_results,
  cv_predictions = svm_cv_predictions,
  best_cv_predictions = svm_best_cv_predictions,
  selection_validation = svm_selection_validation,
  classification_threshold = classification_threshold,
  positive_class = positive_class,
  random_seed = random_seed
)

# Menyimpan objek hasil tuning SVM
saveRDS(
  svm_tuning_bundle,
  "processed_data/machine_learning/svm_tuning_bundle.rds"
)


## -------------------------------------------------------------
# Menentukan file hasil tuning SVM
svm_tuning_output_files <- c(
  "results/machine_learning/svm_config.csv",
  "results/machine_learning/svm_tuning_grid.csv",
  "results/machine_learning/svm_tuning_results.csv",
  "results/machine_learning/svm_tuning_summary.csv",
  "results/machine_learning/svm_best_config.csv",
  "results/machine_learning/svm_top_configs.csv",
  "results/machine_learning/svm_cv_predictions.csv",
  "results/machine_learning/svm_best_cv_predictions.csv",
  "results/machine_learning/svm_selection_validation.csv",
  "processed_data/machine_learning/svm_tuning_bundle.rds",
  "figures/machine_learning/svm_hyperparameter_tuning.png"
)

# Memeriksa ketersediaan file
svm_tuning_output_validation <- data.frame(
  File = svm_tuning_output_files,
  Tersedia = file.exists(svm_tuning_output_files)
)

# Menampilkan hasil pemeriksaan
print(svm_tuning_output_validation)

# Memastikan seluruh file tersedia
stopifnot(
  all(svm_tuning_output_validation$Tersedia)
)

# Memeriksa kesesuaian isi file RDS
stopifnot(
  identical(
    readRDS(
      "processed_data/machine_learning/svm_tuning_bundle.rds"
    ),
    svm_tuning_bundle
  )
)

# Menampilkan ringkasan hasil penyimpanan
cat(
  "Jumlah file yang tersedia:",
  sum(svm_tuning_output_validation$Tersedia),
  "dari",
  nrow(svm_tuning_output_validation),
  "file.\n"
)

cat(
  "Seluruh hasil tuning SVM berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Mengambil raw counts keseluruhan data training
final_train_counts <- counts_mat[
  ,
  train_idx,
  drop = FALSE
]

# Mengambil metadata keseluruhan data training
final_train_metadata <- model_metadata[
  train_idx,
  ,
  drop = FALSE
]

# Menampilkan dimensi raw counts training
dim(final_train_counts)

# Menampilkan dimensi metadata training
dim(final_train_metadata)

# Memeriksa distribusi kondisi
table(final_train_metadata$condition)

# Memeriksa distribusi workflow
table(final_train_metadata$workflow_group)

# Memeriksa distribusi kondisi berdasarkan workflow
table(
  final_train_metadata$condition,
  final_train_metadata$workflow_group
)

# Memeriksa jumlah pasien unik
length(
  unique(final_train_metadata$patient_id)
)

# Menyiapkan formula desain DESeq2
final_design_matrix <- model.matrix(
  ~ workflow_group + condition,
  data = final_train_metadata
)

# Memeriksa dimensi matriks desain
dim(final_design_matrix)

# Memeriksa rank matriks desain
qr(final_design_matrix)$rank

# Membuat objek data training final
final_fit_data <- list(
  counts = final_train_counts,
  metadata = final_train_metadata
)


## -------------------------------------------------------------
# Membuat ringkasan validasi data training final
final_training_validation <- data.frame(
  Pemeriksaan = c(
    "Jumlah sampel training sesuai",
    "Identitas sampel training sesuai",
    "Urutan counts dan metadata sesuai",
    "Tidak terdapat duplikasi pasien",
    "Tidak terdapat sampel testing",
    "Tidak terdapat pasien testing",
    "Kedua kondisi tersedia",
    "Matriks desain full rank"
  ),

  Valid = c(
    ncol(final_train_counts) ==
      length(train_ids),

    identical(
      colnames(final_train_counts),
      train_ids
    ),

    identical(
      colnames(final_train_counts),
      rownames(final_train_metadata)
    ) &&
      identical(
        colnames(final_train_counts),
        final_train_metadata$sample_id
      ),

    anyDuplicated(
      final_train_metadata$patient_id
    ) == 0,

    length(intersect(
      colnames(final_train_counts),
      test_ids
    )) == 0,

    length(intersect(
      final_train_metadata$patient_id,
      test_patient_ids
    )) == 0,

    all(
      table(final_train_metadata$condition) > 0
    ),

    qr(final_design_matrix)$rank ==
      ncol(final_design_matrix)
  )
)

# Menampilkan hasil validasi
print(final_training_validation)

# Memastikan seluruh pemeriksaan terpenuhi
stopifnot(
  all(final_training_validation$Valid)
)

# Menampilkan ringkasan validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(final_training_validation$Valid),
  "dari",
  nrow(final_training_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Menampilkan informasi seleksi fitur final
cat(
  "Memulai seleksi fitur menggunakan",
  ncol(final_train_counts),
  "sampel training.\n"
)

# Menjalankan seleksi fitur pada seluruh training
final_feature_result <- run_training_feature_selection(
  fit_data = final_fit_data,
  annotation = gene_annotation,
  min_count = min_total_count,
  alpha = alpha_threshold,
  lfc_min = lfc_threshold,
  n_top = n_top_genes
)

# Menampilkan komponen hasil seleksi fitur
names(final_feature_result)

# Menampilkan ringkasan hasil seleksi fitur
print(final_feature_result$summary)

# Menampilkan ringkasan referensi normalisasi
print(
  final_feature_result$normalization_reference$summary
)

# Memeriksa distribusi size factor training final
summary(final_feature_result$size_factors)

# Menampilkan daftar gen terpilih
print(final_feature_result$top_genes)

# Memeriksa jumlah gen terpilih
length(
  final_feature_result$selected_gene_ids
)

# Memeriksa distribusi regulasi gen terpilih
table(
  final_feature_result$top_genes$Regulation
)

cat(
  "Proses seleksi fitur training final selesai.\n"
)


## -------------------------------------------------------------
# Memastikan sumber seleksi fitur sesuai
stopifnot(
  identical(
    final_feature_result$training_sample_ids,
    train_ids
  ),

  identical(
    final_feature_result$normalization_reference$
      training_sample_ids,
    train_ids
  ),

  length(intersect(
    final_feature_result$training_sample_ids,
    test_ids
  )) == 0,

  length(
    final_feature_result$selected_gene_ids
  ) > 0,

  length(
    final_feature_result$selected_gene_ids
  ) <= n_top_genes
)

# Menentukan lokasi checkpoint
final_feature_checkpoint_path <- paste0(
  "processed_data/machine_learning/",
  "final_feature_checkpoint.rds"
)

# Menyimpan checkpoint seleksi fitur final
saveRDS(
  final_feature_result,
  final_feature_checkpoint_path
)

# Memeriksa ketersediaan checkpoint
file.exists(final_feature_checkpoint_path)

# Memeriksa kesesuaian isi checkpoint
stopifnot(
  identical(
    readRDS(final_feature_checkpoint_path),
    final_feature_result
  )
)

cat(
  "Checkpoint seleksi fitur final berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Mengambil daftar gen final
final_top_genes <- final_feature_result$top_genes

# Mengambil ID gen terpilih
final_selected_gene_ids <-
  final_feature_result$selected_gene_ids

# Membuat ringkasan validasi seleksi fitur final
final_feature_validation <- data.frame(
  Pemeriksaan = c(
    "Sumber data sesuai training",
    "Referensi normalisasi sesuai training",
    "Tidak melibatkan sampel testing",
    "Jumlah fitur sesuai",
    "Seluruh ID fitur unik",
    "Seluruh fitur tersedia pada gen filtered",
    "Seluruh padj memenuhi kriteria",
    "Seluruh log2FoldChange memenuhi kriteria",
    "Seluruh fitur mencapai konvergensi",
    "Urutan fitur sesuai peringkat",
    "Size factor valid"
  ),

  Valid = c(
    identical(
      final_feature_result$training_sample_ids,
      train_ids
    ),

    identical(
      final_feature_result$normalization_reference$
        training_sample_ids,
      train_ids
    ),

    length(intersect(
      final_feature_result$training_sample_ids,
      test_ids
    )) == 0,

    nrow(final_top_genes) == min(
      n_top_genes,
      final_feature_result$summary$Jumlah_DEG_Signifikan
    ),

    anyDuplicated(final_selected_gene_ids) == 0 &&
      identical(
        final_selected_gene_ids,
        final_top_genes$gene_id
      ),

    all(
      final_selected_gene_ids %in%
        final_feature_result$filtered_gene_ids
    ),

    all(
      is.finite(final_top_genes$padj) &
        final_top_genes$padj < alpha_threshold
    ),

    all(
      is.finite(final_top_genes$log2FoldChange) &
        abs(final_top_genes$log2FoldChange) >=
          lfc_threshold
    ),

    all(final_top_genes$betaConv %in% TRUE),

    identical(
      order(
        final_top_genes$padj,
        final_top_genes$gene_id
      ),
      seq_len(nrow(final_top_genes))
    ) &&
      identical(
        final_top_genes$Rank,
        seq_len(nrow(final_top_genes))
      ),

    identical(
      names(final_feature_result$size_factors),
      train_ids
    ) &&
      all(is.finite(
        final_feature_result$size_factors
      )) &&
      all(final_feature_result$size_factors > 0)
  )
)

# Menampilkan hasil validasi
print(final_feature_validation)

# Memastikan seluruh pemeriksaan terpenuhi
stopifnot(
  all(final_feature_validation$Valid)
)

# Menampilkan ringkasan validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(final_feature_validation$Valid),
  "dari",
  nrow(final_feature_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Melakukan normalisasi dan transformasi
# pada keseluruhan data training
final_train_transform <- transform_expression_features(
  input_counts = final_train_counts,
  feature_result = final_feature_result
)

# Membentuk matriks fitur Random Forest
final_x_train_rf <- final_train_transform$features

# Memeriksa dimensi matriks fitur
dim(final_x_train_rf)

# Menampilkan sebagian matriks fitur
final_x_train_rf[1:5, 1:5]

# Memeriksa rentang nilai fitur
range(final_x_train_rf)

# Memeriksa distribusi size factor
summary(final_train_transform$size_factors)

# Memeriksa kesesuaian size factor
isTRUE(
  all.equal(
    final_train_transform$size_factors,
    final_feature_result$size_factors
  )
)

# Memastikan hasil transformasi sesuai
stopifnot(
  identical(
    rownames(final_x_train_rf),
    train_ids
  ),

  identical(
    colnames(final_x_train_rf),
    final_selected_gene_ids
  ),

  isTRUE(all.equal(
    final_train_transform$size_factors,
    final_feature_result$size_factors
  )),

  !anyNA(final_x_train_rf),

  all(is.finite(final_x_train_rf)),

  all(final_x_train_rf >= 0)
)


## -------------------------------------------------------------
# Menghitung mean setiap fitur training final
final_feature_means <- colMeans(
  final_x_train_rf
)

# Menghitung standar deviasi setiap fitur
final_feature_sds <- apply(
  final_x_train_rf,
  MARGIN = 2,
  FUN = sd
)

# Membuat ringkasan statistik fitur
final_feature_statistics <- data.frame(
  gene_id = names(final_feature_means),

  gene_name = final_top_genes$gene_name[
    match(
      names(final_feature_means),
      final_top_genes$gene_id
    )
  ],

  Mean = as.numeric(final_feature_means),

  SD = as.numeric(final_feature_sds)
)

# Menampilkan statistik setiap fitur
print(final_feature_statistics)

# Memeriksa rentang standar deviasi
range(final_feature_sds)

# Menentukan fitur dengan standar deviasi valid
final_valid_sd <- (
  is.finite(final_feature_sds) &
    final_feature_sds > 0
)

# Memeriksa jumlah fitur yang tidak valid
cat(
  "Jumlah fitur dengan SD tidak valid:",
  sum(!final_valid_sd),
  "\n"
)

# Menyimpan ID fitur yang dipertahankan
final_model_gene_ids <- names(
  final_feature_sds
)[final_valid_sd]

# Mengeluarkan fitur yang tidak valid
# dari matriks yang digunakan kedua model
final_x_train_rf <- final_x_train_rf[
  ,
  final_model_gene_ids,
  drop = FALSE
]

# Memeriksa jumlah fitur akhir
cat(
  "Jumlah fitur akhir:",
  ncol(final_x_train_rf),
  "\n"
)

# Memastikan jumlah fitur mendukung
# konfigurasi Random Forest terpilih
stopifnot(
  ncol(final_x_train_rf) >= rf_best_mtry,

  all(is.finite(final_x_train_rf)),

  all(apply(
    final_x_train_rf,
    2,
    sd
  ) > 0)
)


## -------------------------------------------------------------
# Membentuk parameter standardisasi final
final_scaler <- fit_feature_scaler(
  fit_features = final_x_train_rf
)

# Membentuk matriks fitur SVM final
final_x_train_svm <- apply_feature_scaler(
  input_features = final_x_train_rf,
  scaler = final_scaler
)

# Memeriksa dimensi matriks fitur SVM
dim(final_x_train_svm)

# Menampilkan sebagian matriks fitur
final_x_train_svm[1:5, 1:5]

# Memeriksa rentang nilai fitur
range(final_x_train_svm)

# Memeriksa mean setiap fitur
round(
  colMeans(final_x_train_svm),
  8
)

# Memeriksa standar deviasi setiap fitur
round(
  apply(final_x_train_svm, 2, sd),
  8
)

# Memastikan hasil standardisasi sesuai
stopifnot(
  identical(
    dim(final_x_train_rf),
    dim(final_x_train_svm)
  ),

  identical(
    rownames(final_x_train_rf),
    rownames(final_x_train_svm)
  ),

  identical(
    colnames(final_x_train_rf),
    colnames(final_x_train_svm)
  ),

  identical(
    final_scaler$training_sample_ids,
    train_ids
  ),

  all(
    abs(colMeans(
      final_x_train_svm
    )) < 1e-8
  ),

  all(
    abs(apply(
      final_x_train_svm,
      2,
      sd
    ) - 1) < 1e-8
  ),

  !anyNA(final_x_train_svm),

  all(is.finite(final_x_train_svm))
)

cat(
  "Standardisasi fitur SVM final berhasil.\n"
)


## -------------------------------------------------------------
# Membentuk label klasifikasi training final
final_y_train <- create_classification_labels(
  feature_matrix = final_x_train_rf,
  metadata = final_train_metadata
)

# Memeriksa jumlah label
length(final_y_train)

# Memeriksa distribusi kondisi
table(final_y_train)

# Memeriksa level faktor
levels(final_y_train)

# Memastikan label sesuai dengan kedua model
stopifnot(
  length(final_y_train) ==
    nrow(final_x_train_rf),

  identical(
    names(final_y_train),
    rownames(final_x_train_rf)
  ),

  identical(
    names(final_y_train),
    rownames(final_x_train_svm)
  ),

  !anyNA(final_y_train),

  all(table(final_y_train) > 0),

  length(intersect(
    names(final_y_train),
    test_ids
  )) == 0
)

# Membuat ringkasan data pemodelan final
final_model_data_summary <- data.frame(
  Model = c(
    "Random Forest",
    "Support Vector Machine"
  ),

  Jumlah_Training = c(
    nrow(final_x_train_rf),
    nrow(final_x_train_svm)
  ),

  Jumlah_Fitur = c(
    ncol(final_x_train_rf),
    ncol(final_x_train_svm)
  ),

  Normal = sum(final_y_train == "Normal"),

  TNBC = sum(final_y_train == "TNBC"),

  Standardisasi = c(
    FALSE,
    TRUE
  )
)

# Menampilkan ringkasan data pemodelan
print(final_model_data_summary)


## -------------------------------------------------------------
# Melatih model Random Forest final
final_rf_model <- train_random_forest(
  x_train = final_x_train_rf,
  y_train = final_y_train,
  mtry = rf_best_mtry,
  ntree = rf_best_ntree,
  seed = random_seed
)

# Menampilkan informasi model Random Forest final
print(final_rf_model)

# Memeriksa tipe objek model
class(final_rf_model)

# Memeriksa jenis pemodelan
final_rf_model$type

# Memeriksa jumlah decision tree
final_rf_model$ntree

# Memeriksa nilai mtry
final_rf_model$mtry

# Memeriksa kelas yang dipelajari
final_rf_model$classes

# Memeriksa dimensi feature importance
dim(final_rf_model$importance)

# Mengambil nilai OOB error akhir
final_rf_oob_error <- unname(
  tail(
    final_rf_model$err.rate[, "OOB"],
    1
  )
)

# Menghitung OOB accuracy
final_rf_oob_accuracy <- 1 - final_rf_oob_error

# Menampilkan ringkasan OOB
cat(
  "OOB Error Rate:",
  round(final_rf_oob_error * 100, 4),
  "%\n"
)

cat(
  "OOB Accuracy:",
  round(final_rf_oob_accuracy * 100, 4),
  "%\n"
)

# Memastikan konfigurasi model final sesuai
stopifnot(
  inherits(final_rf_model, "randomForest"),

  final_rf_model$type == "classification",

  final_rf_model$ntree == rf_best_ntree,

  final_rf_model$mtry == rf_best_mtry,

  identical(
    final_rf_model$classes,
    c("Normal", "TNBC")
  ),

  identical(
    rownames(final_rf_model$importance),
    final_model_gene_ids
  ),

  sum(final_rf_model$confusion[, c("Normal", "TNBC")]) ==
    length(final_y_train)
)


## -------------------------------------------------------------
# Melatih model Support Vector Machine final
final_svm_model <- train_svm(
  x_train = final_x_train_svm,
  y_train = final_y_train,
  cost = svm_best_cost,
  gamma = svm_best_gamma,
  seed = random_seed
)

# Menampilkan informasi model SVM final
print(final_svm_model)

# Memeriksa tipe objek model
class(final_svm_model)

# Memeriksa nilai cost
final_svm_model$cost

# Memeriksa nilai gamma
final_svm_model$gamma

# Memeriksa kelas yang dipelajari
final_svm_model$levels

# Memeriksa jumlah support vector
final_svm_model$tot.nSV

# Memeriksa dimensi matriks support vector
dim(final_svm_model$SV)

# Memeriksa standardisasi internal
any(final_svm_model$scaled)

# Mengambil label aktual support vector
final_svm_sv_labels <- final_y_train[
  final_svm_model$index
]

# Menampilkan jumlah support vector setiap kelas
table(final_svm_sv_labels)

# Menghitung persentase support vector
final_svm_sv_percentage <-
  final_svm_model$tot.nSV /
  nrow(final_x_train_svm) * 100

# Menampilkan persentase support vector
cat(
  "Persentase support vector:",
  round(final_svm_sv_percentage, 4),
  "%\n"
)

# Memastikan konfigurasi model final sesuai
stopifnot(
  inherits(final_svm_model, "svm"),

  isTRUE(all.equal(
    final_svm_model$cost,
    svm_best_cost
  )),

  isTRUE(all.equal(
    final_svm_model$gamma,
    svm_best_gamma
  )),

  identical(
    final_svm_model$levels,
    c("Normal", "TNBC")
  ),

  !any(final_svm_model$scaled),

  final_svm_model$tot.nSV > 0,

  final_svm_model$tot.nSV <=
    nrow(final_x_train_svm),

  ncol(final_svm_model$SV) ==
    ncol(final_x_train_svm),

  length(final_svm_model$index) ==
    final_svm_model$tot.nSV,

  all(
    final_svm_model$index %in%
      seq_len(nrow(final_x_train_svm))
  )
)


## -------------------------------------------------------------
# Membuat ringkasan konfigurasi model final
final_model_training_summary <- data.frame(
  Model = c(
    "Random Forest",
    "Support Vector Machine"
  ),

  Jumlah_Training = c(
    nrow(final_x_train_rf),
    nrow(final_x_train_svm)
  ),

  Jumlah_Fitur = c(
    ncol(final_x_train_rf),
    ncol(final_x_train_svm)
  ),

  Konfigurasi = c(
    paste0(
      "Ntree = ", final_rf_model$ntree,
      "; Mtry = ", final_rf_model$mtry
    ),

    paste0(
      "Cost = ", final_svm_model$cost,
      "; Gamma = ", final_svm_model$gamma
    )
  ),

  Mean_AUC_CV = c(
    rf_best_config$Mean_AUC,
    svm_best_config$Mean_AUC
  ),

  SD_AUC_CV = c(
    rf_best_config$SD_AUC,
    svm_best_config$SD_AUC
  ),

  Standardisasi = c(
    FALSE,
    TRUE
  )
)

# Menampilkan ringkasan model final
print(final_model_training_summary)

# Membuat ringkasan validasi model final
final_model_validation <- data.frame(
  Pemeriksaan = c(
    "Model Random Forest tersedia",
    "Model SVM tersedia",
    "Hyperparameter Random Forest sesuai",
    "Hyperparameter SVM sesuai",
    "Identitas fitur kedua model sesuai",
    "Identitas sampel kedua model sesuai",
    "Label training kedua model sesuai",
    "Referensi normalisasi berasal dari training",
    "Parameter standardisasi berasal dari training",
    "Tidak melibatkan sampel testing"
  ),

  Valid = c(
    inherits(
      final_rf_model,
      "randomForest"
    ),

    inherits(
      final_svm_model,
      "svm"
    ),

    final_rf_model$ntree == rf_best_ntree &&
      final_rf_model$mtry == rf_best_mtry,

    isTRUE(all.equal(
      final_svm_model$cost,
      svm_best_cost
    )) &&
      isTRUE(all.equal(
        final_svm_model$gamma,
        svm_best_gamma
      )),

    identical(
      colnames(final_x_train_rf),
      final_model_gene_ids
    ) &&
      identical(
        colnames(final_x_train_svm),
        final_model_gene_ids
      ),

    identical(
      rownames(final_x_train_rf),
      train_ids
    ) &&
      identical(
        rownames(final_x_train_svm),
        train_ids
      ),

    identical(
      names(final_y_train),
      rownames(final_x_train_rf)
    ) &&
      identical(
        names(final_y_train),
        rownames(final_x_train_svm)
      ),

    identical(
      final_feature_result$normalization_reference$
        training_sample_ids,
      train_ids
    ),

    identical(
      final_scaler$training_sample_ids,
      train_ids
    ),

    length(intersect(
      c(
        rownames(final_x_train_rf),
        rownames(final_x_train_svm),
        names(final_y_train)
      ),
      test_ids
    )) == 0
  )
)

# Menampilkan hasil validasi model final
print(final_model_validation)

# Memastikan seluruh pemeriksaan terpenuhi
stopifnot(
  all(final_model_validation$Valid)
)

# Menampilkan ringkasan validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(final_model_validation$Valid),
  "dari",
  nrow(final_model_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Memastikan seluruh validasi model terpenuhi
stopifnot(
  all(final_training_validation$Valid),
  all(final_feature_validation$Valid),
  all(final_model_validation$Valid)
)

# Menggabungkan parameter preprocessing final
final_preprocessing <- list(
  selected_gene_ids = final_selected_gene_ids,
  model_gene_ids = final_model_gene_ids,
  top_genes = final_top_genes,

  normalization_reference =
    final_feature_result$normalization_reference,

  training_size_factors =
    final_feature_result$size_factors,

  scaler = final_scaler,

  transformation = "log2(normalized_count + 1)",

  min_total_count = min_total_count,
  alpha_threshold = alpha_threshold,
  lfc_threshold = lfc_threshold,
  n_top_genes = n_top_genes,

  training_sample_ids = train_ids,

  class_levels = levels(final_y_train),
  positive_class = positive_class,
  classification_threshold = classification_threshold,
  random_seed = random_seed
)

# Menggabungkan data pemodelan training final
final_training_data <- list(
  x_train_rf = final_x_train_rf,
  x_train_svm = final_x_train_svm,
  y_train = final_y_train,
  metadata = final_train_metadata
)

# Menyimpan model Random Forest final
saveRDS(
  final_rf_model,
  "processed_data/machine_learning/final_rf_model.rds"
)

# Menyimpan model SVM final
saveRDS(
  final_svm_model,
  "processed_data/machine_learning/final_svm_model.rds"
)

# Menyimpan parameter preprocessing final
saveRDS(
  final_preprocessing,
  "processed_data/machine_learning/final_preprocessing.rds"
)

# Menyimpan data pemodelan training final
saveRDS(
  final_training_data,
  "processed_data/machine_learning/final_training_data.rds"
)

cat(
  "Kedua model final dan parameter preprocessing berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Menyimpan daftar gen final
write.csv(
  final_top_genes,
  "results/machine_learning/final_top_genes.csv",
  row.names = FALSE
)

# Menyimpan ringkasan hasil seleksi fitur
write.csv(
  final_feature_result$summary,
  "results/machine_learning/final_feature_summary.csv",
  row.names = FALSE
)

# Menyimpan statistik fitur final
write.csv(
  final_feature_statistics,
  "results/machine_learning/final_feature_statistics.csv",
  row.names = FALSE
)

# Menyimpan ringkasan pelatihan kedua model
write.csv(
  final_model_training_summary,
  "results/machine_learning/final_model_training_summary.csv",
  row.names = FALSE
)

# Membentuk tabel confusion matrix OOB
final_rf_oob_confusion <- data.frame(
  Actual = rownames(final_rf_model$confusion),
  final_rf_model$confusion,
  row.names = NULL
)

# Menyimpan confusion matrix OOB
write.csv(
  final_rf_oob_confusion,
  "results/machine_learning/final_rf_oob_confusion.csv",
  row.names = FALSE
)

# Membuat ringkasan hasil pelatihan internal
final_training_diagnostics <- data.frame(
  Model = c(
    "Random Forest",
    "Random Forest",
    "SVM",
    "SVM",
    "SVM",
    "SVM"
  ),

  Pemeriksaan = c(
    "OOB Error Rate",
    "OOB Accuracy",
    "Jumlah Support Vector",
    "Support Vector Normal",
    "Support Vector TNBC",
    "Persentase Support Vector"
  ),

  Nilai = c(
    final_rf_oob_error,
    final_rf_oob_accuracy,
    final_svm_model$tot.nSV,
    sum(final_svm_sv_labels == "Normal"),
    sum(final_svm_sv_labels == "TNBC"),
    final_svm_sv_percentage
  ),

  Satuan = c(
    "Proporsi",
    "Proporsi",
    "Sampel",
    "Sampel",
    "Sampel",
    "Persen"
  )
)

# Menampilkan ringkasan pelatihan internal
print(final_training_diagnostics)

# Menyimpan ringkasan pelatihan internal
write.csv(
  final_training_diagnostics,
  "results/machine_learning/final_training_diagnostics.csv",
  row.names = FALSE
)

# Menggabungkan hasil validasi
final_validation_summary <- rbind(
  data.frame(
    Tahap = "Persiapan Data Training",
    final_training_validation
  ),

  data.frame(
    Tahap = "Seleksi Fitur Final",
    final_feature_validation
  ),

  data.frame(
    Tahap = "Pelatihan Model Final",
    final_model_validation
  )
)

# Menyimpan dokumentasi validasi
write.csv(
  final_validation_summary,
  "results/machine_learning/final_validation_summary.csv",
  row.names = FALSE
)

# Menampilkan jumlah pemeriksaan valid
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(final_validation_summary$Valid),
  "dari",
  nrow(final_validation_summary),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Menentukan file hasil pemodelan final
final_model_output_files <- c(
  "processed_data/machine_learning/final_rf_model.rds",
  "processed_data/machine_learning/final_svm_model.rds",
  "processed_data/machine_learning/final_preprocessing.rds",
  "processed_data/machine_learning/final_training_data.rds",
  "results/machine_learning/final_top_genes.csv",
  "results/machine_learning/final_feature_summary.csv",
  "results/machine_learning/final_feature_statistics.csv",
  "results/machine_learning/final_model_training_summary.csv",
  "results/machine_learning/final_rf_oob_confusion.csv",
  "results/machine_learning/final_training_diagnostics.csv",
  "results/machine_learning/final_validation_summary.csv"
)

# Memeriksa ketersediaan file
final_model_output_validation <- data.frame(
  File = final_model_output_files,
  Tersedia = file.exists(
    final_model_output_files
  )
)

# Menampilkan hasil pemeriksaan
print(final_model_output_validation)

# Memastikan seluruh file tersedia
stopifnot(
  all(final_model_output_validation$Tersedia)
)

# Memeriksa kesesuaian isi file RDS
final_rds_validation <- data.frame(
  Objek = c(
    "Random Forest Final",
    "SVM Final",
    "Preprocessing Final",
    "Training Data Final"
  ),

  Valid = c(
    identical(
      readRDS(
        "processed_data/machine_learning/final_rf_model.rds"
      ),
      final_rf_model
    ),

    identical(
      readRDS(
        "processed_data/machine_learning/final_svm_model.rds"
      ),
      final_svm_model
    ),

    identical(
      readRDS(
        "processed_data/machine_learning/final_preprocessing.rds"
      ),
      final_preprocessing
    ),

    identical(
      readRDS(
        "processed_data/machine_learning/final_training_data.rds"
      ),
      final_training_data
    )
  )
)

# Menampilkan hasil validasi file RDS
print(final_rds_validation)

# Memastikan seluruh objek RDS sesuai
stopifnot(
  all(final_rds_validation$Valid)
)

# Menampilkan ringkasan penyimpanan
cat(
  "Jumlah file yang tersedia:",
  sum(final_model_output_validation$Tersedia),
  "dari",
  nrow(final_model_output_validation),
  "file.\n"
)

cat(
  "Jumlah file RDS yang valid:",
  sum(final_rds_validation$Valid),
  "dari",
  nrow(final_rds_validation),
  "file RDS.\n"
)

cat(
  "Seluruh hasil pemodelan final berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Mengambil raw counts data testing
final_test_counts <- counts_mat[
  ,
  test_idx,
  drop = FALSE
]

# Mengambil metadata data testing
final_test_metadata <- model_metadata[
  test_idx,
  ,
  drop = FALSE
]

# Memeriksa dimensi raw counts testing
dim(final_test_counts)

# Memeriksa dimensi metadata testing
dim(final_test_metadata)

# Memeriksa distribusi kondisi
table(final_test_metadata$condition)

# Memeriksa distribusi workflow
table(final_test_metadata$workflow_group)

# Memeriksa distribusi kondisi berdasarkan workflow
table(
  final_test_metadata$condition,
  final_test_metadata$workflow_group
)

# Memeriksa jumlah pasien unik
length(
  unique(final_test_metadata$patient_id)
)

# Memeriksa tumpang tindih sampel training dan testing
length(
  intersect(
    colnames(final_test_counts),
    train_ids
  )
)

# Memeriksa tumpang tindih pasien training dan testing
length(
  intersect(
    final_test_metadata$patient_id,
    final_train_metadata$patient_id
  )
)

# Memastikan data testing sesuai pembagian awal
stopifnot(
  ncol(final_test_counts) == length(test_ids),

  identical(
    colnames(final_test_counts),
    test_ids
  ),

  identical(
    colnames(final_test_counts),
    rownames(final_test_metadata)
  ),

  identical(
    colnames(final_test_counts),
    final_test_metadata$sample_id
  ),

  anyDuplicated(
    final_test_metadata$patient_id
  ) == 0,

  length(intersect(
    colnames(final_test_counts),
    train_ids
  )) == 0,

  length(intersect(
    final_test_metadata$patient_id,
    final_train_metadata$patient_id
  )) == 0,

  all(table(final_test_metadata$condition) > 0)
)

cat(
  "Data testing final berhasil disiapkan.\n"
)


## -------------------------------------------------------------
# Memastikan referensi normalisasi berasal dari training
stopifnot(
  identical(
    final_feature_result$normalization_reference,
    final_preprocessing$normalization_reference
  ),

  identical(
    final_feature_result$normalization_reference$
      training_sample_ids,
    train_ids
  ),

  length(intersect(
    final_feature_result$normalization_reference$
      training_sample_ids,
    test_ids
  )) == 0
)

# Melakukan normalisasi dan transformasi log2
# menggunakan referensi dari data training
final_test_transform <- transform_expression_features(
  input_counts = final_test_counts,
  feature_result = final_feature_result
)

# Membentuk matriks fitur testing Random Forest
final_x_test_rf <- final_test_transform$features[
  ,
  final_preprocessing$model_gene_ids,
  drop = FALSE
]

# Memeriksa dimensi matriks fitur
dim(final_x_test_rf)

# Menampilkan sebagian matriks fitur
final_x_test_rf[1:5, 1:5]

# Memeriksa rentang nilai fitur
range(final_x_test_rf)

# Memeriksa distribusi size factor testing
summary(final_test_transform$size_factors)

# Memeriksa kesesuaian fitur training dan testing
identical(
  colnames(final_x_train_rf),
  colnames(final_x_test_rf)
)

# Memeriksa missing value
sum(is.na(final_x_test_rf))

# Memeriksa nilai tidak finite
sum(!is.finite(final_x_test_rf))

# Memastikan hasil transformasi valid
stopifnot(
  identical(
    rownames(final_x_test_rf),
    test_ids
  ),

  identical(
    colnames(final_x_test_rf),
    final_preprocessing$model_gene_ids
  ),

  identical(
    colnames(final_x_test_rf),
    colnames(final_x_train_rf)
  ),

  identical(
    names(final_test_transform$size_factors),
    test_ids
  ),

  all(is.finite(
    final_test_transform$size_factors
  )),

  all(final_test_transform$size_factors > 0),

  !anyNA(final_x_test_rf),

  all(is.finite(final_x_test_rf)),

  all(final_x_test_rf >= 0)
)

cat(
  "Normalisasi dan transformasi testing berhasil.\n"
)


## -------------------------------------------------------------
# Memastikan parameter standardisasi berasal dari training
stopifnot(
  identical(
    final_scaler,
    final_preprocessing$scaler
  ),

  identical(
    final_preprocessing$scaler$training_sample_ids,
    train_ids
  ),

  length(intersect(
    final_preprocessing$scaler$training_sample_ids,
    test_ids
  )) == 0
)

# Melakukan standardisasi fitur testing
# menggunakan parameter data training
final_x_test_svm <- apply_feature_scaler(
  input_features = final_x_test_rf,
  scaler = final_preprocessing$scaler
)

# Memeriksa dimensi matriks fitur SVM
dim(final_x_test_svm)

# Menampilkan sebagian matriks fitur
final_x_test_svm[1:5, 1:5]

# Memeriksa rentang nilai fitur
range(final_x_test_svm)

# Memeriksa mean setiap fitur testing
round(
  colMeans(final_x_test_svm),
  4
)

# Memeriksa standar deviasi setiap fitur testing
round(
  apply(final_x_test_svm, 2, sd),
  4
)

# Memeriksa kesesuaian fitur training dan testing
identical(
  colnames(final_x_train_svm),
  colnames(final_x_test_svm)
)

# Memeriksa missing value
sum(is.na(final_x_test_svm))

# Memeriksa nilai tidak finite
sum(!is.finite(final_x_test_svm))

# Memastikan hasil standardisasi sesuai
stopifnot(
  identical(
    dim(final_x_test_rf),
    dim(final_x_test_svm)
  ),

  identical(
    rownames(final_x_test_svm),
    test_ids
  ),

  identical(
    colnames(final_x_test_svm),
    colnames(final_x_train_svm)
  ),

  !anyNA(final_x_test_svm),

  all(is.finite(final_x_test_svm))
)

cat(
  "Standardisasi fitur testing SVM berhasil.\n"
)


## -------------------------------------------------------------
# Membentuk label aktual data testing
final_y_test <- create_classification_labels(
  feature_matrix = final_x_test_rf,
  metadata = final_test_metadata
)

# Memeriksa jumlah label
length(final_y_test)

# Memeriksa distribusi kondisi
table(final_y_test)

# Memeriksa level faktor
levels(final_y_test)

# Memastikan kesesuaian label testing
stopifnot(
  length(final_y_test) == length(test_ids),

  identical(
    names(final_y_test),
    rownames(final_x_test_rf)
  ),

  identical(
    names(final_y_test),
    rownames(final_x_test_svm)
  ),

  identical(
    levels(final_y_test),
    final_preprocessing$class_levels
  ),

  !anyNA(final_y_test),

  all(table(final_y_test) > 0)
)

# Membuat ringkasan data pemodelan testing
final_test_data_summary <- data.frame(
  Model = c(
    "Random Forest",
    "Support Vector Machine"
  ),

  Jumlah_Testing = c(
    nrow(final_x_test_rf),
    nrow(final_x_test_svm)
  ),

  Jumlah_Fitur = c(
    ncol(final_x_test_rf),
    ncol(final_x_test_svm)
  ),

  Normal = sum(final_y_test == "Normal"),

  TNBC = sum(final_y_test == "TNBC"),

  Standardisasi = c(
    FALSE,
    TRUE
  )
)

# Menampilkan ringkasan data testing
print(final_test_data_summary)


## -------------------------------------------------------------
# Memastikan konfigurasi prediksi sesuai
stopifnot(
  inherits(final_rf_model, "randomForest"),

  identical(
    colnames(final_x_test_rf),
    final_model_gene_ids
  ),

  identical(
    rownames(final_x_test_rf),
    test_ids
  ),

  positive_class == "TNBC",

  classification_threshold == 0.5
)

# Menghasilkan probabilitas kelas Random Forest
final_rf_prob_matrix <- predict(
  final_rf_model,
  newdata = final_x_test_rf,
  type = "prob"
)

# Menampilkan sebagian hasil probabilitas
head(final_rf_prob_matrix, 10)

# Memeriksa dimensi matriks probabilitas
dim(final_rf_prob_matrix)

# Memeriksa nama kolom probabilitas
colnames(final_rf_prob_matrix)

# Memastikan probabilitas valid
stopifnot(
  is.matrix(final_rf_prob_matrix),

  identical(
    rownames(final_rf_prob_matrix),
    test_ids
  ),

  setequal(
    colnames(final_rf_prob_matrix),
    c("Normal", "TNBC")
  ),

  all(is.finite(final_rf_prob_matrix)),
  all(final_rf_prob_matrix >= 0),
  all(final_rf_prob_matrix <= 1),

  all(
    abs(
      rowSums(final_rf_prob_matrix) - 1
    ) < 1e-8
  )
)

# Mengambil probabilitas kelas positif TNBC
final_rf_prob <- final_rf_prob_matrix[
  ,
  positive_class
]

# Menentukan label prediksi berdasarkan threshold
final_rf_pred <- factor(
  ifelse(
    final_rf_prob >= classification_threshold,
    "TNBC",
    "Normal"
  ),
  levels = c("Normal", "TNBC")
)

# Memberikan nama berdasarkan ID sampel
names(final_rf_pred) <- test_ids

# Memeriksa jumlah hasil prediksi
length(final_rf_pred)

# Memeriksa distribusi probabilitas TNBC
summary(final_rf_prob)

# Memeriksa distribusi label prediksi
table(final_rf_pred)

# Memastikan hasil prediksi sesuai
stopifnot(
  length(final_rf_pred) == length(test_ids),

  identical(
    names(final_rf_prob),
    test_ids
  ),

  identical(
    names(final_rf_pred),
    test_ids
  ),

  !anyNA(final_rf_pred)
)

cat(
  "Prediksi Random Forest final berhasil.\n"
)


## -------------------------------------------------------------
# Memastikan konfigurasi prediksi SVM sesuai
stopifnot(
  inherits(final_svm_model, "svm"),

  identical(
    colnames(final_x_test_svm),
    final_model_gene_ids
  ),

  identical(
    rownames(final_x_test_svm),
    test_ids
  ),

  !any(final_svm_model$scaled)
)

# Menghasilkan prediksi probabilitas SVM
final_svm_prediction <- predict(
  final_svm_model,
  newdata = final_x_test_svm,
  probability = TRUE
)

# Mengambil matriks probabilitas kelas
final_svm_prob_matrix <- attr(
  final_svm_prediction,
  "probabilities"
)

# Menampilkan sebagian hasil probabilitas
head(final_svm_prob_matrix, 10)

# Memeriksa dimensi matriks probabilitas
dim(final_svm_prob_matrix)

# Memeriksa nama kolom probabilitas
colnames(final_svm_prob_matrix)

# Memastikan probabilitas valid
stopifnot(
  is.matrix(final_svm_prob_matrix),

  identical(
    rownames(final_svm_prob_matrix),
    test_ids
  ),

  setequal(
    colnames(final_svm_prob_matrix),
    c("Normal", "TNBC")
  ),

  all(is.finite(final_svm_prob_matrix)),
  all(final_svm_prob_matrix >= 0),
  all(final_svm_prob_matrix <= 1),

  all(
    abs(
      rowSums(final_svm_prob_matrix) - 1
    ) < 1e-8
  )
)

# Mengambil probabilitas kelas positif TNBC
final_svm_prob <- final_svm_prob_matrix[
  ,
  positive_class
]

# Menentukan label prediksi berdasarkan threshold
final_svm_pred <- factor(
  ifelse(
    final_svm_prob >= classification_threshold,
    "TNBC",
    "Normal"
  ),
  levels = c("Normal", "TNBC")
)

# Memberikan nama berdasarkan ID sampel
names(final_svm_pred) <- test_ids

# Memeriksa jumlah hasil prediksi
length(final_svm_pred)

# Memeriksa distribusi probabilitas TNBC
summary(final_svm_prob)

# Memeriksa distribusi label prediksi
table(final_svm_pred)

# Memastikan hasil prediksi sesuai
stopifnot(
  length(final_svm_pred) == length(test_ids),

  identical(
    names(final_svm_prob),
    test_ids
  ),

  identical(
    names(final_svm_pred),
    test_ids
  ),

  !anyNA(final_svm_pred)
)

cat(
  "Prediksi SVM final berhasil.\n"
)


## -------------------------------------------------------------
# Memastikan identitas sampel kedua model sesuai
stopifnot(
  identical(
    names(final_y_test),
    test_ids
  ),

  identical(
    names(final_rf_prob),
    test_ids
  ),

  identical(
    names(final_svm_prob),
    test_ids
  ),

  identical(
    names(final_rf_pred),
    test_ids
  ),

  identical(
    names(final_svm_pred),
    test_ids
  ),

  identical(
    final_test_metadata$sample_id,
    test_ids
  )
)

# Menggabungkan hasil prediksi kedua model
final_test_predictions <- data.frame(
  sample_id = test_ids,

  patient_id = final_test_metadata$patient_id,

  workflow_group =
    final_test_metadata$workflow_group,

  Actual = final_y_test,

  RF_Probability_TNBC =
    as.numeric(final_rf_prob),

  RF_Predicted = final_rf_pred,

  SVM_Probability_TNBC =
    as.numeric(final_svm_prob),

  SVM_Predicted = final_svm_pred,

  row.names = NULL
)

# Menampilkan sebagian hasil prediksi
head(final_test_predictions, 10)

# Memeriksa dimensi tabel
dim(final_test_predictions)

# Memeriksa distribusi label aktual
table(final_test_predictions$Actual)

# Memeriksa distribusi prediksi Random Forest
table(final_test_predictions$RF_Predicted)

# Memeriksa distribusi prediksi SVM
table(final_test_predictions$SVM_Predicted)

# Membuat ringkasan distribusi hasil prediksi
final_prediction_summary <- data.frame(
  Kondisi = c("Normal", "TNBC"),

  Aktual = as.integer(
    table(final_y_test)
  ),

  Random_Forest = as.integer(
    table(final_rf_pred)
  ),

  SVM = as.integer(
    table(final_svm_pred)
  )
)

# Menampilkan ringkasan hasil prediksi
print(final_prediction_summary)

# Memastikan tabel hasil prediksi sesuai
stopifnot(
  nrow(final_test_predictions) ==
    length(test_ids),

  anyDuplicated(
    final_test_predictions$sample_id
  ) == 0,

  identical(
    final_test_predictions$sample_id,
    test_ids
  ),

  !anyNA(final_test_predictions),

  length(intersect(
    final_test_predictions$sample_id,
    train_ids
  )) == 0
)

cat(
  "Hasil prediksi kedua model berhasil digabungkan.\n"
)


## -------------------------------------------------------------
# Membuat tabel validasi akhir hasil prediksi
final_prediction_validation <- data.frame(
  Pemeriksaan = c(
    "Jumlah sampel testing sesuai",
    "Identitas sampel testing sesuai",
    "Tidak terdapat duplikasi sampel",
    "Tidak terdapat tumpang tindih dengan training",
    "Label aktual sesuai",
    "Probabilitas Random Forest valid",
    "Probabilitas SVM valid",
    "Threshold Random Forest sesuai",
    "Threshold SVM sesuai",
    "Tidak terdapat missing value"
  ),

  Valid = c(
    nrow(final_test_predictions) == 48,

    identical(
      final_test_predictions$sample_id,
      test_ids
    ),

    anyDuplicated(
      final_test_predictions$sample_id
    ) == 0,

    length(intersect(
      final_test_predictions$sample_id,
      train_ids
    )) == 0,

    identical(
      as.character(final_test_predictions$Actual),
      as.character(final_y_test)
    ),

    all(is.finite(final_rf_prob)) &&
      all(final_rf_prob >= 0 & final_rf_prob <= 1),

    all(is.finite(final_svm_prob)) &&
      all(final_svm_prob >= 0 & final_svm_prob <= 1),

    identical(
      as.character(final_rf_pred),
      unname(ifelse(
        final_rf_prob >= classification_threshold,
        "TNBC",
        "Normal"
      ))
    ),

    identical(
      as.character(final_svm_pred),
      unname(ifelse(
        final_svm_prob >= classification_threshold,
        "TNBC",
        "Normal"
      ))
    ),

    !anyNA(final_test_predictions)
  )
)

# Menampilkan hasil validasi
print(final_prediction_validation)

# Memastikan seluruh pemeriksaan valid
stopifnot(
  all(final_prediction_validation$Valid)
)

# Menampilkan ringkasan validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(final_prediction_validation$Valid),
  "dari",
  nrow(final_prediction_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Menyimpan tabel hasil prediksi kedua model
write.csv(
  final_test_predictions,
  "results/machine_learning/final_test_predictions.csv",
  row.names = FALSE
)

# Menyimpan ringkasan distribusi prediksi
write.csv(
  final_prediction_summary,
  "results/machine_learning/final_prediction_summary.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi prediksi
write.csv(
  final_prediction_validation,
  "results/machine_learning/final_prediction_validation.csv",
  row.names = FALSE
)

# Membentuk checkpoint prediksi testing
final_test_bundle <- list(
  test_ids = test_ids,
  test_metadata = final_test_metadata,

  x_test_rf = final_x_test_rf,
  x_test_svm = final_x_test_svm,
  y_test = final_y_test,

  test_size_factors =
    final_test_transform$size_factors,

  rf_prob_matrix = final_rf_prob_matrix,
  rf_prob = final_rf_prob,
  rf_pred = final_rf_pred,

  svm_prob_matrix = final_svm_prob_matrix,
  svm_prob = final_svm_prob,
  svm_pred = final_svm_pred,

  test_predictions = final_test_predictions,
  prediction_summary = final_prediction_summary,
  prediction_validation = final_prediction_validation,

  model_gene_ids = final_model_gene_ids,
  positive_class = positive_class,
  classification_threshold = classification_threshold,
  random_seed = random_seed
)

# Menyimpan checkpoint dalam format RDS
saveRDS(
  final_test_bundle,
  "processed_data/machine_learning/final_test_bundle.rds"
)

# Memeriksa ketersediaan file
final_prediction_output_files <- c(
  "results/machine_learning/final_test_predictions.csv",
  "results/machine_learning/final_prediction_summary.csv",
  "results/machine_learning/final_prediction_validation.csv",
  "processed_data/machine_learning/final_test_bundle.rds"
)

final_prediction_output_validation <- data.frame(
  File = final_prediction_output_files,
  Tersedia = file.exists(
    final_prediction_output_files
  )
)

print(final_prediction_output_validation)

# Memeriksa kesesuaian isi checkpoint RDS
final_test_bundle_valid <- identical(
  readRDS(
    "processed_data/machine_learning/final_test_bundle.rds"
  ),
  final_test_bundle
)

# Memastikan penyimpanan berhasil
stopifnot(
  all(final_prediction_output_validation$Tersedia),
  final_test_bundle_valid
)

cat(
  "Jumlah file yang tersedia:",
  sum(final_prediction_output_validation$Tersedia),
  "dari",
  nrow(final_prediction_output_validation),
  "file.\n"
)

cat(
  "Validasi isi checkpoint RDS:",
  final_test_bundle_valid,
  "\n"
)

cat(
  "Seluruh hasil prediksi testing berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Membentuk confusion matrix Random Forest
final_rf_cm <- caret::confusionMatrix(
  data = final_rf_pred,
  reference = final_y_test,
  positive = positive_class,
  mode = "everything"
)

# Menampilkan confusion matrix dan metrik
print(final_rf_cm)

# Mengambil komponen confusion matrix
final_rf_tn <- as.numeric(
  final_rf_cm$table["Normal", "Normal"]
)

final_rf_fp <- as.numeric(
  final_rf_cm$table["TNBC", "Normal"]
)

final_rf_fn <- as.numeric(
  final_rf_cm$table["Normal", "TNBC"]
)

final_rf_tp <- as.numeric(
  final_rf_cm$table["TNBC", "TNBC"]
)

# Membentuk ringkasan confusion matrix
final_rf_cm_summary <- data.frame(
  Model = "Random Forest",
  TP = final_rf_tp,
  TN = final_rf_tn,
  FP = final_rf_fp,
  FN = final_rf_fn
)

# Menampilkan ringkasan
print(final_rf_cm_summary)

# Memastikan jumlah sampel sesuai
stopifnot(
  sum(final_rf_cm$table) == 48,
  final_rf_tp + final_rf_fn == 28,
  final_rf_tn + final_rf_fp == 20
)

cat(
  "Confusion matrix Random Forest berhasil dihitung.\n"
)


## -------------------------------------------------------------
# Membentuk confusion matrix SVM
final_svm_cm <- caret::confusionMatrix(
  data = final_svm_pred,
  reference = final_y_test,
  positive = positive_class,
  mode = "everything"
)

# Menampilkan confusion matrix dan metrik
print(final_svm_cm)

# Mengambil komponen confusion matrix
final_svm_tn <- as.numeric(
  final_svm_cm$table["Normal", "Normal"]
)

final_svm_fp <- as.numeric(
  final_svm_cm$table["TNBC", "Normal"]
)

final_svm_fn <- as.numeric(
  final_svm_cm$table["Normal", "TNBC"]
)

final_svm_tp <- as.numeric(
  final_svm_cm$table["TNBC", "TNBC"]
)

# Membentuk ringkasan confusion matrix
final_svm_cm_summary <- data.frame(
  Model = "Support Vector Machine",
  TP = final_svm_tp,
  TN = final_svm_tn,
  FP = final_svm_fp,
  FN = final_svm_fn
)

# Menampilkan ringkasan
print(final_svm_cm_summary)

# Memastikan jumlah sampel sesuai
stopifnot(
  sum(final_svm_cm$table) == 48,
  final_svm_tp + final_svm_fn == 28,
  final_svm_tn + final_svm_fp == 20
)

cat(
  "Confusion matrix SVM berhasil dihitung.\n"
)


## -------------------------------------------------------------
# Mengidentifikasi kesalahan prediksi
final_rf_error <- final_rf_pred != final_y_test

final_svm_error <- final_svm_pred != final_y_test

# Menggabungkan ringkasan confusion matrix
final_confusion_summary <- rbind(
  final_rf_cm_summary,
  final_svm_cm_summary
)

# Menambahkan jumlah prediksi benar dan salah
final_confusion_summary$Jumlah_Benar <-
  final_confusion_summary$TP +
  final_confusion_summary$TN

final_confusion_summary$Jumlah_Salah <-
  final_confusion_summary$FP +
  final_confusion_summary$FN

# Menampilkan perbandingan confusion matrix
print(final_confusion_summary)

# Mengidentifikasi sampel yang salah diprediksi
# oleh minimal salah satu model
final_misclassified_samples <- final_test_predictions[
  final_rf_error | final_svm_error,
  ,
  drop = FALSE
]

# Menambahkan informasi kesalahan setiap model
final_misclassified_samples$RF_Error <-
  final_rf_error[
    final_rf_error | final_svm_error
  ]

final_misclassified_samples$SVM_Error <-
  final_svm_error[
    final_rf_error | final_svm_error
  ]

# Menampilkan sampel yang salah diklasifikasikan
print(final_misclassified_samples)

# Membuat ringkasan kesesuaian prediksi kedua model
final_error_comparison <- data.frame(
  Keterangan = c(
    "Kedua model benar",
    "Hanya Random Forest salah",
    "Hanya SVM salah",
    "Kedua model salah"
  ),

  Jumlah_Sampel = c(
    sum(!final_rf_error & !final_svm_error),
    sum(final_rf_error & !final_svm_error),
    sum(!final_rf_error & final_svm_error),
    sum(final_rf_error & final_svm_error)
  )
)

# Menampilkan ringkasan kesalahan
print(final_error_comparison)

# Memeriksa kesesuaian jumlah sampel
stopifnot(
  sum(final_error_comparison$Jumlah_Sampel) == 48,

  sum(final_rf_error) ==
    final_rf_fp + final_rf_fn,

  sum(final_svm_error) ==
    final_svm_fp + final_svm_fn
)

cat(
  "Perbandingan kesalahan klasifikasi berhasil dilakukan.\n"
)


## -------------------------------------------------------------
# Membuat fungsi perhitungan metrik klasifikasi
calculate_classification_metrics <- function(
  tp, tn, fp, fn
) {

  # Fungsi pembagian yang aman
  safe_divide <- function(numerator, denominator) {
    if (denominator == 0) {
      return(NA_real_)
    }

    numerator / denominator
  }

  # Menghitung accuracy
  accuracy <- safe_divide(
    tp + tn,
    tp + tn + fp + fn
  )

  # Menghitung precision
  precision <- safe_divide(
    tp,
    tp + fp
  )

  # Menghitung recall
  recall <- safe_divide(
    tp,
    tp + fn
  )

  # Menghitung specificity
  specificity <- safe_divide(
    tn,
    tn + fp
  )

  # Menghitung F1-score
  f1 <- safe_divide(
    2 * tp,
    2 * tp + fp + fn
  )

  # Menggabungkan hasil perhitungan
  c(
    Accuracy = accuracy,
    Precision = precision,
    Recall = recall,
    Specificity = specificity,
    F1_Score = f1
  )
}

# Menghitung metrik Random Forest
final_rf_metrics <- calculate_classification_metrics(
  tp = final_rf_tp,
  tn = final_rf_tn,
  fp = final_rf_fp,
  fn = final_rf_fn
)

# Menghitung metrik SVM
final_svm_metrics <- calculate_classification_metrics(
  tp = final_svm_tp,
  tn = final_svm_tn,
  fp = final_svm_fp,
  fn = final_svm_fn
)

# Menampilkan hasil perhitungan
print(final_rf_metrics)
print(final_svm_metrics)

# Mengambil metrik otomatis dari caret
extract_caret_metrics <- function(cm) {

  c(
    Accuracy = unname(cm$overall["Accuracy"]),

    Precision = unname(cm$byClass["Precision"]),

    Recall = unname(cm$byClass["Recall"]),

    Specificity =
      unname(cm$byClass["Specificity"]),

    F1_Score = unname(cm$byClass["F1"])
  )
}

# Memvalidasi hasil perhitungan dengan caret
final_rf_metrics_valid <- isTRUE(
  all.equal(
    final_rf_metrics,
    extract_caret_metrics(final_rf_cm)
  )
)

final_svm_metrics_valid <- isTRUE(
  all.equal(
    final_svm_metrics,
    extract_caret_metrics(final_svm_cm)
  )
)

# Menampilkan hasil validasi
cat(
  "Validasi metrik Random Forest:",
  final_rf_metrics_valid,
  "\n"
)

cat(
  "Validasi metrik SVM:",
  final_svm_metrics_valid,
  "\n"
)

# Memastikan hasil perhitungan sesuai
stopifnot(
  final_rf_metrics_valid,
  final_svm_metrics_valid
)

cat(
  "Seluruh metrik klasifikasi berhasil dihitung.\n"
)


## -------------------------------------------------------------
# Membentuk objek ROC Random Forest
final_rf_roc <- pROC::roc(
  response = final_y_test,
  predictor = final_rf_prob,
  levels = c("Normal", "TNBC"),
  direction = "<",
  quiet = TRUE
)

# Membentuk objek ROC SVM
final_svm_roc <- pROC::roc(
  response = final_y_test,
  predictor = final_svm_prob,
  levels = c("Normal", "TNBC"),
  direction = "<",
  quiet = TRUE
)

# Menghitung AUC Random Forest
final_rf_auc <- as.numeric(
  pROC::auc(final_rf_roc)
)

# Menghitung AUC SVM
final_svm_auc <- as.numeric(
  pROC::auc(final_svm_roc)
)

# Menampilkan hasil AUC
cat(
  "AUC Testing Random Forest:",
  sprintf("%.8f", final_rf_auc),
  "\n"
)

cat(
  "AUC Testing SVM:",
  sprintf("%.8f", final_svm_auc),
  "\n"
)

# Menghitung selisih AUC
final_auc_difference <-
  final_svm_auc - final_rf_auc

cat(
  "Selisih AUC SVM - Random Forest:",
  sprintf("%.8f", final_auc_difference),
  "\n"
)

# Memastikan hasil AUC valid
stopifnot(
  is.finite(final_rf_auc),
  is.finite(final_svm_auc),

  final_rf_auc >= 0,
  final_rf_auc <= 1,

  final_svm_auc >= 0,
  final_svm_auc <= 1,

  length(final_rf_roc$cases) == 28,
  length(final_rf_roc$controls) == 20,

  length(final_svm_roc$cases) == 28,
  length(final_svm_roc$controls) == 20,

  identical(
    final_rf_roc$direction,
    final_svm_roc$direction
  )
)

cat(
  "AUC-ROC kedua model berhasil dihitung.\n"
)


## -------------------------------------------------------------
# Menggabungkan seluruh metrik evaluasi
final_model_metrics <- data.frame(
  Model = c(
    "Random Forest",
    "Support Vector Machine"
  ),

  Accuracy = c(
    final_rf_metrics["Accuracy"],
    final_svm_metrics["Accuracy"]
  ),

  Precision = c(
    final_rf_metrics["Precision"],
    final_svm_metrics["Precision"]
  ),

  Recall = c(
    final_rf_metrics["Recall"],
    final_svm_metrics["Recall"]
  ),

  Specificity = c(
    final_rf_metrics["Specificity"],
    final_svm_metrics["Specificity"]
  ),

  F1_Score = c(
    final_rf_metrics["F1_Score"],
    final_svm_metrics["F1_Score"]
  ),

  AUC_Testing = c(
    final_rf_auc,
    final_svm_auc
  ),

  Mean_AUC_CV = c(
    rf_best_config$Mean_AUC,
    svm_best_config$Mean_AUC
  ),

  SD_AUC_CV = c(
    rf_best_config$SD_AUC,
    svm_best_config$SD_AUC
  ),

  row.names = NULL
)

# Menampilkan tabel hasil evaluasi
print(final_model_metrics)

# Membentuk tabel perbandingan dalam persen
final_model_metrics_percent <- final_model_metrics[
  ,
  c(
    "Model",
    "Accuracy",
    "Precision",
    "Recall",
    "Specificity",
    "F1_Score",
    "AUC_Testing"
  )
]

# Mengubah nilai menjadi persentase
final_model_metrics_percent[, -1] <- round(
  final_model_metrics_percent[, -1] * 100,
  2
)

# Menampilkan tabel persentase
print(final_model_metrics_percent)

# Memastikan tabel metrik valid
stopifnot(
  nrow(final_model_metrics) == 2,

  !anyNA(final_model_metrics),

  all(is.finite(
    as.matrix(final_model_metrics[, -1])
  )),

  all(
    as.matrix(final_model_metrics[, -1]) >= 0
  ),

  all(
    as.matrix(final_model_metrics[, -1]) <= 1
  )
)

cat(
  "Tabel perbandingan performa berhasil dibentuk.\n"
)


## -------------------------------------------------------------
# Menyimpan tabel metrik evaluasi
write.csv(
  final_model_metrics,
  "results/machine_learning/final_model_metrics.csv",
  row.names = FALSE
)

# Menyimpan metrik dalam persentase
write.csv(
  final_model_metrics_percent,
  "results/machine_learning/final_model_metrics_percent.csv",
  row.names = FALSE
)

# Menyimpan ringkasan confusion matrix
write.csv(
  final_confusion_summary,
  "results/machine_learning/final_confusion_summary.csv",
  row.names = FALSE
)

# Menyimpan informasi sampel yang salah diklasifikasikan
write.csv(
  final_misclassified_samples,
  "results/machine_learning/final_misclassified_samples.csv",
  row.names = FALSE
)

# Menyimpan perbandingan kesalahan klasifikasi
write.csv(
  final_error_comparison,
  "results/machine_learning/final_error_comparison.csv",
  row.names = FALSE
)

# Membentuk checkpoint hasil evaluasi
final_evaluation_bundle <- list(
  test_predictions = final_test_predictions,

  rf_cm = final_rf_cm,
  svm_cm = final_svm_cm,

  confusion_summary = final_confusion_summary,

  rf_metrics = final_rf_metrics,
  svm_metrics = final_svm_metrics,

  rf_roc = final_rf_roc,
  svm_roc = final_svm_roc,

  rf_auc = final_rf_auc,
  svm_auc = final_svm_auc,
  auc_difference = final_auc_difference,

  model_metrics = final_model_metrics,
  model_metrics_percent = final_model_metrics_percent,

  misclassified_samples = final_misclassified_samples,
  error_comparison = final_error_comparison,

  positive_class = positive_class,
  classification_threshold = classification_threshold,
  random_seed = random_seed
)

# Menyimpan checkpoint evaluasi
saveRDS(
  final_evaluation_bundle,
  "processed_data/machine_learning/final_evaluation_bundle.rds"
)

cat(
  "Seluruh hasil evaluasi model berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Menentukan daftar file hasil evaluasi
final_evaluation_output_files <- c(
  "results/machine_learning/final_model_metrics.csv",
  "results/machine_learning/final_model_metrics_percent.csv",
  "results/machine_learning/final_confusion_summary.csv",
  "results/machine_learning/final_misclassified_samples.csv",
  "results/machine_learning/final_error_comparison.csv",
  "processed_data/machine_learning/final_evaluation_bundle.rds"
)

# Memeriksa ketersediaan file
final_evaluation_output_validation <- data.frame(
  File = final_evaluation_output_files,
  Tersedia = file.exists(
    final_evaluation_output_files
  )
)

# Menampilkan hasil pemeriksaan
print(final_evaluation_output_validation)

# Memeriksa kesesuaian isi checkpoint
final_evaluation_bundle_valid <- identical(
  readRDS(
    "processed_data/machine_learning/final_evaluation_bundle.rds"
  ),
  final_evaluation_bundle
)

# Memastikan seluruh file berhasil disimpan
stopifnot(
  all(final_evaluation_output_validation$Tersedia),
  final_evaluation_bundle_valid
)

# Menampilkan ringkasan validasi
cat(
  "Jumlah file yang tersedia:",
  sum(final_evaluation_output_validation$Tersedia),
  "dari",
  nrow(final_evaluation_output_validation),
  "file.\n"
)

cat(
  "Validasi isi checkpoint RDS:",
  final_evaluation_bundle_valid,
  "\n"
)

cat(
  "Seluruh hasil evaluasi berhasil disimpan dan divalidasi.\n"
)


## -------------------------------------------------------------
# Menentukan tingkat kepercayaan
auc_confidence_level <- 0.95

# Menghitung confidence interval AUC Random Forest
final_rf_auc_ci <- pROC::ci.auc(
  final_rf_roc,
  conf.level = auc_confidence_level,
  method = "delong"
)

# Menghitung confidence interval AUC SVM
final_svm_auc_ci <- pROC::ci.auc(
  final_svm_roc,
  conf.level = auc_confidence_level,
  method = "delong"
)

# Menampilkan hasil confidence interval
cat("Confidence Interval AUC Random Forest:\n")
print(final_rf_auc_ci)

cat("\nConfidence Interval AUC SVM:\n")
print(final_svm_auc_ci)

# Membentuk tabel confidence interval AUC
final_auc_ci_summary <- data.frame(
  Model = c(
    "Random Forest",
    "Support Vector Machine"
  ),

  AUC = c(
    final_rf_auc,
    final_svm_auc
  ),

  CI_Lower = c(
    as.numeric(final_rf_auc_ci[1]),
    as.numeric(final_svm_auc_ci[1])
  ),

  CI_Upper = c(
    as.numeric(final_rf_auc_ci[3]),
    as.numeric(final_svm_auc_ci[3])
  ),

  Confidence_Level = auc_confidence_level,

  Method = "DeLong"
)

# Menghitung lebar confidence interval
final_auc_ci_summary$CI_Width <-
  final_auc_ci_summary$CI_Upper -
  final_auc_ci_summary$CI_Lower

# Mengidentifikasi interval degenerat
final_auc_ci_summary$Degenerate_CI <-
  abs(final_auc_ci_summary$CI_Width) < 1e-12

# Menambahkan catatan interpretasi
final_auc_ci_summary$Catatan <- ifelse(
  final_auc_ci_summary$Degenerate_CI,
  "Interval degenerat; estimasi ketidakpastian terbatas",
  "Interval confidence DeLong"
)

# Menampilkan ringkasan hasil
print(final_auc_ci_summary)

# Memastikan hasil perhitungan valid secara numerik
stopifnot(
  all(is.finite(final_auc_ci_summary$CI_Lower)),

  all(is.finite(final_auc_ci_summary$CI_Upper)),

  all(final_auc_ci_summary$CI_Lower >= 0),

  all(final_auc_ci_summary$CI_Upper <= 1),

  all(
    final_auc_ci_summary$CI_Lower <=
      final_auc_ci_summary$AUC + 1e-8
  ),

  all(
    final_auc_ci_summary$CI_Upper >=
      final_auc_ci_summary$AUC - 1e-8
  ),

  all(final_auc_ci_summary$CI_Width >= 0)
)

cat(
  "Confidence interval AUC berhasil dihitung.\n"
)


## -------------------------------------------------------------
# Menentukan tingkat signifikansi pengujian
auc_test_alpha <- 0.05

# Memastikan hasil prediksi berasal dari sampel yang sama
stopifnot(
  identical(
    names(final_rf_prob),
    names(final_svm_prob)
  ),

  identical(
    names(final_rf_prob),
    names(final_y_test)
  ),

  identical(
    final_rf_roc$direction,
    final_svm_roc$direction
  )
)

# Melakukan uji DeLong berpasangan
final_delong_test <- pROC::roc.test(
  final_svm_roc,
  final_rf_roc,
  paired = TRUE,
  method = "delong",
  alternative = "two.sided",
  conf.level = auc_confidence_level
)

# Menampilkan hasil pengujian
print(final_delong_test)

# Mengambil nilai statistik pengujian
final_delong_statistic <- as.numeric(
  final_delong_test$statistic
)

# Mengambil p-value
final_delong_pvalue <-
  final_delong_test$p.value

# Menentukan keputusan pengujian
final_delong_decision <- if (
  !is.finite(final_delong_pvalue)
) {
  "Pengujian tidak dapat diinterpretasikan"
} else if (
  final_delong_pvalue < auc_test_alpha
) {
  "H0 ditolak"
} else {
  "H0 gagal ditolak"
}

# Membentuk ringkasan hasil pengujian
final_delong_summary <- data.frame(
  Perbandingan = "SVM vs Random Forest",

  AUC_RF = final_rf_auc,

  AUC_SVM = final_svm_auc,

  Selisih_AUC = final_svm_auc - final_rf_auc,

  Z_Statistic = final_delong_statistic,

  P_Value = final_delong_pvalue,

  Alpha = auc_test_alpha,

  Keputusan = final_delong_decision,

  Metode = "Paired DeLong Test",

  Catatan = paste(
    "Analisis eksploratif;",
    "jumlah testing terbatas dan AUC SVM sempurna"
  )
)

# Menampilkan ringkasan pengujian
print(final_delong_summary)


## -------------------------------------------------------------
# Membuat direktori penyimpanan grafik
dir.create(
  "figures/machine_learning",
  recursive = TRUE,
  showWarnings = FALSE
)

# Menentukan warna kedua model
model_colors <- c(
  "Random Forest" = "#2878B5",
  "Support Vector Machine" = "#D9534F"
)

# Membuat fungsi ekstraksi titik ROC
extract_roc_points <- function(roc_object, model_name) {

  roc_data <- data.frame(
    Model = model_name,

    FPR = 1 - roc_object$specificities,

    TPR = roc_object$sensitivities,

    Threshold = roc_object$thresholds
  )

  # Mengurutkan koordinat ROC
  roc_data <- roc_data[
    order(roc_data$FPR, roc_data$TPR),
    ,
    drop = FALSE
  ]

  rownames(roc_data) <- NULL

  return(roc_data)
}

# Mengambil titik ROC Random Forest
final_rf_roc_points <- extract_roc_points(
  final_rf_roc,
  "Random Forest"
)

# Mengambil titik ROC SVM
final_svm_roc_points <- extract_roc_points(
  final_svm_roc,
  "Support Vector Machine"
)

# Menggabungkan titik ROC kedua model
final_roc_points <- rbind(
  final_rf_roc_points,
  final_svm_roc_points
)

# Memastikan koordinat ROC valid
stopifnot(
  all(is.finite(final_roc_points$FPR)),
  all(is.finite(final_roc_points$TPR)),
  all(final_roc_points$FPR >= 0),
  all(final_roc_points$FPR <= 1),
  all(final_roc_points$TPR >= 0),
  all(final_roc_points$TPR <= 1)
)

# Menentukan label legenda
roc_legend_labels <- c(
  paste0(
    "Random Forest (AUC = ",
    sprintf("%.6f", final_rf_auc),
    ")"
  ),

  paste0(
    "SVM (AUC = ",
    sprintf("%.6f", final_svm_auc),
    ")"
  )
)

# Membentuk titik operasi pada threshold 0,5
final_roc_operating_points <- data.frame(
  Model = c(
    "Random Forest",
    "Support Vector Machine"
  ),

  FPR = c(
    1 - final_rf_metrics["Specificity"],
    1 - final_svm_metrics["Specificity"]
  ),

  TPR = c(
    final_rf_metrics["Recall"],
    final_svm_metrics["Recall"]
  ),

  Threshold = classification_threshold,

  row.names = NULL
)

# Membuat grafik ROC
final_roc_plot <- ggplot(
  final_roc_points,
  aes(
    x = FPR,
    y = TPR,
    color = Model,
    linetype = Model
  )
) +

  geom_abline(
    intercept = 0,
    slope = 1,
    color = "grey60",
    linetype = "dotted",
    linewidth = 0.8
  ) +

  geom_path(
    linewidth = 1.1
  ) +

  geom_point(
    data = unique(
      final_roc_operating_points[, c("FPR", "TPR")]
    ),
    aes(x = FPR, y = TPR),
    inherit.aes = FALSE,
    shape = 21,
    size = 3,
    color = "black",
    fill = "white"
  ) +

  scale_color_manual(
    values = model_colors,
    breaks = names(model_colors),
    labels = roc_legend_labels
  ) +

  scale_linetype_manual(
    values = c(
      "Random Forest" = "solid",
      "Support Vector Machine" = "dashed"
    ),
    breaks = names(model_colors),
    labels = roc_legend_labels
  ) +

  scale_x_continuous(
    breaks = seq(0, 1, 0.2)
  ) +

  scale_y_continuous(
    breaks = seq(0, 1, 0.2)
  ) +

  coord_equal(
    xlim = c(0, 1),
    ylim = c(0, 1)
  ) +

  labs(
    title = "Perbandingan Kurva ROC Random Forest dan SVM",
    subtitle = "Klasifikasi TNBC dan Normal pada 48 sampel testing",
    x = "False Positive Rate (1 - Specificity)",
    y = "True Positive Rate (Sensitivity)",
    color = NULL,
    linetype = NULL,
    caption = paste(
      "Lingkaran: titik operasi pada threshold 0,5.",
      "Garis diagonal: klasifikasi acak."
    )
  ) +

  theme_minimal(base_size = 12) +

  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),

    plot.subtitle = element_text(
      hjust = 0.5
    ),

    legend.position = "bottom",

    legend.direction = "vertical",

    panel.grid.minor = element_blank()
  )

# Menampilkan grafik
print(final_roc_plot)

# Menyimpan grafik ROC
ggsave(
  filename = "figures/machine_learning/final_roc_comparison.png",
  plot = final_roc_plot,
  width = 9,
  height = 7,
  dpi = 300,
  bg = "white"
)

# Menyimpan titik ROC dalam CSV
write.csv(
  final_roc_points,
  "results/machine_learning/final_roc_points.csv",
  row.names = FALSE
)

# Menyimpan titik operasi threshold 0,5
write.csv(
  final_roc_operating_points,
  "results/machine_learning/final_roc_operating_points.csv",
  row.names = FALSE
)

cat("Grafik dan data titik ROC berhasil disimpan.\n")


## -------------------------------------------------------------
# Membuat fungsi ekstraksi confusion matrix
extract_confusion_data <- function(cm, model_name) {

  cm_data <- as.data.frame(cm$table)

  colnames(cm_data) <- c(
    "Predicted",
    "Actual",
    "Count"
  )

  cm_data$Model <- model_name

  return(cm_data)
}

# Mengambil data confusion matrix Random Forest
final_rf_cm_data <- extract_confusion_data(
  final_rf_cm,
  "Random Forest"
)

# Mengambil data confusion matrix SVM
final_svm_cm_data <- extract_confusion_data(
  final_svm_cm,
  "Support Vector Machine"
)

# Menggabungkan data confusion matrix
final_cm_plot_data <- rbind(
  final_rf_cm_data,
  final_svm_cm_data
)

# Mengatur urutan model dan kelas
final_cm_plot_data$Model <- factor(
  final_cm_plot_data$Model,
  levels = c(
    "Random Forest",
    "Support Vector Machine"
  )
)

final_cm_plot_data$Actual <- factor(
  final_cm_plot_data$Actual,
  levels = c("TNBC", "Normal")
)

final_cm_plot_data$Predicted <- factor(
  final_cm_plot_data$Predicted,
  levels = c("Normal", "TNBC")
)

# Menambahkan keterangan TP, TN, FP, dan FN
final_cm_plot_data$Jenis <- with(
  final_cm_plot_data,
  ifelse(
    Actual == "TNBC" & Predicted == "TNBC",
    "TP",
    ifelse(
      Actual == "Normal" & Predicted == "Normal",
      "TN",
      ifelse(
        Actual == "Normal" & Predicted == "TNBC",
        "FP",
        "FN"
      )
    )
  )
)

# Membentuk label isi confusion matrix
final_cm_plot_data$Label <- paste0(
  final_cm_plot_data$Count,
  "\n(",
  final_cm_plot_data$Jenis,
  ")"
)

# Menampilkan data visualisasi
print(final_cm_plot_data)

# Memastikan jumlah sampel setiap model sesuai
stopifnot(
  all(
    tapply(
      final_cm_plot_data$Count,
      final_cm_plot_data$Model,
      sum
    ) == 48
  )
)

# Membuat visualisasi confusion matrix
final_cm_plot <- ggplot(
  final_cm_plot_data,
  aes(
    x = Predicted,
    y = Actual,
    fill = Count
  )
) +

  geom_tile(
    color = "white",
    linewidth = 1.2
  ) +

  geom_text(
    aes(
      label = Label,
      color = Count >= 15
    ),
    size = 6,
    fontface = "bold"
  ) +

  scale_fill_gradient(
    low = "#F0F4F8",
    high = "#17629C",
    limits = c(0, 28)
  ) +

  scale_color_manual(
    values = c(
      "FALSE" = "#222222",
      "TRUE" = "white"
    ),
    guide = "none"
  ) +

  facet_wrap(
    ~ Model,
    nrow = 1
  ) +

  coord_equal() +

  labs(
    title = "Confusion Matrix Random Forest dan SVM",
    subtitle = "Data testing: 48 sampel | Threshold: 0,5",
    x = "Kelas Prediksi",
    y = "Kelas Aktual",
    fill = "Jumlah Sampel"
  ) +

  theme_minimal(base_size = 12) +

  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),

    plot.subtitle = element_text(
      hjust = 0.5
    ),

    strip.text = element_text(
      face = "bold"
    ),

    panel.grid = element_blank(),

    legend.position = "bottom"
  )

# Menampilkan grafik
print(final_cm_plot)

# Menyimpan grafik confusion matrix
ggsave(
  filename = "figures/machine_learning/final_confusion_matrix.png",
  plot = final_cm_plot,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)

# Menyimpan data visualisasi
write.csv(
  final_cm_plot_data,
  "results/machine_learning/final_confusion_matrix_data.csv",
  row.names = FALSE
)

cat("Visualisasi confusion matrix berhasil disimpan.\n")


## -------------------------------------------------------------
# Menentukan urutan metrik
metric_columns <- c(
  "Accuracy",
  "Precision",
  "Recall",
  "Specificity",
  "F1_Score",
  "AUC_Testing"
)

# Menentukan label metrik
metric_labels <- c(
  "Accuracy",
  "Precision",
  "Recall",
  "Specificity",
  "F1-score",
  "AUC"
)

# Mengubah tabel metrik menjadi format long
final_metrics_plot_data <- do.call(
  rbind,

  lapply(
    metric_columns,

    function(metric) {

      data.frame(
        Model = final_model_metrics$Model,
        Metric = metric,
        Value = final_model_metrics[[metric]]
      )
    }
  )
)

# Mengatur urutan metrik
final_metrics_plot_data$Metric <- factor(
  final_metrics_plot_data$Metric,
  levels = metric_columns,
  labels = metric_labels
)

# Mengatur urutan model
final_metrics_plot_data$Model <- factor(
  final_metrics_plot_data$Model,
  levels = c(
    "Random Forest",
    "Support Vector Machine"
  )
)

# Membuat label persentase
final_metrics_plot_data$Label <- sprintf(
  "%.2f%%",
  final_metrics_plot_data$Value * 100
)

# Menampilkan data visualisasi
print(final_metrics_plot_data)

# Memastikan data visualisasi sesuai
stopifnot(
  nrow(final_metrics_plot_data) == 12,
  all(is.finite(final_metrics_plot_data$Value)),
  all(final_metrics_plot_data$Value >= 0),
  all(final_metrics_plot_data$Value <= 1)
)

# Membuat grafik perbandingan performa
final_metrics_plot <- ggplot(
  final_metrics_plot_data,

  aes(
    x = Metric,
    y = Value,
    fill = Model
  )
) +

  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +

  geom_text(
    aes(label = Label),
    position = position_dodge(width = 0.8),
    vjust = -0.5,
    size = 3.2
  ) +

  scale_fill_manual(
    values = model_colors
  ) +

  scale_y_continuous(
    breaks = seq(0, 1, 0.2),
    labels = scales::label_percent(accuracy = 1),
    expand = expansion(mult = c(0, 0.08))
  ) +

  labs(
    title = "Perbandingan Performa Random Forest dan SVM",
    subtitle = "Evaluasi pada 48 sampel testing",
    x = "Metrik Evaluasi",
    y = "Nilai Metrik",
    fill = NULL
  ) +

  theme_minimal(base_size = 12) +

  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),

    plot.subtitle = element_text(
      hjust = 0.5
    ),

    panel.grid.major.x = element_blank(),

    panel.grid.minor = element_blank(),

    legend.position = "bottom"
  )

# Menampilkan grafik
print(final_metrics_plot)

# Menyimpan grafik perbandingan metrik
ggsave(
  filename = "figures/machine_learning/final_model_performance.png",
  plot = final_metrics_plot,
  width = 12,
  height = 6,
  dpi = 300,
  bg = "white"
)

# Menyimpan data visualisasi metrik
write.csv(
  final_metrics_plot_data,
  "results/machine_learning/final_metrics_plot_data.csv",
  row.names = FALSE
)

cat("Grafik perbandingan performa berhasil disimpan.\n")


## -------------------------------------------------------------
# Menambahkan confidence interval selisih AUC
final_delong_summary$CI_Lower_Difference <-
  as.numeric(final_delong_test$conf.int[1])

final_delong_summary$CI_Upper_Difference <-
  as.numeric(final_delong_test$conf.int[2])

# Menampilkan ringkasan uji DeLong
print(final_delong_summary)

# Menyimpan confidence interval AUC
write.csv(
  final_auc_ci_summary,
  "results/machine_learning/final_auc_ci_summary.csv",
  row.names = FALSE
)

# Menyimpan hasil uji DeLong
write.csv(
  final_delong_summary,
  "results/machine_learning/final_delong_summary.csv",
  row.names = FALSE
)

# Membentuk checkpoint validasi statistik dan visualisasi
final_statistical_bundle <- list(
  confidence_level = auc_confidence_level,
  alpha = auc_test_alpha,

  rf_auc_ci = final_rf_auc_ci,
  svm_auc_ci = final_svm_auc_ci,
  auc_ci_summary = final_auc_ci_summary,

  delong_test = final_delong_test,
  delong_summary = final_delong_summary,

  model_metrics = final_model_metrics,

  roc_points = final_roc_points,
  roc_operating_points = final_roc_operating_points,

  confusion_matrix_data = final_cm_plot_data,
  metrics_plot_data = final_metrics_plot_data,

  positive_class = positive_class,
  classification_threshold = classification_threshold,
  random_seed = random_seed
)

# Menyimpan checkpoint RDS
saveRDS(
  final_statistical_bundle,
  "processed_data/machine_learning/final_statistical_bundle.rds"
)

cat(
  "Hasil validasi statistik dan data visualisasi berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Memvalidasi luas kurva ROC dari data visualisasi
calculate_roc_area <- function(roc_points) {

  sum(
    diff(roc_points$FPR) *
      (
        head(roc_points$TPR, -1) +
        tail(roc_points$TPR, -1)
      ) / 2
  )
}

# Membandingkan luas kurva dengan AUC pROC
final_roc_area_validation <- data.frame(
  Model = c(
    "Random Forest",
    "Support Vector Machine"
  ),

  AUC_pROC = c(
    final_rf_auc,
    final_svm_auc
  ),

  AUC_Plot = c(
    calculate_roc_area(final_rf_roc_points),
    calculate_roc_area(final_svm_roc_points)
  )
)

final_roc_area_validation$Valid <-
  abs(
    final_roc_area_validation$AUC_pROC -
      final_roc_area_validation$AUC_Plot
  ) < 1e-8

print(final_roc_area_validation)

# Membentuk tabel validasi akhir
final_statistical_validation <- data.frame(
  Pemeriksaan = c(
    "Confidence interval AUC berada pada rentang valid",
    "AUC berada dalam confidence interval",
    "Keterbatasan CI SVM terdokumentasi",
    "Selisih AUC sesuai",
    "P-value uji DeLong valid",
    "Titik ROC berada pada rentang valid",
    "Luas kurva ROC sesuai dengan AUC",
    "Titik operasi kedua model sesuai",
    "Jumlah sampel confusion matrix sesuai",
    "Jumlah data visualisasi metrik sesuai"
  ),

  Valid = c(
    all(final_auc_ci_summary$CI_Lower >= 0) &&
      all(final_auc_ci_summary$CI_Upper <= 1),

    all(
      final_auc_ci_summary$AUC >=
        final_auc_ci_summary$CI_Lower - 1e-8
    ) &&
      all(
        final_auc_ci_summary$AUC <=
          final_auc_ci_summary$CI_Upper + 1e-8
      ),

    isTRUE(
      final_auc_ci_summary$Degenerate_CI[
        final_auc_ci_summary$Model ==
          "Support Vector Machine"
      ]
    ),

    isTRUE(all.equal(
      final_delong_summary$Selisih_AUC,
      final_svm_auc - final_rf_auc
    )),

    is.finite(final_delong_pvalue) &&
      final_delong_pvalue >= 0 &&
      final_delong_pvalue <= 1,

    all(
      final_roc_points$FPR >= 0 &
        final_roc_points$FPR <= 1
    ) &&
      all(
        final_roc_points$TPR >= 0 &
          final_roc_points$TPR <= 1
      ),

    all(final_roc_area_validation$Valid),

    all(final_roc_operating_points$FPR == 0) &&
      all(
        abs(
          final_roc_operating_points$TPR - 27 / 28
        ) < 1e-8
      ),

    all(
      tapply(
        final_cm_plot_data$Count,
        final_cm_plot_data$Model,
        sum
      ) == 48
    ),

    nrow(final_metrics_plot_data) == 12
  )
)

# Menampilkan hasil validasi
print(final_statistical_validation)

# Memastikan seluruh pemeriksaan valid
stopifnot(
  all(final_statistical_validation$Valid)
)

# Menyimpan hasil validasi
write.csv(
  final_statistical_validation,
  "results/machine_learning/final_statistical_validation.csv",
  row.names = FALSE
)

# Menampilkan ringkasan
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(final_statistical_validation$Valid),
  "dari",
  nrow(final_statistical_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Menentukan seluruh file keluaran
final_statistical_output_files <- c(
  "figures/machine_learning/final_roc_comparison.png",
  "figures/machine_learning/final_confusion_matrix.png",
  "figures/machine_learning/final_model_performance.png",

  "results/machine_learning/final_roc_points.csv",
  "results/machine_learning/final_roc_operating_points.csv",
  "results/machine_learning/final_confusion_matrix_data.csv",
  "results/machine_learning/final_metrics_plot_data.csv",

  "results/machine_learning/final_auc_ci_summary.csv",
  "results/machine_learning/final_delong_summary.csv",
  "results/machine_learning/final_statistical_validation.csv",

  "processed_data/machine_learning/final_statistical_bundle.rds"
)

# Memeriksa ketersediaan dan ukuran file
final_statistical_output_validation <- data.frame(
  File = final_statistical_output_files,

  Tersedia = file.exists(
    final_statistical_output_files
  ),

  Ukuran_KB = round(
    file.info(
      final_statistical_output_files
    )$size / 1024,
    2
  )
)

# Menampilkan hasil pemeriksaan
print(final_statistical_output_validation)

# Memeriksa isi checkpoint RDS
final_statistical_bundle_valid <- identical(
  readRDS(
    "processed_data/machine_learning/final_statistical_bundle.rds"
  ),
  final_statistical_bundle
)

# Memastikan seluruh file tersedia dan tidak kosong
stopifnot(
  all(final_statistical_output_validation$Tersedia),

  all(final_statistical_output_validation$Ukuran_KB > 0),

  final_statistical_bundle_valid
)

# Menampilkan ringkasan validasi
cat(
  "Jumlah file yang tersedia:",
  sum(final_statistical_output_validation$Tersedia),
  "dari",
  nrow(final_statistical_output_validation),
  "file.\n"
)

cat(
  "Validasi isi checkpoint RDS:",
  final_statistical_bundle_valid,
  "\n"
)

cat(
  "Seluruh hasil validasi statistik dan visualisasi berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Memastikan model Random Forest final tersedia
stopifnot(
  inherits(final_rf_model, "randomForest"),
  final_rf_model$ntree == 500,
  final_rf_model$mtry == 8,
  length(final_model_gene_ids) == 20
)

# Mengambil feature importance
final_rf_importance_matrix <- randomForest::importance(
  final_rf_model,
  scale = FALSE
)

# Menampilkan matriks feature importance
print(final_rf_importance_matrix)

# Memeriksa dimensi
dim(final_rf_importance_matrix)

# Memeriksa nama kolom
colnames(final_rf_importance_matrix)

# Memastikan informasi importance tersedia
stopifnot(
  nrow(final_rf_importance_matrix) == 20,

  all(
    c(
      "MeanDecreaseAccuracy",
      "MeanDecreaseGini"
    ) %in% colnames(final_rf_importance_matrix)
  ),

  setequal(
    rownames(final_rf_importance_matrix),
    final_model_gene_ids
  ),

  all(is.finite(final_rf_importance_matrix))
)

# Membentuk tabel feature importance
final_rf_importance <- data.frame(
  gene_id = rownames(final_rf_importance_matrix),

  MeanDecreaseAccuracy =
    final_rf_importance_matrix[, "MeanDecreaseAccuracy"],

  MeanDecreaseGini =
    final_rf_importance_matrix[, "MeanDecreaseGini"],

  row.names = NULL
)

# Mengurutkan berdasarkan Mean Decrease Gini
final_rf_importance <- final_rf_importance[
  order(
    -final_rf_importance$MeanDecreaseGini,
    final_rf_importance$gene_id
  ),
  ,
  drop = FALSE
]

# Mengatur ulang nomor baris
rownames(final_rf_importance) <- NULL

# Menambahkan ranking feature importance
final_rf_importance$Importance_Rank <-
  seq_len(nrow(final_rf_importance))

# Menampilkan hasil feature importance
print(final_rf_importance)

# Memastikan hasil sesuai
stopifnot(
  nrow(final_rf_importance) == 20,

  anyDuplicated(
    final_rf_importance$gene_id
  ) == 0,

  all(
    diff(final_rf_importance$MeanDecreaseGini) <= 0
  )
)

cat(
  "Feature importance Random Forest berhasil diperoleh.\n"
)


## -------------------------------------------------------------
# Memuat kembali anotasi gen jika belum tersedia
if (!exists("gene_annotation")) {

  gene_annotation <- readRDS(
    "processed_data/gene_annotation.rds"
  )
}

# Memeriksa struktur anotasi gen
dim(gene_annotation)
colnames(gene_annotation)

# Memastikan kolom yang diperlukan tersedia
stopifnot(
  all(
    c(
      "gene_id",
      "gene_name",
      "gene_type"
    ) %in% colnames(gene_annotation)
  ),

  all(
    c(
      "gene_id",
      "log2FoldChange",
      "padj",
      "Regulation",
      "Rank"
    ) %in% colnames(final_top_genes)
  ),

  anyDuplicated(gene_annotation$gene_id) == 0,

  anyDuplicated(final_top_genes$gene_id) == 0
)

# Mencocokkan identitas gen dengan anotasi
importance_annotation_idx <- match(
  final_rf_importance$gene_id,
  gene_annotation$gene_id
)

# Mencocokkan identitas gen dengan hasil DESeq2
importance_deg_idx <- match(
  final_rf_importance$gene_id,
  final_top_genes$gene_id
)

# Memastikan seluruh gen berhasil ditemukan
stopifnot(
  !anyNA(importance_annotation_idx),
  !anyNA(importance_deg_idx)
)

# Menggabungkan informasi gen
final_biomarker_table <- data.frame(
  Importance_Rank =
    final_rf_importance$Importance_Rank,

  gene_id =
    final_rf_importance$gene_id,

  gene_name =
    gene_annotation$gene_name[
      importance_annotation_idx
    ],

  gene_type =
    gene_annotation$gene_type[
      importance_annotation_idx
    ],

  log2FoldChange =
    final_top_genes$log2FoldChange[
      importance_deg_idx
    ],

  padj =
    final_top_genes$padj[
      importance_deg_idx
    ],

  Regulation =
    final_top_genes$Regulation[
      importance_deg_idx
    ],

  DEG_Rank =
    final_top_genes$Rank[
      importance_deg_idx
    ],

  MeanDecreaseAccuracy =
    final_rf_importance$MeanDecreaseAccuracy,

  MeanDecreaseGini =
    final_rf_importance$MeanDecreaseGini,

  row.names = NULL
)

# Menampilkan tabel kandidat biomarker
print(final_biomarker_table)

# Memeriksa dimensi tabel
dim(final_biomarker_table)

# Memvalidasi hasil penggabungan
stopifnot(
  nrow(final_biomarker_table) == 20,

  anyDuplicated(
    final_biomarker_table$gene_id
  ) == 0,

  identical(
    final_biomarker_table$gene_id,
    final_rf_importance$gene_id
  ),

  !anyNA(final_biomarker_table),

  all(
    final_biomarker_table$padj < alpha_threshold
  ),

  all(
    abs(final_biomarker_table$log2FoldChange) >=
      lfc_threshold
  )
)

cat(
  "Feature importance dan informasi DESeq2 berhasil digabungkan.\n"
)


## -------------------------------------------------------------
# Memastikan hasil seleksi fitur CV tersedia
stopifnot(
  length(cv_feature_results) == 5
)

# Mengambil daftar gen terpilih dari setiap fold
cv_gene_sets <- lapply(
  cv_feature_results,

  function(fold_result) {
    unique(fold_result$selected_gene_ids)
  }
)

# Memeriksa jumlah gen pada setiap fold
print(lengths(cv_gene_sets))

stopifnot(
  all(lengths(cv_gene_sets) == 20)
)

# Membentuk matriks keanggotaan gen pada setiap fold
final_gene_cv_membership <- do.call(
  cbind,

  lapply(
    cv_gene_sets,

    function(selected_genes) {

      final_biomarker_table$gene_id %in%
        selected_genes
    }
  )
)

# Memberikan nama baris dan kolom
rownames(final_gene_cv_membership) <-
  final_biomarker_table$gene_id

colnames(final_gene_cv_membership) <-
  paste0("Fold_", seq_along(cv_gene_sets))

# Menambahkan frekuensi seleksi gen
final_biomarker_table$CV_Selection_Frequency <-
  rowSums(final_gene_cv_membership)

# Menghitung persentase konsistensi
final_biomarker_table$CV_Selection_Percent <-
  final_biomarker_table$CV_Selection_Frequency /
  length(cv_gene_sets) * 100

# Membentuk tabel konsistensi gen
final_gene_stability <- data.frame(
  gene_id = final_biomarker_table$gene_id,

  gene_name = final_biomarker_table$gene_name,

  final_gene_cv_membership,

  Frequency =
    final_biomarker_table$CV_Selection_Frequency,

  Percentage =
    final_biomarker_table$CV_Selection_Percent,

  row.names = NULL
)

# Menampilkan konsistensi gen
print(final_gene_stability)

# Menampilkan distribusi frekuensi seleksi
table(
  factor(
    final_gene_stability$Frequency,
    levels = 0:5
  )
)

# Menampilkan gen yang konsisten pada seluruh fold
final_stable_genes <- final_gene_stability[
  final_gene_stability$Frequency == 5,
  ,
  drop = FALSE
]

print(final_stable_genes)

cat(
  "Jumlah gen yang terpilih pada seluruh fold:",
  nrow(final_stable_genes),
  "\n"
)

# Menampilkan tabel kandidat biomarker terbaru
print(final_biomarker_table)

# Memastikan hasil konsistensi valid
stopifnot(
  identical(
    dim(final_gene_cv_membership),
    c(20L, 5L)
  ),

  all(
    final_biomarker_table$CV_Selection_Frequency
      >= 0
  ),

  all(
    final_biomarker_table$CV_Selection_Frequency
      <= 5
  ),

  all(
    final_biomarker_table$CV_Selection_Percent
      >= 0
  ),

  all(
    final_biomarker_table$CV_Selection_Percent
      <= 100
  )
)

cat(
  "Analisis konsistensi seleksi gen berhasil dilakukan.\n"
)


## -------------------------------------------------------------
# Mencari file top 20 DEG anggota pertama
full_cohort_top20_path <- list.files(
  path = ".",
  pattern = "^top20_TNBC_DGE\\.csv$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

# Menampilkan lokasi file
print(full_cohort_top20_path)

# Memastikan hanya terdapat satu file yang sesuai
stopifnot(
  length(full_cohort_top20_path) == 1
)

# Memuat hasil top 20 DEG seluruh kohort
full_cohort_top20 <- read.csv(
  full_cohort_top20_path,
  stringsAsFactors = FALSE
)

# Memeriksa struktur data
dim(full_cohort_top20)
colnames(full_cohort_top20)

# Menampilkan hasil top 20 DEG
print(full_cohort_top20)

# Memastikan data sesuai
stopifnot(
  nrow(full_cohort_top20) == 20,

  "gene_id" %in%
    colnames(full_cohort_top20),

  !anyNA(full_cohort_top20$gene_id),

  all(nzchar(full_cohort_top20$gene_id)),

  anyDuplicated(
    full_cohort_top20$gene_id
  ) == 0
)

cat(
  "Top 20 DEG seluruh kohort berhasil dimuat.\n"
)


## -------------------------------------------------------------
# Mengambil identitas gen dari kedua analisis
training_top20_ids <- final_biomarker_table$gene_id

full_cohort_top20_ids <- full_cohort_top20$gene_id

# Memastikan format identitas gen konsisten
stopifnot(
  all(grepl("^ENSG", training_top20_ids)),
  all(grepl("^ENSG", full_cohort_top20_ids))
)

# Memeriksa kemungkinan perbedaan versi Ensembl
exact_overlap <- intersect(
  training_top20_ids,
  full_cohort_top20_ids
)

stable_id_overlap <- intersect(
  sub("\\.[0-9]+$", "", training_top20_ids),
  sub("\\.[0-9]+$", "", full_cohort_top20_ids)
)

# Berhenti jika terdapat perbedaan versi ID
if (length(exact_overlap) !=
    length(stable_id_overlap)) {

  stop(
    "Terdapat perbedaan versi gene_id. Periksa format ID terlebih dahulu."
  )
}

# Mengidentifikasi gen yang terdapat pada kedua analisis
final_biomarker_table$In_Full_Cohort_Top20 <-
  final_biomarker_table$gene_id %in%
  full_cohort_top20_ids

# Menghitung jumlah gen yang sama
full_cohort_overlap_count <- sum(
  final_biomarker_table$In_Full_Cohort_Top20
)

# Menghitung persentase kesamaan
full_cohort_overlap_percent <-
  full_cohort_overlap_count / 20 * 100

# Mengambil gen yang terdapat pada kedua analisis
final_shared_genes <- final_biomarker_table[
  final_biomarker_table$In_Full_Cohort_Top20,
  ,
  drop = FALSE
]

# Mengambil gen yang hanya terdapat pada training
final_training_only_genes <- final_biomarker_table[
  !final_biomarker_table$In_Full_Cohort_Top20,
  ,
  drop = FALSE
]

# Mengambil gen yang hanya terdapat pada
# top 20 seluruh kohort
full_cohort_only_genes <- full_cohort_top20[
  !full_cohort_top20$gene_id %in%
    training_top20_ids,
  ,
  drop = FALSE
]

# Membuat ringkasan perbandingan
final_gene_overlap_summary <- data.frame(
  Keterangan = c(
    "Gen terpilih pada kedua analisis",
    "Gen hanya pada top 20 training",
    "Gen hanya pada top 20 seluruh kohort"
  ),

  Jumlah_Gen = c(
    nrow(final_shared_genes),
    nrow(final_training_only_genes),
    nrow(full_cohort_only_genes)
  )
)

# Menampilkan ringkasan perbandingan
print(final_gene_overlap_summary)

cat(
  "Persentase kesamaan top 20:",
  full_cohort_overlap_percent,
  "%\n"
)

# Menampilkan gen yang sama
print(
  final_shared_genes[
    ,
    c(
      "gene_name",
      "DEG_Rank",
      "Importance_Rank",
      "CV_Selection_Frequency"
    )
  ]
)

# Menampilkan gen yang hanya terpilih pada training
cat("\nGen hanya pada top 20 training:\n")

print(final_training_only_genes$gene_name)

# Menampilkan gen yang hanya terpilih
# pada seluruh kohort
cat("\nGen hanya pada top 20 seluruh kohort:\n")

print(full_cohort_only_genes$gene_name)

# Menampilkan tabel kandidat biomarker terbaru
print(final_biomarker_table)

# Memvalidasi hasil perbandingan
stopifnot(
  identical(
    dim(final_biomarker_table),
    c(20L, 13L)
  ),

  !anyNA(
    final_biomarker_table$In_Full_Cohort_Top20
  ),

  nrow(final_shared_genes) +
    nrow(final_training_only_genes) == 20,

  nrow(final_shared_genes) +
    nrow(full_cohort_only_genes) == 20
)

cat(
  "Perbandingan top 20 DEG berhasil dilakukan.\n"
)


## -------------------------------------------------------------
# Menyiapkan data visualisasi feature importance
final_importance_plot_data <- final_biomarker_table

# Mengatur urutan gen berdasarkan importance
final_importance_plot_data$Gene_Label <- factor(
  final_importance_plot_data$gene_name,

  levels = rev(
    final_importance_plot_data$gene_name
  )
)

# Mengelompokkan konsistensi seleksi gen
final_importance_plot_data$Stability <- ifelse(
  final_importance_plot_data$CV_Selection_Frequency == 5,
  "Konsisten pada 5 fold",
  "Terpilih kurang dari 5 fold"
)

# Membuat label nilai importance dan frekuensi CV
final_importance_plot_data$Label <- paste0(
  sprintf(
    "%.2f",
    final_importance_plot_data$MeanDecreaseGini
  ),

  " | ",

  final_importance_plot_data$CV_Selection_Frequency,

  "/5 fold"
)

# Membuat grafik feature importance
final_importance_plot <- ggplot(
  final_importance_plot_data,

  aes(
    x = MeanDecreaseGini,
    y = Gene_Label,
    fill = Stability
  )
) +

  geom_col(
    width = 0.75
  ) +

  geom_text(
    aes(label = Label),
    hjust = -0.1,
    size = 3.5
  ) +

  scale_fill_manual(
    values = c(
      "Konsisten pada 5 fold" = "#2878B5",
      "Terpilih kurang dari 5 fold" = "#A3B6C8"
    ),

    breaks = c(
      "Konsisten pada 5 fold",
      "Terpilih kurang dari 5 fold"
    )
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(0, 0.30)
    )
  ) +

  labs(
    title = "Feature Importance Random Forest",

    subtitle = paste(
      "20 kandidat gen TNBC",
      "berdasarkan Mean Decrease Gini"
    ),

    x = "Mean Decrease Gini",

    y = "Nama Gen",

    fill = "Konsistensi Seleksi",

    caption = paste(
      "Label menunjukkan nilai importance",
      "dan frekuensi seleksi pada 5 fold CV."
    )
  ) +

  theme_minimal(base_size = 12) +

  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),

    plot.subtitle = element_text(
      hjust = 0.5
    ),

    axis.text.y = element_text(
      face = "bold"
    ),

    panel.grid.major.y = element_blank(),

    panel.grid.minor = element_blank(),

    legend.position = "bottom"
  )

# Menampilkan grafik
print(final_importance_plot)

# Menyimpan grafik feature importance
ggsave(
  filename = paste0(
    "figures/machine_learning/",
    "final_rf_feature_importance.png"
  ),

  plot = final_importance_plot,
  width = 10,
  height = 9,
  dpi = 300,
  bg = "white"
)

# Memastikan file berhasil disimpan
stopifnot(
  file.exists(
    "figures/machine_learning/final_rf_feature_importance.png"
  )
)

cat(
  "Grafik feature importance berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Menampilkan kembali hasil perbandingan top 20
print(final_gene_overlap_summary)

cat(
  "Persentase kesamaan top 20:",
  full_cohort_overlap_percent,
  "%\n"
)

# Menentukan kandidat biomarker prioritas
final_priority_biomarkers <- final_biomarker_table[
  final_biomarker_table$CV_Selection_Frequency == 5 &
    final_biomarker_table$In_Full_Cohort_Top20,
  ,
  drop = FALSE
]

# Mengurutkan berdasarkan Mean Decrease Gini
final_priority_biomarkers <- final_priority_biomarkers[
  order(
    -final_priority_biomarkers$MeanDecreaseGini,
    final_priority_biomarkers$gene_id
  ),
  ,
  drop = FALSE
]

# Mengambil lima kandidat untuk pembahasan biologis
final_priority_biomarkers <- head(
  final_priority_biomarkers,
  5
)

# Mengatur ulang nomor baris
rownames(final_priority_biomarkers) <- NULL

# Menampilkan kandidat biomarker prioritas
print(
  final_priority_biomarkers[
    ,
    c(
      "Importance_Rank",
      "gene_name",
      "log2FoldChange",
      "padj",
      "MeanDecreaseAccuracy",
      "MeanDecreaseGini",
      "CV_Selection_Frequency",
      "In_Full_Cohort_Top20"
    )
  ]
)

# Memastikan kandidat memenuhi kriteria
stopifnot(
  nrow(final_priority_biomarkers) == 5,

  all(
    final_priority_biomarkers$CV_Selection_Frequency == 5
  ),

  all(
    final_priority_biomarkers$In_Full_Cohort_Top20
  ),

  all(
    final_priority_biomarkers$padj < alpha_threshold
  )
)

cat(
  "Kandidat biomarker prioritas berhasil diidentifikasi.\n"
)


## -------------------------------------------------------------
# Membuat tabel validasi kandidat biomarker
final_biomarker_validation <- data.frame(
  Pemeriksaan = c(
    "Jumlah kandidat biomarker sesuai",
    "Identitas gen sesuai fitur model",
    "Tidak terdapat duplikasi gene_id",
    "Tidak terdapat missing value",
    "Seluruh gen memenuhi kriteria adjusted p-value",
    "Seluruh gen memenuhi kriteria log2FoldChange",
    "Ranking Mean Decrease Gini sesuai",
    "Frekuensi seleksi CV valid",
    "Jumlah gen konsisten pada seluruh fold sesuai",
    "Perbandingan top 20 seluruh kohort sesuai",
    "Jumlah kandidat prioritas sesuai",
    "Grafik feature importance tersedia"
  ),

  Valid = c(
    nrow(final_biomarker_table) == 20,

    setequal(
      final_biomarker_table$gene_id,
      final_model_gene_ids
    ),

    anyDuplicated(
      final_biomarker_table$gene_id
    ) == 0,

    !anyNA(final_biomarker_table),

    all(
      final_biomarker_table$padj <
        alpha_threshold
    ),

    all(
      abs(final_biomarker_table$log2FoldChange) >=
        lfc_threshold
    ),

    all(
      diff(final_biomarker_table$MeanDecreaseGini) <= 0
    ),

    all(
      final_biomarker_table$CV_Selection_Frequency >= 0 &
        final_biomarker_table$CV_Selection_Frequency <= 5
    ),

    sum(
      final_biomarker_table$CV_Selection_Frequency == 5
    ) == 13,

    sum(
      final_biomarker_table$In_Full_Cohort_Top20
    ) == 19,

    nrow(final_priority_biomarkers) == 5,

    file.exists(
      "figures/machine_learning/final_rf_feature_importance.png"
    )
  )
)

# Menampilkan hasil validasi
print(final_biomarker_validation)

# Memastikan seluruh pemeriksaan valid
stopifnot(
  all(final_biomarker_validation$Valid)
)

# Menampilkan ringkasan
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(final_biomarker_validation$Valid),
  "dari",
  nrow(final_biomarker_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Menyimpan tabel seluruh kandidat biomarker
write.csv(
  final_biomarker_table,
  "results/machine_learning/final_biomarker_table.csv",
  row.names = FALSE
)

# Menyimpan feature importance Random Forest
write.csv(
  final_rf_importance,
  "results/machine_learning/final_rf_importance.csv",
  row.names = FALSE
)

# Menyimpan hasil konsistensi seleksi gen
write.csv(
  final_gene_stability,
  "results/machine_learning/final_gene_stability.csv",
  row.names = FALSE
)

# Menyimpan ringkasan kesamaan gen
write.csv(
  final_gene_overlap_summary,
  "results/machine_learning/final_gene_overlap_summary.csv",
  row.names = FALSE
)

# Menyimpan kandidat biomarker prioritas
write.csv(
  final_priority_biomarkers,
  "results/machine_learning/final_priority_biomarkers.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi
write.csv(
  final_biomarker_validation,
  "results/machine_learning/final_biomarker_validation.csv",
  row.names = FALSE
)

# Membentuk checkpoint kandidat biomarker
final_biomarker_bundle <- list(
  importance_matrix = final_rf_importance_matrix,
  importance_table = final_rf_importance,

  biomarker_table = final_biomarker_table,
  priority_biomarkers = final_priority_biomarkers,

  cv_gene_membership = final_gene_cv_membership,
  gene_stability = final_gene_stability,
  stable_genes = final_stable_genes,

  full_cohort_top20_path = full_cohort_top20_path,
  full_cohort_top20 = full_cohort_top20,

  shared_genes = final_shared_genes,
  training_only_genes = final_training_only_genes,
  full_cohort_only_genes = full_cohort_only_genes,

  overlap_summary = final_gene_overlap_summary,
  overlap_percent = full_cohort_overlap_percent,

  importance_plot_data = final_importance_plot_data,

  validation = final_biomarker_validation
)

# Menyimpan checkpoint RDS
saveRDS(
  final_biomarker_bundle,
  "processed_data/machine_learning/final_biomarker_bundle.rds"
)

cat(
  "Seluruh hasil identifikasi kandidat biomarker berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Menentukan daftar file keluaran
final_biomarker_output_files <- c(
  "figures/machine_learning/final_rf_feature_importance.png",

  "results/machine_learning/final_biomarker_table.csv",
  "results/machine_learning/final_rf_importance.csv",
  "results/machine_learning/final_gene_stability.csv",
  "results/machine_learning/final_gene_overlap_summary.csv",
  "results/machine_learning/final_priority_biomarkers.csv",
  "results/machine_learning/final_biomarker_validation.csv",

  "processed_data/machine_learning/final_biomarker_bundle.rds"
)

# Memeriksa ketersediaan dan ukuran file
final_biomarker_output_validation <- data.frame(
  File = final_biomarker_output_files,

  Tersedia = file.exists(
    final_biomarker_output_files
  ),

  Ukuran_KB = round(
    file.info(final_biomarker_output_files)$size / 1024,
    2
  )
)

print(final_biomarker_output_validation)

# Memvalidasi isi checkpoint RDS
final_biomarker_bundle_valid <- identical(
  readRDS(
    "processed_data/machine_learning/final_biomarker_bundle.rds"
  ),
  final_biomarker_bundle
)

# Memastikan seluruh file berhasil disimpan
stopifnot(
  all(final_biomarker_output_validation$Tersedia),

  all(file.info(final_biomarker_output_files)$size > 0),

  final_biomarker_bundle_valid
)

# Menampilkan ringkasan penyimpanan
cat(
  "Jumlah file yang tersedia:",
  sum(final_biomarker_output_validation$Tersedia),
  "dari",
  nrow(final_biomarker_output_validation),
  "file.\n"
)

cat(
  "Validasi isi checkpoint RDS:",
  final_biomarker_bundle_valid,
  "\n"
)

cat(
  "Seluruh hasil kandidat biomarker berhasil disimpan dan divalidasi.\n"
)


## -------------------------------------------------------------
# Memastikan hasil prediksi final tersedia
stopifnot(
  nrow(final_test_predictions) == 48,

  all(
    c(
      "sample_id",
      "patient_id",
      "workflow_group",
      "Actual",
      "RF_Probability_TNBC",
      "RF_Predicted",
      "SVM_Probability_TNBC",
      "SVM_Predicted"
    ) %in% colnames(final_test_predictions)
  )
)

# Memeriksa distribusi workflow testing
table(final_test_predictions$workflow_group)

table(
  final_test_predictions$Actual,
  final_test_predictions$workflow_group
)

# Mengambil subset testing Workflow_1
workflow1_test_predictions <- final_test_predictions[
  final_test_predictions$workflow_group ==
    "Workflow_1",
  ,
  drop = FALSE
]

# Mengambil sampel Workflow_2
workflow2_test_predictions <- final_test_predictions[
  final_test_predictions$workflow_group ==
    "Workflow_2",
  ,
  drop = FALSE
]

# Memeriksa dimensi subset Workflow_1
dim(workflow1_test_predictions)

# Memeriksa distribusi kelas aktual
table(workflow1_test_predictions$Actual)

# Menampilkan sampel Workflow_2
print(workflow2_test_predictions)

# Memvalidasi subset testing
stopifnot(
  nrow(workflow1_test_predictions) == 47,

  nrow(workflow2_test_predictions) == 1,

  sum(
    workflow1_test_predictions$Actual == "Normal"
  ) == 20,

  sum(
    workflow1_test_predictions$Actual == "TNBC"
  ) == 27,

  all(
    workflow1_test_predictions$workflow_group ==
      "Workflow_1"
  ),

  anyDuplicated(
    workflow1_test_predictions$patient_id
  ) == 0,

  length(intersect(
    workflow1_test_predictions$sample_id,
    train_ids
  )) == 0,

  !anyNA(workflow1_test_predictions)
)

cat(
  "Subset testing Workflow_1 berhasil disiapkan.\n"
)


## -------------------------------------------------------------
# Membuat fungsi evaluasi subset testing
evaluate_workflow_subset <- function(
  actual,
  probability,
  predicted,
  model_name
) {

  # Mengatur kelas aktual dan prediksi
  actual <- factor(
    actual,
    levels = c("Normal", "TNBC")
  )

  predicted <- factor(
    predicted,
    levels = c("Normal", "TNBC")
  )

  # Memvalidasi input evaluasi
  stopifnot(
    length(actual) == length(predicted),
    length(actual) == length(probability),

    !anyNA(actual),
    !anyNA(predicted),

    all(is.finite(probability)),
    all(probability >= 0 & probability <= 1),

    identical(
      as.character(predicted),
      unname(ifelse(
        probability >= classification_threshold,
        "TNBC",
        "Normal"
      ))
    )
  )

  # Menghitung confusion matrix
  cm <- caret::confusionMatrix(
    data = predicted,
    reference = actual,
    positive = "TNBC",
    mode = "everything"
  )

  # Mengambil komponen confusion matrix
  tn <- as.numeric(
    cm$table["Normal", "Normal"]
  )

  fp <- as.numeric(
    cm$table["TNBC", "Normal"]
  )

  fn <- as.numeric(
    cm$table["Normal", "TNBC"]
  )

  tp <- as.numeric(
    cm$table["TNBC", "TNBC"]
  )

  # Membentuk objek ROC
  roc_object <- pROC::roc(
    response = actual,
    predictor = probability,
    levels = c("Normal", "TNBC"),
    direction = "<",
    quiet = TRUE
  )

  # Menghitung AUC
  auc_value <- as.numeric(
    pROC::auc(roc_object)
  )

  # Membentuk tabel hasil evaluasi
  metrics <- data.frame(
    Model = model_name,

    Dataset = "Workflow_1",

    Jumlah_Testing = length(actual),

    TP = tp,
    TN = tn,
    FP = fp,
    FN = fn,

    Accuracy = unname(
      cm$overall["Accuracy"]
    ),

    Precision = unname(
      cm$byClass["Precision"]
    ),

    Recall = unname(
      cm$byClass["Recall"]
    ),

    Specificity = unname(
      cm$byClass["Specificity"]
    ),

    F1_Score = unname(
      cm$byClass["F1"]
    ),

    AUC_Testing = auc_value
  )

  # Mengembalikan hasil evaluasi
  list(
    confusion_matrix = cm,
    roc = roc_object,
    metrics = metrics
  )
}

# Evaluasi Random Forest pada Workflow_1
workflow1_rf_result <- evaluate_workflow_subset(
  actual = workflow1_test_predictions$Actual,

  probability =
    workflow1_test_predictions$RF_Probability_TNBC,

  predicted =
    workflow1_test_predictions$RF_Predicted,

  model_name = "Random Forest"
)

# Evaluasi SVM pada Workflow_1
workflow1_svm_result <- evaluate_workflow_subset(
  actual = workflow1_test_predictions$Actual,

  probability =
    workflow1_test_predictions$SVM_Probability_TNBC,

  predicted =
    workflow1_test_predictions$SVM_Predicted,

  model_name = "Support Vector Machine"
)

# Menampilkan confusion matrix kedua model
print(workflow1_rf_result$confusion_matrix)
print(workflow1_svm_result$confusion_matrix)

# Menggabungkan hasil evaluasi kedua model
workflow1_model_metrics <- rbind(
  workflow1_rf_result$metrics,
  workflow1_svm_result$metrics
)

# Menampilkan hasil evaluasi
print(workflow1_model_metrics)

# Memvalidasi hasil evaluasi
stopifnot(
  nrow(workflow1_model_metrics) == 2,

  all(workflow1_model_metrics$Jumlah_Testing == 47),

  all(
    workflow1_model_metrics$TP +
    workflow1_model_metrics$FN == 27
  ),

  all(
    workflow1_model_metrics$TN +
    workflow1_model_metrics$FP == 20
  ),

  all(
    workflow1_model_metrics$AUC_Testing >= 0 &
    workflow1_model_metrics$AUC_Testing <= 1
  ),

  !anyNA(workflow1_model_metrics)
)

cat(
  "Evaluasi kedua model pada Workflow_1 berhasil dilakukan.\n"
)


## -------------------------------------------------------------
# Menentukan metrik yang dibandingkan
workflow_metric_columns <- c(
  "Accuracy",
  "Precision",
  "Recall",
  "Specificity",
  "F1_Score",
  "AUC_Testing"
)

# Membentuk tabel evaluasi seluruh workflow
all_workflow_metrics <- final_model_metrics[
  ,
  c("Model", workflow_metric_columns)
]

all_workflow_metrics$Dataset <-
  "Seluruh Workflow"

all_workflow_metrics$Jumlah_Testing <- 48

# Mengatur urutan kolom
all_workflow_metrics <- all_workflow_metrics[
  ,
  c(
    "Model",
    "Dataset",
    "Jumlah_Testing",
    workflow_metric_columns
  )
]

# Membentuk tabel evaluasi Workflow_1
workflow1_comparison_metrics <- workflow1_model_metrics[
  ,
  colnames(all_workflow_metrics)
]

# Menggabungkan hasil evaluasi
final_workflow_comparison <- rbind(
  all_workflow_metrics,
  workflow1_comparison_metrics
)

# Menampilkan hasil perbandingan
print(final_workflow_comparison)

# Memastikan urutan model sama
stopifnot(
  identical(
    all_workflow_metrics$Model,
    workflow1_comparison_metrics$Model
  )
)

# Menghitung perubahan metrik
final_workflow_difference <- data.frame(
  Model = all_workflow_metrics$Model,

  workflow1_comparison_metrics[
    ,
    workflow_metric_columns
  ] -
  all_workflow_metrics[
    ,
    workflow_metric_columns
  ],

  row.names = NULL
)

# Menampilkan perubahan metrik
print(final_workflow_difference)

# Mengubah perubahan menjadi poin persentase
final_workflow_difference_percent <-
  final_workflow_difference

final_workflow_difference_percent[, -1] <-
  round(
    final_workflow_difference[, -1] * 100,
    6
  )

# Menampilkan perubahan dalam poin persentase
print(final_workflow_difference_percent)

# Memvalidasi tabel perbandingan
stopifnot(
  nrow(final_workflow_comparison) == 4,

  nrow(final_workflow_difference) == 2,

  !anyNA(final_workflow_comparison),

  !anyNA(final_workflow_difference)
)

cat(
  "Perbandingan performa berdasarkan workflow berhasil dilakukan.\n"
)


## -------------------------------------------------------------
# Membentuk tabel validasi analisis sensitivitas
final_workflow_validation <- data.frame(
  Pemeriksaan = c(
    "Jumlah sampel testing utama tetap sesuai",
    "Jumlah subset Workflow_1 sesuai",
    "Jumlah sampel Workflow_2 sesuai",
    "Distribusi kelas Workflow_1 sesuai",
    "Tidak terdapat tumpang tindih dengan training",
    "Sampel Workflow_2 diprediksi benar",
    "Jumlah sampel confusion matrix sesuai",
    "Seluruh metrik berada pada rentang valid",
    "Perubahan metrik sesuai",
    "Tidak terdapat missing value"
  ),

  Valid = c(
    nrow(final_test_predictions) == 48,

    nrow(workflow1_test_predictions) == 47,

    nrow(workflow2_test_predictions) == 1,

    sum(
      workflow1_test_predictions$Actual == "Normal"
    ) == 20 &&
      sum(
        workflow1_test_predictions$Actual == "TNBC"
      ) == 27,

    length(intersect(
      workflow1_test_predictions$sample_id,
      train_ids
    )) == 0,

    all(
      workflow2_test_predictions$RF_Predicted ==
        workflow2_test_predictions$Actual
    ) &&
      all(
        workflow2_test_predictions$SVM_Predicted ==
          workflow2_test_predictions$Actual
      ),

    all(
      rowSums(
        workflow1_model_metrics[
          ,
          c("TP", "TN", "FP", "FN")
        ]
      ) == 47
    ),

    all(is.finite(
      as.matrix(
        final_workflow_comparison[
          ,
          workflow_metric_columns
        ]
      )
    )) &&
      all(
        as.matrix(
          final_workflow_comparison[
            ,
            workflow_metric_columns
          ]
        ) >= 0
      ) &&
      all(
        as.matrix(
          final_workflow_comparison[
            ,
            workflow_metric_columns
          ]
        ) <= 1
      ),

    isTRUE(all.equal(
      final_workflow_difference[
        ,
        workflow_metric_columns
      ],

      workflow1_comparison_metrics[
        ,
        workflow_metric_columns
      ] -
        all_workflow_metrics[
          ,
          workflow_metric_columns
        ]
    )),

    !anyNA(final_workflow_comparison) &&
      !anyNA(final_workflow_difference)
  )
)

# Menampilkan hasil validasi
print(final_workflow_validation)

# Memastikan seluruh pemeriksaan valid
stopifnot(
  all(final_workflow_validation$Valid)
)

# Menampilkan ringkasan validasi
cat(
  "Jumlah pemeriksaan yang valid:",
  sum(final_workflow_validation$Valid),
  "dari",
  nrow(final_workflow_validation),
  "pemeriksaan.\n"
)


## -------------------------------------------------------------
# Menyimpan metrik evaluasi Workflow_1
write.csv(
  workflow1_model_metrics,
  "results/machine_learning/workflow1_model_metrics.csv",
  row.names = FALSE
)

# Menyimpan tabel perbandingan performa
write.csv(
  final_workflow_comparison,
  "results/machine_learning/final_workflow_comparison.csv",
  row.names = FALSE
)

# Menyimpan perubahan metrik dalam desimal
write.csv(
  final_workflow_difference,
  "results/machine_learning/final_workflow_difference.csv",
  row.names = FALSE
)

# Menyimpan perubahan dalam poin persentase
write.csv(
  final_workflow_difference_percent,
  "results/machine_learning/final_workflow_difference_percent.csv",
  row.names = FALSE
)

# Menyimpan informasi sampel Workflow_2
write.csv(
  workflow2_test_predictions,
  "results/machine_learning/workflow2_test_predictions.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi
write.csv(
  final_workflow_validation,
  "results/machine_learning/final_workflow_validation.csv",
  row.names = FALSE
)

# Membentuk checkpoint analisis sensitivitas
final_workflow_bundle <- list(
  workflow1_predictions =
    workflow1_test_predictions,

  workflow2_predictions =
    workflow2_test_predictions,

  workflow1_rf_result =
    workflow1_rf_result,

  workflow1_svm_result =
    workflow1_svm_result,

  workflow1_model_metrics =
    workflow1_model_metrics,

  comparison =
    final_workflow_comparison,

  difference =
    final_workflow_difference,

  difference_percent =
    final_workflow_difference_percent,

  validation =
    final_workflow_validation,

  positive_class = positive_class,

  classification_threshold =
    classification_threshold,

  retraining_performed = FALSE
)

# Menyimpan checkpoint RDS
saveRDS(
  final_workflow_bundle,
  "processed_data/machine_learning/final_workflow_bundle.rds"
)

cat(
  "Seluruh hasil analisis sensitivitas berhasil disimpan.\n"
)


## -------------------------------------------------------------
# Menentukan daftar file keluaran
final_workflow_output_files <- c(
  "results/machine_learning/workflow1_model_metrics.csv",
  "results/machine_learning/final_workflow_comparison.csv",
  "results/machine_learning/final_workflow_difference.csv",
  "results/machine_learning/final_workflow_difference_percent.csv",
  "results/machine_learning/workflow2_test_predictions.csv",
  "results/machine_learning/final_workflow_validation.csv",
  "processed_data/machine_learning/final_workflow_bundle.rds"
)

# Memeriksa ketersediaan dan ukuran file
final_workflow_output_validation <- data.frame(
  File = final_workflow_output_files,

  Tersedia = file.exists(
    final_workflow_output_files
  ),

  Ukuran_KB = round(
    file.info(
      final_workflow_output_files
    )$size / 1024,
    2
  )
)

# Menampilkan hasil pemeriksaan
print(final_workflow_output_validation)

# Memvalidasi isi checkpoint RDS
final_workflow_bundle_valid <- identical(
  readRDS(
    "processed_data/machine_learning/final_workflow_bundle.rds"
  ),
  final_workflow_bundle
)

# Memastikan seluruh file berhasil disimpan
stopifnot(
  all(final_workflow_output_validation$Tersedia),

  all(
    file.info(final_workflow_output_files)$size > 0
  ),

  final_workflow_bundle_valid
)

# Menampilkan ringkasan validasi
cat(
  "Jumlah file yang tersedia:",
  sum(final_workflow_output_validation$Tersedia),
  "dari",
  nrow(final_workflow_output_validation),
  "file.\n"
)

cat(
  "Validasi isi checkpoint RDS:",
  final_workflow_bundle_valid,
  "\n"
)

cat(
  "Seluruh hasil analisis sensitivitas berhasil disimpan dan divalidasi.\n"
)

