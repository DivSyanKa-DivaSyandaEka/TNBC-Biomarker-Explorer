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
# Menentukan daftar file utama
handover_required_files <- c(

  # Model dan preprocessing
  "processed_data/machine_learning/final_rf_model.rds",
  "processed_data/machine_learning/final_svm_model.rds",
  "processed_data/machine_learning/final_preprocessing.rds",

  # Hasil prediksi dan evaluasi
  "processed_data/machine_learning/final_test_bundle.rds",
  "processed_data/machine_learning/final_evaluation_bundle.rds",
  "processed_data/machine_learning/final_statistical_bundle.rds",

  # Kandidat biomarker dan sensitivitas
  "processed_data/machine_learning/final_biomarker_bundle.rds",
  "processed_data/machine_learning/final_workflow_bundle.rds",

  # Tabel hasil utama
  "results/machine_learning/final_model_metrics.csv",
  "results/machine_learning/final_test_predictions.csv",
  "results/machine_learning/final_biomarker_table.csv",
  "results/machine_learning/final_priority_biomarkers.csv",
  "results/machine_learning/final_workflow_comparison.csv",

  # Visualisasi utama
  "figures/machine_learning/final_roc_comparison.png",
  "figures/machine_learning/final_confusion_matrix.png",
  "figures/machine_learning/final_model_performance.png",
  "figures/machine_learning/final_rf_feature_importance.png"
)

# Memeriksa ketersediaan dan ukuran file
handover_file_validation <- data.frame(
  File = handover_required_files,

  Tersedia = file.exists(
    handover_required_files
  ),

  Ukuran_KB = round(
    file.info(handover_required_files)$size / 1024,
    2
  )
)

# Menampilkan hasil pemeriksaan
print(handover_file_validation)

# Memastikan seluruh file tersedia dan tidak kosong
stopifnot(
  all(handover_file_validation$Tersedia),

  all(
    file.info(handover_required_files)$size > 0
  )
)

# Menampilkan ringkasan pemeriksaan
cat(
  "Jumlah file yang tersedia:",
  sum(handover_file_validation$Tersedia),
  "dari",
  nrow(handover_file_validation),
  "file.\n"
)

cat(
  "Seluruh file utama siap digunakan untuk serah terima.\n"
)


## -------------------------------------------------------------
# Memuat package yang diperlukan
library(randomForest)
library(e1071)

# Menentukan direktori penyimpanan
ml_path <- "processed_data/machine_learning"

# Memuat model final
handover_rf_model <- readRDS(
  file.path(ml_path, "final_rf_model.rds")
)

handover_svm_model <- readRDS(
  file.path(ml_path, "final_svm_model.rds")
)

# Memuat parameter preprocessing
handover_preprocessing <- readRDS(
  file.path(ml_path, "final_preprocessing.rds")
)

# Memuat hasil testing
handover_test <- readRDS(
  file.path(ml_path, "final_test_bundle.rds")
)

# Memuat hasil evaluasi
handover_evaluation <- readRDS(
  file.path(ml_path, "final_evaluation_bundle.rds")
)

# Memuat hasil validasi statistik
handover_statistical <- readRDS(
  file.path(ml_path, "final_statistical_bundle.rds")
)

# Memuat kandidat biomarker
handover_biomarker <- readRDS(
  file.path(ml_path, "final_biomarker_bundle.rds")
)

# Memuat hasil analisis sensitivitas
handover_workflow <- readRDS(
  file.path(ml_path, "final_workflow_bundle.rds")
)

# Memeriksa kelas model
class(handover_rf_model)
class(handover_svm_model)

# Memeriksa jumlah fitur
length(handover_preprocessing$model_gene_ids)

# Memeriksa dimensi tabel hasil utama
dim(handover_evaluation$model_metrics)
dim(handover_biomarker$biomarker_table)
dim(handover_biomarker$priority_biomarkers)

# Validasi objek utama
stopifnot(
  inherits(handover_rf_model, "randomForest"),
  inherits(handover_svm_model, "svm"),

  length(
    handover_preprocessing$model_gene_ids
  ) == 20,

  nrow(handover_evaluation$model_metrics) == 2,

  nrow(handover_biomarker$biomarker_table) == 20,

  nrow(handover_biomarker$priority_biomarkers) == 5
)

cat("Seluruh objek utama berhasil dimuat kembali.\n")


## -------------------------------------------------------------
# Membentuk model bundle
ml_bundle <- list(

  # Identitas penelitian
  dataset = "TCGA-BRCA",
  classification = "TNBC vs Normal",

  # Model final
  rf_model = handover_rf_model,
  svm_model = handover_svm_model,

  # Parameter preprocessing
  preprocessing = handover_preprocessing,

  # Identitas dan urutan fitur
  model_gene_ids =
    handover_preprocessing$model_gene_ids,

  # Konfigurasi klasifikasi
  class_levels =
    handover_preprocessing$class_levels,

  positive_class =
    handover_preprocessing$positive_class,

  classification_threshold =
    handover_preprocessing$classification_threshold,

  random_seed =
    handover_preprocessing$random_seed
)

# Menyimpan model bundle
saveRDS(
  ml_bundle,
  "processed_data/ml_bundle.rds"
)

# Menampilkan komponen bundle
names(ml_bundle)

cat("Model bundle berhasil disimpan.\n")


## -------------------------------------------------------------
# Membentuk results bundle untuk R Shiny
ml_results <- list(

  # Identitas penelitian
  dataset = "TCGA-BRCA",
  classification = "TNBC vs Normal",

  # Hasil evaluasi model
  model_metrics =
    handover_evaluation$model_metrics,

  model_metrics_percent =
    handover_evaluation$model_metrics_percent,

  confusion_summary =
    handover_evaluation$confusion_summary,

  # Data visualisasi
  roc_points =
    handover_statistical$roc_points,

  confusion_matrix_data =
    handover_statistical$confusion_matrix_data,

  metrics_plot_data =
    handover_statistical$metrics_plot_data,

  # Hasil validasi statistik
  auc_ci_summary =
    handover_statistical$auc_ci_summary,

  delong_summary =
    handover_statistical$delong_summary,

  # Kandidat biomarker
  feature_importance =
    handover_biomarker$importance_table,

  biomarker_table =
    handover_biomarker$biomarker_table,

  priority_biomarkers =
    handover_biomarker$priority_biomarkers,

  gene_stability =
    handover_biomarker$gene_stability,

  gene_overlap_summary =
    handover_biomarker$overlap_summary,

  gene_overlap_percent =
    handover_biomarker$overlap_percent,

  # Analisis sensitivitas
  workflow_comparison =
    handover_workflow$comparison,

  workflow_difference_percent =
    handover_workflow$difference_percent
)

# Memastikan tidak terdapat komponen kosong
stopifnot(
  !any(vapply(ml_results, is.null, logical(1)))
)

# Menyimpan results bundle
saveRDS(
  ml_results,
  "processed_data/ml_results.rds"
)

# Menampilkan komponen bundle
names(ml_results)

cat("Results bundle berhasil disimpan.\n")


## -------------------------------------------------------------
# Menentukan file keluaran
bundle_files <- c(
  "processed_data/ml_bundle.rds",
  "processed_data/ml_results.rds"
)

# Memeriksa ketersediaan dan ukuran file
bundle_file_validation <- data.frame(
  File = bundle_files,
  Tersedia = file.exists(bundle_files),

  Ukuran_KB = round(
    file.info(bundle_files)$size / 1024,
    2
  )
)

print(bundle_file_validation)

# Membaca kembali file bundle
ml_bundle_check <- readRDS(bundle_files[1])
ml_results_check <- readRDS(bundle_files[2])

# Validasi isi file
bundle_content_validation <- data.frame(
  Pemeriksaan = c(
    "Model bundle berhasil dibaca",
    "Results bundle berhasil dibaca",
    "Model Random Forest tersedia",
    "Model SVM tersedia",
    "Jumlah fitur sesuai",
    "Metrik kedua model tersedia",
    "Data kurva ROC tersedia",
    "Jumlah kandidat biomarker sesuai",
    "Jumlah kandidat prioritas sesuai",
    "Hasil analisis sensitivitas tersedia"
  ),

  Valid = c(
    identical(ml_bundle_check, ml_bundle),

    identical(ml_results_check, ml_results),

    inherits(
      ml_bundle_check$rf_model,
      "randomForest"
    ),

    inherits(
      ml_bundle_check$svm_model,
      "svm"
    ),

    length(ml_bundle_check$model_gene_ids) == 20,

    nrow(ml_results_check$model_metrics) == 2,

    nrow(ml_results_check$roc_points) > 0,

    nrow(ml_results_check$biomarker_table) == 20,

    nrow(ml_results_check$priority_biomarkers) == 5,

    nrow(ml_results_check$workflow_comparison) == 4
  )
)

print(bundle_content_validation)

# Memastikan seluruh pemeriksaan berhasil
stopifnot(
  all(bundle_file_validation$Tersedia),
  all(file.info(bundle_files)$size > 0),
  all(bundle_content_validation$Valid)
)

cat(
  "Jumlah file yang tersedia:",
  sum(bundle_file_validation$Tersedia),
  "dari",
  nrow(bundle_file_validation),
  "file.\n"
)

cat(
  "Jumlah pemeriksaan yang valid:",
  sum(bundle_content_validation$Valid),
  "dari",
  nrow(bundle_content_validation),
  "pemeriksaan.\n"
)

cat("Kedua bundle berhasil disimpan dan divalidasi.\n")


## -------------------------------------------------------------
# Memuat kembali model dan data testing
handover_model_check <- readRDS(
  "processed_data/ml_bundle.rds"
)

handover_test_check <- readRDS(
  "processed_data/machine_learning/final_test_bundle.rds"
)

# Mengambil matriks fitur testing
x_rf_check <- handover_test_check$x_test_rf
x_svm_check <- handover_test_check$x_test_svm

# Memastikan urutan fitur sesuai model
stopifnot(
  identical(
    colnames(x_rf_check),
    handover_model_check$model_gene_ids
  ),

  identical(
    colnames(x_svm_check),
    handover_model_check$model_gene_ids
  )
)

# Prediksi ulang Random Forest
rf_probability_check <- predict(
  handover_model_check$rf_model,
  newdata = x_rf_check,
  type = "prob"
)[, "TNBC"]

# Prediksi ulang SVM
svm_prediction_check <- predict(
  handover_model_check$svm_model,
  newdata = x_svm_check,
  probability = TRUE
)

svm_probability_check <- attr(
  svm_prediction_check,
  "probabilities"
)[, "TNBC"]

# Menggunakan threshold klasifikasi yang sama
threshold_check <-
  handover_model_check$classification_threshold

rf_label_check <- ifelse(
  rf_probability_check >= threshold_check,
  "TNBC",
  "Normal"
)

svm_label_check <- ifelse(
  svm_probability_check >= threshold_check,
  "TNBC",
  "Normal"
)

# Mengambil hasil prediksi sebelumnya
original_predictions <-
  handover_test_check$test_predictions

# Memvalidasi kesesuaian prediksi
handover_prediction_validation <- data.frame(
  Pemeriksaan = c(
    "Jumlah sampel testing RF sesuai",
    "Jumlah sampel testing SVM sesuai",
    "Probabilitas RF sesuai",
    "Probabilitas SVM sesuai",
    "Label prediksi RF identik",
    "Label prediksi SVM identik"
  ),

  Valid = c(
    nrow(x_rf_check) == 48,

    nrow(x_svm_check) == 48,

    isTRUE(all.equal(
      as.numeric(rf_probability_check),
      as.numeric(original_predictions$RF_Probability_TNBC),
      tolerance = 1e-8
    )),

    isTRUE(all.equal(
      as.numeric(svm_probability_check),
      as.numeric(original_predictions$SVM_Probability_TNBC),
      tolerance = 1e-8
    )),

    identical(
      as.character(rf_label_check),
      as.character(original_predictions$RF_Predicted)
    ),

    identical(
      as.character(svm_label_check),
      as.character(original_predictions$SVM_Predicted)
    )
  )
)

print(handover_prediction_validation)

stopifnot(
  all(handover_prediction_validation$Valid)
)

cat(
  "Jumlah pemeriksaan yang valid:",
  sum(handover_prediction_validation$Valid),
  "dari",
  nrow(handover_prediction_validation),
  "pemeriksaan.\n"
)

cat("Pengujian prediksi ulang berhasil dilakukan.\n")


## -------------------------------------------------------------
# Menyimpan hasil pemeriksaan file
write.csv(
  handover_file_validation,
  "results/machine_learning/handover_file_validation.csv",
  row.names = FALSE
)

# Menyimpan hasil validasi bundle
write.csv(
  bundle_content_validation,
  "results/machine_learning/bundle_content_validation.csv",
  row.names = FALSE
)

# Menyimpan hasil pengujian prediksi
write.csv(
  handover_prediction_validation,
  "results/machine_learning/handover_prediction_validation.csv",
  row.names = FALSE
)

# Menyimpan informasi sesi R
writeLines(
  capture.output(sessionInfo()),
  "results/machine_learning/session_info.txt"
)

# Memeriksa versi package utama
ml_packages <- c(
  "DESeq2",
  "randomForest",
  "e1071",
  "caret",
  "pROC",
  "ggplot2",
  "rmarkdown",
  "knitr"
)

ml_package_versions <- data.frame(
  Package = ml_packages,

  Version = vapply(
    ml_packages,
    function(pkg) {
      if (requireNamespace(pkg, quietly = TRUE)) {
        as.character(packageVersion(pkg))
      } else {
        "Not installed"
      }
    },
    character(1)
  )
)

print(ml_package_versions)

# Menyimpan informasi versi package
write.csv(
  ml_package_versions,
  "results/machine_learning/package_versions.csv",
  row.names = FALSE
)

# Memeriksa file dokumentasi
documentation_files <- c(
  "results/machine_learning/handover_file_validation.csv",
  "results/machine_learning/bundle_content_validation.csv",
  "results/machine_learning/handover_prediction_validation.csv",
  "results/machine_learning/session_info.txt",
  "results/machine_learning/package_versions.csv"
)

documentation_validation <- data.frame(
  File = documentation_files,
  Tersedia = file.exists(documentation_files),
  Ukuran_KB = round(
    file.info(documentation_files)$size / 1024,
    2
  )
)

print(documentation_validation)

stopifnot(
  all(documentation_validation$Tersedia),
  all(file.info(documentation_files)$size > 0)
)

cat(
  "Jumlah file dokumentasi yang tersedia:",
  sum(documentation_validation$Tersedia),
  "dari",
  nrow(documentation_validation),
  "file.\n"
)

cat("Dokumentasi hasil penelitian berhasil disimpan.\n")

