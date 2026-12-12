# TNBC Biomarker Explorer: Analisis Ekspresi Gen dan Identifikasi Kandidat Biomarker Triple-Negative Breast Cancer Menggunakan DESeq2, Random Forest, dan Support Vector Machine

Proyek Ujian Akhir Semester (UAS) Bioinformatika  
S1 Sains Data — Kelompok 1  
Fakultas Matematika dan Ilmu Pengetahuan Alam  
Universitas Negeri Surabaya  
Tahun Akademik 2026/2027

## Anggota Kelompok

| Nama | NIM | GitHub |
|---|---|---|
| Diva Cahya Fatikhah | 23031554206 | [@divacahya21](https://github.com/divacahya21) |
| Rosdiana Vivia Syandana | 23031554171 | [@vviasyanda](https://github.com/vviasyanda) |
| Eka Arinda Wulandari | 23031554185 | [@ekaarinda](https://github.com/ekaarinda) |

## Akses Aplikasi

Aplikasi TNBC Biomarker Explorer dapat diakses secara daring melalui shinyapps.io tanpa memerlukan instalasi R maupun RStudio.

**Live Application:**  
https://vviasyanda.shinyapps.io/tnbc-biomarker-explorer/

**GitHub Repository:**  
https://github.com/DivSyanKa-DivaSyandaEka/TNBC-Biomarker-Explorer

## Deskripsi Proyek

Proyek ini bertujuan menganalisis karakteristik ekspresi gen pada Triple-Negative Breast Cancer (TNBC) dibandingkan dengan jaringan payudara normal menggunakan pendekatan bioinformatika, statistika, dan machine learning.

TNBC merupakan subtipe kanker payudara yang ditandai dengan status negatif terhadap reseptor estrogen (ER), reseptor progesteron (PR), dan HER2 berdasarkan kriteria klasifikasi klinis.

Data transkriptomik diperoleh dari proyek The Cancer Genome Atlas Breast Invasive Carcinoma (TCGA-BRCA) melalui National Cancer Institute Genomic Data Commons (NCI GDC).

Analisis dilakukan menggunakan DESeq2 dengan pendekatan distribusi Binomial Negatif, pengujian Wald, dan koreksi False Discovery Rate (FDR). Eksplorasi pola ekspresi gen dilakukan melalui Principal Component Analysis (PCA), Volcano Plot, dan Clustered Heatmap.

Random Forest dan Support Vector Machine digunakan untuk membandingkan performa klasifikasi sampel TNBC dan normal. Identifikasi kandidat biomarker dilakukan berdasarkan feature importance dan stabilitas seleksi gen selama cross-validation.

Hasil penelitian diintegrasikan ke dalam aplikasi web interaktif berbasis R Shiny yang terdiri atas sembilan halaman utama. Proses komputasi berat dipisahkan dari aplikasi dan hasilnya disimpan dalam format RDS terkompresi untuk mendukung efisiensi komputasi dan mengurangi risiko timeout pada server.

Proyek dikembangkan dengan memperhatikan prinsip Sains Terbuka, reprodusibilitas penelitian, Sustainable Development Goals (SDGs), dan Edu-Technoecopreneurship.

## Tujuan Proyek

- Mengimplementasikan alur kerja analisis transkriptomik menggunakan dataset publik TCGA-BRCA.
- Melakukan preprocessing dan quality control terhadap data ekspresi gen.
- Mengidentifikasi Differentially Expressed Genes (DEGs) antara sampel TNBC dan normal menggunakan DESeq2.
- Mengeksplorasi pola variasi ekspresi gen melalui PCA, Volcano Plot, dan Clustered Heatmap.
- Membandingkan performa Random Forest dan Support Vector Machine menggunakan metrik klasifikasi dan ROC-AUC.
- Mengidentifikasi kandidat biomarker potensial berdasarkan feature importance dan stabilitas seleksi gen.
- Mengembangkan aplikasi R Shiny dengan kontrol analisis reaktif dan visualisasi interaktif.
- Mendukung penerapan prinsip Sains Terbuka dan reprodusibilitas penelitian bioinformatika.

## Rumusan Masalah

1. Bagaimana karakteristik data ekspresi gen pada sampel TNBC dan jaringan payudara normal dalam dataset TCGA-BRCA?
2. Gen apa saja yang mengalami perubahan ekspresi secara signifikan antara sampel TNBC dan normal?
3. Bagaimana pola variasi dan pengelompokan sampel berdasarkan profil ekspresi gen?
4. Bagaimana perbandingan performa Random Forest dan Support Vector Machine dalam klasifikasi TNBC dan normal?
5. Gen apa saja yang berpotensi menjadi kandidat biomarker berdasarkan feature importance dan stabilitas seleksi?
6. Bagaimana hasil analisis bioinformatika dapat diintegrasikan ke dalam aplikasi web interaktif yang efisien, informatif, dan mendukung reprodusibilitas penelitian?

## Dataset

Dataset yang digunakan berasal dari proyek The Cancer Genome Atlas Breast Invasive Carcinoma (TCGA-BRCA).

- Sumber: [NCI Genomic Data Commons](https://portal.gdc.cancer.gov/)
- Project ID: [TCGA-BRCA](https://portal.gdc.cancer.gov/projects/TCGA-BRCA)
- Jenis data: RNA sequencing gene expression
- Kategori akses data RNA-Seq: Open Access
- Anotasi gen: GENCODE v36
- Klasifikasi: TNBC vs. Normal
- Kebijakan akses: [NCI GDC Data Access Policies](https://gdc.cancer.gov/access-data/data-access-policies)
- Publikasi rujukan proyek TCGA-BRCA: [Comprehensive molecular portraits of human breast tumours](https://doi.org/10.1038/nature11412)

### Spesifikasi Dataset

| Parameter | Keterangan |
|---|---:|
| Jumlah sampel | 241 |
| Sampel normal | 101 |
| Sampel TNBC | 140 |
| Jumlah gen awal | 60.660 |
| Jumlah gen setelah preprocessing | 52.511 |
| Jumlah gen yang dikeluarkan melalui filtering | 8.149 |
| Anotasi gen | GENCODE v36 |

### Distribusi Sampel

| Kondisi | Jumlah sampel | Persentase |
|---|---:|---:|
| Normal | 101 | 41,91% |
| TNBC | 140 | 58,09% |
| **Total** | **241** | **100,00%** |

### Distribusi Workflow

| Workflow | Normal | TNBC | Total |
|---|---:|---:|---:|
| Workflow mayoritas | 101 | 137 | 238 |
| Workflow minoritas | 0 | 3 | 3 |
| **Total** | **101** | **140** | **241** |

Perbedaan workflow pemrosesan data perlu diperhatikan karena berpotensi menjadi sumber variasi teknis dalam analisis transkriptomik.

Dokumentasi akuisisi data, seleksi sampel, metadata, dan identifikasi workflow tersedia pada [Data Acquisition](01_download_data.Rmd).

## Arsitektur Sistem

Proyek menerapkan arsitektur yang memisahkan proses analisis bioinformatika secara offline dari proses penyajian hasil melalui aplikasi R Shiny.

| Komponen | Fungsi |
|---|---|
| NCI Genomic Data Commons | Sumber data transkriptomik dan metadata TCGA-BRCA. |
| TCGAbiolinks | Akuisisi dan pengolahan data TCGA. |
| R | Bahasa pemrograman untuk analisis statistika dan bioinformatika. |
| Bioconductor | Ekosistem package analisis data biologis. |
| DESeq2 | Normalisasi dan analisis ekspresi gen diferensial. |
| Random Forest | Klasifikasi dan pengukuran feature importance. |
| Support Vector Machine | Klasifikasi sampel berdasarkan fitur ekspresi gen. |
| R Markdown | Dokumentasi workflow analisis yang dapat direproduksi. |
| RDS | Penyimpanan objek data dan hasil komputasi. |
| R Shiny | Pengembangan aplikasi web interaktif. |
| bslib | Pengembangan antarmuka aplikasi. |
| ggplot2 | Visualisasi statistika. |
| plotly | Visualisasi interaktif. |
| pheatmap | Visualisasi Clustered Heatmap. |
| DT | Penyajian tabel data interaktif. |
| shinyapps.io | Publikasi aplikasi web. |
| GitHub | Penyimpanan kode sumber dan dokumentasi proyek. |
| Git LFS | Pengelolaan file berukuran besar. |

### Alur Penelitian dan Pemrosesan Data

```mermaid
flowchart TD
    A["TCGA-BRCA - NCI GDC"] --> B["01 Data Acquisition"]
    B --> C["02 Preprocessing and Quality Control"]
    C --> D["03 Differential Expression - DESeq2"]
    D --> E["04 Visualization and Biological Interpretation"]

    C --> F["05 Machine Learning"]
    F --> G["Random Forest"]
    F --> H["Support Vector Machine"]
    G --> I["Model Evaluation"]
    H --> I
    I --> J["06 Machine Learning Handover"]

    E --> K["07 Application Data Preparation"]
    J --> K
    C --> K

    K --> L["Integrated app_data.rds"]
    L --> M["08 R Shiny Application"]

    M --> N["Interactive Analysis Controls"]
    N --> O["Volcano Plot"]
    N --> P["Clustered Heatmap"]
    N --> Q["Gene Explorer"]

    M --> R["Model Evaluation"]
    M --> S["Biomarker Discovery"]
    M --> T["09 Testing and Deployment"]
    T --> U["shinyapps.io"]

    K --> V["10 GitHub and Documentation"]
    U --> V
    V --> W["Technical Report and Presentation"]

    classDef source fill:#FCE7F0,stroke:#D65B88,color:#24365B
    classDef processing fill:#E5EDF8,stroke:#527DC5,color:#24365B
    classDef analysis fill:#DFF2F1,stroke:#389E98,color:#24365B
    classDef storage fill:#F4E8F2,stroke:#956B91,color:#24365B
    classDef application fill:#24365B,stroke:#24365B,color:#FFFFFF
    classDef output fill:#F8E0EB,stroke:#D65B88,color:#24365B

    class A source
    class B,C,D,E processing
    class F,G,H,I,J analysis
    class K,L storage
    class M,N,T application
    class O,P,Q,R,S,U,V,W output
```

Proses komputasi berat dilakukan pada tahap analisis offline. Aplikasi menggunakan hasil analisis yang telah disimpan dalam `app_data.rds` sehingga normalisasi DESeq2 dan pelatihan model machine learning tidak dijalankan kembali ketika pengguna mengakses aplikasi.

## Metode

Tahapan pengerjaan proyek meliputi:

### 1. Data Acquisition

Akuisisi data RNA sequencing dan metadata TCGA-BRCA menggunakan TCGAbiolinks, identifikasi sampel TNBC dan normal, pemeriksaan anotasi gen, serta validasi karakteristik dataset.

### 2. Data Preprocessing and Quality Control

Pemeriksaan struktur count matrix, kesesuaian metadata, distribusi library size, jumlah gen terdeteksi, filtering gen, dan identifikasi sampel yang memiliki karakteristik kualitas data berbeda.

### 3. Differential Expression Analysis

Pemodelan data cacah ekspresi gen menggunakan DESeq2 dengan distribusi Binomial Negatif. Pengujian signifikansi dilakukan menggunakan Wald Test dengan koreksi False Discovery Rate melalui metode Benjamini–Hochberg.

### 4. Visualization and Biological Interpretation

Eksplorasi hasil analisis melalui PCA, Volcano Plot, dan Clustered Heatmap untuk mengidentifikasi pola variasi transkriptomik, perubahan ekspresi gen, dan pengelompokan sampel.

### 5. Machine Learning Classification

Pengembangan model Random Forest dan Support Vector Machine melalui pembagian data pelatihan dan pengujian, feature selection, cross-validation, hyperparameter tuning, serta evaluasi performa klasifikasi.

### 6. Machine Learning Handover

Integrasi hasil evaluasi model, ROC Curve, Confusion Matrix, feature importance, stabilitas seleksi gen, perbandingan statistik, dan kandidat biomarker ke dalam objek hasil machine learning.

### 7. Application Data Preparation

Integrasi dataset, hasil quality control, PCA, differential expression, matriks ekspresi, hasil machine learning, dan kandidat biomarker ke dalam objek RDS yang telah divalidasi.

### 8. R Shiny Application Development

Pengembangan antarmuka dan server aplikasi dengan sembilan halaman interaktif, pengaturan ambang batas analisis, visualisasi, pencarian gen, dan pengunduhan hasil.

### 9. Application Testing and Deployment

Pengujian sintaks, fungsi aplikasi, reaktivitas, konsistensi data, visualisasi, navigasi, pengunduhan CSV, dan publikasi aplikasi melalui shinyapps.io.

### 10. GitHub and Project Documentation

Pengelolaan kode sumber, hasil penelitian, file RDS, dokumentasi reprodusibilitas, laporan teknis, dan salindia presentasi.

## Struktur Repository

```text
.
├── 01_download_data.Rmd
├── 01_download_data.html
├── 02_preprocessing.Rmd
├── 02_preprocessing.html
├── 03_differential_expression.Rmd
├── 03_differential_expression.html
├── 04_visualization_and_interpretation.Rmd
├── 04_visualization_and_interpretation.html
├── 05_machine_learning.Rmd
├── 05_machine_learning.html
├── 06_ml_handover.Rmd
├── 06_ml_handover.html
├── 07_app_data_preparation.Rmd
├── 07_app_data_preparation.pdf
├── 01_preprocessing.R
├── 01_analysis_pipeline.R
├── scripts/
│   ├── 01_download_data.R
│   ├── 02_preprocessing.R
│   ├── 03_differential_expression.R
│   ├── 04_visualization_and_interpretation.R
│   ├── 05_machine_learning.R
│   ├── 06_ml_handover.R
│   └── 07_app_data_preparation.R
├── app/
│   ├── app.R
│   ├── data/
│   │   └── app_data.rds
│   └── www/
│       ├── style.css
│       └── tnbc-logo.svg
├── docs/
│   └── screenshots/
├── figures/
│   ├── PCA_TNBC_vs_Normal.png
│   ├── Volcano_TNBC_vs_Normal.png
│   ├── Heatmap_Top20_TNBC_vs_Normal.png
│   └── machine_learning/
│       ├── final_confusion_matrix.png
│       ├── final_model_performance.png
│       ├── final_rf_feature_importance.png
│       ├── final_roc_comparison.png
│       ├── rf_hyperparameter_tuning.png
│       └── svm_hyperparameter_tuning.png
├── metadata/
├── processed_data/
│   └── machine_learning/
├── results/
│   ├── application/
│   ├── deseq2/
│   ├── machine_learning/
│   └── preprocessing/
├── reports/
├── presentation/
├── .gitattributes
├── .gitignore
├── TNBC-Biomarker-Explorer-UASBIOINFOR.Rproj
└── README.md
```

Struktur tersebut menggambarkan direktori kerja proyek dan rencana publikasi repository. Folder kosong tidak ditampilkan oleh Git, sedangkan file yang dikecualikan melalui `.gitignore` tetap tersedia pada perangkat lokal.

### Deskripsi File dan Folder

| File atau folder | Keterangan |
|---|---|
| `01_download_data.Rmd` | Akuisisi dataset dan seleksi sampel. |
| `02_preprocessing.Rmd` | Preprocessing dan quality control. |
| `03_differential_expression.Rmd` | Analisis ekspresi gen diferensial. |
| `04_visualization_and_interpretation.Rmd` | Visualisasi dan interpretasi biologis. |
| `05_machine_learning.Rmd` | Pengembangan dan evaluasi model klasifikasi. |
| `06_ml_handover.Rmd` | Integrasi hasil machine learning. |
| `07_app_data_preparation.Rmd` | Persiapan dan validasi data aplikasi. |
| `01_preprocessing.R` | Skrip pengendali akuisisi data dan preprocessing. |
| `01_analysis_pipeline.R` | Skrip pengendali analisis bioinformatika dan machine learning secara offline. |
| `scripts/` | Tujuh skrip R yang diekstrak dari workflow R Markdown asli. |
| `app/` | Kode sumber dan aset aplikasi R Shiny. |
| `app/data/` | Objek data terintegrasi untuk aplikasi. |
| `app/www/` | Stylesheet dan logo aplikasi. |
| `docs/` | Dokumentasi pendukung dan screenshot. |
| `figures/` | Grafik hasil analisis bioinformatika dan machine learning. |
| `metadata/` | Metadata dataset dan informasi sampel. |
| `processed_data/` | Objek data terproses dan hasil komputasi offline. |
| `results/` | Tabel hasil analisis, evaluasi, dan validasi. |
| `reports/` | Laporan teknis proyek. |
| `presentation/` | Salindia presentasi. |
| `.gitattributes` | Konfigurasi pelacakan file menggunakan Git LFS. |
| `.gitignore` | Konfigurasi pengecualian file lokal. |

### Pengelolaan File Berukuran Besar

Objek `processed_data/dds_final.rds` memiliki ukuran 293,116 MiB sehingga melebihi batas file individual GitHub biasa. File ini ditangani menggunakan Git LFS.

| File | Ukuran lokal |
|---|---:|
| `processed_data/dds_final.rds` | 293,116 MiB |
| `processed_data/vst_matrix.rds` | 28,199 MiB |
| `processed_data/counts_matrix.rds` | 16,294 MiB |
| `processed_data/counts_filtered.rds` | 15,761 MiB |
| `app/data/app_data.rds` | 31,163 MiB |

Git LFS dikonfigurasi secara khusus untuk `processed_data/dds_final.rds`. Objek RDS lainnya dapat disimpan menggunakan Git biasa.

Dataset mentah, file sementara RStudio, arsip kompresi redundan, dan konfigurasi deployment lokal dikecualikan dari publikasi sesuai konfigurasi repository.

Distribusi metadata dan objek hasil pengolahan tetap harus memenuhi kebijakan akses data NIH dan NCI GDC.

## Installation and Setup

### 1. System Requirements

| Perangkat lunak | Versi atau keterangan |
|---|---|
| Sistem operasi pengembangan | Windows 11 |
| R | 4.6.1 |
| RStudio | IDE pengembangan |
| Git | Version control |
| Git LFS | 3.7.1 |
| rsconnect | 1.12.1 |
| Browser | Browser modern yang mendukung JavaScript |

Kebutuhan memori untuk menjalankan aplikasi berbeda dengan kebutuhan memori untuk menjalankan seluruh pipeline DESeq2 dan machine learning.

### 2. Clone Repository

Jalankan perintah berikut melalui Git Bash atau Terminal:

```bash
git lfs install
git clone https://github.com/DivSyanKa-DivaSyandaEka/TNBC-Biomarker-Explorer.git
cd TNBC-Biomarker-Explorer
git lfs pull
```

Pastikan proses pengunduhan objek Git LFS selesai sebelum menjalankan aplikasi atau menggunakan objek hasil analisis.

### 3. Open RStudio Project

Buka file:

```text
TNBC-Biomarker-Explorer-UASBIOINFOR.Rproj
```

Pastikan working directory berada pada root folder repository.

```r
getwd()
```

### 4. Install Application Dependencies

Jalankan melalui Console RStudio:

```r
install.packages(c(
    "shiny",
    "bslib",
    "ggplot2",
    "plotly",
    "DT",
    "pheatmap",
    "dplyr",
    "scales",
    "bsicons"
))
```

### 5. Application Environment

| Package | Versi pada environment pengembangan |
|---|---|
| shiny | 1.14.0 |
| bslib | 0.12.0 |
| ggplot2 | 4.0.4 |
| plotly | 4.12.1 |
| DT | 0.34.0 |
| pheatmap | 1.0.13 |
| dplyr | 1.2.1 |
| scales | 1.4.0 |
| bsicons | 0.1.2 |

Versi tersebut merupakan versi yang tercatat pada environment pengembangan aplikasi. Perintah instalasi package biasa dapat memasang versi yang berbeda.

### 6. Verify Application Files

```r
file.exists(c(
    "app/app.R",
    "app/data/app_data.rds",
    "app/www/style.css",
    "app/www/tnbc-logo.svg"
))
```

Keempat file harus tersedia sebelum aplikasi dijalankan.

## How to Run

### 1. Run Application Locally

Jalankan melalui Console RStudio dari root folder repository:

```r
shiny::runApp("app")
```

Aplikasi akan dijalankan melalui server lokal dan dapat diakses menggunakan browser.

Pengguna tidak perlu menjalankan ulang normalisasi DESeq2 maupun pelatihan model apabila file `app/data/app_data.rds` telah tersedia.

### 2. Run Application Online

Aplikasi dapat diakses melalui:

https://vviasyanda.shinyapps.io/tnbc-biomarker-explorer/

Akses aplikasi daring tidak memerlukan instalasi R, RStudio, DESeq2, Random Forest, atau Support Vector Machine pada perangkat pengguna.

### 3. Reproduce Research Pipeline

Bagian ini digunakan apabila pengguna ingin mereproduksi analisis dari dataset sumber, bukan sekadar menjalankan aplikasi.

Instal package utama analisis yang digunakan dalam workflow:

```r
install.packages(c(
    "BiocManager",
    "rmarkdown",
    "knitr",
    "dplyr",
    "ggplot2",
    "pheatmap",
    "randomForest",
    "e1071",
    "caret",
    "pROC"
))

BiocManager::install(c(
    "TCGAbiolinks",
    "DESeq2"
))
```

Daftar tersebut merupakan dependensi utama. Periksa kebutuhan package tambahan dan konfigurasi setiap workflow sebelum eksekusi.

#### Structured R Scripts

Selain dokumentasi R Markdown, proyek menyediakan tujuh skrip R hasil ekstraksi menggunakan `knitr::purl()` dan dua skrip pengendali pada direktori utama.

| Skrip | Fungsi |
|---|---|
| `01_preprocessing.R` | Mengendalikan tahap akuisisi data dan preprocessing. |
| `01_analysis_pipeline.R` | Mengendalikan tahap analisis ekspresi gen, visualisasi, machine learning, dan persiapan data aplikasi. |
| `scripts/` | Menyimpan kode R dari tahapan 01 sampai 07. |

Urutan skrip pengendali untuk reproduksi penelitian:

```r
source("01_preprocessing.R")
source("01_analysis_pipeline.R")
```

Seluruh sembilan skrip telah lolos pemeriksaan sintaks R. Eksekusi pipeline secara menyeluruh pada lingkungan baru belum divalidasi.

Jalankan skrip dari direktori utama proyek setelah memeriksa dependensi, konfigurasi direktori, akses dataset, dan kebutuhan komputasi.

Eksekusi pipeline dapat mengunduh ulang dataset, menjalankan komputasi berat, dan menimpa hasil analisis sebelumnya. Tahapan ini tidak diperlukan apabila pengguna hanya ingin menjalankan aplikasi R Shiny.


### 4. Data Acquisition

Buka:

```text
01_download_data.Rmd
```

Jalankan code chunk secara berurutan atau gunakan fitur Knit setelah memastikan konfigurasi akuisisi data sesuai.

Tahap ini mencakup pengunduhan dataset TCGA-BRCA, seleksi sampel, dan persiapan metadata.

Dataset mentah disimpan pada direktori lokal `raw_data/`.

### 5. Data Preprocessing

Buka:

```text
02_preprocessing.Rmd
```

Jalankan setelah count matrix dan metadata hasil akuisisi data tersedia.

Hasil preprocessing disimpan pada direktori `processed_data/`, sedangkan hasil validasi disimpan pada `results/preprocessing/`.

### 6. Differential Expression Analysis

Buka:

```text
03_differential_expression.Rmd
```

Jalankan setelah objek count matrix terfilter dan metadata preprocessing tersedia.

Tahap ini menghasilkan objek DESeq2, hasil differential expression, daftar gen signifikan, dan matriks ekspresi tertransformasi.

### 7. Visualization and Interpretation

Buka:

```text
04_visualization_and_interpretation.Rmd
```

Tahap ini menggunakan hasil analisis sebelumnya untuk menghasilkan PCA, Volcano Plot, Clustered Heatmap, dan interpretasi biologis.

Grafik disimpan pada direktori `figures/`.

### 8. Machine Learning

Buka:

```text
05_machine_learning.Rmd
```

Jalankan setelah input analisis tersedia dan seluruh dependensi machine learning telah terinstal.

Tahap ini mencakup pembagian data, feature selection, cross-validation, hyperparameter tuning, pelatihan model, dan evaluasi akhir.

### 9. Machine Learning Handover

Buka:

```text
06_ml_handover.Rmd
```

Tahap ini mengintegrasikan hasil model, evaluasi statistik, feature importance, dan kandidat biomarker untuk kebutuhan pengembangan aplikasi.

### 10. Application Data Preparation

Buka:

```text
07_app_data_preparation.Rmd
```

Jalankan setelah seluruh hasil analisis tahap sebelumnya tersedia.

Target output:

```text
app/data/app_data.rds
```

Objek tersebut digunakan sebagai sumber data utama aplikasi R Shiny.

### 11. Final Application Execution

```r
shiny::runApp("app")
```

### Important Notes

- Jalankan workflow secara berurutan apabila melakukan reproduksi penelitian dari awal.
- Periksa working directory, ketersediaan input, versi package, dan konfigurasi setiap workflow.
- Jangan menjalankan ulang proses komputasi berat apabila hanya ingin menggunakan aplikasi.
- Amankan objek hasil penelitian sebelumnya sebelum menjalankan workflow yang dapat menimpa file output.
- Dataset mentah dapat diperoleh kembali melalui NCI GDC sesuai ketentuan akses data.
- Pengujian aplikasi lokal dan daring telah dilakukan pada environment pengembangan.
- Reproduksi seluruh pipeline melalui clone repository pada perangkat baru masih memerlukan pengujian.

## Data Acquisition Results

Akuisisi dataset menghasilkan 241 sampel yang digunakan untuk analisis TNBC dan normal.

| Indikator | Hasil |
|---|---:|
| Sampel normal | 101 |
| Sampel TNBC | 140 |
| Total sampel | 241 |
| Jumlah gen awal | 60.660 |
| Anotasi gen | GENCODE v36 |
| Jumlah workflow | 2 |

File pendukung akuisisi data tersedia pada direktori `metadata/`.

Dokumentasi:

- [Data Acquisition — R Markdown](01_download_data.Rmd)
- [Data Acquisition — HTML](01_download_data.html)

## Data Preprocessing and Quality Control

Preprocessing dilakukan untuk menyiapkan data ekspresi gen sebelum analisis statistika dan machine learning.

### 1. Preprocessing Summary

| Parameter | Sebelum preprocessing | Sesudah preprocessing |
|---|---:|---:|
| Jumlah sampel | 241 | 241 |
| Jumlah gen | 60.660 | 52.511 |
| Proporsi nilai nol | 45,23% | 36,86% |

Sebanyak 8.149 gen dikeluarkan melalui proses filtering. Seluruh 241 sampel dipertahankan pada dataset hasil preprocessing.

### 2. Sample Quality Control

| Indikator | Hasil |
|---|---:|
| Sampel yang dianalisis | 241 |
| Library size outlier | 1 |
| Detected genes outlier | 4 |
| Sampel unik dengan QC flag | 5 |
| Sampel normal dengan QC flag | 1 |
| Sampel TNBC dengan QC flag | 4 |

QC flag digunakan sebagai indikator pemeriksaan karakteristik sampel dan tidak secara otomatis menyebabkan penghapusan sampel.

### 3. Output Files

- [Preprocessing Summary](results/preprocessing/preprocessing_summary.csv)
- [Sample Quality Control](results/preprocessing/sample_qc.csv)
- [QC Flagged Samples](results/preprocessing/qc_flagged_samples.csv)
- [Gene Filter Status](results/preprocessing/gene_filter_status.csv)
- [Workflow Mapping](results/preprocessing/workflow_mapping.csv)
- [Final Validation](results/preprocessing/final_validation.csv)

Dokumentasi lebih lengkap tersedia pada [Data Preprocessing](02_preprocessing.Rmd).

## Differential Expression Analysis

Analisis ekspresi gen diferensial dilakukan menggunakan DESeq2 untuk mengidentifikasi perubahan ekspresi gen antara sampel TNBC dan normal.

### 1. Statistical Framework

| Komponen | Metode |
|---|---|
| Distribusi data cacah | Binomial Negatif |
| Analisis ekspresi gen | DESeq2 |
| Pengujian signifikansi | Wald Test |
| Koreksi pengujian berganda | Benjamini–Hochberg FDR |
| Perbandingan | TNBC vs. Normal |
| Ambang batas log2 Fold Change | Absolute log2 Fold Change ≥ 1 |
| Ambang batas adjusted p-value | Kurang dari 0,05 |

### 2. Differential Expression Results

| Kategori | Jumlah gen |
|---|---:|
| Total gen setelah preprocessing | 52.511 |
| Gen dengan adjusted p-value tersedia | 40.596 |
| Significant DEGs | 12.467 |
| Upregulated genes | 7.141 |
| Downregulated genes | 5.326 |
| Not significant | 28.129 |
| Adjusted p-value tidak tersedia | 11.915 |

Jumlah gen signifikan merupakan hasil berdasarkan ambang batas awal penelitian. Jumlah tersebut dapat berubah ketika pengguna mengubah pengaturan analisis pada aplikasi.

Gen dengan adjusted p-value yang tidak tersedia tidak dikategorikan sebagai gen signifikan maupun gen tidak signifikan berdasarkan pengujian tersebut.

### 3. Volcano Plot

![Volcano Plot TNBC vs Normal](figures/Volcano_TNBC_vs_Normal.png)

Volcano Plot digunakan untuk menggambarkan hubungan antara perubahan ekspresi gen dan tingkat signifikansi statistik.

Gen dengan log2 Fold Change positif menunjukkan peningkatan ekspresi pada TNBC relatif terhadap normal, sedangkan nilai negatif menunjukkan penurunan ekspresi.

### 4. Output Files

- [DESeq2 All Results](results/deseq2/deseq2_all_results.csv)
- [DESeq2 Summary](results/deseq2/deseq2_summary.csv)
- [Significant DEGs](results/deseq2/significant_DEGs.csv)
- [Upregulated Genes](results/deseq2/upregulated_genes.csv)
- [Downregulated Genes](results/deseq2/downregulated_genes.csv)
- [Top 20 Differentially Expressed Genes](results/deseq2/top20_TNBC_DGE.csv)

Dokumentasi metode dan hasil tersedia pada [Differential Expression Analysis](03_differential_expression.Rmd).

## Visualization and Biological Interpretation

### 1. Principal Component Analysis

PCA digunakan untuk mengeksplorasi variasi multivariat data ekspresi gen dengan mereduksi dimensi data ke dalam sejumlah komponen utama.

| Komponen | Explained variance |
|---|---:|
| PC1 | 39,33% |
| PC2 | 12,56% |
| PC3 | 5,43% |
| PC4 | 4,98% |
| PC5 | 2,74% |
| PC6 | 1,86% |
| Kumulatif PC1 dan PC2 | 51,89% |

![PCA TNBC vs Normal](figures/PCA_TNBC_vs_Normal.png)

Dua komponen utama pertama menjelaskan sekitar 51,89% variasi pada data yang digunakan dalam PCA. Visualisasi tersebut mendukung eksplorasi pola pemisahan sampel berdasarkan kondisi biologis dan karakteristik teknis.

### 2. Clustered Heatmap

![Clustered Heatmap Top 20 Genes](figures/Heatmap_Top20_TNBC_vs_Normal.png)

Clustered Heatmap digunakan untuk mengeksplorasi pola ekspresi relatif gen dan kemiripan antarsampel.

Visualisasi interaktif pada aplikasi menggunakan standardisasi ekspresi per gen dan menyediakan pengaturan jumlah gen, kondisi sampel, arah perubahan ekspresi, serta hierarchical clustering.

### 3. Biological Interpretation

Perubahan ekspresi gen antara TNBC dan normal menunjukkan adanya perbedaan karakteristik transkriptomik pada kohort penelitian.

Hasil PCA dan Clustered Heatmap digunakan sebagai pendukung eksplorasi pola tersebut, sedangkan hasil DESeq2 memberikan informasi mengenai arah perubahan ekspresi dan signifikansi statistik masing-masing gen.

Interpretasi biologis tidak hanya mempertimbangkan signifikansi statistik, tetapi juga besarnya perubahan ekspresi, fungsi biologis gen, dan keterbatasan dataset.

Dokumentasi:

- [Visualization and Biological Interpretation](04_visualization_and_interpretation.Rmd)
- [Research Figures](figures/)

## Machine Learning Classification

Random Forest dan Support Vector Machine digunakan untuk mengklasifikasikan sampel TNBC dan normal berdasarkan fitur ekspresi gen.

### 1. Model Development

| Parameter | Keterangan |
|---|---|
| Klasifikasi | Binary classification |
| Model pertama | Random Forest |
| Model kedua | Support Vector Machine |
| Jumlah sampel | 241 |
| Jumlah sampel pengujian | 48 |
| Cross-validation | 5-fold |
| Evaluasi utama | ROC-AUC dan metrik klasifikasi |

Pengembangan model mencakup feature selection, cross-validation, hyperparameter tuning, pelatihan model, dan evaluasi pada data pengujian.

### 2. Hyperparameter Tuning

#### Random Forest

| Parameter | Hasil |
|---|---:|
| Best mtry | 8 |
| Mean cross-validation AUC | 0,988719 |

![Random Forest Hyperparameter Tuning](figures/machine_learning/rf_hyperparameter_tuning.png)

#### Support Vector Machine

| Parameter | Hasil |
|---|---:|
| Cost | 0,1 |
| Gamma | 0,01 |
| Mean cross-validation AUC | 0,994343 |

![SVM Hyperparameter Tuning](figures/machine_learning/svm_hyperparameter_tuning.png)

### 3. Final Model Evaluation

| Metrik | Random Forest | SVM |
|---|---:|---:|
| Accuracy | 97,92% | 97,92% |
| Precision | 100,00% | 100,00% |
| Recall | 96,43% | 96,43% |
| Specificity | 100,00% | 100,00% |
| F1-score | 98,18% | 98,18% |
| ROC-AUC | 0,9982 | 1,0000 |

![Final Model Performance](figures/machine_learning/final_model_performance.png)

### 4. Confusion Matrix

| Indikator | Random Forest | SVM |
|---|---:|---:|
| True Negative | 20 | 20 |
| False Positive | 0 | 0 |
| False Negative | 1 | 1 |
| True Positive | 27 | 27 |
| Total sampel pengujian | 48 | 48 |
| Prediksi benar | 47 | 47 |

![Final Confusion Matrix](figures/machine_learning/final_confusion_matrix.png)

Kedua model menghasilkan jumlah prediksi benar dan salah yang sama pada data pengujian.

### 5. ROC Curve

![ROC Curve Comparison](figures/machine_learning/final_roc_comparison.png)

Random Forest menghasilkan ROC-AUC sebesar 0,9982, sedangkan Support Vector Machine menghasilkan ROC-AUC sebesar 1,0000.

Nilai tersebut menunjukkan kemampuan diskriminasi yang tinggi pada data pengujian internal. Namun, hasil tersebut belum dapat digeneralisasikan sebagai performa diagnostik pada populasi klinis.

### 6. Statistical Model Comparison

| Parameter | Hasil |
|---|---:|
| Metode perbandingan | DeLong Test |
| p-value | 0,4795 |
| Tingkat signifikansi | 0,05 |
| Kesimpulan | Tidak terdapat bukti perbedaan ROC-AUC yang signifikan |

Hasil pengujian menunjukkan bahwa perbedaan ROC-AUC antara Random Forest dan SVM tidak signifikan secara statistik pada data pengujian yang digunakan.

### 7. Output Files

- [Final Model Metrics](results/machine_learning/final_model_metrics.csv)
- [Confusion Summary](results/machine_learning/final_confusion_summary.csv)
- [ROC Points](results/machine_learning/final_roc_points.csv)
- [AUC Confidence Interval](results/machine_learning/final_auc_ci_summary.csv)
- [DeLong Summary](results/machine_learning/final_delong_summary.csv)
- [RF Tuning Results](results/machine_learning/rf_tuning_results.csv)
- [SVM Tuning Results](results/machine_learning/svm_tuning_results.csv)

Dokumentasi:

- [Machine Learning](05_machine_learning.Rmd)
- [Machine Learning Handover](06_ml_handover.Rmd)

## Biomarker Discovery

Identifikasi kandidat biomarker dilakukan dengan mempertimbangkan hasil feature importance Random Forest dan stabilitas seleksi gen selama cross-validation.

### 1. Feature Importance

![Random Forest Feature Importance](figures/machine_learning/final_rf_feature_importance.png)

Pengukuran feature importance menggunakan:

- Mean Decrease Accuracy
- Mean Decrease Gini

Feature importance menggambarkan kontribusi fitur terhadap model klasifikasi, bukan bukti langsung mengenai hubungan sebab-akibat biologis.

### 2. Priority Biomarker Candidates

| Gen | Frekuensi seleksi | Stabilitas |
|---|---:|---:|
| KIF4A | 5/5 | 100% |
| MTFR2 | 5/5 | 100% |
| MELK | 5/5 | 100% |
| TPX2 | 5/5 | 100% |
| PLK1 | 5/5 | 100% |

Kelima gen tersebut merupakan kandidat biomarker prioritas berdasarkan hasil analisis komputasional dan konsistensi seleksi selama cross-validation.

Stabilitas seleksi sebesar 100% menunjukkan bahwa gen tersebut terpilih pada seluruh lima fold, bukan menunjukkan akurasi diagnostik klinis sebesar 100%.

### 3. Gene Selection Overlap

| Indikator | Hasil |
|---|---:|
| Jumlah gen pada masing-masing daftar Top 20 | 20 |
| Gen yang sama pada kedua daftar | 19 |
| Gen unik pada masing-masing daftar | 1 |
| Persentase overlap terhadap 20 gen | 95% |

Hasil overlap menunjukkan tingkat kesesuaian yang tinggi antara kedua daftar gen yang dibandingkan dalam workflow penelitian.

### 4. Output Files

- [Final Biomarker Table](results/machine_learning/final_biomarker_table.csv)
- [Priority Biomarkers](results/machine_learning/final_priority_biomarkers.csv)
- [Random Forest Importance](results/machine_learning/final_rf_importance.csv)
- [Gene Selection Stability](results/machine_learning/final_gene_stability.csv)
- [Gene Overlap Summary](results/machine_learning/final_gene_overlap_summary.csv)

Kandidat biomarker yang dihasilkan masih memerlukan validasi biologis, eksperimental, dan klinis secara independen.

## Application Data Preparation

Tahap persiapan data aplikasi dilakukan untuk mengintegrasikan hasil analisis tahap sebelumnya ke dalam satu objek data terkompresi.

### 1. Integrated Application Data

| Parameter | Hasil |
|---|---|
| Nama file | `app_data.rds` |
| Lokasi | `app/data/app_data.rds` |
| Format | RDS |
| Ukuran | 31,163 MiB |
| Jumlah komponen utama | 9 |
| Jumlah sampel | 241 |
| Jumlah gen | 52.511 |
| Final validation | 13/13 PASS |

Objek data aplikasi mencakup informasi proyek, konfigurasi aplikasi, karakteristik dataset, quality control, PCA, differential expression, matriks ekspresi, hasil machine learning, dan kandidat biomarker.

### 2. Data Validation

Validasi dilakukan untuk memastikan:

- Ketersediaan komponen data aplikasi.
- Konsistensi jumlah sampel dan gen.
- Kesesuaian identitas dan kondisi sampel.
- Konsistensi hasil differential expression.
- Kesesuaian matriks ekspresi dengan anotasi.
- Konsistensi hasil machine learning.
- Ketersediaan kandidat biomarker.
- Keterbacaan objek RDS.

### 3. Documentation

- [Application Data Preparation — R Markdown](07_app_data_preparation.Rmd)
- [Application Data Preparation — PDF](07_app_data_preparation.pdf)
- [Application Components](results/application/app_components.csv)
- [Data Consistency](results/application/data_consistency.csv)
- [Final Validation](results/application/final_validation.csv)
- [Application Session Information](results/application/session_info.txt)

## R Shiny Application

TNBC Biomarker Explorer merupakan aplikasi web interaktif yang mengintegrasikan hasil analisis bioinformatika dan machine learning.

### 1. Application Architecture

```mermaid
flowchart TD
    A["Offline Bioinformatics Analysis"] --> B["Integrated RDS Object"]
    B --> C["R Shiny Server"]
    C --> D["Reactive Analysis Controls"]
    C --> E["Precomputed Research Results"]

    D --> F["Differential Expression"]
    D --> G["Clustered Heatmap"]
    D --> H["Gene Explorer"]

    E --> I["Overview and Dataset QC"]
    E --> J["PCA"]
    E --> K["Model Evaluation"]
    E --> L["Biomarker Discovery"]
    E --> M["About Project"]

    F --> N["Interactive Web Interface"]
    G --> N
    H --> N
    I --> N
    J --> N
    K --> N
    L --> N
    M --> N

    classDef offline fill:#E5EDF8,stroke:#527DC5,color:#24365B
    classDef data fill:#DFF2F1,stroke:#389E98,color:#24365B
    classDef server fill:#24365B,stroke:#24365B,color:#FFFFFF
    classDef page fill:#FCE7F0,stroke:#D65B88,color:#24365B

    class A offline
    class B data
    class C,D,E server
    class F,G,H,I,J,K,L,M,N page
```

### 2. Application Pages

| Halaman | Fungsi |
|---|---|
| Overview | Ringkasan penelitian, dataset, hasil utama, SDGs, dan sumber data. |
| Dataset & QC | Eksplorasi distribusi sampel, workflow, preprocessing, dan kualitas data. |
| PCA | Eksplorasi pola variasi transkriptomik dan explained variance. |
| Differential Expression | Volcano Plot, distribusi gen signifikan, dan tabel hasil DESeq2. |
| Clustered Heatmap | Eksplorasi pola ekspresi gen dan hierarchical clustering. |
| Gene Explorer | Pencarian gen, informasi gen, dan profil ekspresi. |
| Model Evaluation | ROC Curve, Confusion Matrix, metrik klasifikasi, dan evaluasi statistik. |
| Biomarker Discovery | Feature importance, stabilitas seleksi, dan eksplorasi kandidat biomarker. |
| About Project | Metodologi, arsitektur aplikasi, Sains Terbuka, SDGs, tim, dan referensi. |

### 3. Reactive Analysis Controls

Aplikasi menyediakan pengaturan analisis yang digunakan secara bersama pada halaman Differential Expression, Clustered Heatmap, dan Gene Explorer.

| Parameter | Rentang | Nilai awal |
|---|---|---:|
| Absolute log2 Fold Change | 0–5 | 1 |
| Adjusted p-value | 0,001–0,100 | 0,05 |

Perubahan ambang batas akan memperbarui hasil visualisasi dan tabel gen berdasarkan objek differential expression yang telah tersedia.

Proses tersebut tidak menjalankan kembali model DESeq2.

### 4. Interactive Features

- Navigasi sembilan halaman aplikasi.
- Pengaturan log2 Fold Change dan adjusted p-value.
- Sinkronisasi ambang batas analisis antarhalaman terkait.
- Penyaringan sampel berdasarkan kondisi dan workflow.
- Visualisasi PCA interaktif.
- Volcano Plot interaktif.
- Pengaturan jumlah gen pada Clustered Heatmap.
- Pengaturan hierarchical clustering.
- Pencarian dan penyaringan gen.
- Eksplorasi profil ekspresi gen.
- Perbandingan ROC Curve.
- Eksplorasi feature importance.
- Eksplorasi kandidat biomarker.
- Pengunduhan tabel hasil analisis dalam format CSV.

### 5. Computational Efficiency

Aplikasi menggunakan objek hasil komputasi yang telah disimpan untuk menghindari pengulangan normalisasi DESeq2 dan pelatihan model machine learning pada server.

Visualisasi, penyaringan, dan perhitungan ringan dilakukan secara reaktif berdasarkan pengaturan pengguna.

Ukuran file RDS terkompresi tidak secara langsung menunjukkan kebutuhan memori ketika objek dimuat ke dalam R.

### 6. Application Source Files

- [R Shiny Application](app/app.R)
- [Integrated Application Data](app/data/app_data.rds)
- [Application Stylesheet](app/www/style.css)
- [Application Logo](app/www/tnbc-logo.svg)

## Application Testing and Deployment

### 1. Local Application Testing

| Pengujian | Hasil |
|---|---|
| Ketersediaan file aplikasi | 4/4 PASS |
| Pemeriksaan sintaks R | PASS |
| Application startup | 8/8 PASS |
| Page navigation | 9/9 PASS |
| Visualization testing | 52/52 PASS |
| Reactive analysis controls | PASS |
| Cross-page data consistency | PASS |
| CSV download functionality | PASS |
| Responsive layout | PASS |

Pengujian startup, navigasi, dan visualisasi menghasilkan total 69 pemeriksaan manual yang berhasil.

Pemeriksaan file, sintaks, reaktivitas, konsistensi, pengunduhan, dan tampilan juga telah dilakukan pada environment pengembangan.

### 2. Reactive Functionality Testing

Pengujian dilakukan dengan mengubah ambang batas log2 Fold Change pada adjusted p-value sebesar 0,05.

| Indikator | log2FC ≥ 1 | log2FC ≥ 0 |
|---|---:|---:|
| Significant DEGs | 12.467 | 26.390 |
| Upregulated genes | 7.141 | 14.829 |
| Downregulated genes | 5.326 | 11.561 |
| Not significant | 28.129 | 14.206 |

Perubahan hasil sesuai dengan perluasan kriteria signifikansi ketika ambang batas absolute log2 Fold Change diturunkan.

Sinkronisasi hasil pada Differential Expression, Clustered Heatmap, dan Gene Explorer telah diperiksa secara manual.

### 3. Deployment Files

| File | Ukuran |
|---|---:|
| `app.R` | 0,1721 MiB |
| `data/app_data.rds` | 31,1626 MiB |
| `www/style.css` | 0,0457 MiB |
| `www/tnbc-logo.svg` | 0,0004 MiB |
| **Total** | **31,3808 MiB** |

Deployment aplikasi hanya membutuhkan empat file utama tersebut.

Pemeriksaan menggunakan rsconnect mengidentifikasi 72 package dalam keseluruhan dependensi aplikasi. Package DESeq2, randomForest, dan e1071 tidak diperlukan untuk menjalankan aplikasi yang telah menggunakan hasil komputasi offline.

### 4. Deployment Environment

| Parameter | Keterangan |
|---|---|
| Platform | shinyapps.io |
| Deployment package | rsconnect |
| Versi rsconnect | 1.12.1 |
| R version | 4.6.1 |
| Application name | tnbc-biomarker-explorer |
| Deployment status | Successful |

### 5. Online Application Testing

| Pemeriksaan | Hasil |
|---|---|
| Akses melalui tautan publik | PASS |
| Akses tanpa login melalui incognito | PASS |
| Navigasi sembilan halaman | PASS |
| Visualisasi dan tabel | PASS |
| Pengaturan slider | PASS |
| Sinkronisasi antarhalaman | PASS |
| Pengunduhan CSV | PASS |
| Tidak terjadi crash atau timeout selama pengujian | PASS |
| Konsistensi tampilan lokal dan daring | PASS |
| **Total** | **9/9 PASS** |

Hasil tersebut merupakan pengujian manual pada environment pengembangan dan aplikasi daring. Pengujian beban server, penggunaan RAM secara terukur, serta pengujian banyak pengguna secara bersamaan belum dilakukan.

### 6. Live Application

https://vviasyanda.shinyapps.io/tnbc-biomarker-explorer/

## Panduan Demonstrasi Aplikasi

Demonstrasi aplikasi dapat dilakukan melalui tahapan berikut:

1. Buka halaman Overview untuk menjelaskan tujuan penelitian, dataset, dan hasil utama.
2. Buka Dataset & QC untuk menunjukkan karakteristik dan kualitas dataset.
3. Buka PCA untuk menjelaskan pola variasi ekspresi gen.
4. Buka Differential Expression dan ubah ambang batas log2 Fold Change atau adjusted p-value.
5. Buka Clustered Heatmap untuk menunjukkan perubahan gen yang ditampilkan.
6. Buka Gene Explorer untuk mencari gen dan mengeksplorasi profil ekspresinya.
7. Buka Model Evaluation untuk membandingkan Random Forest dan SVM.
8. Buka Biomarker Discovery untuk menunjukkan kandidat biomarker prioritas.
9. Buka About Project untuk menjelaskan arsitektur aplikasi, Sains Terbuka, SDGs, dan nilai edukasi produk.

Apabila akses internet mengalami kendala, aplikasi dapat dijalankan secara lokal menggunakan `shiny::runApp("app")`.

## Sustainable Development Goals

### SDG 3 — Good Health and Well-Being

Proyek mendukung edukasi dan eksplorasi penelitian kesehatan melalui analisis transkriptomik kanker payudara dan identifikasi kandidat biomarker.

Kontribusi proyek berada pada ruang lingkup pembelajaran, eksplorasi data biologis, dan pengembangan pemahaman terhadap penerapan metode komputasional dalam penelitian kesehatan.

### SDG 12 — Responsible Consumption and Production

Proyek menerapkan penggunaan sumber daya komputasi secara bertanggung jawab melalui:

- Pemisahan komputasi berat dari aplikasi interaktif.
- Pemanfaatan kembali hasil analisis yang telah disimpan.
- Pengurangan pengulangan proses komputasi.
- Dokumentasi workflow penelitian.
- Pemanfaatan dataset publik sesuai kebijakan akses.
- Penerapan prinsip Sains Terbuka dan reprodusibilitas.

## Edu-Technoecopreneurship

TNBC Biomarker Explorer dikembangkan sebagai purwarupa produk edukasi digital yang mengintegrasikan bioinformatika, statistika, machine learning, dan teknologi aplikasi web.

### 1. Permasalahan Pengguna

Analisis transkriptomik membutuhkan pemahaman statistika, pemrograman, pengelolaan data biologis, dan sumber daya komputasi yang tidak selalu tersedia bagi seluruh pengguna.

### 2. Solusi yang Ditawarkan

Aplikasi menyediakan akses terhadap hasil analisis yang telah diproses melalui antarmuka interaktif sehingga pengguna dapat mengeksplorasi hasil penelitian tanpa menjalankan seluruh proses komputasi.

### 3. Value Proposition

| Nilai | Keterangan |
|---|---|
| Educational Value | Mendukung pembelajaran analisis transkriptomik dan machine learning. |
| Research Value | Mempermudah eksplorasi hasil penelitian dan kandidat biomarker. |
| Technological Value | Mengintegrasikan visualisasi interaktif dalam aplikasi R Shiny. |
| Accessibility | Memungkinkan akses melalui browser tanpa instalasi perangkat lunak analisis. |
| Computational Efficiency | Memanfaatkan kembali hasil komputasi offline. |
| Open Science | Mendukung transparansi sumber data, metode, dan hasil penelitian. |

### 4. Target Pengguna

- Mahasiswa bioinformatika dan sains data.
- Dosen dan pendidik.
- Peneliti yang memerlukan eksplorasi awal hasil analisis transkriptomik.
- Pengguna yang ingin mempelajari penerapan machine learning dalam penelitian biologis.

### 5. Potensi Pengembangan

Pengembangan selanjutnya dapat mencakup integrasi dataset independen, perluasan subtipe kanker, penambahan dokumentasi biologis, dan evaluasi pengalaman pengguna.

Potensi tersebut merupakan arah pengembangan, bukan fitur yang telah diimplementasikan.

## Open Science and Data Access

Proyek menerapkan prinsip Sains Terbuka dengan mendokumentasikan identitas dataset, sumber data, publikasi rujukan, metode analisis, kode sumber, dan kebijakan penggunaan data.

| Komponen | Keterangan |
|---|---|
| Dataset identifier | TCGA-BRCA |
| Repository | NCI Genomic Data Commons |
| RNA-Seq data access | Open Access |
| Original project publication | The Cancer Genome Atlas Network (2012) |
| DOI | 10.1038/nature11412 |
| Data access policy | NIH Genomic Data Sharing Policy dan NCI GDC Data Access Policies |

Informasi sumber data dan publikasi rujukan juga disajikan pada halaman Overview dan About Project aplikasi.

Status Open Access tidak secara otomatis memberikan lisensi bebas untuk seluruh metadata dan objek turunan. Publikasi file tetap harus mengikuti kebijakan akses dan penggunaan data yang berlaku.

Proyek tidak menetapkan lisensi independen terhadap dataset asli TCGA.

## Kesesuaian dengan Panduan UAS Bioinformatika

| Ketentuan | Implementasi |
|---|---|
| Dataset publik nyata | TCGA-BRCA |
| Preprocessing dan quality control | Tahap 01–02 |
| Pemodelan Binomial Negatif | DESeq2 |
| Wald Test dan koreksi FDR | Tahap 03 |
| PCA | Tahap 04 dan aplikasi |
| Volcano Plot | Tahap 04 dan aplikasi |
| Clustered Heatmap | Tahap 04 dan aplikasi |
| Random Forest dan SVM | Tahap 05–06 |
| Pemisahan komputasi berat | Workflow R Markdown dan `01_analysis_pipeline.R` |
| Penyimpanan objek terkompresi | `app/data/app_data.rds` |
| Kontrol log2 Fold Change | Tersedia pada aplikasi |
| Kontrol adjusted p-value | Tersedia pada aplikasi |
| Tabel pencarian gen | Gene Explorer |
| Sains Terbuka | Overview, About Project, dan README |
| Publikasi shinyapps.io | Berhasil dan terverifikasi |
| Skrip R terstruktur | Tersedia dan telah melalui validasi sintaks |
| Repository GitHub | Dipublikasikan dan terverifikasi |
| Edu-Technoecopreneurship | Purwarupa platform edukasi bioinformatika |
| Laporan teknis PDF | Dalam tahap penyusunan |
| Salindia presentasi PDF | Dalam tahap penyusunan |

## Project Progress

| Tahapan | Status |
|---|---|
| Data Acquisition | Completed |
| Sample Selection and Metadata Validation | Completed |
| Data Preprocessing | Completed |
| Quality Control | Completed |
| Differential Expression Analysis | Completed |
| Principal Component Analysis | Completed |
| Volcano Plot Visualization | Completed |
| Clustered Heatmap Visualization | Completed |
| Biological Interpretation | Completed |
| Machine Learning Data Preparation | Completed |
| Feature Selection | Completed |
| Cross-validation | Completed |
| Random Forest Hyperparameter Tuning | Completed |
| SVM Hyperparameter Tuning | Completed |
| Final Model Training | Completed |
| Model Performance Evaluation | Completed |
| ROC-AUC Comparison | Completed |
| Biomarker Candidate Identification | Completed |
| Machine Learning Handover | Completed |
| Application Data Preparation | Completed |
| Application Data Validation | Completed |
| R Shiny UI Development | Completed |
| R Shiny Server Development | Completed |
| Interactive Visualization | Completed |
| Reactive Analysis Controls | Completed |
| Local Application Testing | Completed |
| shinyapps.io Deployment | Completed |
| Online Application Testing | Completed |
| GitHub Repository Setup | Completed |
| Git LFS Configuration | Completed |
| README Documentation | Completed |
| Structured R Script Preparation | Completed |
| Source Code and Data Publication | Completed |
| Repository Reproducibility Testing | Repository verified; full pipeline rerun not performed |
| Final Application Redeployment | Completed |
| Technical Report | Pending |
| Presentation Slides | Pending |

## Documentation

Dokumentasi utama penelitian:

| Tahap | Source Code | Dokumentasi |
|---|---|---|
| Data Acquisition | [R Markdown](01_download_data.Rmd) | [HTML](01_download_data.html) |
| Preprocessing | [R Markdown](02_preprocessing.Rmd) | [HTML](02_preprocessing.html) |
| Differential Expression | [R Markdown](03_differential_expression.Rmd) | [HTML](03_differential_expression.html) |
| Visualization and Interpretation | [R Markdown](04_visualization_and_interpretation.Rmd) | [HTML](04_visualization_and_interpretation.html) |
| Machine Learning | [R Markdown](05_machine_learning.Rmd) | [HTML](05_machine_learning.html) |
| Machine Learning Handover | [R Markdown](06_ml_handover.Rmd) | [HTML](06_ml_handover.html) |
| Application Data Preparation | [R Markdown](07_app_data_preparation.Rmd) | [PDF](07_app_data_preparation.pdf) |

Dokumentasi hasil penelitian:

- [Preprocessing Results](results/preprocessing/)
- [Differential Expression Results](results/deseq2/)
- [Machine Learning Results](results/machine_learning/)
- [Application Validation Results](results/application/)
- [Research Figures](figures/)
- [Machine Learning Figures](figures/machine_learning/)
- [R Shiny Source Code](app/app.R)
- [Live Application](https://vviasyanda.shinyapps.io/tnbc-biomarker-explorer/)


### Ketersediaan Data dan Reproduksibilitas

Data mentah dan salinan lengkap data klinis tidak disertakan dalam repository.
Data tersebut dapat diperoleh kembali melalui NCI Genomic Data Commons
menggunakan workflow `01_download_data.Rmd` atau `scripts/01_download_data.R`.

File klinis yang tidak dipublikasikan:

- `metadata/clinical_brca.csv`
- `metadata/clinical_brca.rds`

Repository menyediakan kode sumber, data terproses, hasil analisis,
dan objek RDS yang diperlukan untuk menjalankan aplikasi Shiny.
Validasi sintaks skrip dan pengujian aplikasi telah dilakukan.
Eksekusi ulang keseluruhan pipeline dari awal setelah publikasi
repository belum dilakukan.

## Research Limitations

- Penelitian menggunakan kohort terpilih dari dataset TCGA-BRCA.
- Jumlah sampel TNBC dan normal tidak sepenuhnya seimbang.
- Perbedaan workflow pemrosesan data berpotensi menjadi sumber variasi teknis.
- Gen dengan adjusted p-value yang tidak tersedia tidak dapat diklasifikasikan berdasarkan ambang batas signifikansi tersebut.
- PCA hanya menjelaskan variasi berdasarkan komponen dan fitur yang digunakan dalam analisis.
- Hasil klasifikasi terbatas pada rancangan evaluasi internal penelitian.
- ROC-AUC yang tinggi tidak secara otomatis menunjukkan kemampuan generalisasi pada dataset independen.
- Feature importance tidak membuktikan hubungan sebab-akibat biologis.
- Kandidat biomarker masih memerlukan validasi eksperimental dan klinis.
- Pengujian aplikasi belum mencakup pengujian beban server dalam skala besar.
- Reproduksi seluruh pipeline pada perangkat baru masih memerlukan pengujian tambahan.

Aplikasi dikembangkan untuk tujuan edukasi dan eksplorasi penelitian, bukan sebagai alat diagnosis, penentuan terapi, maupun pengambilan keputusan klinis.

## Kesimpulan

Proyek TNBC Biomarker Explorer mengintegrasikan analisis transkriptomik, statistika, machine learning, dan pengembangan aplikasi web untuk mengeksplorasi karakteristik ekspresi gen pada Triple-Negative Breast Cancer.

Analisis terhadap 241 sampel dan 52.511 gen menghasilkan 12.467 Differentially Expressed Genes berdasarkan ambang batas awal penelitian.

Random Forest dan Support Vector Machine menghasilkan accuracy sebesar 97,92% dengan ROC-AUC masing-masing sebesar 0,9982 dan 1,0000 pada data pengujian internal.

Lima kandidat biomarker prioritas, yaitu KIF4A, MTFR2, MELK, TPX2, dan PLK1, menunjukkan konsistensi seleksi pada seluruh lima fold cross-validation.

Hasil penelitian berhasil diintegrasikan ke dalam aplikasi R Shiny dengan sembilan halaman interaktif dan telah dipublikasikan melalui shinyapps.io.

Pemisahan komputasi offline dan aplikasi interaktif mendukung efisiensi penggunaan sumber daya, aksesibilitas hasil penelitian, dan penerapan prinsip Sains Terbuka.

## Referensi

- The Cancer Genome Atlas Network. (2012). Comprehensive molecular portraits of human breast tumours. *Nature, 490*, 61–70. https://doi.org/10.1038/nature11412
- Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology, 15*, 550. https://doi.org/10.1186/s13059-014-0550-8
- Breiman, L. (2001). Random forests. *Machine Learning, 45*, 5–32. https://doi.org/10.1023/A:1010933404324
- Cortes, C., & Vapnik, V. (1995). Support-vector networks. *Machine Learning, 20*, 273–297. https://doi.org/10.1007/BF00994018
- [National Cancer Institute — Genomic Data Commons](https://portal.gdc.cancer.gov/)
- [NCI GDC Data Access Policies](https://gdc.cancer.gov/access-data/data-access-policies)
- [Bioconductor — DESeq2](https://bioconductor.org/packages/DESeq2/)
- [Bioconductor — TCGAbiolinks](https://bioconductor.org/packages/TCGAbiolinks/)
- [R Project](https://www.r-project.org/)
- [Shiny Documentation](https://shiny.posit.co/)
- [Git Large File Storage](https://git-lfs.com/)

## Acknowledgements

Hasil penelitian dalam proyek ini didasarkan pada data yang dihasilkan oleh The Cancer Genome Atlas Research Network.

Proyek dikembangkan sebagai bagian dari pelaksanaan Ujian Akhir Semester Mata Kuliah Bioinformatika, Program Studi S1 Sains Data, Fakultas Matematika dan Ilmu Pengetahuan Alam, Universitas Negeri Surabaya.

## Teknologi

![R](https://img.shields.io/badge/R-527DC5?style=flat&logo=r&logoColor=white)
![RStudio](https://img.shields.io/badge/RStudio-527DC5?style=flat&logo=rstudioide&logoColor=white)
![Bioconductor](https://img.shields.io/badge/Bioconductor-389E98?style=flat)
![TCGAbiolinks](https://img.shields.io/badge/TCGAbiolinks-389E98?style=flat)
![DESeq2](https://img.shields.io/badge/DESeq2-D65B88?style=flat)
![Random Forest](https://img.shields.io/badge/Random%20Forest-389E98?style=flat)
![SVM](https://img.shields.io/badge/Support%20Vector%20Machine-956B91?style=flat)
![R Markdown](https://img.shields.io/badge/R%20Markdown-527DC5?style=flat&logo=r&logoColor=white)
![Shiny](https://img.shields.io/badge/R%20Shiny-24365B?style=flat&logo=r&logoColor=white)
![bslib](https://img.shields.io/badge/bslib-D65B88?style=flat)
![ggplot2](https://img.shields.io/badge/ggplot2-956B91?style=flat)
![Plotly](https://img.shields.io/badge/Plotly-527DC5?style=flat&logo=plotly&logoColor=white)
![pheatmap](https://img.shields.io/badge/pheatmap-D65B88?style=flat)
![DT](https://img.shields.io/badge/DT-389E98?style=flat)
![dplyr](https://img.shields.io/badge/dplyr-389E98?style=flat)
![CSS](https://img.shields.io/badge/CSS-527DC5?style=flat&logo=css&logoColor=white)
![shinyapps.io](https://img.shields.io/badge/shinyapps.io-D65B88?style=flat)
![Git](https://img.shields.io/badge/Git-956B91?style=flat&logo=git&logoColor=white)
![Git LFS](https://img.shields.io/badge/Git%20LFS-389E98?style=flat&logo=git&logoColor=white)
![GitHub](https://img.shields.io/badge/GitHub-24365B?style=flat&logo=github&logoColor=white)

---
