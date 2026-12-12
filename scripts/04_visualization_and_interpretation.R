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
# Memanggil package
library(ggplot2)
library(pheatmap)

## -------------------------------------------------------------
# Memanggil hasil analisis ekspresi gen
deg_annotated <- readRDS(
  "processed_data/deseq2_results.rds"
)

# Memanggil daftar 20 gen teratas
top20_genes <- readRDS(
  "processed_data/top20_genes.rds"
)

# Memanggil matriks hasil transformasi VST
vst_matrix <- readRDS(
  "processed_data/vst_matrix.rds"
)

# Memanggil hasil PCA
pca_df <- readRDS(
  "processed_data/pca_results.rds"
)

# Memanggil persentase variansi PCA
pca_variance_percentage <- readRDS(
  "processed_data/pca_variance.rds"
)

# Memanggil metadata sampel
model_metadata <- readRDS(
  "processed_data/model_metadata.rds"
)

# Menentukan batas signifikansi
alpha_threshold <- 0.05
lfc_threshold <- 1

# Membuat folder penyimpanan visualisasi
dir.create(
  "figures",
  recursive = TRUE,
  showWarnings = FALSE
)

## -------------------------------------------------------------
# Memeriksa dimensi data
dim(deg_annotated)
dim(top20_genes)
dim(vst_matrix)
dim(pca_df)
dim(model_metadata)

# Memeriksa jumlah sampel
table(model_metadata$condition)

# Memeriksa persentase variansi PCA
round(pca_variance_percentage[1:2], 2)

# Memeriksa kategori ekspresi gen
table(deg_annotated$regulation)

## -------------------------------------------------------------
# Memastikan kesesuaian data visualisasi
stopifnot(
  identical(
    colnames(vst_matrix),
    rownames(model_metadata)
  ),

  identical(
    rownames(vst_matrix),
    deg_annotated$gene_id
  ),

  identical(
    as.character(pca_df$sample_id),
    colnames(vst_matrix)
  ),

  all(
    top20_genes$gene_id %in%
      rownames(vst_matrix)
  )
)

cat("Seluruh data berhasil dipanggil.\n")
cat("Data siap digunakan untuk visualisasi.\n")


## -------------------------------------------------------------
# Menentukan urutan kondisi sampel
pca_df$condition <- factor(
  pca_df$condition,
  levels = c("Normal", "TNBC")
)

# Mengambil persentase variansi PC1 dan PC2
pc1_variance <- round(
  pca_variance_percentage[1], 2
)

pc2_variance <- round(
  pca_variance_percentage[2], 2
)

# Menghitung total variansi PC1 dan PC2
total_variance <- round(
  sum(pca_variance_percentage[1:2]), 2
)

# Menampilkan persentase variansi
cat("PC1:", pc1_variance, "%\n")
cat("PC2:", pc2_variance, "%\n")
cat("Total variansi:", total_variance, "%\n")

## -------------------------------------------------------------
# Menentukan warna kelompok sampel
condition_colors <- c(
  "Normal" = "#4E79A7",
  "TNBC" = "#E15759"
)

# Membuat PCA Plot
pca_plot <- ggplot(
  pca_df,
  aes(
    x = PC1,
    y = PC2,
    color = condition
  )
) +
  geom_point(
    size = 3,
    alpha = 0.8
  ) +

  scale_color_manual(
    values = condition_colors,
    labels = c(
      "Normal (n = 101)",
      "TNBC (n = 140)"
    )
  ) +

  labs(
    title = "PCA Plot: TNBC vs Normal",
    subtitle = "500 gen dengan variansi tertinggi",
    x = paste0(
      "PC1 (", pc1_variance, "%)"
    ),
    y = paste0(
      "PC2 (", pc2_variance, "%)"
    ),
    color = "Kondisi Sampel",
    caption = paste0(
      "TCGA-BRCA | 241 sampel | ",
      "Total variansi PC1 dan PC2: ",
      total_variance, "%"
    )
  ) +

  theme_bw(base_size = 12) +

  theme(
    plot.title = element_text(
      face = "bold",
      size = 16,
      hjust = 0.5
    ),

    plot.subtitle = element_text(
      hjust = 0.5,
      size = 11
    ),

    axis.title = element_text(
      face = "bold"
    ),

    legend.position = "bottom",

    legend.title = element_text(
      face = "bold"
    ),

    panel.grid.minor = element_blank(),

    plot.caption = element_text(
      color = "gray40",
      hjust = 0.5,
      size = 10
    )
  )

# Menampilkan PCA Plot
print(pca_plot)

## -------------------------------------------------------------
# Menyimpan PCA Plot dengan resolusi 300 DPI
ggsave(
  filename = "figures/PCA_TNBC_vs_Normal.png",
  plot = pca_plot,
  width = 10,
  height = 7,
  units = "in",
  dpi = 300,
  bg = "white"
)

# Memeriksa keberadaan file
file.exists(
  "figures/PCA_TNBC_vs_Normal.png"
)


## -------------------------------------------------------------
# Mengambil gen dengan adjusted p-value tersedia
volcano_df <- deg_annotated[
  !is.na(deg_annotated$padj),
]

# Menghitung -log10 adjusted p-value
volcano_df$neg_log10_padj <-
  -log10(volcano_df$padj)

# Menentukan urutan kategori
volcano_df$regulation <- factor(
  volcano_df$regulation,
  levels = c(
    "Not Significant",
    "Downregulated",
    "Upregulated"
  )
)

# Mengurutkan agar gen signifikan
# ditampilkan di atas titik abu-abu
volcano_df <- volcano_df[
  order(volcano_df$regulation),
]

# Memeriksa jumlah gen yang divisualisasikan
nrow(volcano_df)

# Memeriksa kategori gen
table(volcano_df$regulation)

# Memeriksa nilai hasil transformasi
summary(volcano_df$neg_log10_padj)

## -------------------------------------------------------------
# Ambang batas log2FoldChange
lfc_threshold <- 1

# Ambang batas adjusted p-value
alpha_threshold <- 0.05

# Menghitung ambang batas sumbu Y
padj_line <- -log10(alpha_threshold)

cat("Batas log2FoldChange: ±", lfc_threshold, "\n")
cat("Batas adjusted p-value:", alpha_threshold, "\n")
cat("Batas -log10(padj):", padj_line, "\n")

## -------------------------------------------------------------
# Menentukan warna kategori gen
volcano_colors <- c(
  "Not Significant" = "gray65",
  "Downregulated" = "#4E79A7",
  "Upregulated" = "#E15759"
)

# Membuat Volcano Plot
volcano_plot <- ggplot(
  volcano_df,
  aes(
    x = log2FoldChange,
    y = neg_log10_padj,
    color = regulation
  )
) +

  geom_point(
    size = 1,
    alpha = 0.6
  ) +

  # Garis batas log2FoldChange
  geom_vline(
    xintercept = c(
      -lfc_threshold,
      lfc_threshold
    ),
    linetype = "dashed",
    color = "gray30"
  ) +

  # Garis batas adjusted p-value
  geom_hline(
    yintercept = padj_line,
    linetype = "dashed",
    color = "gray30"
  ) +

  scale_color_manual(
    values = volcano_colors,
    breaks = c(
      "Upregulated",
      "Downregulated",
      "Not Significant"
    ),
    labels = c(
      "Upregulated (7.141)",
      "Downregulated (5.326)",
      "Not Significant (28.129)"
    )
  ) +

  labs(
    title = "Volcano Plot: TNBC vs Normal",
    subtitle = "|log2FoldChange| >= 1 dan padj < 0.05",
    x = "log2FoldChange (TNBC vs Normal)",
    y = expression(-log[10](padj)),
    color = "Kategori Gen",
    caption = paste0(
      "TCGA-BRCA | 40.596 gen divisualisasikan | ",
      "11.915 gen dengan padj NA tidak ditampilkan"
    )
  ) +

  theme_bw(base_size = 12) +

  theme(
    plot.title = element_text(
      face = "bold",
      size = 16,
      hjust = 0.5
    ),

    plot.subtitle = element_text(
      hjust = 0.5,
      size = 11
    ),

    axis.title = element_text(
      face = "bold"
    ),

    legend.position = "bottom",

    legend.title = element_text(
      face = "bold"
    ),

    panel.grid.minor = element_blank(),

    plot.caption = element_text(
      color = "gray40",
      hjust = 0.5,
      size = 10
    )
  ) +

  guides(
    color = guide_legend(
      override.aes = list(
        size = 3,
        alpha = 1
      )
    )
  )

# Menampilkan Volcano Plot
print(volcano_plot)

## -------------------------------------------------------------
# Menyimpan Volcano Plot dengan resolusi 300 DPI
ggsave(
  filename = "figures/Volcano_TNBC_vs_Normal.png",
  plot = volcano_plot,
  width = 10,
  height = 7,
  units = "in",
  dpi = 300,
  bg = "white"
)

# Memeriksa keberadaan file
file.exists(
  "figures/Volcano_TNBC_vs_Normal.png"
)


## -------------------------------------------------------------
# Mengambil ID 20 gen teratas
heatmap_gene_ids <- top20_genes$gene_id

# Mengambil data ekspresi 20 gen teratas
heatmap_matrix <- vst_matrix[
  heatmap_gene_ids,
  ,
  drop = FALSE
]

# Menggunakan nama gen sebagai label baris
rownames(heatmap_matrix) <- top20_genes$gene_name

# Memeriksa dimensi matriks
dim(heatmap_matrix)

# Menampilkan contoh matriks ekspresi
print(
  heatmap_matrix[1:5, 1:5]
)

# Memeriksa kesesuaian matriks
stopifnot(
  nrow(heatmap_matrix) == 20,
  ncol(heatmap_matrix) == 241,
  all(is.finite(heatmap_matrix)),
  all(apply(heatmap_matrix, 1, sd) > 0)
)

## -------------------------------------------------------------
# Membuat anotasi kondisi sampel
annotation_col <- data.frame(
  Kondisi = model_metadata$condition,
  row.names = rownames(model_metadata)
)

# Menyesuaikan urutan anotasi dengan matriks
annotation_col <- annotation_col[
  colnames(heatmap_matrix),
  ,
  drop = FALSE
]

# Menentukan warna anotasi
annotation_colors <- list(
  Kondisi = c(
    "Normal" = "#4E79A7",
    "TNBC" = "#E15759"
  )
)

# Memeriksa jumlah sampel
table(annotation_col$Kondisi)

# Memastikan identitas dan urutan sampel sesuai
stopifnot(
  identical(
    rownames(annotation_col),
    colnames(heatmap_matrix)
  )
)

## -------------------------------------------------------------
# Menentukan gradasi warna ekspresi gen
heatmap_colors <- colorRampPalette(
  c("#2166AC", "#FFFFFF", "#B2182B")
)(100)

# Membuat Clustered Heatmap
heatmap_plot <- pheatmap(
  heatmap_matrix,

  # Standardisasi ekspresi setiap gen
  scale = "row",

  # Pengelompokan gen dan sampel
  cluster_rows = TRUE,
  cluster_cols = TRUE,

  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",

  # Anotasi kondisi sampel
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,

  # Pengaturan tampilan
  color = heatmap_colors,
  border_color = NA,

  show_rownames = TRUE,
  show_colnames = FALSE,

  fontsize = 11,
  fontsize_row = 10,

  treeheight_row = 50,
  treeheight_col = 50,

  main = "Clustered Heatmap: Top 20 DEG TNBC vs Normal"
)

## -------------------------------------------------------------
# Membuka perangkat penyimpanan PNG
png(
  filename = "figures/Heatmap_Top20_TNBC_vs_Normal.png",
  width = 3600,
  height = 2400,
  res = 300,
  bg = "white"
)

# Menampilkan heatmap pada perangkat PNG
grid::grid.newpage()
grid::grid.draw(heatmap_plot$gtable)

# Menutup perangkat penyimpanan
dev.off()

# Memeriksa keberadaan file
file.exists(
  "figures/Heatmap_Top20_TNBC_vs_Normal.png"
)

