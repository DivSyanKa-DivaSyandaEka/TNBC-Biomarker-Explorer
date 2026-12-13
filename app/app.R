# Load packages
library(shiny)
library(bslib)
library(ggplot2)
library(plotly)
library(DT)
library(pheatmap)
library(dplyr)
library(scales)
library(bsicons)

# Load application data
app_data <- readRDS("data/app_data.rds")

# Project information
project_info <- app_data$project
app_settings <- app_data$settings
dataset_info <- app_data$overview

# Bioinformatics results
qc_data <- app_data$quality_control
pca_data <- app_data$pca$scores
pca_variance <- app_data$pca$variance

de_data <- app_data$differential_expression$results
de_summary <- app_data$differential_expression$summary

# Gene expression data
expression_matrix <- app_data$heatmap$expression
sample_annotation <- app_data$heatmap$sample_annotation
gene_annotation <- app_data$heatmap$gene_annotation

# Machine learning and biomarkers
ml_data <- app_data$machine_learning
biomarker_data <- app_data$biomarkers

# Application colors
app_colors <- c(
  cream = "#F8FAFC",
  rose = "#D65B88",
  sage = "#389E98",
  blue = "#527DC5",
  slate = "#24365B",
  grey = "#DCE3EC"
)

condition_colors <- c(
  Normal = "#389E98",
  TNBC = "#D65B88"
)

regulation_colors <- c(
  Upregulated = "#D65B88",
  Downregulated = "#527DC5",
  "Not Significant" = "#CBD5E1"
)

# Default analysis settings
default_log2fc <- app_settings$default_log2fc
default_padj <- app_settings$default_padj
default_top_n <- app_settings$default_top_n


# Application theme
app_theme <- bs_theme(
  version = 5,
  bg = app_colors["cream"],
  fg = app_colors["slate"],
  primary = app_colors["sage"],
  secondary = app_colors["rose"],
  success = app_colors["sage"],
  info = app_colors["blue"],
  danger = app_colors["rose"],
  base_font = font_collection(
    "Inter", "Segoe UI", "Arial", "sans-serif"
  ),
  heading_font = font_collection(
    "Inter", "Segoe UI", "Arial", "sans-serif"
  )
)

# Page heading
page_heading <- function(title, description) {
  div(
    class = "page-heading",
    tags$h2(title),
    tags$p(description)
  )
}

# Sidebar navigation
nav_item <- function(id, label, icon) {
  actionLink(
    inputId = id,
    label = label,
    icon = bs_icon(icon),
    class = "sidebar-link"
  )
}

# Sidebar section
nav_section <- function(title, ...) {
  div(
    class = "sidebar-section",
    div(class = "sidebar-label", title),
    ...
  )
}

# Summary card
summary_card <- function(title, output_id, icon) {
  div(
    class = "summary-card",
    div(
      class = "summary-card-icon",
      bs_icon(icon)
    ),
    div(
      class = "summary-card-content",
      div(class = "summary-card-label", title),
      div(
        class = "summary-card-value",
        textOutput(output_id)
      )
    )
  )
}

# Analysis card
analysis_card <- function(title, ..., description = NULL) {
  card(
    class = "analysis-card",
    card_header(title),
    if (!is.null(description)) {
      div(class = "analysis-description", description)
    },
    ...
  )
}


# Application sidebar
app_sidebar <- div(
  class = "app-sidebar",
  
  div(
    class = "sidebar-brand",
    div(
      class = "brand-icon",
      tags$img(
        src = "tnbc-logo.svg",
        alt = "TNBC Logo",
        width = "32px",
        height = "32px"
      )
    ),
    div(
      class = "brand-text",
      tags$h4("TNBC"),
      tags$span("Biomarker Explorer")
    )
  ),
  
  nav_section(
    "GENERAL",
    nav_item("nav_overview", "Overview", "house"),
    nav_item(
      "nav_dataset",
      "Dataset & Quality Control",
      "database"
    )
  ),
  
  nav_section(
    "BIOINFORMATICS",
    nav_item("nav_pca", "PCA Analysis", "diagram-3"),
    nav_item(
      "nav_dge",
      "Differential Expression",
      "graph-up"
    ),
    nav_item(
      "nav_heatmap",
      "Clustered Heatmap",
      "grid-3x3-gap"
    ),
    nav_item("nav_genes", "Gene Explorer", "search")
  ),
  
  nav_section(
    "MACHINE LEARNING",
    nav_item(
      "nav_models",
      "Model Evaluation",
      "bar-chart-line"
    ),
    nav_item(
      "nav_biomarkers",
      "Biomarker Explorer",
      "bullseye"
    )
  ),
  
  nav_section(
    "INFORMATION",
    nav_item("nav_about", "About Project", "info-circle")
  ),
  
  div(
    class = "sidebar-footer",
    tags$p("Bioinformatics Project"),
    tags$small("Data Science · UNESA"),
    tags$small("Academic Year 2026/2027")
  )
)


# Shared differential expression controls
analysis_controls <- div(
  class = "analysis-controls",
  
  div(
    class = "controls-heading",
    tags$h5("Analysis Settings"),
    tags$p(
      "Adjust the thresholds to explore differentially expressed genes."
    )
  ),
  
  layout_columns(
    sliderInput(
      inputId = "log2fc",
      label = "Absolute Log2 Fold Change",
      min = 0,
      max = 5,
      value = default_log2fc,
      step = 0.1,
      width = "100%"
    ),
    
    sliderInput(
      inputId = "padj",
      label = "Adjusted P-value",
      min = 0.001,
      max = 0.1,
      value = default_padj,
      step = 0.001,
      width = "100%"
    ),
    
    div(
      class = "reset-control",
      actionButton(
        inputId = "reset_filters",
        label = "Reset Filters",
        icon = bs_icon("arrow-counterclockwise"),
        class = "btn-outline-secondary"
      )
    ),
    
    col_widths = c(5, 5, 2)
  ),
  
  div(
    class = "controls-note",
    bs_icon("info-circle"),
    tags$span(
      "Filters are shared across Differential Expression, 
      Clustered Heatmap, and Gene Explorer."
    )
  )
)


# Application interface
ui <- page_fluid(
  theme = app_theme,
  title = "TNBC Biomarker Explorer",
  
  tags$head(
    tags$link(
      rel = "stylesheet",
      type = "text/css",
      href = "style.css"
    )
  ),
  
  div(
    class = "app-layout",
    
    app_sidebar,
    
    div(
      class = "app-main",
      
      div(
        class = "app-content",
        
        uiOutput("shared_page_heading"),
        
        conditionalPanel(
          condition = paste(
            "output.current_page == 'dge' ||",
            "output.current_page == 'heatmap' ||",
            "output.current_page == 'genes'"
          ),
          analysis_controls
        ),
        
        uiOutput("page_content")
      )
    )
  )
)


# Overview page
overview_page <- function() {
  tagList(
    div(
      class = "hero-section",
      
      div(
        class = "hero-content",
        
        div(
          class = "hero-label",
          "BIOINFORMATICS RESEARCH PLATFORM"
        ),
        
        tags$h1("Explore the Biology Behind TNBC"),
        
        tags$p(
          "Platform eksplorasi ekspresi gen diferensial dan
          kandidat biomarker Triple-Negative Breast Cancer
          menggunakan data transkriptomik TCGA-BRCA."
        ),
        
        div(
          class = "hero-actions",
          
          actionButton(
            "explore_analysis",
            "Explore Analysis",
            icon = bs_icon("arrow-right"),
            class = "btn-primary"
          ),
          
          actionButton(
            "explore_project",
            "About Project",
            class = "btn-outline-secondary"
          )
        )
      ),
      
      div(
        class = "hero-illustration",
        tags$img(
          src = "tnbc-logo.svg",
          alt = "TNBC Illustration",
          width = "140px",
          height = "140px",
          style = "opacity: 0.65;"
        )
      )
    ),
    
    layout_columns(
      summary_card(
        "Total Samples",
        "overview_samples",
        "people"
      ),
      
      summary_card(
        "Total Genes",
        "overview_genes",
        "database"
      ),
      
      summary_card(
        "Significant DEGs",
        "overview_degs",
        "graph-up"
      ),
      
      summary_card(
        "Priority Biomarkers",
        "overview_biomarkers",
        "bullseye"
      ),
      
      col_widths = c(3, 3, 3, 3)
    ),
    
    div(
      class = "overview-note",
      paste0(
        "Ringkasan DEG menggunakan threshold default: |log2FC| ≥ ",
        default_log2fc,
        " dan adjusted p-value < ",
        default_padj,
        "."
      )
    ),
    
    
    layout_columns(
      analysis_card(
        "Sample Distribution",
        plotlyOutput("overview_sample_plot", height = "260px"),
        description = paste(
          "Distribusi sampel jaringan normal dan TNBC",
          "yang digunakan dalam penelitian."
        )
      ),
      
      analysis_card(
        "Differential Expression Summary",
        plotlyOutput("overview_dge_plot", height = "260px"),
        description = paste(
          "Distribusi kategori ekspresi gen berdasarkan",
          "threshold signifikansi default."
        )
      ),
      
      col_widths = c(5, 7)
    ),
    
    
    div(
      class = "section-heading",
      tags$h4("Sustainable Development Goals"),
      tags$p(
        "Kontribusi penelitian terhadap kesehatan
        dan praktik sains terbuka."
      )
    ),
    
    layout_columns(
      div(
        class = "sdg-card",
        
        div(
          class = "sdg-icon sdg-health",
          bs_icon("heart-pulse")
        ),
        
        tags$h5("SDG 3"),
        tags$h6("Good Health and Well-being"),
        
        tags$p(
          "Mendukung penelitian kanker payudara melalui
          eksplorasi ekspresi gen dan identifikasi kandidat
          biomarker TNBC."
        )
      ),
      
      div(
        class = "sdg-card",
        
        div(
          class = "sdg-icon sdg-science",
          bs_icon("unlock")
        ),
        
        tags$h5("SDG 12"),
        tags$h6("Responsible Consumption and Production"),
        
        tags$p(
          "Mendukung pemanfaatan kembali dataset publik,
          transparansi metodologi, dan reprodusibilitas
          penelitian melalui prinsip sains terbuka."
        )
      ),
      
      col_widths = c(6, 6)
    ),
    
    card(
      class = "analysis-card",
      card_header("Open Science & Data Sources"),
      
      card_body(
        style = "padding: 14px 20px; gap: 8px;",
        
        tags$p(
          class = "analysis-description",
          style = "padding: 0; margin: 0 0 6px;",
          paste(
            "Informasi sumber data untuk mendukung transparansi",
            "dan reprodusibilitas penelitian."
          )
        ),
        
        div(
          class = "source-information",
          
          tags$dl(
            tags$dt("Dataset"),
            tags$dd("The Cancer Genome Atlas – Breast Invasive Carcinoma"),
            
            tags$dt("Project Identifier"),
            tags$dd(project_info$dataset),
            
            tags$dt("Data Repository"),
            tags$dd(
              tags$a(
                "NCI Genomic Data Commons",
                href = "https://portal.gdc.cancer.gov/",
                target = "_blank",
                rel = "noopener noreferrer"
              )
            ),
            
            tags$dt("Original Publication"),
            
            tags$dd(
              "The Cancer Genome Atlas Network (2012). ",
              tags$a(
                "Comprehensive molecular portraits of human breast tumours.",
                href = "https://doi.org/10.1038/nature11412",
                target = "_blank",
                rel = "noopener noreferrer"
              ),
              " Nature, 490, 61–70."
            ),
            
            tags$dt("Data License and Access"),
            
            tags$dd(
              "Open Access (RNA-seq data used in this study). Use follows the NIH Genomic Data Sharing Policy and ",
              tags$a(
                "NCI GDC Data Access Policies",
                href = "https://gdc.cancer.gov/access-data/data-access-policies",
                target = "_blank",
                rel = "noopener noreferrer"
              ),
              "."
            )
          )
        )
      )
    )
  )
}

# Overview outputs
overview_server <- function(output) {
  
  output$overview_samples <- renderText({
    comma(dataset_info$total_samples)
  })
  
  output$overview_genes <- renderText({
    comma(dataset_info$total_genes)
  })
  
  output$overview_degs <- renderText({
    count <- de_summary$Count[
      de_summary$Metric == "Significant DEGs"
    ]
    
    comma(count)
  })
  
  output$overview_biomarkers <- renderText({
    comma(nrow(biomarker_data$priority_candidates))
  })
  
  output$overview_sample_plot <- renderPlotly({
    
    samples <- dataset_info$sample_distribution
    
    plot_ly(
      data = samples,
      labels = ~Condition,
      values = ~Count,
      type = "pie",
      hole = 0.65,
      sort = FALSE,
      textinfo = "percent",
      textposition = "inside",
      insidetextfont = list(
        color = "#FFFFFF",
        size = 13
      ),
      hovertemplate = paste0(
        "%{label}<br>",
        "Samples: %{value}<br>",
        "Percentage: %{percent}",
        "<extra></extra>"
      ),
      marker = list(
        colors = unname(
          condition_colors[as.character(samples$Condition)]
        ),
        line = list(
          color = "#FFFFFF",
          width = 3
        )
      )
    ) %>%
      layout(
        paper_bgcolor = "rgba(0,0,0,0)",
        showlegend = TRUE,
        
        legend = list(
          orientation = "h",
          x = 0.5,
          xanchor = "center",
          y = -0.1
        ),
        
        annotations = list(
          list(
            text = paste0(
              "<b>",
              comma(dataset_info$total_samples),
              "</b><br>Samples"
            ),
            x = 0.5,
            y = 0.5,
            showarrow = FALSE,
            font = list(
              size = 18,
              color = app_colors["slate"]
            )
          )
        ),
        
        margin = list(
          l = 20,
          r = 20,
          t = 20,
          b = 50
        )
      ) %>%
      config(displayModeBar = FALSE)
  })
  
  output$overview_dge_plot <- renderPlotly({
    
    categories <- c(
      "Upregulated",
      "Downregulated",
      "Not significant",
      "Adjusted p-value NA"
    )
    
    dge <- de_summary[
      match(categories, de_summary$Metric),
      ,
      drop = FALSE
    ]
    
    dge$Category <- c(
      "Upregulated",
      "Downregulated",
      "Not Significant",
      "Padj Not Available"
    )
    
    bar_colors <- c(
      "#D65B88",
      "#527DC5",
      "#CBD5E1",
      "#94A3B8"
    )
    
    plot_ly(
      data = dge,
      x = ~Count,
      y = ~Category,
      type = "bar",
      orientation = "h",
      text = ~comma(Count),
      textposition = "outside",
      cliponaxis = FALSE,
      marker = list(
        color = bar_colors
      ),
      hovertemplate = paste0(
        "%{y}<br>",
        "Genes: %{x:,}",
        "<extra></extra>"
      )
    ) %>%
      layout(
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        showlegend = FALSE,
        
        xaxis = list(
          title = "Number of Genes",
          range = c(0, max(dge$Count) * 1.25),
          gridcolor = "#DCE3EC",
          zeroline = FALSE
        ),
        
        yaxis = list(
          title = "",
          categoryorder = "array",
          categoryarray = dge$Category,
          autorange = "reversed"
        ),
        
        margin = list(
          l = 135,
          r = 35,
          t = 20,
          b = 50
        )
      ) %>%
      config(displayModeBar = FALSE)
  })
}


# Dataset and quality control page
dataset_page <- function() {
  tagList(
    page_heading(
      "Dataset & Quality Control",
      paste(
        "Eksplorasi karakteristik dataset TCGA-BRCA",
        "dan kualitas data transkriptomik sebelum analisis."
      )
    ),
    
    layout_columns(
      summary_card(
        "Total Samples",
        "dataset_samples",
        "people"
      ),
      
      summary_card(
        "Normal Samples",
        "dataset_normal",
        "person-check"
      ),
      
      summary_card(
        "TNBC Samples",
        "dataset_tnbc",
        "activity"
      ),
      
      summary_card(
        "QC Flagged Samples",
        "dataset_flagged",
        "exclamation-triangle"
      ),
      
      col_widths = c(3, 3, 3, 3)
    ),
    
    layout_columns(
      card(
        class = "analysis-card",
        card_header("Dataset Information"),
        
        card_body(
          style = "padding: 14px 20px; gap: 8px;",
          
          div(
            class = "source-information",
            style = "width: 100%;",
            
            tags$dl(
              tags$dt("Dataset"),
              tags$dd(project_info$dataset),
              
              tags$dt("Data Type"),
              tags$dd("RNA Sequencing (RNA-seq)"),
              
              tags$dt("Cancer Type"),
              tags$dd("Triple-Negative Breast Cancer"),
              
              tags$dt("Comparison"),
              tags$dd(project_info$classification),
              
              tags$dt("Data Source"),
              tags$dd("NCI Genomic Data Commons"),
              
              tags$dt("Analysis Method"),
              tags$dd("DESeq2, Random Forest, and SVM")
            )
          )
        )
      ),
      
      card(
        class = "analysis-card",
        card_header("Workflow Distribution"),
        
        card_body(
          style = "padding: 14px 20px; gap: 8px;",
          
          tags$p(
            class = "analysis-description",
            style = "padding: 0; margin: 0;",
            "Distribusi sampel berdasarkan kelompok workflow pemrosesan data."
          ),
          
          plotlyOutput(
            "dataset_workflow_plot",
            width = "100%",
            height = "210px"
          )
        )
      ),
      
      col_widths = c(5, 7)
    ),
    
    
    analysis_card(
      "Preprocessing Summary",
      description = "Perbandingan karakteristik dataset sebelum dan sesudah preprocessing.",
      DTOutput("preprocessing_table", height = "auto")
    ),
    
    div(
      class = "section-heading",
      
      tags$h4("Sample Quality Assessment"),
      
      tags$p(
        "Evaluasi distribusi library size, jumlah gen
        terdeteksi, dan persentase gen terdeteksi
        pada masing-masing kelompok sampel."
      )
    ),
    
    layout_columns(
      analysis_card(
        "Library Size Distribution",
        
        plotlyOutput(
          "qc_library_plot",
          height = "260px"
        ),
        
        description = paste(
          "Distribusi total read counts pada setiap",
          "kelompok kondisi sampel."
        )
      ),
      
      analysis_card(
        "Detected Genes Distribution",
        
        plotlyOutput(
          "qc_detected_plot",
          height = "260px"
        ),
        
        description = paste(
          "Distribusi jumlah gen dengan ekspresi",
          "yang terdeteksi pada setiap sampel."
        )
      ),
      
      col_widths = c(6, 6)
    ),
    
    analysis_card(
      "Percentage of Detected Genes",
      
      plotlyOutput(
        "qc_percentage_plot",
        height = "260px"
      ),
      
      description = paste(
        "Persentase gen terdeteksi pada masing-masing",
        "sampel berdasarkan hasil quality control."
      )
    ),
    
    div(
      class = "analysis-card",
      
      div(
        class = "card-header",
        "Sample Quality Control Table"
      ),
      
      div(
        class = "analysis-description",
        "Informasi kualitas setiap sampel dengan filter kondisi, workflow, dan status QC."
      ),
      
      div(
        class = "qc-toolbar",
        
        textInput(
          "qc_search",
          "Search",
          value = "",
          placeholder = "Search..."
        ),
        
        selectInput(
          "qc_condition",
          "Sample Condition",
          choices = c("All", "Normal", "TNBC"),
          selected = "All"
        ),
        
        selectInput(
          "qc_workflow",
          "Workflow",
          choices = c(
            "All",
            sort(unique(as.character(qc_data$Workflow)))
          ),
          selected = "All"
        ),
        
        selectInput(
          "qc_entries",
          "Show entries",
          choices = c(10, 25, 50, 100),
          selected = 10
        ),
        
        checkboxInput(
          "qc_flagged_only",
          "Flagged only",
          value = FALSE
        ),
        
        downloadButton(
          "download_qc",
          "Download CSV",
          class = "btn-outline-secondary"
        )
      ),
      
      DTOutput(
        "qc_sample_table",
        height = "auto",
        fill = FALSE
      )
      
    ),
    
    div(
      class = "research-disclaimer",
      
      bs_icon("info-circle"),
      
      div(
        tags$strong("Quality Control Note"),
        
        tags$p(
          "Status flagged menunjukkan sampel yang
          terindikasi outlier berdasarkan pemeriksaan
          quality control sebelumnya. Status tersebut
          tidak secara otomatis menunjukkan bahwa
          sampel harus dikeluarkan dari analisis."
        )
      )
    )
  )
}


# Quality control boxplot
qc_boxplot <- function(variable, axis_title) {
  
  plot_data <- qc_data
  
  plot_data$Value <- plot_data[[variable]]
  
  plot_data$Hover <- paste0(
    "Sample: ", plot_data$Sample,
    "<br>Condition: ", plot_data$Condition,
    "<br>Workflow: ", plot_data$Workflow,
    "<br>", axis_title, ": ",
    comma(plot_data$Value)
  )
  
  plot_ly(
    data = plot_data,
    x = ~Condition,
    y = ~Value,
    color = ~Condition,
    colors = condition_colors,
    type = "box",
    boxpoints = "all",
    jitter = 0.3,
    pointpos = 0,
    text = ~Hover,
    hoverinfo = "text",
    marker = list(
      size = 5,
      opacity = 0.6
    ),
    line = list(width = 1.5)
  ) %>%
    layout(
      paper_bgcolor = "rgba(0,0,0,0)",
      plot_bgcolor = "rgba(0,0,0,0)",
      showlegend = FALSE,
      
      xaxis = list(
        title = "",
        categoryorder = "array",
        categoryarray = c("Normal", "TNBC")
      ),
      
      yaxis = list(
        title = axis_title,
        gridcolor = "#DCE3EC",
        zeroline = FALSE
      ),
      
      margin = list(
        l = 65,
        r = 15,
        t = 10,
        b = 40
      )
    ) %>%
    config(
      displaylogo = FALSE,
      responsive = TRUE
    )
}


# Dataset and quality control outputs
dataset_server <- function(input, output) {
  
  output$dataset_samples <- renderText({
    comma(dataset_info$total_samples)
  })
  
  output$dataset_normal <- renderText({
    comma(dataset_info$total_normal)
  })
  
  output$dataset_tnbc <- renderText({
    comma(dataset_info$total_tnbc)
  })
  
  output$dataset_flagged <- renderText({
    
    flagged <- qc_data$Library_Size_Outlier |
      qc_data$Detected_Genes_Outlier
    
    comma(sum(flagged, na.rm = TRUE))
  })
  
  # Workflow distribution
  output$dataset_workflow_plot <- renderPlotly({
    
    workflow <- dataset_info$workflow_distribution
    
    plot_ly(
      data = workflow,
      x = ~Workflow,
      y = ~Count,
      type = "bar",
      text = ~comma(Count),
      textposition = "outside",
      cliponaxis = FALSE,
      
      marker = list(
        color = rep(
          c("#389E98", "#527DC5"),
          length.out = nrow(workflow)
        )
      ),
      
      hovertemplate = paste0(
        "%{x}<br>",
        "Samples: %{y}",
        "<extra></extra>"
      )
    ) %>%
      layout(
        autosize = TRUE,
        bargap = 0.55,
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        showlegend = FALSE,
        
        xaxis = list(
          title = "",
          tickfont = list(size = 12)
        ),
        
        yaxis = list(
          title = "Number of Samples",
          range = c(0, max(workflow$Count) * 1.15),
          gridcolor = "#DCE3EC",
          zeroline = FALSE
        ),
        
        margin = list(
          l = 55,
          r = 15,
          t = 10,
          b = 30
        )
      ) %>%
      config(displayModeBar = FALSE)
  })
  
  # Preprocessing summary
  output$preprocessing_table <- renderDT({
    data <- dataset_info$preprocessing
    
    format_value <- function(x) {
      ifelse(
        x == trunc(x),
        formatC(x, format = "f", digits = 0, big.mark = ","),
        formatC(x, format = "f", digits = 2, big.mark = ",")
      )
    }
    
    data$Sebelum <- format_value(data$Sebelum)
    data$Sesudah <- format_value(data$Sesudah)
    
    datatable(
      data,
      rownames = FALSE,
      colnames = c("Parameter", "Before", "After"),
      class = "compact stripe",
      options = list(
        dom = "t",
        paging = FALSE,
        searching = FALSE,
        ordering = FALSE,
        autoWidth = FALSE,
        scrollX = FALSE,
        columnDefs = list(
          list(width = "50%", targets = 0),
          list(width = "25%", targets = c(1, 2)),
          list(className = "dt-right", targets = c(1, 2))
        )
      )
    )
  })
  
  # Quality control visualizations
  output$qc_library_plot <- renderPlotly({
    qc_boxplot(
      "Library_Size",
      "Library Size"
    )
  })
  
  output$qc_detected_plot <- renderPlotly({
    qc_boxplot(
      "Detected_Genes",
      "Detected Genes"
    )
  })
  
  output$qc_percentage_plot <- renderPlotly({
    qc_boxplot(
      "Percentage_Detected",
      "Detected Genes (%)"
    )
  })
  
  # Filter sample quality control data
  filtered_qc <- reactive({
    
    req(
      input$qc_condition,
      input$qc_workflow
    )
    
    data <- qc_data
    
    data$QC_Flagged <- data$Library_Size_Outlier |
      data$Detected_Genes_Outlier
    
    if (input$qc_condition != "All") {
      data <- data[
        data$Condition == input$qc_condition,
        ,
        drop = FALSE
      ]
    }
    
    if (input$qc_workflow != "All") {
      data <- data[
        data$Workflow == input$qc_workflow,
        ,
        drop = FALSE
      ]
    }
    
    if (isTRUE(input$qc_flagged_only)) {
      data <- data[
        data$QC_Flagged %in% TRUE,
        ,
        drop = FALSE
      ]
    }
    
    data
  })
  
  # Sample quality control table
  searched_qc <- reactive({
    
    data <- filtered_qc()
    query <- input$qc_search
    
    if (!is.null(query) && nzchar(trimws(query))) {
      query <- tolower(trimws(query))
      
      matched <- apply(data, 1, function(row) {
        any(grepl(
          query,
          tolower(as.character(row)),
          fixed = TRUE
        ), na.rm = TRUE)
      })
      
      data <- data[matched, , drop = FALSE]
    }
    
    data
  })
  
  output$qc_sample_table <- renderDT({
    
    data <- searched_qc()
    
    datatable(
      data,
      rownames = FALSE,
      filter = "none",
      class = "stripe hover compact",
      selection = "none",
      
      colnames = c(
        "Sample",
        "Condition",
        "Workflow",
        "Library Size",
        "Detected Genes",
        "Detected Genes (%)",
        "Library Size Outlier",
        "Detected Genes Outlier",
        "QC Flagged"
      ),
      
      options = list(
        dom = "t<'qc-table-footer'ip>",
        pageLength = as.integer(req(input$qc_entries)),
        scrollX = FALSE,
        scrollY = "",
        autoWidth = FALSE,
        ordering = TRUE
      )
    ) %>%
      formatRound(
        columns = c(
          "Library_Size",
          "Detected_Genes"
        ),
        digits = 0
      ) %>%
      formatRound(
        columns = "Percentage_Detected",
        digits = 2
      )
    
  }, server = TRUE)
  
  # Download filtered quality control data
  output$download_qc <- downloadHandler(
    
    filename = function() {
      paste0(
        "TNBC_sample_quality_control_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      write.csv(
        searched_qc(),
        file,
        row.names = FALSE
      )
    }
  )
}

# PCA analysis page
pca_page <- function() {
  tagList(
    page_heading(
      "Principal Component Analysis",
      paste(
        "Eksplorasi pola pengelompokan sampel Normal dan TNBC",
        "berdasarkan variasi profil ekspresi gen."
      )
    ),
    
    layout_columns(
      summary_card(
        "Total Samples",
        "pca_samples",
        "people"
      ),
      
      summary_card(
        "PC1 Explained Variance",
        "pca_pc1",
        "graph-up"
      ),
      
      summary_card(
        "PC2 Explained Variance",
        "pca_pc2",
        "graph-up"
      ),
      
      summary_card(
        "Combined Variance",
        "pca_combined",
        "pie-chart"
      ),
      
      col_widths = c(3, 3, 3, 3)
    ),
    
    card(
      class = "analysis-card",
      fill = FALSE,
      
      card_header("Interactive PCA Plot"),
      
      card_body(
        fillable = FALSE,
        
        div(
          class = "analysis-description",
          paste(
            "Setiap titik merepresentasikan satu sampel.",
            "Arahkan kursor pada titik untuk melihat informasi",
            "sampel, workflow, koordinat PCA, dan status QC."
          )
        ),
        
        div(
          class = "pca-toolbar",
          
          selectInput(
            "pca_condition",
            "Sample Condition",
            choices = c("All", "Normal", "TNBC"),
            selected = "All",
            width = "100%"
          ),
          
          selectInput(
            "pca_workflow",
            "Workflow",
            choices = c(
              "All",
              sort(unique(as.character(pca_data$Workflow)))
            ),
            selected = "All",
            width = "100%"
          ),
          
          checkboxInput(
            "pca_highlight_qc",
            "Highlight QC flagged samples",
            value = TRUE
          )
        ),
        
        textOutput("pca_displayed_samples"),
        
        plotlyOutput(
          "pca_scatter_plot",
          height = "480px"
        )
      )
    ),
    
    card(
      class = "analysis-card",
      fill = FALSE,
      
      card_header("Explained Variance"),
      
      card_body(
        fillable = FALSE,
        
        div(
          class = "analysis-description",
          "Proporsi variansi yang dijelaskan oleh setiap principal component."
        ),
        
        selectInput(
          "pca_n_components",
          "Number of Components",
          choices = c(5, 10, 15, 20),
          selected = 10,
          width = "200px"
        ),
        
        plotlyOutput(
          "pca_variance_plot",
          height = "300px"
        )
      )
    ),
    
    card(
      class = "analysis-card",
      fill = FALSE,
      
      card_header("Cumulative Explained Variance"),
      
      card_body(
        fillable = FALSE,
        
        div(
          class = "analysis-description",
          "Akumulasi persentase variansi berdasarkan jumlah principal component."
        ),
        
        plotlyOutput(
          "pca_cumulative_plot",
          height = "280px"
        )
      )
    ),
    
    div(
      class = "analysis-card pca-summary-card",
      
      div(
        class = "card-header",
        "Principal Component Summary"
      ),
      
      DTOutput(
        "pca_variance_table",
        height = "auto",
        fill = FALSE
      )
    ),
    
    analysis_card(
      "Biological Interpretation",
      
      div(
        class = "interpretation-content",
        textOutput("pca_interpretation"),
        
        tags$p(
          "Pola pengelompokan pada PCA dapat digunakan
          untuk mengeksplorasi perbedaan profil ekspresi
          gen antara jaringan Normal dan TNBC."
        ),
        
        tags$p(
          "PCA merupakan analisis eksploratif dan tidak
          secara langsung membuktikan signifikansi
          perbedaan ekspresi gen maupun kemampuan
          klasifikasi suatu model."
        )
      )
    )
  )
}


# PCA analysis outputs
pca_server <- function(input, output) {
  
  pc1_variance <- pca_variance$Variance[
    pca_variance$Component == "PC1"
  ]
  
  pc2_variance <- pca_variance$Variance[
    pca_variance$Component == "PC2"
  ]
  
  combined_variance <- pc1_variance + pc2_variance
  
  output$pca_samples <- renderText({
    comma(nrow(pca_data))
  })
  
  output$pca_pc1 <- renderText({
    sprintf("%.2f%%", pc1_variance)
  })
  
  output$pca_pc2 <- renderText({
    sprintf("%.2f%%", pc2_variance)
  })
  
  output$pca_combined <- renderText({
    sprintf("%.2f%%", combined_variance)
  })
  
  # Filter displayed samples
  filtered_pca <- reactive({
    
    req(
      input$pca_condition,
      input$pca_workflow
    )
    
    data <- pca_data
    
    if (input$pca_condition != "All") {
      data <- data[
        data$Condition == input$pca_condition,
        ,
        drop = FALSE
      ]
    }
    
    if (input$pca_workflow != "All") {
      data <- data[
        data$Workflow == input$pca_workflow,
        ,
        drop = FALSE
      ]
    }
    
    data
  })
  
  output$pca_displayed_samples <- renderText({
    
    paste(
      "Displaying",
      nrow(filtered_pca()),
      "of",
      nrow(pca_data),
      "samples."
    )
  })
  
  # Interactive PCA scatter plot
  output$pca_scatter_plot <- renderPlotly({
    
    data <- filtered_pca()
    
    validate(
      need(
        nrow(data) > 0,
        "No samples match the selected filters."
      )
    )
    
    data$QC_Status <- ifelse(
      is.na(data$QC_Flagged),
      "Not Available",
      ifelse(data$QC_Flagged, "Flagged", "Not Flagged")
    )
    
    data$Hover <- paste0(
      "<b>", data$Sample, "</b>",
      "<br>Condition: ", data$Condition,
      "<br>Workflow: ", data$Workflow,
      "<br>PC1: ", round(data$PC1, 2),
      "<br>PC2: ", round(data$PC2, 2),
      "<br>QC Status: ", data$QC_Status
    )
    
    p <- plot_ly()
    
    for (condition in c("Normal", "TNBC")) {
      
      group_data <- data[
        data$Condition == condition,
        ,
        drop = FALSE
      ]
      
      if (nrow(group_data) > 0) {
        
        p <- p %>%
          add_trace(
            data = group_data,
            x = ~PC1,
            y = ~PC2,
            type = "scatter",
            mode = "markers",
            name = condition,
            text = ~Hover,
            hoverinfo = "text",
            
            marker = list(
              color = unname(condition_colors[condition]),
              size = 9,
              opacity = 0.8,
              line = list(
                color = "#FFFFFF",
                width = 0.7
              )
            )
          )
      }
    }
    
    if (isTRUE(input$pca_highlight_qc)) {
      
      flagged <- data[
        data$QC_Flagged %in% TRUE,
        ,
        drop = FALSE
      ]
      
      if (nrow(flagged) > 0) {
        
        p <- p %>%
          add_trace(
            data = flagged,
            x = ~PC1,
            y = ~PC2,
            type = "scatter",
            mode = "markers",
            name = "QC Flagged",
            text = ~Hover,
            hoverinfo = "text",
            
            marker = list(
              symbol = "circle-open",
              size = 15,
              color = "#24365B",
              line = list(width = 2)
            )
          )
      }
    }
    
    p %>%
      layout(
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        
        xaxis = list(
          title = sprintf(
            "PC1 (%.2f%%)",
            pc1_variance
          ),
          gridcolor = "#DCE3EC",
          zerolinecolor = "#CBD5E1"
        ),
        
        yaxis = list(
          title = sprintf(
            "PC2 (%.2f%%)",
            pc2_variance
          ),
          gridcolor = "#DCE3EC",
          zerolinecolor = "#CBD5E1"
        ),
        
        legend = list(
          orientation = "h",
          x = 0.5,
          xanchor = "center",
          y = -0.18
        ),
        
        hovermode = "closest",
        
        margin = list(
          l = 70,
          r = 30,
          t = 20,
          b = 80
        )
      ) %>%
      config(
        displaylogo = FALSE,
        responsive = TRUE,
        scrollZoom = TRUE
      )
  })
  
  # Selected principal components
  selected_variance <- reactive({
    
    req(input$pca_n_components)
    
    head(
      pca_variance,
      as.integer(input$pca_n_components)
    )
  })
  
  # Scree plot
  output$pca_variance_plot <- renderPlotly({
    
    data <- selected_variance()
    
    bar_colors <- ifelse(
      data$Component %in% c("PC1", "PC2"),
      "#389E98",
      "#527DC5"
    )
    
    plot_ly(
      data = data,
      x = ~Component,
      y = ~Variance,
      type = "bar",
      text = ~sprintf("%.2f%%", Variance),
      textposition = "outside",
      cliponaxis = FALSE,
      
      marker = list(
        color = bar_colors
      ),
      
      hovertemplate = paste0(
        "%{x}<br>",
        "Explained Variance: %{y:.2f}%",
        "<extra></extra>"
      )
    ) %>%
      layout(
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        showlegend = FALSE,
        
        xaxis = list(
          title = "Principal Component",
          categoryorder = "array",
          categoryarray = data$Component
        ),
        
        yaxis = list(
          title = "Explained Variance (%)",
          range = c(0, max(data$Variance) * 1.2),
          gridcolor = "#DCE3EC",
          zeroline = FALSE
        ),
        
        margin = list(
          l = 75,
          r = 25,
          t = 25,
          b = 60
        )
      ) %>%
      config(displaylogo = FALSE)
  })
  
  # Cumulative explained variance
  output$pca_cumulative_plot <- renderPlotly({
    
    data <- selected_variance()
    
    plot_ly(
      data = data,
      x = ~Component,
      y = ~Cumulative,
      type = "scatter",
      mode = "lines+markers",
      fill = "tozeroy",
      fillcolor = "rgba(136,183,181,0.15)",
      
      line = list(
        color = "#389E98",
        width = 3
      ),
      
      marker = list(
        color = "#389E98",
        size = 8
      ),
      
      hovertemplate = paste0(
        "%{x}<br>",
        "Cumulative Variance: %{y:.2f}%",
        "<extra></extra>"
      )
    ) %>%
      layout(
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        showlegend = FALSE,
        
        xaxis = list(
          title = "Principal Component",
          categoryorder = "array",
          categoryarray = data$Component
        ),
        
        yaxis = list(
          title = "Cumulative Variance (%)",
          range = c(0, 100),
          gridcolor = "#DCE3EC",
          zeroline = FALSE
        ),
        
        margin = list(
          l = 75,
          r = 25,
          t = 20,
          b = 60
        )
      ) %>%
      config(displaylogo = FALSE)
  })
  
  # Principal component summary table
  output$pca_variance_table <- renderDT({
    
    datatable(
      selected_variance(),
      rownames = FALSE,
      filter = "none",
      selection = "none",
      class = "stripe hover compact",
      
      colnames = c(
        "Component",
        "Explained Variance (%)",
        "Cumulative Variance (%)"
      ),
      
      options = list(
        dom = "t",
        paging = FALSE,
        scrollX = FALSE,
        autoWidth = FALSE,
        ordering = FALSE
      )
    ) %>%
      formatRound(
        columns = c("Variance", "Cumulative"),
        digits = 2
      )
    
  }, server = TRUE)
  
  # PCA interpretation
  output$pca_interpretation <- renderText({
    
    sprintf(
      paste(
        "Principal Component 1 (PC1) menjelaskan %.2f%%",
        "variansi data, sedangkan Principal Component 2",
        "(PC2) menjelaskan %.2f%%.",
        "Kedua komponen secara kumulatif menjelaskan",
        "%.2f%% dari total variansi data."
      ),
      pc1_variance,
      pc2_variance,
      combined_variance
    )
  })
}


# Shared differential expression filtering
create_de_reactive <- function(input) {
  
  reactive({
    
    req(input$log2fc, input$padj)
    
    data <- app_data$differential_expression$results
    
    available <- is.finite(data$padj) &
      is.finite(data$log2FoldChange)
    
    significant <- available &
      data$padj < input$padj &
      abs(data$log2FoldChange) >= input$log2fc
    
    data$regulation <- "Not Available"
    
    data$regulation[available] <- "Not Significant"
    
    data$regulation[
      significant & data$log2FoldChange > 0
    ] <- "Upregulated"
    
    data$regulation[
      significant & data$log2FoldChange < 0
    ] <- "Downregulated"
    
    data
  })
}

# Select significant genes
get_significant_genes <- function(data) {
  
  selected <- data[
    data$regulation %in% c(
      "Upregulated",
      "Downregulated"
    ),
    ,
    drop = FALSE
  ]
  
  selected[
    order(selected$padj, selected$gene_id),
    ,
    drop = FALSE
  ]
}


# Differential expression page
dge_page <- function() {
  tagList(
    
    layout_columns(
      summary_card(
        "Significant DEGs",
        "dge_significant",
        "graph-up"
      ),
      
      summary_card(
        "Upregulated",
        "dge_upregulated",
        "arrow-up-circle"
      ),
      
      summary_card(
        "Downregulated",
        "dge_downregulated",
        "arrow-down-circle"
      ),
      
      summary_card(
        "Not Significant",
        "dge_not_significant",
        "dash-circle"
      ),
      
      col_widths = c(3, 3, 3, 3)
    ),
    
    card(
      class = "analysis-card",
      fill = FALSE,
      
      card_header("Interactive Volcano Plot"),
      
      card_body(
        fillable = FALSE,
        
        div(
          class = "analysis-description",
          paste(
            "Visualisasi hubungan antara perubahan ekspresi gen",
            "dan signifikansi statistik berdasarkan threshold",
            "yang dipilih."
          )
        ),
        
        textOutput("volcano_status"),
        
        plotlyOutput(
          "volcano_plot",
          height = "440px"
        )
      )
    ),
    
    layout_columns(
      card(
        class = "analysis-card",
        fill = FALSE,
        
        card_header("Gene Regulation Distribution"),
        
        card_body(
          fillable = FALSE,
          
          plotlyOutput(
            "dge_distribution_plot",
            height = "220px"
          )
        )
      ),
      
      card(
        class = "analysis-card",
        fill = FALSE,
        
        card_header("Differential Expression Summary"),
        
        card_body(
          fillable = FALSE,
          
          DTOutput(
            "dge_summary_table",
            height = "auto",
            fill = FALSE
          )
        )
      ),
      
      col_widths = c(6, 6),
      fill = FALSE
    ),
    
    div(
      class = "analysis-card dge-table-card",
      
      div(
        class = "card-header",
        "Top Differentially Expressed Genes"
      ),
      
      div(
        class = "analysis-description",
        paste(
          "Gen signifikan diurutkan berdasarkan adjusted",
          "p-value terkecil sesuai threshold aktif."
        )
      ),
      
      div(
        class = "dge-toolbar",
        
        textInput(
          "dge_search",
          "Search",
          value = "",
          placeholder = "Search..."
        ),
        
        selectInput(
          "dge_top_n",
          "Number of Genes",
          choices = c(10, 20, 50, 100),
          selected = 20
        ),
        
        selectInput(
          "dge_direction",
          "Regulation",
          choices = c(
            "All Significant",
            "Upregulated",
            "Downregulated"
          ),
          selected = "All Significant"
        ),
        
        selectInput(
          "dge_entries",
          "Show entries",
          choices = c(10, 20, 50, 100),
          selected = 10
        ),
        
        downloadButton(
          "download_dge",
          "Download CSV",
          class = "btn-outline-secondary"
        )
      ),
      
      DTOutput(
        "dge_top_table",
        height = "auto",
        fill = FALSE
      )
    ),
    
    analysis_card(
      "Biological Interpretation",
      
      div(
        class = "interpretation-content",
        
        textOutput("dge_interpretation"),
        
        tags$p(
          "Gen upregulated memiliki ekspresi relatif lebih
          tinggi pada TNBC dibandingkan jaringan Normal,
          sedangkan gen downregulated memiliki ekspresi
          relatif lebih rendah."
        ),
        
        tags$p(
          "Perubahan ekspresi gen dapat digunakan sebagai
          dasar eksplorasi kandidat biomarker, tetapi
          signifikansi statistik saja belum membuktikan
          validitas klinis suatu biomarker."
        )
      )
    ),
    
    div(
      class = "research-disclaimer qc-note",
      
      bs_icon("info-circle"),
      
      div(
        tags$strong("Statistical Note"),
        
        tags$p(
          "Gen dengan adjusted p-value yang tidak tersedia
          tidak ditampilkan pada Volcano Plot dan tidak
          dikategorikan sebagai DEG signifikan."
        ),
        
        tags$p(
          "Perubahan threshold hanya memperbarui seleksi
          hasil DESeq2 yang sudah tersedia, bukan
          menjalankan ulang analisis DESeq2."
        )
      )
    )
  )
}


# Differential expression outputs
dge_server <- function(input, output, de_reactive) {
  
  regulation_colors <- c(
    "Upregulated" = "#D65B88",
    "Downregulated" = "#527DC5",
    "Not Significant" = "#CBD5E1",
    "Not Available" = "#94A3B8"
  )
  
  # Gene regulation summary
  regulation_summary <- reactive({
    
    data <- de_reactive()
    
    categories <- c(
      "Upregulated",
      "Downregulated",
      "Not Significant",
      "Not Available"
    )
    
    counts <- table(
      factor(
        data$regulation,
        levels = categories
      )
    )
    
    data.frame(
      Regulation = categories,
      Count = as.integer(counts),
      Percentage = as.numeric(counts) /
        nrow(data) * 100
    )
  })
  
  # Dynamic summary cards
  output$dge_significant <- renderText({
    
    data <- get_significant_genes(de_reactive())
    
    comma(nrow(data))
  })
  
  output$dge_upregulated <- renderText({
    
    data <- de_reactive()
    
    comma(
      sum(data$regulation == "Upregulated")
    )
  })
  
  output$dge_downregulated <- renderText({
    
    data <- de_reactive()
    
    comma(
      sum(data$regulation == "Downregulated")
    )
  })
  
  output$dge_not_significant <- renderText({
    
    data <- de_reactive()
    
    comma(
      sum(data$regulation == "Not Significant")
    )
  })
  
  # Volcano plot data
  volcano_data <- reactive({
    
    data <- de_reactive()
    
    data[
      is.finite(data$log2FoldChange) &
        is.finite(data$neg_log10_padj) &
        data$regulation != "Not Available",
      ,
      drop = FALSE
    ]
  })
  
  output$volcano_status <- renderText({
    
    data <- volcano_data()
    
    paste0(
      "Displaying ",
      comma(nrow(data)),
      " genes. Active thresholds: |log2FC| >= ",
      input$log2fc,
      " and adjusted p-value < ",
      input$padj,
      "."
    )
  })
  
  # Interactive volcano plot
  output$volcano_plot <- renderPlotly({
    
    data <- volcano_data()
    
    validate(
      need(
        nrow(data) > 0,
        "No valid gene statistics are available."
      )
    )
    
    data$Hover <- paste0(
      "<b>", data$gene_name, "</b>",
      "<br>Ensembl ID: ", data$gene_id,
      "<br>Gene Type: ", data$gene_type,
      "<br>Base Mean: ", round(data$baseMean, 2),
      "<br>Log2 Fold Change: ",
      round(data$log2FoldChange, 3),
      "<br>Adjusted P-value: ",
      formatC(data$padj, format = "e", digits = 3),
      "<br>Regulation: ", data$regulation
    )
    
    p <- plot_ly()
    
    categories <- c(
      "Not Significant",
      "Downregulated",
      "Upregulated"
    )
    
    for (category in categories) {
      
      group_data <- data[
        data$regulation == category,
        ,
        drop = FALSE
      ]
      
      if (nrow(group_data) > 0) {
        
        p <- p %>%
          add_trace(
            data = group_data,
            x = ~log2FoldChange,
            y = ~neg_log10_padj,
            type = "scattergl",
            mode = "markers",
            name = category,
            text = ~Hover,
            hoverinfo = "text",
            
            marker = list(
              color = unname(
                regulation_colors[category]
              ),
              
              size = ifelse(
                category == "Not Significant",
                4,
                5
              ),
              
              opacity = ifelse(
                category == "Not Significant",
                0.45,
                0.75
              )
            )
          )
      }
    }
    
    fc_threshold <- input$log2fc
    
    padj_threshold <- -log10(input$padj)
    
    threshold_lines <- list(
      
      list(
        type = "line",
        xref = "x",
        yref = "paper",
        x0 = -fc_threshold,
        x1 = -fc_threshold,
        y0 = 0,
        y1 = 1,
        
        line = list(
          color = "#64748B",
          dash = "dash",
          width = 1
        )
      ),
      
      list(
        type = "line",
        xref = "x",
        yref = "paper",
        x0 = fc_threshold,
        x1 = fc_threshold,
        y0 = 0,
        y1 = 1,
        
        line = list(
          color = "#64748B",
          dash = "dash",
          width = 1
        )
      ),
      
      list(
        type = "line",
        xref = "paper",
        yref = "y",
        x0 = 0,
        x1 = 1,
        y0 = padj_threshold,
        y1 = padj_threshold,
        
        line = list(
          color = "#64748B",
          dash = "dash",
          width = 1
        )
      )
    )
    
    p %>%
      layout(
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        
        xaxis = list(
          title = "Log2 Fold Change",
          gridcolor = "#DCE3EC",
          zerolinecolor = "#CBD5E1"
        ),
        
        yaxis = list(
          title = "-Log10 Adjusted P-value",
          gridcolor = "#DCE3EC",
          rangemode = "tozero"
        ),
        
        shapes = threshold_lines,
        
        legend = list(
          orientation = "h",
          x = 0.5,
          xanchor = "center",
          y = -0.18
        ),
        
        hovermode = "closest",
        
        margin = list(
          l = 80,
          r = 30,
          t = 25,
          b = 85
        )
      ) %>%
      config(
        displaylogo = FALSE,
        responsive = TRUE,
        scrollZoom = TRUE,
        
        toImageButtonOptions = list(
          format = "png",
          filename = "TNBC_Volcano_Plot",
          width = 1200,
          height = 800,
          scale = 2
        )
      )
  })
  
  # Gene regulation distribution
  output$dge_distribution_plot <- renderPlotly({
    
    data <- regulation_summary()
    
    plot_ly(
      data = data,
      labels = ~Regulation,
      values = ~Count,
      type = "pie",
      hole = 0.6,
      sort = FALSE,
      textinfo = "percent",
      textposition = "inside",
      insidetextorientation = "horizontal",
      textfont = list(
        size = 11
      ),
      domain = list(
        x = c(0, 0.60),
        y = c(0, 1)
      ),
      
      marker = list(
        colors = unname(
          regulation_colors[data$Regulation]
        ),
        
        line = list(
          color = "#FFFFFF",
          width = 2
        )
      ),
      
      hovertemplate = paste0(
        "%{label}<br>",
        "Genes: %{value:,}<br>",
        "Percentage: %{percent}",
        "<extra></extra>"
      )
    ) %>%
      
      layout(
        paper_bgcolor = "rgba(0,0,0,0)",
        
        legend = list(
          orientation = "v",
          x = 0.65,
          y = 0.5,
          xanchor = "left",
          yanchor = "middle",
          font = list(size = 11),
          traceorder = "normal"
        ),
        
        margin = list(
          l = 0,
          r = 0,
          t = 5,
          b = 5
        ),
        
        annotations = list(
          list(
            text = paste0(
              "<b>",
              comma(sum(data$Count)),
              "</b><br>Genes"
            ),
            x = 0.30,
            y = 0.50,
            showarrow = FALSE,
            font = list(
              size = 17,
              color = "#24365B"
            )
          )
        )
      ) %>%
      config(displayModeBar = FALSE)
  })
  
  # Differential expression summary table
  output$dge_summary_table <- renderDT({
    
    datatable(
      regulation_summary(),
      rownames = FALSE,
      filter = "none",
      selection = "none",
      class = "stripe hover compact",
      
      colnames = c(
        "Regulation",
        "Gene Count",
        "Percentage (%)"
      ),
      
      options = list(
        dom = "t",
        paging = FALSE,
        ordering = FALSE,
        scrollX = FALSE,
        autoWidth = FALSE
      )
    ) %>%
      formatRound(
        columns = "Count",
        digits = 0
      ) %>%
      formatRound(
        columns = "Percentage",
        digits = 2
      )
  })
  
  # Select significant genes by regulation
  selected_dge <- reactive({
    
    req(input$dge_direction)
    
    data <- get_significant_genes(de_reactive())
    
    if (input$dge_direction != "All Significant") {
      
      data <- data[
        data$regulation == input$dge_direction,
        ,
        drop = FALSE
      ]
    }
    
    data
  })
  
  # Top differentially expressed genes
  output$dge_top_table <- renderDT({
    
    req(input$dge_top_n, input$dge_entries)
    
    data <- head(
      selected_dge(),
      as.integer(input$dge_top_n)
    )
    
    query <- input$dge_search
    
    if (!is.null(query) && nzchar(trimws(query))) {
      
      query <- tolower(trimws(query))
      
      matched <- grepl(
        query,
        tolower(as.character(data$gene_name)),
        fixed = TRUE
      ) | grepl(
        query,
        tolower(as.character(data$gene_id)),
        fixed = TRUE
      )
      
      data <- data[matched, , drop = FALSE]
    }
    
    data <- data[, c(
      "gene_id",
      "gene_name",
      "gene_type",
      "baseMean",
      "log2FoldChange",
      "padj",
      "regulation"
    )]
    
    datatable(
      data,
      rownames = FALSE,
      filter = "none",
      selection = "none",
      class = "stripe hover compact",
      
      colnames = c(
        "Ensembl ID",
        "Gene Name",
        "Gene Type",
        "Base Mean",
        "Log2 Fold Change",
        "Adjusted P-value",
        "Regulation"
      ),
      
      options = list(
        dom = "t<'dge-table-footer'ip>",
        pageLength = as.integer(input$dge_entries),
        scrollX = FALSE,
        autoWidth = FALSE,
        order = list(list(5, "asc")),
        
        language = list(
          emptyTable = "No significant genes match the selected filters."
        )
      )
    ) %>%
      formatRound(
        columns = "baseMean",
        digits = 2
      ) %>%
      formatRound(
        columns = "log2FoldChange",
        digits = 3
      ) %>%
      formatSignif(
        columns = "padj",
        digits = 4
      )
    
  }, server = TRUE)
  
  # Download significant genes
  output$download_dge <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "TNBC_DEGs_log2FC_",
        input$log2fc,
        "_padj_",
        input$padj,
        "_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      
      write.csv(
        selected_dge(),
        file,
        row.names = FALSE
      )
    }
  )
  
  # Dynamic biological interpretation
  output$dge_interpretation <- renderText({
    
    data <- de_reactive()
    
    up <- sum(
      data$regulation == "Upregulated"
    )
    
    down <- sum(
      data$regulation == "Downregulated"
    )
    
    total <- up + down
    
    paste0(
      "Berdasarkan threshold absolut log2 Fold Change >= ",
      input$log2fc,
      " dan adjusted p-value < ",
      input$padj,
      ", diperoleh ",
      comma(total),
      " gen dengan ekspresi diferensial signifikan, ",
      "terdiri atas ",
      comma(up),
      " gen upregulated dan ",
      comma(down),
      " gen downregulated."
    )
  })
}


# Clustered heatmap page
heatmap_page <- function() {
  tagList(
    layout_columns(
      summary_card(
        "Available Significant Genes",
        "heatmap_available_genes",
        "diagram-3"
      ),
      
      summary_card(
        "Displayed Genes",
        "heatmap_displayed_genes",
        "grid-3x3"
      ),
      
      summary_card(
        "Total Samples",
        "heatmap_samples",
        "people"
      ),
      
      col_widths = c(4, 4, 4)
    ),
    
    card(
      class = "analysis-card heatmap-settings-card",
      fill = FALSE,
      card_header("Heatmap Settings"),
      card_body(fillable = FALSE,
                div(class = "analysis-description", "Gen dipilih berdasarkan adjusted p-value terkecil dari hasil filtering yang aktif."),
                
                layout_columns(
                  selectInput(
                    "heatmap_top_n",
                    "Number of Genes",
                    choices = c(10, 20, 30, 50),
                    selected = 20
                  ),
                  
                  selectInput(
                    "heatmap_regulation",
                    "Gene Regulation",
                    choices = c(
                      "All Significant",
                      "Upregulated",
                      "Downregulated"
                    ),
                    selected = "All Significant"
                  ),
                  
                  selectInput(
                    "heatmap_condition",
                    "Sample Condition",
                    choices = c("All", "Normal", "TNBC"),
                    selected = "All"
                  ),
                  
                  col_widths = c(4, 4, 4)
                ),
                
                layout_columns(
                  checkboxInput(
                    "heatmap_cluster_rows",
                    "Cluster genes",
                    value = TRUE
                  ),
                  
                  checkboxInput(
                    "heatmap_cluster_cols",
                    "Cluster samples",
                    value = TRUE
                  ),
                  
                  checkboxInput(
                    "heatmap_show_names",
                    "Show sample labels",
                    value = FALSE
                  ),
                  
                  col_widths = c(4, 4, 4)
                )
      )
    ),
    
    card(
      class = "analysis-card heatmap-plot-card",
      fill = FALSE,
      card_header("Dynamic Gene Expression Heatmap"),
      card_body(fillable = FALSE,
                div(class = "analysis-description", "Visualisasi ekspresi gen menggunakan matriks Variance Stabilizing Transformation (VST) dengan standardisasi Z-score per gen."),
                
                textOutput("heatmap_status"),
                
                div(
                  class = "table-toolbar",
                  
                  downloadButton(
                    "download_heatmap",
                    "Download Heatmap PNG",
                    class = "btn-outline-secondary"
                  )
                ),
                
                div(
                  class = "heatmap-container",
                  
                  imageOutput(
                    "heatmap_plot",
                    width = "100%",
                    height = "auto"
                  )
                )
      )
    ),
    
    div(
      class = "analysis-card heatmap-table-card",
      div(class = "card-header", "Selected Genes"),
      div(class = "analysis-description",
          "Daftar gen yang digunakan dalam visualisasi Clustered Heatmap berdasarkan filter aktif."),
      div(class = "heatmap-table-toolbar",
          textInput("heatmap_search", "Search", placeholder = "Search..."),
          selectInput("heatmap_entries", "Show entries", choices = c(10, 20, 50), selected = 10),
          downloadButton("download_heatmap_genes", "Download Selected Genes", class = "btn-outline-secondary")
      ),
      DTOutput("heatmap_gene_table", height = "auto", fill = FALSE)
    ),
    
    card(
      class = "analysis-card heatmap-interpretation-card",
      fill = FALSE,
      card_header("Heatmap Interpretation"),
      card_body(fillable = FALSE,
                
                div(
                  class = "interpretation-content",
                  
                  textOutput("heatmap_interpretation"),
                  
                  tags$ul(
                    tags$li(
                      "Warna biru menunjukkan ekspresi relatif rendah."
                    ),
                    
                    tags$li(
                      "Warna putih menunjukkan ekspresi mendekati
            rata-rata gen."
                    ),
                    
                    tags$li(
                      "Warna merah muda menunjukkan ekspresi
            relatif tinggi."
                    ),
                    
                    tags$li(
                      "Dendrogram menunjukkan kemiripan pola
            ekspresi antar gen maupun antar sampel."
                    )
                  ),
                  
                  tags$p(
                    "Pengelompokan sampel digunakan untuk
          mengeksplorasi pola biologis dan tidak
          secara langsung menunjukkan akurasi
          klasifikasi suatu model."
                  )
                )
      )
    ),
    
    div(
      class = "research-disclaimer",
      
      bs_icon("info-circle"),
      
      div(
        tags$strong("Heatmap Methodology"),
        
        tags$p(
          "Heatmap menggunakan matriks VST yang telah
          dipersiapkan sebelumnya. Hierarchical clustering
          menggunakan Euclidean distance dan complete
          linkage berdasarkan ekspresi terstandardisasi."
        ),
        
        tags$p(
          "Perubahan filter tidak menjalankan ulang
          DESeq2 maupun proses VST."
        )
      )
    )
  )
}


# Generate clustered heatmap
generate_heatmap <- function(
    mat,
    annotation,
    gene_labels,
    cluster_rows,
    cluster_cols,
    show_names,
    filename
) {
  
  heatmap_colors <- colorRampPalette(
    c(
      "#527DC5",
      "#F8FAFC",
      "#D65B88"
    )
  )(100)
  
  annotation_colors <- list(
    Condition = c(
      "Normal" = "#389E98",
      "TNBC" = "#D65B88"
    )
  )
  
  scaled_mat <- t(scale(t(mat)))
  
  color_limit <- max(abs(scaled_mat))
  
  heatmap_breaks <- seq(
    -color_limit,
    color_limit,
    length.out = 101
  )
  
  pheatmap::pheatmap(
    scaled_mat,
    
    scale = "none",
    
    cluster_rows = cluster_rows &&
      nrow(scaled_mat) > 1,
    
    cluster_cols = cluster_cols &&
      ncol(scaled_mat) > 1,
    
    clustering_distance_rows = "euclidean",
    clustering_distance_cols = "euclidean",
    clustering_method = "complete",
    
    annotation_col = annotation,
    annotation_colors = annotation_colors,
    
    annotation_names_col = TRUE,
    
    color = heatmap_colors,
    breaks = heatmap_breaks,
    
    labels_row = gene_labels,
    
    show_rownames = TRUE,
    show_colnames = show_names,
    
    fontsize = 10,
    fontsize_row = 9,
    fontsize_col = 5,
    
    border_color = NA,
    
    treeheight_row = 45,
    treeheight_col = 45,
    
    main = paste(
      "Clustered Heatmap -",
      nrow(scaled_mat),
      "Genes"
    ),
    
    filename = filename,
    
    width = if (show_names) 16 else 12,
    
    height = max(
      7,
      nrow(scaled_mat) * 0.22 + 2
    ),
    
    silent = TRUE
  )
  
  invisible(filename)
}


# Clustered heatmap outputs
heatmap_server <- function(input, output, de_reactive) {
  
  expression_matrix <- app_data$heatmap$expression
  
  sample_annotation <- app_data$heatmap$sample_annotation
  
  gene_annotation <- app_data$heatmap$gene_annotation
  
  # Select significant genes
  heatmap_candidates <- reactive({
    
    req(input$heatmap_regulation)
    
    data <- get_significant_genes(de_reactive())
    
    if (input$heatmap_regulation != "All Significant") {
      
      data <- data[
        data$regulation == input$heatmap_regulation,
        ,
        drop = FALSE
      ]
    }
    
    data <- data[
      data$gene_id %in% rownames(expression_matrix),
      ,
      drop = FALSE
    ]
    
    data[!duplicated(data$gene_id), , drop = FALSE]
  })
  
  # Select samples
  heatmap_selected_samples <- reactive({
    
    req(input$heatmap_condition)
    
    annotation <- sample_annotation
    
    if (input$heatmap_condition != "All") {
      
      annotation <- annotation[
        annotation$Condition == input$heatmap_condition,
        ,
        drop = FALSE
      ]
    }
    
    colnames(expression_matrix)[
      colnames(expression_matrix) %in%
        rownames(annotation)
    ]
  })
  
  # Prepare expression matrix
  heatmap_data <- reactive({
    
    req(input$heatmap_top_n)
    
    candidates <- heatmap_candidates()
    
    selected_samples <- heatmap_selected_samples()
    
    top_n <- as.integer(input$heatmap_top_n)
    
    if (nrow(candidates) == 0 ||
        length(selected_samples) < 2) {
      
      return(
        expression_matrix[
          character(0),
          selected_samples,
          drop = FALSE
        ]
      )
    }
    
    mat <- expression_matrix[
      candidates$gene_id,
      selected_samples,
      drop = FALSE
    ]
    
    valid_rows <- apply(
      mat,
      1,
      function(x) {
        
        all(is.finite(x)) &&
          is.finite(sd(x)) &&
          sd(x) > 0
      }
    )
    
    mat <- mat[
      valid_rows,
      ,
      drop = FALSE
    ]
    
    head(mat, top_n)
  })
  
  # Prepare sample annotation
  heatmap_annotation <- reactive({
    
    mat <- heatmap_data()
    
    sample_annotation[
      colnames(mat),
      "Condition",
      drop = FALSE
    ]
  })
  
  # Prepare gene labels
  heatmap_labels <- reactive({
    
    mat <- heatmap_data()
    
    gene_ids <- rownames(mat)
    
    labels <- as.character(
      gene_annotation$gene_name[
        match(
          gene_ids,
          gene_annotation$gene_id
        )
      ]
    )
    
    missing_labels <- is.na(labels) |
      labels == ""
    
    labels[missing_labels] <- gene_ids[missing_labels]
    
    duplicated_labels <- duplicated(labels) |
      duplicated(labels, fromLast = TRUE)
    
    labels[duplicated_labels] <- paste0(
      labels[duplicated_labels],
      " (",
      gene_ids[duplicated_labels],
      ")"
    )
    
    labels
  })
  
  # Summary cards
  output$heatmap_available_genes <- renderText({
    
    comma(nrow(heatmap_candidates()))
  })
  
  output$heatmap_displayed_genes <- renderText({
    
    comma(nrow(heatmap_data()))
  })
  
  output$heatmap_samples <- renderText({
    
    comma(length(heatmap_selected_samples()))
  })
  
  output$heatmap_status <- renderText({
    
    mat <- heatmap_data()
    
    paste0(
      "Displaying ",
      comma(nrow(mat)),
      " genes across ",
      comma(ncol(mat)),
      " samples. Active thresholds: |log2FC| >= ",
      input$log2fc,
      " and adjusted p-value < ",
      input$padj,
      "."
    )
  })
  
  # Render heatmap as PNG
  output$heatmap_plot <- renderImage({
    
    mat <- heatmap_data()
    
    validate(
      need(
        nrow(mat) >= 2,
        paste(
          "Not enough valid genes for clustered heatmap.",
          "Please adjust the selected thresholds."
        )
      ),
      
      need(
        ncol(mat) >= 2,
        "At least two samples are required."
      )
    )
    
    outfile <- tempfile(
      pattern = "tnbc_heatmap_",
      fileext = ".png"
    )
    
    generate_heatmap(
      mat = mat,
      annotation = heatmap_annotation(),
      gene_labels = heatmap_labels(),
      
      cluster_rows = isTRUE(
        input$heatmap_cluster_rows
      ),
      
      cluster_cols = isTRUE(
        input$heatmap_cluster_cols
      ),
      
      show_names = isTRUE(
        input$heatmap_show_names
      ),
      
      filename = outfile
    )
    
    validate(
      need(
        file.exists(outfile) &&
          file.info(outfile)$size > 0,
        "Heatmap image could not be generated."
      )
    )
    
    list(
      src = outfile,
      contentType = "image/png",
      
      alt = paste(
        "Clustered gene expression heatmap of",
        nrow(mat),
        "genes and",
        ncol(mat),
        "samples"
      ),
      
      style = "width: 100%; height: auto; display: block;"
    )
    
  }, deleteFile = TRUE)
  
  # Selected gene information
  selected_heatmap_genes <- reactive({
    
    mat <- heatmap_data()
    
    candidates <- heatmap_candidates()
    
    data <- candidates[
      match(
        rownames(mat),
        candidates$gene_id
      ),
      ,
      drop = FALSE
    ]
    
    data[, c(
      "gene_id",
      "gene_name",
      "gene_type",
      "log2FoldChange",
      "padj",
      "regulation"
    )]
  })
  
  # Selected genes table
  output$heatmap_gene_table <- renderDT({
    data <- selected_heatmap_genes()
    query <- input$heatmap_search
    if (!is.null(query) && nzchar(trimws(query))) {
      query <- tolower(trimws(query))
      matched <- Reduce(`|`, lapply(data, function(column) {
        grepl(query, tolower(as.character(column)), fixed = TRUE)
      }))
      data <- data[matched, , drop = FALSE]
    }
    datatable(
      data,
      rownames = FALSE,
      filter = "none",
      selection = "none",
      class = "stripe hover compact",
      colnames = c("Ensembl ID", "Gene Name", "Gene Type", "Log2 Fold Change", "Adjusted P-value", "Regulation"),
      options = list(
        dom = "t<'heatmap-table-footer'ip>",
        pageLength = as.integer(req(input$heatmap_entries)),
        scrollX = FALSE,
        scrollY = "",
        autoWidth = FALSE,
        order = list(list(4, "asc")),
        language = list(emptyTable = "No genes match the selected filters.")
      )
    ) %>%
      formatRound("log2FoldChange", 3) %>%
      formatSignif("padj", 4)
  }, server = TRUE)
  
  # Download heatmap image
  output$download_heatmap <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "TNBC_Clustered_Heatmap_",
        nrow(heatmap_data()),
        "_genes_",
        Sys.Date(),
        ".png"
      )
    },
    
    contentType = "image/png",
    
    content = function(file) {
      
      mat <- heatmap_data()
      
      validate(
        need(
          nrow(mat) >= 2 && ncol(mat) >= 2,
          "Not enough data to generate heatmap."
        )
      )
      
      outfile <- tempfile(fileext = ".png")
      
      on.exit(
        unlink(outfile),
        add = TRUE
      )
      
      generate_heatmap(
        mat = mat,
        annotation = heatmap_annotation(),
        gene_labels = heatmap_labels(),
        
        cluster_rows = isTRUE(
          input$heatmap_cluster_rows
        ),
        
        cluster_cols = isTRUE(
          input$heatmap_cluster_cols
        ),
        
        show_names = isTRUE(
          input$heatmap_show_names
        ),
        
        filename = outfile
      )
      
      if (!file.copy(outfile, file, overwrite = TRUE)) {
        stop("Heatmap download could not be generated.")
      }
    }
  )
  
  # Download selected genes
  output$download_heatmap_genes <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "TNBC_Heatmap_Selected_Genes_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      
      write.csv(
        selected_heatmap_genes(),
        file,
        row.names = FALSE
      )
    }
  )
  
  # Dynamic interpretation
  output$heatmap_interpretation <- renderText({
    
    mat <- heatmap_data()
    
    annotation <- heatmap_annotation()
    
    normal_count <- sum(
      annotation$Condition == "Normal",
      na.rm = TRUE
    )
    
    tnbc_count <- sum(
      annotation$Condition == "TNBC",
      na.rm = TRUE
    )
    
    paste0(
      "Visualisasi menampilkan ",
      nrow(mat),
      " gen terpilih berdasarkan threshold aktif ",
      "pada ",
      ncol(mat),
      " sampel, terdiri atas ",
      normal_count,
      " sampel Normal dan ",
      tnbc_count,
      " sampel TNBC. Warna menunjukkan variasi ",
      "ekspresi relatif setiap gen terhadap ",
      "rata-rata ekspresinya pada sampel terpilih."
    )
  })
}


# Gene explorer page
gene_page <- function() {
  tagList(
    layout_columns(
      summary_card(
        "Total Genes",
        "gene_total",
        "database"
      ),
      
      summary_card(
        "Significant DEGs",
        "gene_significant",
        "graph-up"
      ),
      
      summary_card(
        "Matched Genes",
        "gene_matched",
        "search"
      ),
      
      summary_card(
        "Priority Biomarkers",
        "gene_priority",
        "bullseye"
      ),
      
      col_widths = c(3, 3, 3, 3)
    ),
    
    card(
      class = "analysis-card gene-filter-card", fill = FALSE,
      card_header("Gene Search & Filters"),
      card_body(fillable = FALSE,
                div(class = "analysis-description", "Pencarian dapat dilakukan menggunakan nama gen, Ensembl ID, kategori regulasi, dan tipe gen."),
                layout_columns(
                  textInput(
                    "gene_search",
                    "Search Gene",
                    placeholder = "Enter gene name or Ensembl ID",
                    width = "100%"
                  ),
                  
                  selectInput(
                    "gene_regulation",
                    "Regulation",
                    choices = c(
                      "All Genes",
                      "All Significant",
                      "Upregulated",
                      "Downregulated",
                      "Not Significant",
                      "Not Available"
                    ),
                    selected = "All Significant"
                  ),
                  
                  col_widths = c(6, 6), fill = FALSE
                ),
                
                layout_columns(
                  selectInput(
                    "gene_type",
                    "Gene Type",
                    choices = c(
                      "All",
                      sort(
                        unique(
                          as.character(
                            na.omit(de_data$gene_type)
                          )
                        )
                      )
                    ),
                    selected = "All"
                  ),
                  
                  selectInput(
                    "gene_sort",
                    "Sort Genes By",
                    choices = c(
                      "Adjusted P-value" = "padj",
                      "Absolute Log2 Fold Change" = "abs_log2fc",
                      "Base Mean" = "baseMean",
                      "Gene Name" = "gene_name"
                    ),
                    selected = "padj"
                  ),
                  
                  col_widths = c(6, 6), fill = FALSE
                ),
                
                layout_columns(
                  checkboxInput(
                    "gene_biomarker_only",
                    "Show biomarker candidates only",
                    value = FALSE
                  ),
                  
                  actionButton(
                    "reset_gene_filters",
                    "Reset Search Filters",
                    icon = bs_icon("arrow-counterclockwise"),
                    class = "btn-outline-secondary"
                  ),
                  
                  col_widths = c(8, 4), fill = FALSE
                )
      )
    ),
    div(class = "analysis-card gene-table-card",
        div(class = "card-header", "Gene Expression Results"),
        div(class = "analysis-description", "Tabel diperbarui secara otomatis berdasarkan threshold dan filter pencarian yang aktif."),
        textOutput("gene_search_status"),
        div(class = "gene-table-toolbar",
            textInput("gene_table_search", "Search", placeholder = "Search table...", width = "100%"),
            selectInput("gene_entries", "Show entries", choices = c(10, 25, 50, 100), selected = 10),
            downloadButton("download_gene_results", "Download Filtered Genes", class = "btn-outline-secondary")
        ),
        DTOutput("gene_results_table", height = "auto", fill = FALSE)
    ),
    card(class = "analysis-card gene-detail-card", fill = FALSE,
         card_header("Selected Gene Details"),
         card_body(fillable = FALSE,
                   div(class = "analysis-description", "Klik salah satu baris pada tabel untuk menampilkan informasi gen secara lebih rinci."),
                   uiOutput("selected_gene_details")
         )
    ),
    card(class = "analysis-card gene-expression-card", fill = FALSE,
         card_header("Selected Gene Expression"),
         card_body(fillable = FALSE,
                   div(class = "analysis-description", "Distribusi nilai ekspresi VST gen terpilih pada sampel Normal dan TNBC."),
                   plotlyOutput("selected_gene_expression", height = "340px")
         )
    ),
    analysis_card(
      "Understanding Gene Statistics",
      
      div(
        class = "source-information",
        
        tags$dl(
          tags$dt("Ensembl ID"),
          tags$dd(
            "Identitas unik gen dalam database Ensembl."
          ),
          
          tags$dt("Gene Name"),
          tags$dd(
            "Simbol atau nama gen yang digunakan
            untuk identifikasi biologis."
          ),
          
          tags$dt("Base Mean"),
          tags$dd(
            "Rata-rata normalized counts suatu gen
            pada seluruh sampel."
          ),
          
          tags$dt("Log2 Fold Change"),
          tags$dd(
            "Besarnya perubahan ekspresi gen antara
            kelompok TNBC dan Normal dalam skala log2."
          ),
          
          tags$dt("P-value"),
          tags$dd(
            "Nilai probabilitas statistik berdasarkan
            pengujian hipotesis nol."
          ),
          
          tags$dt("Adjusted P-value"),
          tags$dd(
            "P-value yang telah dikoreksi untuk
            multiple hypothesis testing."
          ),
          
          tags$dt("Regulation"),
          tags$dd(
            "Kategori ekspresi gen berdasarkan
            threshold signifikansi yang aktif."
          )
        )
      )
    ),
    
    div(
      class = "research-disclaimer",
      
      bs_icon("info-circle"),
      
      div(
        tags$strong("Research Note"),
        
        tags$p(
          "Status kandidat biomarker berasal dari hasil
          analisis machine learning sebelumnya.
          Perubahan threshold tidak menjalankan ulang
          proses seleksi fitur maupun training model."
        )
      )
    )
  )
}


# Gene explorer outputs
gene_server <- function(input, output, session, de_reactive) {
  
  candidate_ids <- unique(
    as.character(
      biomarker_data$all_candidates$gene_id
    )
  )
  
  priority_ids <- unique(
    as.character(
      biomarker_data$priority_candidates$gene_id
    )
  )
  
  # Reset gene search filters
  observeEvent(input$reset_gene_filters, {
    
    updateTextInput(
      session,
      "gene_search",
      value = ""
    )
    
    updateSelectInput(
      session,
      "gene_regulation",
      selected = "All Significant"
    )
    
    updateSelectInput(
      session,
      "gene_type",
      selected = "All"
    )
    
    updateSelectInput(
      session,
      "gene_sort",
      selected = "padj"
    )
    
    updateCheckboxInput(
      session,
      "gene_biomarker_only",
      value = FALSE
    )
  })
  
  # Debounce gene search
  search_query <- debounce(
    reactive(input$gene_search),
    millis = 350
  )
  
  # Filter gene expression results
  filtered_genes <- reactive({
    
    req(
      input$gene_regulation,
      input$gene_type,
      input$gene_sort
    )
    
    data <- de_reactive()
    
    query <- search_query()
    
    if (is.null(query)) {
      query <- ""
    }
    
    query <- trimws(query)
    
    if (nzchar(query)) {
      
      name_match <- grepl(
        tolower(query),
        tolower(as.character(data$gene_name)),
        fixed = TRUE
      )
      
      id_match <- grepl(
        tolower(query),
        tolower(as.character(data$gene_id)),
        fixed = TRUE
      )
      
      data <- data[
        name_match | id_match,
        ,
        drop = FALSE
      ]
    }
    
    if (input$gene_regulation == "All Significant") {
      
      data <- get_significant_genes(data)
      
    } else if (input$gene_regulation != "All Genes") {
      
      data <- data[
        data$regulation == input$gene_regulation,
        ,
        drop = FALSE
      ]
    }
    
    if (input$gene_type != "All") {
      
      data <- data[
        data$gene_type %in% input$gene_type,
        ,
        drop = FALSE
      ]
    }
    
    if (isTRUE(input$gene_biomarker_only)) {
      
      data <- data[
        data$gene_id %in% candidate_ids,
        ,
        drop = FALSE
      ]
    }
    
    data$Biomarker_Status <- ifelse(
      data$gene_id %in% priority_ids,
      "Priority Biomarker",
      
      ifelse(
        data$gene_id %in% candidate_ids,
        "Candidate Biomarker",
        "-"
      )
    )
    
    sort_index <- switch(
      input$gene_sort,
      
      padj = order(
        data$padj,
        data$gene_id,
        na.last = TRUE
      ),
      
      abs_log2fc = order(
        -abs(data$log2FoldChange),
        data$gene_id,
        na.last = TRUE
      ),
      
      baseMean = order(
        -data$baseMean,
        data$gene_id,
        na.last = TRUE
      ),
      
      gene_name = order(
        data$gene_name,
        data$gene_id,
        na.last = TRUE
      )
    )
    
    data[
      sort_index,
      ,
      drop = FALSE
    ]
  })
  
  # Summary cards
  output$gene_total <- renderText({
    
    comma(nrow(de_data))
  })
  
  output$gene_significant <- renderText({
    
    comma(
      nrow(
        get_significant_genes(de_reactive())
      )
    )
  })
  
  output$gene_matched <- renderText({
    
    comma(nrow(filtered_genes()))
  })
  
  output$gene_priority <- renderText({
    
    comma(length(priority_ids))
  })
  
  output$gene_search_status <- renderText({
    
    paste0(
      "Found ",
      comma(nrow(filtered_genes())),
      " matching genes out of ",
      comma(nrow(de_data)),
      " total genes."
    )
  })
  
  # Gene results table
  output$gene_results_table <- renderDT({
    
    req(input$gene_entries)
    data <- filtered_genes()
    
    data <- data[, c(
      "gene_id",
      "gene_name",
      "gene_type",
      "baseMean",
      "log2FoldChange",
      "pvalue",
      "padj",
      "regulation",
      "Biomarker_Status"
    )]
    
    datatable(
      data,
      
      rownames = FALSE,
      
      selection = "single",
      
      filter = "none",
      
      class = "stripe hover compact",
      
      colnames = c(
        "Ensembl ID",
        "Gene Name",
        "Gene Type",
        "Base Mean",
        "Log2 Fold Change",
        "P-value",
        "Adjusted P-value",
        "Regulation",
        "Biomarker Status"
      ),
      
      options = list(
        dom = "t<'gene-table-footer'ip>",
        pageLength = as.integer(input$gene_entries),
        search = list(search = input$gene_table_search),
        scrollX = FALSE,
        autoWidth = FALSE,
        processing = TRUE,
        order = list(),
        
        language = list(
          emptyTable = "No genes match the selected filters.",
          search = "Search table:"
        )
      )
    ) %>%
      formatRound(
        columns = "baseMean",
        digits = 2
      ) %>%
      formatRound(
        columns = "log2FoldChange",
        digits = 3
      ) %>%
      formatSignif(
        columns = c("pvalue", "padj"),
        digits = 4
      )
    
  }, server = TRUE)
  
  # Clear selection when filters change
  gene_table_proxy <- dataTableProxy(
    "gene_results_table",
    session = session
  )
  
  observeEvent(filtered_genes(), {
    
    selectRows(
      gene_table_proxy,
      NULL
    )
    
  }, ignoreInit = TRUE)
  
  # Selected gene
  selected_gene <- reactive({
    
    selected_row <- input$gene_results_table_rows_selected
    
    data <- filtered_genes()
    
    if (length(selected_row) != 1 ||
        selected_row > nrow(data)) {
      
      return(NULL)
    }
    
    data[
      selected_row,
      ,
      drop = FALSE
    ]
  })
  
  # Selected gene details
  output$selected_gene_details <- renderUI({
    
    gene <- selected_gene()
    
    if (is.null(gene)) {
      
      return(
        div(
          class = "empty-state",
          
          bs_icon("search"),
          
          tags$p(
            "Select a gene from the table to explore its details."
          )
        )
      )
    }
    
    gene_label <- as.character(gene$gene_name)
    
    if (is.na(gene_label) || gene_label == "") {
      
      gene_label <- gene$gene_id
    }
    
    ensembl_id <- sub(
      "\\.[0-9]+$",
      "",
      gene$gene_id
    )
    
    tagList(
      div(
        class = "gene-detail-heading",
        
        tags$h3(gene_label),
        
        tags$p(gene$gene_id)
      ),
      
      layout_columns(
        div(
          class = "gene-detail-item",
          
          tags$small("Gene Type"),
          
          tags$h6(gene$gene_type)
        ),
        
        div(
          class = "gene-detail-item",
          
          tags$small("Log2 Fold Change"),
          
          tags$h6(
            round(gene$log2FoldChange, 3)
          )
        ),
        
        div(
          class = "gene-detail-item",
          
          tags$small("Adjusted P-value"),
          
          tags$h6(
            formatC(
              gene$padj,
              format = "e",
              digits = 3
            )
          )
        ),
        
        col_widths = c(4, 4, 4), fill = FALSE
      ),
      
      div(
        class = "source-information",
        
        tags$dl(
          tags$dt("Base Mean"),
          
          tags$dd(
            comma(
              gene$baseMean,
              accuracy = 0.01
            )
          ),
          
          tags$dt("Regulation"),
          
          tags$dd(gene$regulation),
          
          tags$dt("Biomarker Status"),
          
          tags$dd(gene$Biomarker_Status)
        )
      ),
      
      tags$a(
        "Explore Gene in Ensembl",
        
        href = paste0(
          "https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=",
          URLencode(ensembl_id, reserved = TRUE)
        ),
        
        target = "_blank",
        rel = "noopener noreferrer",
        
        class = "btn btn-outline-secondary gene-ensembl-link"
      )
    )
  })
  
  # Selected gene expression plot
  output$selected_gene_expression <- renderPlotly({
    
    gene <- selected_gene()
    
    validate(
      need(
        !is.null(gene),
        "Select a gene to display its expression profile."
      )
    )
    
    gene_id <- as.character(gene$gene_id)
    
    validate(
      need(
        gene_id %in% rownames(expression_matrix),
        "Expression data are not available for this gene."
      )
    )
    
    sample_ids <- colnames(expression_matrix)
    
    annotation <- sample_annotation[
      sample_ids,
      ,
      drop = FALSE
    ]
    
    plot_data <- data.frame(
      Sample = sample_ids,
      
      Condition = annotation$Condition,
      
      Expression = as.numeric(
        expression_matrix[
          gene_id,
          sample_ids
        ]
      )
    )
    
    plot_data$Hover <- paste0(
      "Sample: ", plot_data$Sample,
      "<br>Condition: ", plot_data$Condition,
      "<br>VST Expression: ",
      round(plot_data$Expression, 3)
    )
    
    gene_label <- as.character(gene$gene_name)
    
    if (is.na(gene_label) || gene_label == "") {
      
      gene_label <- gene_id
    }
    
    plot_ly(
      data = plot_data,
      
      x = ~Condition,
      y = ~Expression,
      
      color = ~Condition,
      colors = condition_colors,
      
      type = "box",
      
      boxpoints = "all",
      jitter = 0.3,
      pointpos = 0,
      
      text = ~Hover,
      hoverinfo = "text",
      
      marker = list(
        size = 6,
        opacity = 0.65
      ),
      
      line = list(
        width = 1.5
      )
    ) %>%
      layout(
        title = list(
          text = paste(
            gene_label,
            "Expression Profile"
          )
        ),
        
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        
        showlegend = FALSE,
        
        xaxis = list(
          title = "",
          categoryorder = "array",
          categoryarray = c("Normal", "TNBC")
        ),
        
        yaxis = list(
          title = "VST Expression",
          gridcolor = "#DCE3EC",
          zeroline = FALSE
        ),
        
        margin = list(
          l = 75,
          r = 25,
          t = 38,
          b = 38
        )
      ) %>%
      config(
        displaylogo = FALSE,
        responsive = TRUE
      )
  })
  
  # Download filtered gene results
  output$download_gene_results <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "TNBC_Gene_Explorer_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      
      write.csv(
        filtered_genes(),
        file,
        row.names = FALSE
      )
    }
  )
}


# Model evaluation page
model_card <- function(title, ..., description = NULL) {
  card(
    class = "analysis-card model-card",
    fill = FALSE,
    card_header(title),
    card_body(
      fillable = FALSE,
      if (!is.null(description)) {
        div(class = "analysis-description", description)
      },
      ...
    )
  )
}

model_page <- function() {
  div(
    class = "model-page",
    page_heading(
      "Machine Learning Model Evaluation",
      paste(
        "Evaluasi performa Random Forest dan Support Vector",
        "Machine dalam klasifikasi sampel Normal dan TNBC."
      )
    ),
    
    layout_columns(
      summary_card(
        "Testing Samples",
        "model_test_samples",
        "people"
      ),
      
      summary_card(
        "Random Forest AUC",
        "model_rf_auc",
        "graph-up"
      ),
      
      summary_card(
        "SVM AUC",
        "model_svm_auc",
        "graph-up"
      ),
      
      summary_card(
        "DeLong P-value",
        "model_delong_pvalue",
        "clipboard-data"
      ),
      
      col_widths = c(3, 3, 3, 3),
      fill = FALSE
    ),
    
    model_card(
      "Receiver Operating Characteristic (ROC)",
      
      checkboxGroupInput(
        "roc_models",
        "Display Models",
        choices = c(
          "Random Forest",
          "Support Vector Machine"
        ),
        selected = c(
          "Random Forest",
          "Support Vector Machine"
        ),
        inline = TRUE
      ),
      
      plotlyOutput(
        "model_roc_plot",
        height = "360px"
      ),
      
      description = paste(
        "Kurva ROC menunjukkan hubungan antara True",
        "Positive Rate dan False Positive Rate pada",
        "berbagai threshold klasifikasi."
      )
    ),
    
    model_card(
      "Model Performance Comparison",
      
      plotlyOutput(
        "model_metrics_plot",
        height = "300px"
      ),
      
      div(class = "model-table", DTOutput("model_metrics_table", height = "auto", fill = FALSE)),
      
      description = paste(
        "Perbandingan metrik evaluasi kedua model",
        "berdasarkan hasil testing."
      )
    ),
    
    layout_columns(
      model_card(
        "Random Forest Confusion Matrix",
        
        plotlyOutput(
          "rf_confusion_plot",
          height = "280px"
        )
      ),
      
      model_card(
        "SVM Confusion Matrix",
        
        plotlyOutput(
          "svm_confusion_plot",
          height = "280px"
        )
      ),
      
      col_widths = c(6, 6),
      fill = FALSE
    ),
    
    model_card(
      "Confusion Matrix Summary",
      
      div(class = "model-table", DTOutput("model_confusion_table", height = "auto", fill = FALSE)),
      
      description = paste(
        "TNBC merupakan kelas positif, sedangkan",
        "Normal merupakan kelas negatif."
      )
    ),
    
    model_card(
      "AUC Confidence Interval",
      
      plotlyOutput(
        "model_auc_ci_plot",
        height = "230px"
      ),
      
      div(class = "model-table", DTOutput("model_auc_ci_table", height = "auto", fill = FALSE)),
      
      description = paste(
        "Estimasi AUC dan confidence interval",
        "berdasarkan hasil evaluasi statistik model."
      )
    ),
    
    model_card(
      "DeLong Statistical Test",
      
      div(class = "model-table", DTOutput("model_delong_table", height = "auto", fill = FALSE)),
      
      div(
        class = "interpretation-content",
        
        textOutput("model_delong_interpretation")
      ),
      
      description = paste(
        "Uji DeLong digunakan untuk membandingkan",
        "AUC kedua model pada data testing yang sama."
      )
    ),
    
    model_card(
      "Workflow Sensitivity Analysis",
      
      div(class = "model-table-title", "Performance by Workflow"),
      div(class = "model-table", DTOutput("model_workflow_table", height = "auto", fill = FALSE)),
      
      div(class = "model-table-title", "Performance Difference (%)"),
      div(class = "model-table", DTOutput("model_workflow_difference", height = "auto", fill = FALSE)),
      
      description = paste(
        "Hasil analisis sensitivitas terhadap",
        "perbedaan workflow pada penelitian."
      )
    ),
    
    model_card(
      "Download Evaluation Results",
      
      layout_columns(
        downloadButton(
          "download_model_metrics",
          "Download Performance Metrics",
          class = "btn-outline-secondary"
        ),
        
        downloadButton(
          "download_model_roc",
          "Download ROC Data",
          class = "btn-outline-secondary"
        ),
        
        downloadButton(
          "download_model_statistics",
          "Download DeLong Results",
          class = "btn-outline-secondary"
        ),
        
        col_widths = c(4, 4, 4),
        fill = FALSE
      )
    ),
    
    model_card(
      "Model Interpretation",
      
      div(
        class = "interpretation-content",
        
        textOutput("model_interpretation"),
        
        tags$p(
          "Performa yang tinggi pada data testing
          menunjukkan potensi model dalam membedakan
          sampel Normal dan TNBC pada dataset penelitian."
        ),
        
        tags$p(
          "AUC yang mendekati atau mencapai 1 tidak
          menjamin bahwa model akan memiliki performa
          yang sama pada populasi atau dataset eksternal."
        )
      )
    ),
    
    div(
      class = "research-disclaimer",
      
      bs_icon("info-circle"),
      
      div(
        tags$strong("Model Limitations"),
        
        tags$p(
          "Hasil evaluasi berasal dari dataset penelitian
          dan belum melalui validasi klinis eksternal."
        ),
        
        tags$p(
          "Aplikasi tidak digunakan sebagai alat diagnosis
          kanker maupun pengambilan keputusan medis."
        ),
        
        tags$p(
          "Seluruh hasil machine learning dimuat dari
          data yang telah diproses sebelumnya tanpa
          melakukan training ulang."
        )
      )
    )
  )
}


# Confusion matrix visualization
create_confusion_plot <- function(model_name) {
  
  data <- ml_data$confusion_matrix_data
  
  data <- data[
    data$Model == model_name,
    ,
    drop = FALSE
  ]
  
  classes <- c("Normal", "TNBC")
  
  counts <- matrix(
    0,
    nrow = 2,
    ncol = 2,
    dimnames = list(classes, classes)
  )
  
  for (i in seq_len(nrow(data))) {
    
    counts[
      as.character(data$Actual[i]),
      as.character(data$Predicted[i])
    ] <- data$Count[i]
  }
  
  labels <- lapply(
    seq_len(nrow(data)),
    function(i) {
      
      list(
        x = as.character(data$Predicted[i]),
        y = as.character(data$Actual[i]),
        
        text = paste0(
          "<b>", data$Count[i], "</b>",
          "<br>(", data$Jenis[i], ")"
        ),
        
        showarrow = FALSE,
        
        font = list(
          size = 17,
          color = "#24365B"
        )
      )
    }
  )
  
  plot_ly(
    x = classes,
    y = classes,
    z = counts,
    
    type = "heatmap",
    
    colorscale = list(
      c(0, "#F8FAFC"),
      c(1, "#389E98")
    ),
    
    zmin = 0,
    
    zmax = max(
      ml_data$confusion_matrix_data$Count
    ),
    
    xgap = 3,
    ygap = 3,
    
    showscale = FALSE,
    
    hovertemplate = paste0(
      "Actual: %{y}<br>",
      "Predicted: %{x}<br>",
      "Count: %{z}",
      "<extra></extra>"
    )
  ) %>%
    layout(
      paper_bgcolor = "rgba(0,0,0,0)",
      plot_bgcolor = "rgba(0,0,0,0)",
      
      annotations = labels,
      
      xaxis = list(
        title = "Predicted Class",
        categoryorder = "array",
        categoryarray = classes,
        fixedrange = TRUE
      ),
      
      yaxis = list(
        title = "Actual Class",
        categoryorder = "array",
        categoryarray = classes,
        autorange = "reversed",
        fixedrange = TRUE
      ),
      
      margin = list(
        l = 75,
        r = 15,
        t = 10,
        b = 50
      )
    ) %>%
    config(
      displayModeBar = FALSE
    )
}


# Machine learning evaluation outputs
model_server <- function(input, output) {
  
  model_names <- c(
    "Random Forest",
    "Support Vector Machine"
  )
  
  model_colors <- c(
    "Random Forest" = "#389E98",
    "Support Vector Machine" = "#527DC5"
  )
  
  metrics <- ml_data$model_metrics
  
  metrics_percent <- ml_data$model_metrics_percent
  
  auc_ci <- ml_data$auc_ci_summary
  
  delong <- ml_data$delong_summary
  
  confusion <- ml_data$confusion_summary
  
  rf_auc <- auc_ci$AUC[
    auc_ci$Model == "Random Forest"
  ]
  
  svm_auc <- auc_ci$AUC[
    auc_ci$Model == "Support Vector Machine"
  ]
  
  # Summary cards
  output$model_test_samples <- renderText({
    
    data <- confusion[
      confusion$Model == "Random Forest",
      ,
      drop = FALSE
    ]
    
    comma(
      sum(data$TP, data$TN, data$FP, data$FN)
    )
  })
  
  output$model_rf_auc <- renderText({
    
    sprintf("%.4f", rf_auc)
  })
  
  output$model_svm_auc <- renderText({
    
    sprintf("%.4f", svm_auc)
  })
  
  output$model_delong_pvalue <- renderText({
    
    sprintf("%.4f", delong$P_Value[1])
  })
  
  # Interactive ROC curve
  output$model_roc_plot <- renderPlotly({
    
    selected_models <- input$roc_models
    
    validate(
      need(
        length(selected_models) > 0,
        "Select at least one model."
      )
    )
    
    p <- plot_ly()
    
    p <- p %>%
      add_trace(
        x = c(0, 1),
        y = c(0, 1),
        
        type = "scatter",
        mode = "lines",
        
        name = "Random Classifier",
        
        line = list(
          color = "#94A3B8",
          dash = "dash",
          width = 1.5
        ),
        
        hoverinfo = "skip"
      )
    
    for (model in selected_models) {
      
      data <- ml_data$roc_points
      
      data <- data[
        data$Model == model,
        ,
        drop = FALSE
      ]
      
      data <- data[
        order(data$FPR, data$TPR),
        ,
        drop = FALSE
      ]
      
      model_auc <- auc_ci$AUC[
        auc_ci$Model == model
      ]
      
      data$Hover <- paste0(
        "<b>", model, "</b>",
        "<br>AUC: ", round(model_auc, 6),
        "<br>False Positive Rate: ",
        round(data$FPR, 4),
        "<br>True Positive Rate: ",
        round(data$TPR, 4),
        "<br>Threshold: ",
        round(data$Threshold, 4)
      )
      
      p <- p %>%
        add_trace(
          data = data,
          
          x = ~FPR,
          y = ~TPR,
          
          type = "scatter",
          mode = "lines",
          
          name = paste0(
            model,
            " (AUC = ",
            sprintf("%.4f", model_auc),
            ")"
          ),
          
          text = ~Hover,
          hoverinfo = "text",
          
          line = list(
            color = unname(model_colors[model]),
            
            width = 3,
            
            dash = if (
              model == "Random Forest"
            ) "solid" else "dash"
          )
        )
    }
    
    p %>%
      layout(
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        
        xaxis = list(
          title = "False Positive Rate",
          range = c(-0.02, 1.02),
          zeroline = FALSE,
          dtick = 0.2,
          gridcolor = "#DCE3EC"
        ),
        
        yaxis = list(
          title = "True Positive Rate",
          range = c(-0.02, 1.02),
          zeroline = FALSE,
          dtick = 0.2,
          gridcolor = "#DCE3EC"
        ),
        
        legend = list(
          orientation = "h",
          x = 0.5,
          xanchor = "center",
          y = -0.2
        ),
        
        hovermode = "closest",
        
        margin = list(
          l = 65,
          r = 15,
          t = 12,
          b = 85
        )
      ) %>%
      config(
        displaylogo = FALSE,
        responsive = TRUE,
        scrollZoom = TRUE,
        
        toImageButtonOptions = list(
          format = "png",
          filename = "TNBC_ROC_Comparison",
          width = 1000,
          height = 800,
          scale = 2
        )
      )
  })
  
  # Performance metrics comparison
  output$model_metrics_plot <- renderPlotly({
    
    metric_columns <- c(
      "Accuracy",
      "Precision",
      "Recall",
      "Specificity",
      "F1_Score",
      "AUC_Testing"
    )
    
    metric_labels <- c(
      "Accuracy",
      "Precision",
      "Recall",
      "Specificity",
      "F1-Score",
      "AUC"
    )
    
    p <- plot_ly()
    
    for (model in model_names) {
      
      data <- metrics_percent[
        metrics_percent$Model == model,
        ,
        drop = FALSE
      ]
      
      values <- as.numeric(
        unlist(data[1, metric_columns])
      )
      
      p <- p %>%
        add_bars(
          x = metric_labels,
          y = values,
          
          name = model,
          
          marker = list(
            color = unname(model_colors[model])
          ),
          
          text = sprintf("%.2f%%", values),
          textposition = "outside",
          textfont = list(size = 11),
          cliponaxis = FALSE,
          
          hovertemplate = paste0(
            "%{x}<br>",
            "Score: %{y:.2f}%",
            "<extra>", model, "</extra>"
          )
        )
    }
    
    p %>%
      layout(
        barmode = "group",
        bargap = 0.25,
        
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        
        xaxis = list(
          title = "",
          categoryorder = "array",
          categoryarray = metric_labels
        ),
        
        yaxis = list(
          title = "Performance (%)",
          range = c(0, 112),
          tickvals = seq(0, 100, 20),
          gridcolor = "#DCE3EC"
        ),
        
        legend = list(
          orientation = "h",
          x = 0.5,
          xanchor = "center",
          y = -0.15
        ),
        
        margin = list(
          l = 60,
          r = 15,
          t = 10,
          b = 65
        )
      ) %>%
      config(
        displaylogo = FALSE,
        responsive = TRUE
      )
  })
  
  # Performance metrics table
  output$model_metrics_table <- renderDT({
    
    datatable(
      metrics_percent,
      
      rownames = FALSE,
      class = "stripe hover compact",
      filter = "none",
      selection = "none",
      
      colnames = c(
        "Model",
        "Accuracy (%)",
        "Precision (%)",
        "Recall (%)",
        "Specificity (%)",
        "F1-Score (%)",
        "AUC (%)"
      ),
      
      options = list(
        dom = "t",
        paging = FALSE,
        ordering = FALSE,
        scrollX = FALSE,
        autoWidth = FALSE
      )
    ) %>%
      formatRound(
        columns = setdiff(
          names(metrics_percent),
          "Model"
        ),
        digits = 2
      )
  })
  
  # Confusion matrix plots
  output$rf_confusion_plot <- renderPlotly({
    
    create_confusion_plot("Random Forest")
  })
  
  output$svm_confusion_plot <- renderPlotly({
    
    create_confusion_plot(
      "Support Vector Machine"
    )
  })
  
  # Confusion matrix summary
  output$model_confusion_table <- renderDT({
    
    data <- confusion[, c(
      "Model",
      "TP",
      "TN",
      "FP",
      "FN"
    )]
    
    data$Correct <- data$TP + data$TN
    
    data$Incorrect <- data$FP + data$FN
    
    datatable(
      data,
      
      rownames = FALSE,
      class = "stripe hover compact",
      filter = "none",
      selection = "none",
      
      options = list(
        dom = "t",
        paging = FALSE,
        ordering = FALSE,
        scrollX = FALSE,
        autoWidth = FALSE
      )
    )
  })
  
  # AUC confidence interval plot
  output$model_auc_ci_plot <- renderPlotly({
    
    p <- plot_ly()
    
    for (model in model_names) {
      
      data <- auc_ci[
        auc_ci$Model == model,
        ,
        drop = FALSE
      ]
      
      p <- p %>%
        add_trace(
          x = data$AUC,
          y = as.character(data$Model),
          
          type = "scatter",
          mode = "markers",
          
          name = model,
          
          marker = list(
            size = 13,
            color = unname(model_colors[model])
          ),
          
          error_x = list(
            type = "data",
            symmetric = FALSE,
            
            array = data$CI_Upper - data$AUC,
            
            arrayminus = data$AUC - data$CI_Lower,
            
            color = unname(model_colors[model]),
            
            thickness = 2,
            width = 7,
            visible = TRUE
          ),
          
          text = paste0(
            "<b>", model, "</b>",
            "<br>AUC: ", round(data$AUC, 6),
            "<br>Lower CI: ",
            round(data$CI_Lower, 6),
            "<br>Upper CI: ",
            round(data$CI_Upper, 6)
          ),
          
          hoverinfo = "text"
        )
    }
    
    lower_limit <- max(
      0,
      min(auc_ci$CI_Lower) - 0.005
    )
    
    p %>%
      layout(
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        
        showlegend = FALSE,
        
        xaxis = list(
          title = "Area Under the Curve (AUC)",
          range = c(lower_limit, 1.002),
          tickformat = ".3f",
          gridcolor = "#DCE3EC"
        ),
        
        yaxis = list(
          title = "",
          categoryorder = "array",
          categoryarray = rev(model_names)
        ),
        
        margin = list(
          l = 175,
          r = 20,
          t = 10,
          b = 50
        )
      ) %>%
      config(displaylogo = FALSE)
  })
  
  # AUC confidence interval table
  output$model_auc_ci_table <- renderDT({
    
    data <- auc_ci[, c(
      "Model",
      "AUC",
      "CI_Lower",
      "CI_Upper",
      "Confidence_Level",
      "Method",
      "Degenerate_CI"
    )]
    
    data$Confidence_Level <-
      data$Confidence_Level * 100
    
    data$Degenerate_CI <- ifelse(data$Degenerate_CI, "Yes", "No")
    
    datatable(
      data,
      
      rownames = FALSE,
      class = "stripe hover compact",
      filter = "none",
      selection = "none",
      
      colnames = c(
        "Model",
        "AUC",
        "Lower CI",
        "Upper CI",
        "Confidence Level (%)",
        "Method",
        "Degenerate CI"
      ),
      
      options = list(
        dom = "t",
        paging = FALSE,
        ordering = FALSE,
        scrollX = FALSE,
        autoWidth = FALSE
      )
    ) %>%
      formatRound(
        columns = c(
          "AUC",
          "CI_Lower",
          "CI_Upper"
        ),
        digits = 6
      ) %>%
      formatRound(
        columns = "Confidence_Level",
        digits = 0
      )
  })
  
  # DeLong test results
  output$model_delong_table <- renderDT({
    
    data <- delong[, c(
      "Perbandingan",
      "AUC_RF",
      "AUC_SVM",
      "Selisih_AUC",
      "Z_Statistic",
      "P_Value",
      "Alpha",
      "Keputusan",
      "CI_Lower_Difference",
      "CI_Upper_Difference"
    )]
    
    datatable(
      data,
      
      rownames = FALSE,
      class = "stripe hover compact",
      filter = "none",
      selection = "none",
      
      colnames = c("Comparison", "RF AUC", "SVM AUC", "AUC Difference", "Z-Statistic", "P-value", "Alpha", "Decision", "Lower CI", "Upper CI"),
      options = list(
        dom = "t",
        paging = FALSE,
        ordering = FALSE,
        scrollX = FALSE,
        autoWidth = FALSE
      )
    ) %>%
      formatRound(
        columns = names(data)[
          vapply(data, is.numeric, logical(1))
        ],
        digits = 6
      )
  })
  
  # DeLong test interpretation
  output$model_delong_interpretation <- renderText({
    
    p_value <- delong$P_Value[1]
    
    alpha <- delong$Alpha[1]
    
    conclusion <- if (p_value < alpha) {
      
      paste(
        "Terdapat perbedaan AUC yang",
        "signifikan secara statistik."
      )
      
    } else {
      
      paste(
        "Tidak terdapat bukti yang cukup",
        "untuk menyatakan adanya perbedaan",
        "AUC yang signifikan secara statistik."
      )
    }
    
    paste0(
      "Uji DeLong menghasilkan p-value sebesar ",
      sprintf("%.4f", p_value),
      " dengan tingkat signifikansi ",
      alpha,
      ". ",
      conclusion
    )
  })
  
  # Workflow sensitivity analysis
  output$model_workflow_table <- renderDT({
    
    data <- ml_data$workflow_comparison
    
    datatable(
      data,
      
      rownames = FALSE,
      class = "stripe hover compact",
      filter = "none",
      selection = "none",
      
      colnames = c("Model", "Dataset", "Testing Samples", "Accuracy", "Precision", "Recall", "Specificity", "F1-Score", "AUC"),
      options = list(
        dom = "t",
        paging = FALSE,
        ordering = FALSE,
        scrollX = FALSE,
        autoWidth = FALSE
      )
    ) %>%
      formatRound(
        columns = names(data)[
          vapply(data, is.numeric, logical(1))
        ],
        digits = 4
      ) %>%
      formatRound("Jumlah_Testing", digits = 0)
  })
  
  output$model_workflow_difference <- renderDT({
    
    data <- ml_data$workflow_difference_percent
    
    datatable(
      data,
      
      rownames = FALSE,
      class = "stripe hover compact",
      filter = "none",
      selection = "none",
      
      colnames = c("Model", "Accuracy", "Precision", "Recall", "Specificity", "F1-Score", "AUC"),
      options = list(
        dom = "t",
        paging = FALSE,
        ordering = FALSE,
        scrollX = FALSE,
        autoWidth = FALSE
      )
    ) %>%
      formatRound(
        columns = names(data)[
          vapply(data, is.numeric, logical(1))
        ],
        digits = 4
      )
  })
  
  # Download performance metrics
  output$download_model_metrics <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "TNBC_Model_Performance_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      
      write.csv(
        metrics,
        file,
        row.names = FALSE
      )
    }
  )
  
  # Download ROC data
  output$download_model_roc <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "TNBC_ROC_Data_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      
      data <- ml_data$roc_points
      
      data <- data[
        data$Model %in% input$roc_models,
        ,
        drop = FALSE
      ]
      
      write.csv(
        data,
        file,
        row.names = FALSE
      )
    }
  )
  
  # Download statistical results
  output$download_model_statistics <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "TNBC_DeLong_Test_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      
      write.csv(
        delong,
        file,
        row.names = FALSE
      )
    }
  )
  
  # Model performance interpretation
  output$model_interpretation <- renderText({
    
    rf_accuracy <- metrics_percent$Accuracy[
      metrics_percent$Model == "Random Forest"
    ]
    
    svm_accuracy <- metrics_percent$Accuracy[
      metrics_percent$Model ==
        "Support Vector Machine"
    ]
    
    degenerate_models <- as.character(
      auc_ci$Model[
        auc_ci$Degenerate_CI %in% TRUE
      ]
    )
    
    ci_note <- if (length(degenerate_models) > 0) {
      
      paste0(
        " Confidence interval degeneratif pada ",
        paste(degenerate_models, collapse = ", "),
        " perlu diinterpretasikan secara hati-hati",
        " karena keterbatasan estimasi pada data testing."
      )
      
    } else {
      ""
    }
    
    paste0(
      "Random Forest memperoleh accuracy sebesar ",
      sprintf("%.2f%%", rf_accuracy),
      " dengan AUC ",
      sprintf("%.6f", rf_auc),
      ", sedangkan Support Vector Machine memperoleh ",
      "accuracy sebesar ",
      sprintf("%.2f%%", svm_accuracy),
      " dengan AUC ",
      sprintf("%.6f", svm_auc),
      ". ",
      "Perbandingan performa perlu mempertimbangkan ",
      "hasil pengujian statistik dan keterbatasan ",
      "jumlah sampel testing.",
      ci_note
    )
  })
}


# Biomarker explorer page
biomarker_analysis_card <- function(title, ..., description = NULL) {
  card(
    class = "analysis-card", fill = FALSE,
    card_header(title),
    card_body(fillable = FALSE,
              if (!is.null(description)) div(class = "analysis-description", description),
              ...
    )
  )
}

biomarker_page <- function() {
  
  div(
    class = "biomarker-page",
    page_heading(
      "TNBC Biomarker Explorer",
      paste(
        "Eksplorasi kandidat biomarker TNBC berdasarkan",
        "differential expression, feature importance,",
        "dan stabilitas seleksi gen."
      )
    ),
    
    layout_columns(
      summary_card(
        "Biomarker Candidates",
        "biomarker_total",
        "bullseye"
      ),
      
      summary_card(
        "Priority Biomarkers",
        "biomarker_priority_total",
        "star"
      ),
      
      summary_card(
        "Consistently Selected Genes",
        "biomarker_stable_total",
        "check-circle"
      ),
      
      summary_card(
        "Gene Selection Overlap",
        "biomarker_overlap",
        "intersect"
      ),
      
      col_widths = c(3, 3, 3, 3)
    ),
    
    biomarker_analysis_card(
      "Priority Biomarkers",
      
      uiOutput("priority_biomarker_cards"),
      
      description = paste(
        "Kandidat biomarker prioritas berdasarkan",
        "hasil seleksi dan evaluasi machine learning",
        "yang telah dilakukan sebelumnya."
      )
    ),
    
    biomarker_analysis_card(
      "Random Forest Feature Importance",
      
      layout_columns(
        selectInput(
          "biomarker_importance_metric",
          "Importance Metric",
          
          choices = c(
            "Mean Decrease Gini" =
              "MeanDecreaseGini",
            
            "Mean Decrease Accuracy" =
              "MeanDecreaseAccuracy"
          ),
          
          selected = "MeanDecreaseGini",
          width = "100%"
        ),
        
        selectInput(
          "biomarker_top_n",
          "Number of Genes",
          
          choices = c(
            "Top 5" = 5,
            "Top 10" = 10,
            "Top 15" = 15,
            "All 20" = 20
          ),
          
          selected = 20,
          width = "100%"
        ),
        
        col_widths = c(8, 4)
      ),
      
      plotlyOutput(
        "biomarker_importance_plot",
        height = "460px"
      ),
      
      textOutput(
        "biomarker_importance_description"
      ),
      
      description = paste(
        "Visualisasi kontribusi relatif setiap gen",
        "terhadap model Random Forest."
      )
    ),
    
    biomarker_analysis_card(
      "Gene Selection Stability",
      
      plotlyOutput(
        "biomarker_stability_plot",
        height = "440px"
      ),
      
      div(class = "biomarker-stability-toolbar",
          textInput("biomarker_stability_search", "Search", placeholder = "Search..."),
          selectInput("biomarker_stability_entries", "Show entries", choices = c(5, 10, 20), selected = 10)),
      DTOutput("biomarker_stability_table", height = "auto", fill = FALSE),
      
      description = paste(
        "Konsistensi pemilihan gen pada lima fold",
        "cross-validation. Frekuensi seleksi yang tinggi",
        "menunjukkan stabilitas dalam proses seleksi fitur."
      )
    ),
    
    biomarker_analysis_card(
      "Biomarker Candidate Table",
      
      div(
        class = "biomarker-toolbar",
        textInput("biomarker_candidate_search", "Search", placeholder = "Search..."),
        selectInput("biomarker_candidate_filter", "Candidate Category",
                    choices = c("All Candidates" = "all", "Priority Biomarkers" = "priority")),
        selectInput("biomarker_candidate_entries", "Show entries", choices = c(5, 10, 20), selected = 10),
        downloadButton("download_biomarker_candidates", "Download Candidates", class = "btn-outline-secondary")
      ),
      
      DTOutput("biomarker_candidate_table", height = "auto", fill = FALSE),
      
      description = paste(
        "Daftar kandidat biomarker beserta hasil",
        "differential expression, feature importance,",
        "dan stabilitas seleksi gen."
      )
    ),
    
    biomarker_analysis_card(
      "Individual Biomarker Profile",
      
      selectizeInput(
        "selected_biomarker",
        "Select Biomarker",
        
        choices = setNames(biomarker_data$all_candidates$gene_id,
                           paste0(biomarker_data$all_candidates$gene_name, " (", biomarker_data$all_candidates$gene_id, ")")),
        selected = biomarker_data$priority_candidates$gene_id[1],
        
        options = list(
          placeholder = "Search gene name or Ensembl ID"
        ),
        
        width = "100%"
      ),
      
      uiOutput("biomarker_gene_profile"),
      
      plotlyOutput(
        "biomarker_expression_plot",
        height = "320px"
      ),
      
      description = paste(
        "Profil individual kandidat biomarker dan",
        "distribusi ekspresi gen pada kelompok",
        "Normal dan TNBC."
      )
    ),
    
    biomarker_analysis_card(
      "Gene Selection Overlap",
      
      layout_columns(
        plotlyOutput(
          "biomarker_overlap_plot",
          height = "260px"
        ),
        
        div(
          class = "interpretation-content",
          
          DTOutput("biomarker_overlap_table", height = "auto", fill = FALSE),
          
          textOutput(
            "biomarker_overlap_interpretation"
          )
        ),
        
        col_widths = c(6, 6)
      ),
      
      description = paste(
        "Perbandingan gen yang terpilih pada analisis",
        "training dan full cohort."
      )
    ),
    
    biomarker_analysis_card(
      "Download Biomarker Results",
      
      layout_columns(
        downloadButton(
          "download_priority_biomarkers",
          "Priority Biomarkers",
          class = "btn-outline-secondary"
        ),
        
        downloadButton(
          "download_feature_importance",
          "Feature Importance",
          class = "btn-outline-secondary"
        ),
        
        downloadButton(
          "download_gene_stability",
          "Gene Stability",
          class = "btn-outline-secondary"
        ),
        
        col_widths = c(4, 4, 4)
      )
    ),
    
    biomarker_analysis_card(
      "Biomarker Interpretation",
      
      div(
        class = "interpretation-content",
        
        tags$p(
          "Kandidat biomarker diperoleh melalui
          integrasi analisis differential expression
          dan seleksi fitur machine learning."
        ),
        
        tags$p(
          "Feature importance menggambarkan kontribusi
          gen terhadap model klasifikasi, tetapi tidak
          secara langsung membuktikan hubungan kausal
          dengan perkembangan TNBC."
        ),
        
        tags$p(
          "Stabilitas seleksi pada cross-validation
          memberikan informasi mengenai konsistensi
          pemilihan gen dalam dataset penelitian."
        )
      )
    ),
    
    div(
      class = "research-disclaimer",
      
      bs_icon("info-circle"),
      
      div(
        tags$strong("Research Limitations"),
        
        tags$p(
          "Seluruh gen yang ditampilkan merupakan
          kandidat biomarker penelitian dan belum
          tervalidasi secara klinis."
        ),
        
        tags$p(
          "Perubahan threshold pada halaman Differential
          Expression tidak mengubah kandidat biomarker
          hasil machine learning yang telah disimpan."
        )
      )
    )
  )
}


# Priority biomarker card
priority_biomarker_card <- function(data) {
  
  div(
    class = "priority-biomarker-card",
    
    div(
      class = "biomarker-card-header",
      
      div(
        class = "biomarker-rank",
        
        paste0(
          "RF Rank #",
          data$Importance_Rank
        )
      ),
      
      div(
        class = "biomarker-priority-label",
        
        bs_icon("star-fill"),
        
        "Priority"
      )
    ),
    
    div(
      class = "biomarker-gene-name",
      
      data$gene_name
    ),
    
    div(
      class = "biomarker-gene-id",
      
      data$gene_id
    ),
    
    div(
      class = "biomarker-regulation",
      
      bs_icon(
        if (data$Regulation == "Upregulated") {
          "arrow-up-right"
        } else {
          "arrow-down-right"
        }
      ),
      
      data$Regulation
    ),
    
    div(
      class = "biomarker-card-metrics",
      
      div(
        tags$small("Log2 Fold Change"),
        
        tags$strong(
          sprintf("%.3f", data$log2FoldChange)
        )
      ),
      
      div(
        tags$small("Mean Decrease Gini"),
        
        tags$strong(
          sprintf("%.3f", data$MeanDecreaseGini)
        )
      ),
      
      div(
        tags$small("Adjusted P-value"),
        
        tags$strong(
          formatC(
            data$padj,
            format = "e",
            digits = 2
          )
        )
      ),
      
      div(
        tags$small("CV Selection"),
        
        tags$strong(
          paste0(
            data$CV_Selection_Frequency,
            "/5 folds"
          )
        )
      )
    ),
    
    div(
      class = "biomarker-stability",
      
      div(
        class = "biomarker-stability-label",
        
        tags$span("Selection Stability"),
        
        tags$strong(
          paste0(
            data$CV_Selection_Percent,
            "%"
          )
        )
      ),
      
      div(
        class = "biomarker-progress-track",
        
        div(
          class = "biomarker-progress-fill",
          
          style = paste0(
            "width: ",
            data$CV_Selection_Percent,
            "%;"
          )
        )
      )
    )
  )
}


# Biomarker explorer outputs
biomarker_server <- function(input, output, session) {
  
  candidates <- biomarker_data$all_candidates
  
  priority <- biomarker_data$priority_candidates
  
  importance <- biomarker_data$feature_importance
  
  stability <- biomarker_data$gene_stability
  
  overlap <- ml_data$gene_overlap_summary
  
  priority_ids <- priority$gene_id
  
  fold_columns <- paste0("Fold_", 1:5)
  
  candidates <- candidates[
    order(candidates$Importance_Rank),
    ,
    drop = FALSE
  ]
  
  priority <- priority[
    order(priority$Importance_Rank),
    ,
    drop = FALSE
  ]
  
  # Summary cards
  output$biomarker_total <- renderText({
    
    comma(nrow(candidates))
  })
  
  output$biomarker_priority_total <- renderText({
    
    comma(nrow(priority))
  })
  
  output$biomarker_stable_total <- renderText({
    
    comma(
      sum(
        stability$Frequency == length(fold_columns),
        na.rm = TRUE
      )
    )
  })
  
  output$biomarker_overlap <- renderText({
    
    paste0(
      round(ml_data$gene_overlap_percent, 2),
      "%"
    )
  })
  
  # Priority biomarker cards
  output$priority_biomarker_cards <- renderUI({
    
    cards <- lapply(
      seq_len(nrow(priority)),
      function(i) {
        
        priority_biomarker_card(
          priority[i, , drop = FALSE]
        )
      }
    )
    
    div(
      class = "priority-biomarker-grid",
      cards
    )
  })
  
  # Feature importance visualization
  output$biomarker_importance_plot <- renderPlotly({
    
    req(
      input$biomarker_importance_metric,
      input$biomarker_top_n
    )
    
    metric <- input$biomarker_importance_metric
    
    top_n <- as.integer(
      input$biomarker_top_n
    )
    
    data <- importance
    
    data$gene_name <- candidates$gene_name[
      match(
        data$gene_id,
        candidates$gene_id
      )
    ]
    
    missing_names <- is.na(data$gene_name) |
      data$gene_name == ""
    
    data$gene_name[missing_names] <-
      data$gene_id[missing_names]
    
    data$Importance <- data[[metric]]
    
    data$Priority <- ifelse(
      data$gene_id %in% priority_ids,
      "Priority Biomarker",
      "Other Candidate"
    )
    
    data <- data[
      order(
        -data$Importance,
        data$gene_id
      ),
      ,
      drop = FALSE
    ]
    
    data <- head(data, top_n)
    
    data$Gene_Label <- make.unique(
      data$gene_name
    )
    
    data$Hover <- paste0(
      "<b>", data$gene_name, "</b>",
      "<br>Ensembl ID: ", data$gene_id,
      "<br>Original RF Rank: ",
      data$Importance_Rank,
      "<br>Importance: ",
      round(data$Importance, 5),
      "<br>Category: ",
      data$Priority
    )
    
    metric_label <- if (
      metric == "MeanDecreaseGini"
    ) {
      
      "Mean Decrease Gini"
      
    } else {
      
      "Mean Decrease Accuracy"
    }
    
    plot_ly(
      data = data,
      
      x = ~Importance,
      y = ~Gene_Label,
      
      type = "bar",
      orientation = "h",
      
      color = ~Priority,
      
      colors = c(
        "Priority Biomarker" = "#D65B88",
        "Other Candidate" = "#389E98"
      ),
      
      text = ~Hover,
      hoverinfo = "text"
    ) %>%
      layout(
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        
        xaxis = list(
          title = list(
            text = metric_label,
            standoff = 12
          ),
          gridcolor = "#DCE3EC",
          zeroline = TRUE,
          automargin = TRUE
        ),
        
        yaxis = list(
          title = "",
          categoryorder = "array",
          categoryarray = rev(data$Gene_Label)
        ),
        
        legend = list(
          orientation = "h",
          x = 0.5,
          xanchor = "center",
          y = -0.22,
          yanchor = "top",
          font = list(size = 11)
        ),
        
        margin = list(
          l = 65,
          r = 15,
          t = 8,
          b = 100
        )
      ) %>%
      config(
        displaylogo = FALSE,
        responsive = TRUE,
        
        toImageButtonOptions = list(
          format = "png",
          filename = "TNBC_Feature_Importance",
          width = 1000,
          height = 800,
          scale = 2
        )
      )
  })
  
  # Feature importance explanation
  output$biomarker_importance_description <- renderText({
    
    req(input$biomarker_importance_metric)
    
    if (
      input$biomarker_importance_metric ==
      "MeanDecreaseGini"
    ) {
      
      paste(
        "Mean Decrease Gini mengukur kontribusi gen",
        "terhadap penurunan impurity pada proses",
        "pembentukan pohon Random Forest."
      )
      
    } else {
      
      paste(
        "Mean Decrease Accuracy menggambarkan",
        "penurunan performa model ketika informasi",
        "suatu fitur diacak."
      )
    }
  })
  
  # Cross-validation stability heatmap
  output$biomarker_stability_plot <- renderPlotly({
    
    data <- stability
    
    data$Importance_Rank <-
      candidates$Importance_Rank[
        match(
          data$gene_id,
          candidates$gene_id
        )
      ]
    
    data <- data[
      order(data$Importance_Rank),
      ,
      drop = FALSE
    ]
    
    gene_labels <- make.unique(
      as.character(data$gene_name)
    )
    
    selected_matrix <- as.matrix(
      data[, fold_columns, drop = FALSE]
    )
    
    storage.mode(selected_matrix) <- "numeric"
    
    rownames(selected_matrix) <- gene_labels
    
    colnames(selected_matrix) <- paste(
      "Fold",
      seq_along(fold_columns)
    )
    
    hover_matrix <- matrix(
      "",
      nrow = nrow(selected_matrix),
      ncol = ncol(selected_matrix)
    )
    
    for (i in seq_len(nrow(selected_matrix))) {
      
      for (j in seq_len(ncol(selected_matrix))) {
        
        hover_matrix[i, j] <- paste0(
          "<b>", data$gene_name[i], "</b>",
          "<br>Fold: ", j,
          "<br>Status: ",
          
          if (
            isTRUE(selected_matrix[i, j] == 1)
          ) {
            "Selected"
          } else {
            "Not Selected"
          },
          
          "<br>Selection Frequency: ",
          data$Frequency[i],
          "/5",
          
          "<br>Stability: ",
          data$Percentage[i],
          "%"
        )
      }
    }
    
    plot_ly(
      x = colnames(selected_matrix),
      y = rownames(selected_matrix),
      
      z = selected_matrix,
      
      type = "heatmap",
      
      text = hover_matrix,
      hoverinfo = "text",
      
      colorscale = list(
        c(0, "#DCE3EC"),
        c(0.4999, "#DCE3EC"),
        c(0.5, "#389E98"),
        c(1, "#389E98")
      ),
      
      zmin = 0,
      zmax = 1,
      
      xgap = 3,
      ygap = 3,
      
      colorbar = list(
        tickvals = c(0, 1),
        
        ticktext = c(
          "Not Selected",
          "Selected"
        )
      )
    ) %>%
      layout(
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        
        xaxis = list(
          title = "Cross-validation Fold",
          fixedrange = TRUE
        ),
        
        yaxis = list(
          title = "",
          autorange = "reversed",
          fixedrange = TRUE
        ),
        
        margin = list(
          l = 65,
          r = 15,
          t = 8,
          b = 50
        )
      ) %>%
      config(
        displaylogo = FALSE,
        responsive = TRUE
      )
  })
  
  # Gene stability table
  output$biomarker_stability_table <- renderDT({
    
    data <- stability[, c(
      "gene_name",
      "Fold_1",
      "Fold_2",
      "Fold_3",
      "Fold_4",
      "Fold_5",
      "Frequency",
      "Percentage"
    )]
    
    for (column in fold_columns) {
      
      data[[column]] <- ifelse(
        data[[column]],
        "Selected",
        "Not Selected"
      )
    }
    
    req(input$biomarker_stability_entries)
    query <- tolower(trimws(input$biomarker_stability_search %||% ""))
    if (nzchar(query)) data <- data[grepl(query, tolower(as.character(data$gene_name)), fixed = TRUE), , drop = FALSE]
    
    datatable(
      data,
      
      rownames = FALSE,
      selection = "none",
      class = "stripe hover compact",
      
      colnames = c(
        "Gene",
        "Fold 1",
        "Fold 2",
        "Fold 3",
        "Fold 4",
        "Fold 5",
        "Frequency",
        "Stability (%)"
      ),
      
      options = list(
        dom = "t<'biomarker-table-footer'ip>",
        pageLength = as.integer(input$biomarker_stability_entries),
        scrollX = FALSE,
        autoWidth = FALSE,
        
        order = list(
          list(7, "desc")
        )
      )
    )
  })
  
  # Filter biomarker candidates
  filtered_biomarkers <- reactive({
    
    req(input$biomarker_candidate_filter)
    
    if (
      input$biomarker_candidate_filter == "priority"
    ) {
      
      priority
      
    } else {
      
      candidates
    }
  })
  
  # Biomarker candidate table
  output$biomarker_candidate_table <- renderDT({
    
    data <- filtered_biomarkers()
    
    data$Category <- ifelse(
      data$gene_id %in% priority_ids,
      "Priority",
      "Candidate"
    )
    
    data <- data[, c(
      "Importance_Rank",
      "gene_name",
      "gene_id",
      "log2FoldChange",
      "padj",
      "Regulation",
      "MeanDecreaseAccuracy",
      "MeanDecreaseGini",
      "CV_Selection_Frequency",
      "CV_Selection_Percent",
      "Category"
    )]
    
    req(input$biomarker_candidate_entries)
    query <- tolower(trimws(input$biomarker_candidate_search %||% ""))
    if (nzchar(query)) data <- data[grepl(query, tolower(as.character(data$gene_name)), fixed = TRUE) | grepl(query, tolower(as.character(data$gene_id)), fixed = TRUE), , drop = FALSE]
    
    datatable(
      data,
      
      rownames = FALSE,
      selection = "none",
      class = "stripe hover compact",
      
      colnames = c(
        "RF Rank",
        "Gene",
        "Ensembl ID",
        "Log2FC",
        "Adjusted P-value",
        "Regulation",
        "Mean Decrease Accuracy",
        "Mean Decrease Gini",
        "CV Frequency",
        "CV Stability (%)",
        "Category"
      ),
      
      filter = "none",
      
      options = list(
        dom = "t<'biomarker-table-footer'ip>",
        pageLength = as.integer(input$biomarker_candidate_entries),
        scrollX = FALSE,
        autoWidth = FALSE,
        
        order = list(
          list(0, "asc")
        )
      )
    ) %>%
      formatRound(
        columns = c(
          "log2FoldChange",
          "MeanDecreaseAccuracy",
          "MeanDecreaseGini"
        ),
        digits = 4
      ) %>%
      formatSignif(
        columns = "padj",
        digits = 3
      )
  })
  
  # Individual biomarker selection
  observeEvent(
    input$selected_biomarker,
    {
      if (
        identical(input$selected_biomarker, "")
      ) {
        
        updateSelectizeInput(
          session,
          "selected_biomarker",
          selected = priority$gene_id[1]
        )
      }
    },
    ignoreNULL = TRUE
  )
  
  output$biomarker_gene_profile <- renderUI({
    
    gene_choices <- setNames(
      candidates$gene_id,
      
      paste0(
        candidates$gene_name,
        " (",
        candidates$gene_id,
        ")"
      )
    )
    
    if (
      is.null(input$selected_biomarker) ||
      !input$selected_biomarker %in% candidates$gene_id
    ) {
      
      updateSelectizeInput(
        session,
        
        "selected_biomarker",
        
        choices = gene_choices,
        
        selected = priority$gene_id[1],
        
        server = FALSE
      )
      
      return(
        div("Loading biomarker profile...")
      )
    }
    
    data <- candidates[
      candidates$gene_id ==
        input$selected_biomarker,
      ,
      drop = FALSE
    ]
    
    req(nrow(data) == 1)
    
    div(
      class = "biomarker-profile",
      
      div(
        class = "biomarker-profile-heading",
        
        tags$h3(data$gene_name),
        
        tags$p(data$gene_id),
        
        tags$span(
          class = "biomarker-profile-category",
          
          if (data$gene_id %in% priority_ids) {
            
            "Priority Biomarker"
            
          } else {
            
            "Biomarker Candidate"
          }
        )
      ),
      
      layout_columns(
        div(
          class = "biomarker-profile-item",
          
          tags$small("Gene Type"),
          
          tags$strong(data$gene_type)
        ),
        
        div(
          class = "biomarker-profile-item",
          
          tags$small("RF Importance Rank"),
          
          tags$strong(data$Importance_Rank)
        ),
        
        div(
          class = "biomarker-profile-item",
          
          tags$small("DEG Rank"),
          
          tags$strong(data$DEG_Rank)
        ),
        
        div(
          class = "biomarker-profile-item",
          
          tags$small("Regulation"),
          
          tags$strong(data$Regulation)
        ),
        
        col_widths = c(3, 3, 3, 3)
      ),
      
      layout_columns(
        div(
          class = "biomarker-profile-item",
          
          tags$small("Log2 Fold Change"),
          
          tags$strong(
            sprintf("%.4f", data$log2FoldChange)
          )
        ),
        
        div(
          class = "biomarker-profile-item",
          
          tags$small("Adjusted P-value"),
          
          tags$strong(
            formatC(
              data$padj,
              format = "e",
              digits = 3
            )
          )
        ),
        
        div(
          class = "biomarker-profile-item",
          
          tags$small("Mean Decrease Accuracy"),
          
          tags$strong(
            sprintf(
              "%.5f",
              data$MeanDecreaseAccuracy
            )
          )
        ),
        
        div(
          class = "biomarker-profile-item",
          
          tags$small("Mean Decrease Gini"),
          
          tags$strong(
            sprintf(
              "%.4f",
              data$MeanDecreaseGini
            )
          )
        ),
        
        col_widths = c(3, 3, 3, 3)
      ),
      
      layout_columns(
        div(
          class = "biomarker-profile-item",
          
          tags$small("CV Selection Frequency"),
          
          tags$strong(
            paste0(
              data$CV_Selection_Frequency,
              "/5 folds"
            )
          )
        ),
        
        div(
          class = "biomarker-profile-item",
          
          tags$small("CV Stability"),
          
          tags$strong(
            paste0(
              data$CV_Selection_Percent,
              "%"
            )
          )
        ),
        
        div(
          class = "biomarker-profile-item",
          
          tags$small("Full Cohort Top 20"),
          
          tags$strong(
            ifelse(
              data$In_Full_Cohort_Top20,
              "Yes",
              "No"
            )
          )
        ),
        
        col_widths = c(4, 4, 4)
      ),
      
      tags$small(
        "Statistik gen pada profil ini berasal dari
        tabel kandidat biomarker hasil machine learning."
      )
    )
  })
  
  # Individual gene expression distribution
  output$biomarker_expression_plot <- renderPlotly({
    
    req(input$selected_biomarker)
    
    gene_id <- input$selected_biomarker
    
    validate(
      need(
        gene_id %in% rownames(expression_matrix),
        "Gene expression data is unavailable."
      )
    )
    
    gene_name <- candidates$gene_name[
      match(gene_id, candidates$gene_id)
    ]
    
    sample_ids <- colnames(expression_matrix)
    
    data <- data.frame(
      Sample = sample_ids,
      
      Condition = as.character(
        sample_annotation[
          sample_ids,
          "Condition"
        ]
      ),
      
      Expression = as.numeric(
        expression_matrix[
          gene_id,
          sample_ids
        ]
      )
    )
    
    data$Condition <- factor(
      data$Condition,
      levels = c("Normal", "TNBC")
    )
    
    data$Hover <- paste0(
      "<b>", gene_name, "</b>",
      "<br>Sample: ", data$Sample,
      "<br>Condition: ", data$Condition,
      "<br>VST Expression: ",
      round(data$Expression, 4)
    )
    
    plot_ly(
      data = data,
      
      x = ~Condition,
      y = ~Expression,
      
      type = "box",
      
      color = ~Condition,
      colors = condition_colors,
      
      boxpoints = "all",
      
      jitter = 0.35,
      pointpos = 0,
      
      marker = list(
        size = 5,
        opacity = 0.55
      ),
      
      text = ~Hover,
      hoverinfo = "text"
    ) %>%
      layout(
        title = list(
          text = paste(
            gene_name,
            "- Gene Expression Distribution"
          ),
          
          font = list(size = 15)
        ),
        
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        
        xaxis = list(
          title = "Sample Condition",
          
          categoryorder = "array",
          
          categoryarray = c(
            "Normal",
            "TNBC"
          )
        ),
        
        yaxis = list(
          title = "VST Expression",
          gridcolor = "#DCE3EC"
        ),
        
        showlegend = FALSE,
        
        margin = list(
          l = 75,
          r = 30,
          t = 55,
          b = 60
        )
      ) %>%
      config(
        displaylogo = FALSE,
        responsive = TRUE
      )
  })
  
  # Gene selection overlap
  output$biomarker_overlap_plot <- renderPlotly({
    
    plot_ly(
      data = overlap,
      
      labels = ~Keterangan,
      values = ~Jumlah_Gen,
      
      type = "pie",
      hole = 0.65,
      
      sort = FALSE,
      
      marker = list(
        colors = c(
          "#389E98",
          "#D65B88",
          "#527DC5"
        ),
        
        line = list(
          color = "#FFFFFF",
          width = 2
        )
      ),
      
      textinfo = "value",
      
      hovertemplate = paste0(
        "%{label}<br>",
        "Genes: %{value}",
        "<extra></extra>"
      )
    ) %>%
      layout(
        paper_bgcolor = "rgba(0,0,0,0)",
        
        annotations = list(
          list(
            x = 0.5,
            y = 0.5,
            
            text = paste0(
              "<b>",
              ml_data$gene_overlap_percent,
              "%</b><br>Overlap"
            ),
            
            showarrow = FALSE,
            
            font = list(size = 17)
          )
        ),
        
        showlegend = FALSE,
        
        legend = list(
          orientation = "h",
          x = 0.5,
          xanchor = "center",
          y = -0.15
        ),
        
        margin = list(
          l = 8,
          r = 8,
          t = 8,
          b = 8
        )
      ) %>%
      config(displayModeBar = FALSE)
  })
  
  output$biomarker_overlap_table <- renderDT({
    
    datatable(
      overlap,
      
      rownames = FALSE,
      class = "stripe hover compact",
      
      colnames = c(
        "Description",
        "Number of Genes"
      ),
      
      options = list(
        dom = "t",
        paging = FALSE,
        ordering = FALSE,
        scrollX = FALSE,
        autoWidth = FALSE
      )
    )
  })
  
  output$biomarker_overlap_interpretation <- renderText({
    
    paste0(
      "Persentase overlap seleksi gen sebesar ",
      ml_data$gene_overlap_percent,
      "% (19 dari 20 gen pada masing-masing daftar) menunjukkan kesesuaian kandidat ",
      "gen antara analisis training dan full cohort. ",
      "Hasil ini bukan pengganti validasi eksternal."
    )
  })
  
  # Download filtered candidates
  output$download_biomarker_candidates <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "TNBC_Biomarker_Candidates_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      
      write.csv(
        filtered_biomarkers(),
        file,
        row.names = FALSE
      )
    }
  )
  
  # Download priority biomarkers
  output$download_priority_biomarkers <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "TNBC_Priority_Biomarkers_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      
      write.csv(
        priority,
        file,
        row.names = FALSE
      )
    }
  )
  
  # Download feature importance
  output$download_feature_importance <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "TNBC_Feature_Importance_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      
      write.csv(
        importance,
        file,
        row.names = FALSE
      )
    }
  )
  
  # Download gene stability
  output$download_gene_stability <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "TNBC_Gene_Stability_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      
      write.csv(
        stability,
        file,
        row.names = FALSE
      )
    }
  )
}


# About project page
about_page <- function() {
  
  tagList(
    page_heading(
      "About Project",
      paste(
        "Informasi penelitian, metodologi, pengembangan",
        "aplikasi, dan kontribusi terhadap Sustainable",
        "Development Goals."
      )
    ),
    
    div(
      class = "about-hero",
      
      div(
        class = "about-hero-icon",
        tags$img(
          src = "tnbc-logo.svg",
          alt = "TNBC Logo",
          width = "72px",
          height = "72px"
        )
      ),
      
      div(
        class = "about-hero-content",
        
        tags$small("BIOINFORMATICS RESEARCH PLATFORM"),
        
        tags$h2(project_info$name),
        
        tags$p(
          "Transcriptomic Analysis and Machine Learning
          for Triple-Negative Breast Cancer
          Biomarker Discovery"
        ),
        
        tags$span(
          class = "about-project-label",
          "Academic Research Project"
        )
      )
    ),
    
    layout_columns(
      analysis_card(
        "Project Background",
        
        div(
          class = "interpretation-content",
          
          tags$p(
            "Triple-Negative Breast Cancer (TNBC)
            merupakan subtipe kanker payudara yang
            tidak mengekspresikan reseptor estrogen,
            progesteron, dan HER2."
          ),
          
          tags$p(
            "Analisis transkriptomik memungkinkan
            identifikasi perubahan ekspresi gen
            antara jaringan Normal dan TNBC."
          ),
          
          tags$p(
            "Penelitian ini mengintegrasikan analisis
            statistika dan machine learning untuk
            mengeksplorasi kandidat biomarker yang
            berpotensi membedakan kedua kelompok."
          )
        )
      ),
      
      analysis_card(
        "Research Objectives",
        
        tags$ul(
          class = "about-objectives",
          
          tags$li(
            "Menganalisis karakteristik dan kualitas
            dataset transkriptomik TCGA-BRCA."
          ),
          
          tags$li(
            "Mengidentifikasi gen yang terekspresi
            diferensial antara Normal dan TNBC."
          ),
          
          tags$li(
            "Membandingkan performa Random Forest
            dan Support Vector Machine."
          ),
          
          tags$li(
            "Mengidentifikasi kandidat biomarker
            berdasarkan hasil analisis dan
            stabilitas seleksi fitur."
          ),
          
          tags$li(
            "Mengembangkan platform eksplorasi
            bioinformatika berbasis web."
          )
        )
      ),
      
      col_widths = c(6, 6)
    ),
    
    analysis_card(
      "Academic Information",
      
      div(
        class = "source-information",
        
        tags$dl(
          tags$dt("Institution"),
          tags$dd("Universitas Negeri Surabaya"),
          
          tags$dt("Faculty"),
          tags$dd(
            "Fakultas Matematika dan Ilmu Pengetahuan Alam"
          ),
          
          tags$dt("Study Program"),
          tags$dd("S1 Sains Data"),
          
          tags$dt("Course"),
          tags$dd("Bioinformatika"),
          
          tags$dt("Academic Year"),
          tags$dd("2026/2027"),
          
          tags$dt("Project Group"),
          tags$dd("Kelompok 1"),
          
          tags$dt("Project Topic"),
          tags$dd(
            "Penemuan Biomarker Subtipe Kanker Payudara"
          ),
          
          tags$dt("Research Dataset"),
          tags$dd(project_info$dataset),
          
          tags$dt("Classification"),
          tags$dd(project_info$classification)
        )
      )
    ),
    
    analysis_card(
      "Research Methodology",
      
      uiOutput("about_research_pipeline"),
      
      description = paste(
        "Alur penelitian dari akuisisi data hingga",
        "pengembangan aplikasi web interaktif."
      )
    ),
    
    analysis_card(
      "Application Architecture",
      
      div(
        class = "architecture-container",
        
        div(
          class = "architecture-layer",
          
          bs_icon("database"),
          
          tags$h5("Data Source"),
          
          tags$p(
            "TCGA-BRCA RNA-seq and Sample Metadata"
          )
        ),
        
        div(
          class = "architecture-arrow",
          bs_icon("arrow-down")
        ),
        
        div(
          class = "architecture-layer",
          
          bs_icon("cpu"),
          
          tags$h5("Offline Analysis"),
          
          tags$p(
            "Preprocessing, DESeq2, PCA,
            Random Forest and SVM"
          )
        ),
        
        div(
          class = "architecture-arrow",
          bs_icon("arrow-down")
        ),
        
        div(
          class = "architecture-layer architecture-data",
          
          bs_icon("file-earmark-binary"),
          
          tags$h5("Integrated Application Data"),
          
          tags$p("app/data/app_data.rds"),
          
          textOutput("about_data_size")
        ),
        
        div(
          class = "architecture-arrow",
          bs_icon("arrow-down")
        ),
        
        div(
          class = "architecture-layer",
          
          bs_icon("gear"),
          
          tags$h5("R Shiny Server"),
          
          tags$p(
            "Reactive Filtering, Visualization,
            Data Exploration and Downloads"
          )
        ),
        
        div(
          class = "architecture-arrow",
          bs_icon("arrow-down")
        ),
        
        div(
          class = "architecture-layer architecture-interface",
          
          bs_icon("window"),
          
          tags$h5("Interactive Web Application"),
          
          tags$p(
            "TNBC Biomarker Explorer"
          )
        )
      ),
      
      div(
        class = "interpretation-content",
        
        tags$p(
          "Komputasi berat dilakukan melalui skrip
          analisis terpisah sebelum aplikasi dijalankan.
          Hasil analisis disimpan dalam format RDS
          terkompresi dan dimuat oleh app.R."
        ),
        
        tags$p(
          "Aplikasi melakukan filtering, visualisasi,
          dan eksplorasi hasil secara reaktif tanpa
          menjalankan ulang DESeq2 maupun pelatihan
          model machine learning."
        )
      )
    ),
    
    div(
      class = "section-heading",
      
      tags$h4("Sustainable Development Goals"),
      
      tags$p(
        "Kontribusi penelitian terhadap tujuan
        pembangunan berkelanjutan."
      )
    ),
    
    layout_columns(
      div(
        class = "sdg-card",
        
        div(
          class = "sdg-icon sdg-health",
          bs_icon("heart-pulse")
        ),
        
        tags$small("SDG 3"),
        
        tags$h4("Good Health and Well-being"),
        
        tags$p(
          "Mendukung pengembangan pengetahuan
          mengenai kanker payudara melalui
          eksplorasi data molekuler dan
          identifikasi kandidat biomarker TNBC."
        ),
        
        tags$p(
          "Penelitian berkontribusi pada pendidikan
          dan riset kesehatan, bukan pada diagnosis
          atau pengobatan pasien secara langsung."
        )
      ),
      
      div(
        class = "sdg-card",
        
        div(
          class = "sdg-icon sdg-science",
          bs_icon("recycle")
        ),
        
        tags$small("SDG 12"),
        
        tags$h4(
          "Responsible Consumption and Production"
        ),
        
        tags$p(
          "Mendorong penggunaan kembali data
          penelitian publik secara bertanggung
          jawab melalui dokumentasi sumber,
          transparansi metode, dan reproduksibilitas."
        ),
        
        tags$p(
          "Pemisahan komputasi berat dan aplikasi
          membantu mengurangi pengulangan proses
          analisis yang tidak diperlukan."
        )
      ),
      
      col_widths = c(6, 6)
    ),
    
    analysis_card(
      "Edu-Technoecopreneurship",
      
      div(
        class = "interpretation-content",
        
        tags$p(
          "TNBC Biomarker Explorer dirancang sebagai
          platform edukasi bioinformatika yang
          mengintegrasikan data penelitian,
          analisis statistika, machine learning,
          dan teknologi web interaktif."
        )
      ),
      
      layout_columns(
        div(
          class = "value-card",
          
          bs_icon("mortarboard"),
          
          tags$h5("Educational Value"),
          
          tags$p(
            "Membantu mahasiswa memahami analisis
            transkriptomik dan machine learning
            menggunakan dataset penelitian nyata."
          )
        ),
        
        div(
          class = "value-card",
          
          bs_icon("laptop"),
          
          tags$h5("Technology Value"),
          
          tags$p(
            "Menyediakan visualisasi dan eksplorasi
            data melalui antarmuka web tanpa
            mengharuskan pengguna menulis kode."
          )
        ),
        
        div(
          class = "value-card",
          
          bs_icon("lightbulb"),
          
          tags$h5("Innovation Potential"),
          
          tags$p(
            "Berpotensi dikembangkan menjadi
            media pembelajaran bioinformatika
            dan platform eksplorasi data riset."
          )
        ),
        
        col_widths = c(4, 4, 4)
      ),
      
      div(
        class = "source-information",
        
        tags$dl(
          tags$dt("Target Users"),
          
          tags$dd(
            "Mahasiswa, akademisi, dan peneliti
            pemula di bidang bioinformatika."
          ),
          
          tags$dt("Value Proposition"),
          
          tags$dd(
            "Eksplorasi hasil analisis transkriptomik
            dan machine learning dalam satu
            platform interaktif."
          ),
          
          tags$dt("Product Development"),
          
          tags$dd(
            "Potensi pengembangan sebagai media
            praktikum, pembelajaran berbasis proyek,
            dan eksplorasi dataset penelitian lain."
          )
        )
      )
    ),
    
    analysis_card(
      "Open Science and Reproducibility",
      
      div(
        class = "source-information",
        
        tags$dl(
          tags$dt("Dataset Project Identifier"),
          
          tags$dd(project_info$dataset),
          
          tags$dt("Data Repository"),
          
          tags$dd(
            tags$a(
              "NCI Genomic Data Commons",
              
              href = "https://portal.gdc.cancer.gov/",
              
              target = "_blank",
              
              rel = "noopener noreferrer"
            )
          ),
          
          tags$dt("Original Publication"),
          
          tags$dd(
            "The Cancer Genome Atlas Network (2012). ",
            tags$a(
              "Comprehensive molecular portraits of human breast tumours.",
              href = "https://doi.org/10.1038/nature11412",
              target = "_blank",
              rel = "noopener noreferrer"
            ),
            " Nature, 490, 61–70."
          ),
          
          tags$dt("Data License and Access"),
          
          tags$dd(
            "Open Access (RNA-seq data used in this study). Use follows the NIH Genomic Data Sharing Policy and ",
            tags$a(
              "NCI GDC Data Access Policies",
              href = "https://gdc.cancer.gov/access-data/data-access-policies",
              target = "_blank",
              rel = "noopener noreferrer"
            ),
            "."
          ),
          
          tags$dt("Reproducibility"),
          
          tags$dd(
            "Documented analysis scripts,
            processed RDS data, and application
            source code."
          ),
          
          tags$dt("Source Code Repository"),
          
          tags$dd(
            tags$a(
              "TNBC Biomarker Explorer — GitHub",
              href = "https://github.com/DivSyanKa-DivaSyandaEka/TNBC-Biomarker-Explorer",
              target = "_blank",
              rel = "noopener noreferrer"
            )
          ),
          
          tags$dt("Application Deployment"),
          
          tags$dd(
            tags$a(
              "TNBC Biomarker Explorer — shinyapps.io",
              href = "https://vviasyanda.shinyapps.io/tnbc-biomarker-explorer/",
              target = "_blank",
              rel = "noopener noreferrer"
            )
          )
        )
      ),
      
      div(
        class = "interpretation-content",
        
        tags$p(
          "Penggunaan data penelitian harus mengikuti
          ketentuan akses, lisensi, dan sitasi
          yang berlaku pada sumber data."
        )
      )
    ),
    
    analysis_card(
      "Project Team",
      
      layout_columns(
        div(
          class = "team-card",
          
          div(
            class = "team-avatar",
            bs_icon("database")
          ),
          
          tags$h5("Member 1"),
          
          tags$p(
            "Data Acquisition and
            Transcriptomic Analysis"
          ),
          
          tags$small(
            "Preprocessing, DESeq2,
            PCA and Differential Expression"
          )
        ),
        
        div(
          class = "team-card",
          
          div(
            class = "team-avatar",
            bs_icon("cpu")
          ),
          
          tags$h5("Member 2"),
          
          tags$p(
            "Machine Learning and
            Biomarker Discovery"
          ),
          
          tags$small(
            "Random Forest, SVM,
            Model Evaluation and Feature Selection"
          )
        ),
        
        div(
          class = "team-card",
          
          div(
            class = "team-avatar",
            bs_icon("code-slash")
          ),
          
          tags$h5("Member 3"),
          
          tags$p(
            "Application Development
            and Deployment"
          ),
          
          tags$small(
            "Data Integration, R Shiny,
            UI/UX and Application Documentation"
          )
        ),
        
        col_widths = c(4, 4, 4)
      )
    ),
    
    analysis_card(
      "Technology Stack",
      
      uiOutput("about_technology_stack"),
      
      description = paste(
        "Perangkat dan pustaka utama yang digunakan",
        "dalam pengembangan aplikasi."
      )
    ),
    
    analysis_card(
      "Research Limitations",
      
      div(
        class = "interpretation-content",
        
        tags$ul(
          tags$li(
            "Penelitian menggunakan dataset
            sekunder TCGA-BRCA."
          ),
          
          tags$li(
            "Hasil evaluasi model terbatas pada
            dataset penelitian dan pembagian
            data testing yang digunakan."
          ),
          
          tags$li(
            "Feature importance tidak membuktikan
            hubungan kausal suatu gen dengan TNBC."
          ),
          
          tags$li(
            "Kandidat biomarker belum melalui
            validasi klinis dan validasi
            dataset eksternal."
          ),
          
          tags$li(
            "Aplikasi tidak menyediakan prediksi
            diagnosis untuk pasien baru."
          )
        )
      )
    ),
    
    analysis_card(
      "References",
      
      div(
        class = "reference-list",
        
        tags$p(
          "Bashari, N., Naghizadeh, M., Chegini, M. K., Sadeghi, E. S., Zamani, A., & Mahdevar, M. (2025). Therapeutic potential of PLK1, KIF4A, CDCA5, UBE2C, CDT1, SKA3, AURKB, and PTTG1 genes in triple-negative breast cancer: Correlating their expression with sensitivity to GSK 461364 and IKK 16 drugs. ",
          tags$em("Biochemical Genetics, 63"),
          "(5), 3845–3862. ",
          tags$a(
            "https://doi.org/10.1007/s10528-024-10907-1",
            href = "https://doi.org/10.1007/s10528-024-10907-1",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "Breiman, L. (2001). Random forests. ",
          tags$em("Machine Learning, 45"),
          ", 5–32. ",
          tags$a(
            "https://doi.org/10.1023/A:1010933404324",
            href = "https://doi.org/10.1023/A:1010933404324",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "Cortes, C., & Vapnik, V. (1995). Support-vector networks. ",
          tags$em("Machine Learning, 20"),
          ", 273–297. ",
          tags$a(
            "https://doi.org/10.1007/BF00994018",
            href = "https://doi.org/10.1007/BF00994018",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "DeLong, E. R., DeLong, D. M., & Clarke-Pearson, D. L. (1988). Comparing the areas under two or more correlated receiver operating characteristic curves: A nonparametric approach. ",
          tags$em("Biometrics, 44"),
          "(3), 837–845. ",
          tags$a(
            "https://doi.org/10.2307/2531595",
            href = "https://doi.org/10.2307/2531595",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "Elango, R., Vishnubalaji, R., Shaath, H., & Alajez, N. M. (2021). Molecular subtyping and functional validation of TTK, TPX2, UBE2C, and LRP8 in sensitivity of TNBC to paclitaxel. ",
          tags$em("Molecular Therapy – Methods & Clinical Development, 20"),
          ", 601–614. ",
          tags$a(
            "https://doi.org/10.1016/j.omtm.2021.01.013",
            href = "https://doi.org/10.1016/j.omtm.2021.01.013",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "Giuliano, C. J., Lin, A., Smith, J. C., Palladino, A. C., & Sheltzer, J. M. (2018). MELK expression correlates with tumor mitotic activity but is not required for cancer growth. ",
          tags$em("eLife, 7"),
          ", e32838. ",
          tags$a(
            "https://doi.org/10.7554/eLife.32838",
            href = "https://doi.org/10.7554/eLife.32838",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. ",
          tags$em("Genome Biology, 15"),
          ", Article 550. ",
          tags$a(
            "https://doi.org/10.1186/s13059-014-0550-8",
            href = "https://doi.org/10.1186/s13059-014-0550-8",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "Lu, G., Lai, Y., Wang, T., Lin, W., Lu, J., Ma, Y., Chen, Y., Ma, H., Liu, R., & Li, J. (2019). Mitochondrial fission regulator 2 (MTFR2) promotes growth, migration, invasion and tumour progression in breast cancer cells. ",
          tags$em("Aging, 11"),
          "(22), 10203–10219. ",
          tags$a(
            "https://doi.org/10.18632/aging.102442",
            href = "https://doi.org/10.18632/aging.102442",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "National Cancer Institute. (n.d.-a). ",
          tags$em("GDC data access policies"),
          ". ",
          tags$a(
            "https://gdc.cancer.gov/access-data/data-access-policies",
            href = "https://gdc.cancer.gov/access-data/data-access-policies",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "National Cancer Institute. (n.d.-b). ",
          tags$em("TCGA-BRCA project"),
          ". ",
          tags$a(
            "https://portal.gdc.cancer.gov/projects/TCGA-BRCA",
            href = "https://portal.gdc.cancer.gov/projects/TCGA-BRCA",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "Robin, X., Turck, N., Hainard, A., Tiberti, N., Lisacek, F., Sanchez, J. C., & Müller, M. (2011). pROC: An open-source package for R and S+ to analyze and compare ROC curves. ",
          tags$em("BMC Bioinformatics, 12"),
          ", Article 77. ",
          tags$a(
            "https://doi.org/10.1186/1471-2105-12-77",
            href = "https://doi.org/10.1186/1471-2105-12-77",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "The Cancer Genome Atlas Network. (2012). Comprehensive molecular portraits of human breast tumours. ",
          tags$em("Nature, 490"),
          ", 61–70. ",
          tags$a(
            "https://doi.org/10.1038/nature11412",
            href = "https://doi.org/10.1038/nature11412",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "United Nations. (n.d.-a). ",
          tags$em("Goal 3: Ensure healthy lives and promote well-being for all at all ages"),
          ". ",
          tags$a(
            "https://sdgs.un.org/goals/goal3",
            href = "https://sdgs.un.org/goals/goal3",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
        
        tags$p(
          "United Nations. (n.d.-b). ",
          tags$em("Goal 12: Ensure sustainable consumption and production patterns"),
          ". ",
          tags$a(
            "https://sdgs.un.org/goals/goal12",
            href = "https://sdgs.un.org/goals/goal12",
            target = "_blank",
            rel = "noopener noreferrer"
          )
        ),
      )
    ),
    
    div(
      class = "research-disclaimer",
      
      bs_icon("info-circle"),
      
      div(
        tags$strong(
          "Research and Educational Disclaimer"
        ),
        
        tags$p(
          "TNBC Biomarker Explorer merupakan
          purwarupa aplikasi akademik yang
          dikembangkan untuk keperluan penelitian
          dan pendidikan bioinformatika."
        ),
        
        tags$p(
          "Aplikasi bukan perangkat medis dan
          tidak dimaksudkan untuk diagnosis,
          prognosis, maupun rekomendasi terapi."
        )
      )
    )
  )
}


# About project outputs
about_server <- function(output) {
  
  output$about_research_pipeline <- renderUI({
    
    stages <- data.frame(
      Stage = 1:8,
      
      Title = c(
        "Data Acquisition",
        "Data Preprocessing",
        "Differential Expression",
        "Exploratory Analysis",
        "Machine Learning",
        "Biomarker Discovery",
        "Application Data Preparation",
        "Web Application Development"
      ),
      
      Description = c(
        "TCGA-BRCA RNA-seq and sample metadata.",
        
        "Sample selection, gene filtering,
        and quality control.",
        
        "DESeq2, negative binomial model,
        Wald test, and FDR correction.",
        
        "PCA, Volcano Plot,
        and Clustered Heatmap.",
        
        "Random Forest and Support
        Vector Machine classification.",
        
        "Feature importance and
        gene selection stability.",
        
        "Integration of research results
        into compressed RDS data.",
        
        "Interactive visualization
        and exploration using R Shiny."
      ),
      
      Icon = c(
        "database",
        "funnel",
        "graph-up",
        "diagram-3",
        "cpu",
        "bullseye",
        "file-earmark-binary",
        "window"
      ),
      
      stringsAsFactors = FALSE
    )
    
    div(
      class = "research-pipeline",
      
      lapply(
        seq_len(nrow(stages)),
        function(i) {
          
          div(
            class = "pipeline-step",
            
            div(
              class = "pipeline-number",
              sprintf("%02d", stages$Stage[i])
            ),
            
            div(
              class = "pipeline-icon",
              bs_icon(stages$Icon[i])
            ),
            
            div(
              class = "pipeline-content",
              
              tags$h5(stages$Title[i]),
              
              tags$p(stages$Description[i])
            )
          )
        }
      )
    )
  })
  
  # Application data size
  output$about_data_size <- renderText({
    
    data_size <- file.info(
      "data/app_data.rds"
    )$size / 1024^2
    
    paste0(
      sprintf("%.3f", data_size),
      " MB | ",
      length(app_data),
      " integrated components"
    )
  })
  
  # Technology stack
  output$about_technology_stack <- renderUI({
    
    packages <- data.frame(
      Package = c(
        "shiny",
        "bslib",
        "ggplot2",
        "plotly",
        "DT",
        "pheatmap",
        "dplyr",
        "scales",
        "bsicons"
      ),
      
      Purpose = c(
        "Web Application Framework",
        "Bootstrap UI and Layout",
        "Statistical Visualization",
        "Interactive Visualization",
        "Interactive Data Tables",
        "Clustered Heatmap",
        "Data Manipulation",
        "Data Formatting",
        "Interface Icons"
      ),
      
      stringsAsFactors = FALSE
    )
    
    div(
      class = "technology-grid",
      
      div(
        class = "technology-card",
        
        tags$h5("R"),
        
        tags$small(
          paste(
            "Version",
            getRversion()
          )
        ),
        
        tags$p(
          "Statistical Computing Language"
        )
      ),
      
      lapply(
        seq_len(nrow(packages)),
        function(i) {
          
          div(
            class = "technology-card",
            
            tags$h5(packages$Package[i]),
            
            tags$small(
              paste(
                "Version",
                
                as.character(
                  packageVersion(
                    packages$Package[i]
                  )
                )
              )
            ),
            
            tags$p(packages$Purpose[i])
          )
        }
      )
    )
  })
}


# Main application server
server <- function(input, output, session) {
  
  current_page <- reactiveVal("overview")
  
  observe({
    session$sendCustomMessage(
      "active-nav",
      paste0("nav_", current_page())
    )
  })
  
  pages <- list(
    overview = overview_page,
    dataset = dataset_page,
    pca = pca_page,
    dge = dge_page,
    heatmap = heatmap_page,
    genes = gene_page,
    models = model_page,
    biomarkers = biomarker_page,
    about = about_page
  )
  
  navigation <- c(
    nav_overview = "overview",
    nav_dataset = "dataset",
    nav_pca = "pca",
    nav_dge = "dge",
    nav_heatmap = "heatmap",
    nav_genes = "genes",
    nav_models = "models",
    nav_biomarkers = "biomarkers",
    nav_about = "about"
  )
  
  # Sidebar navigation
  for (nav_id in names(navigation)) {
    
    local({
      
      id <- nav_id
      page <- navigation[[id]]
      
      observeEvent(input[[id]], {
        
        current_page(page)
        
      }, ignoreInit = TRUE)
    })
  }
  
  # Overview navigation buttons
  observeEvent(input$explore_analysis, {
    
    current_page("dge")
  })
  
  observeEvent(input$explore_project, {
    
    current_page("about")
  })
  
  # Current page
  output$current_page <- renderText({
    
    current_page()
  })
  
  outputOptions(
    output,
    "current_page",
    suspendWhenHidden = FALSE
  )
  
  
  output$shared_page_heading <- renderUI({
    if (current_page() == "dge") {
      page_heading(
        "Differential Expression Analysis",
        paste(
          "Eksplorasi perubahan ekspresi gen antara jaringan",
          "TNBC dan Normal berdasarkan hasil analisis DESeq2."
        )
      )
    } else if (current_page() == "heatmap") {
      page_heading("Dynamic Clustered Heatmap", paste("Eksplorasi pola ekspresi gen signifikan dan", "pengelompokan sampel Normal serta TNBC."))
    } else if (current_page() == "genes") {
      page_heading("Gene Explorer", "Eksplorasi informasi gen dan statistik ekspresi diferensial berdasarkan hasil analisis DESeq2.")
    }
  })
  
  output$page_content <- renderUI({
    
    page_function <- pages[[current_page()]]
    
    page_function()
  })
  
  # Reset shared analysis thresholds
  observeEvent(input$reset_filters, {
    
    updateSliderInput(
      session,
      "log2fc",
      value = default_log2fc
    )
    
    updateSliderInput(
      session,
      "padj",
      value = default_padj
    )
  })
  
  # Shared differential expression data
  de_reactive <- create_de_reactive(input)
  
  # Page servers
  overview_server(output)
  
  dataset_server(input, output)
  
  pca_server(input, output)
  
  dge_server(input, output, de_reactive)
  
  heatmap_server(input, output, de_reactive)
  
  gene_server(
    input,
    output,
    session,
    de_reactive
  )
  
  model_server(input, output)
  
  biomarker_server(input, output, session)
  
  about_server(output)
}

ui <- tagList(
  tags$head(
    tags$script(HTML("
      Shiny.addCustomMessageHandler('active-nav', function(id) {
        document.querySelectorAll('.sidebar-link').forEach(function(link) {
          link.classList.toggle('active', link.id === id);
        });
      });
    "))
  ),
  ui
)

shinyApp(ui = ui, server = server)


