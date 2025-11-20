library(shiny)
library(dplyr)
library(shinyjs)

# Define standard genetic code: AA to codons (for GC3 mode)
aa_codons_std <- list(
  "A" = c("GCT", "GCC", "GCA", "GCG"),
  "R" = c("CGT", "CGC", "CGA", "CGG", "AGA", "AGG"),
  "N" = c("AAT", "AAC"),
  "D" = c("GAT", "GAC"),
  "C" = c("TGT", "TGC"),
  "Q" = c("CAA", "CAG"),
  "E" = c("GAA", "GAG"),
  "G" = c("GGT", "GGC", "GGA", "GGG"),
  "H" = c("CAT", "CAC"),
  "I" = c("ATT", "ATC", "ATA"),
  "L" = c("TTA", "TTG", "CTT", "CTC", "CTA", "CTG"),
  "K" = c("AAA", "AAG"),
  "M" = c("ATG"),
  "F" = c("TTT", "TTC"),
  "P" = c("CCT", "CCC", "CCA", "CCG"),
  "S" = c("TCT", "TCC", "TCA", "TCG", "AGT", "AGC"),
  "T" = c("ACT", "ACC", "ACA", "ACG"),
  "W" = c("TGG"),
  "Y" = c("TAT", "TAC"),
  "V" = c("GTT", "GTC", "GTA", "GTG"),
  "*" = c("TAA", "TAG", "TGA")
)

# Codon to AA (for GC3 mode)
codon_to_aa_std <- list()
for (aa in names(aa_codons_std)) {
  for (cod in aa_codons_std[[aa]]) {
    codon_to_aa_std[[cod]] <- aa
  }
}

# GC3 and non-GC3 codons per AA (for GC3 mode)
gc3_codons_std <- list()
non_gc3_codons_std <- list()
for (aa in names(aa_codons_std)) {
  cods <- aa_codons_std[[aa]]
  third <- substr(cods, 3, 3)
  gc3_codons_std[[aa]] <- cods[third %in% c("G", "C")]
  non_gc3_codons_std[[aa]] <- cods[!third %in% c("G", "C")]
}

common_enzymes <- c(
  "EcoRI" = "GAATTC",
  "BamHI" = "GGATCC",
  "HindIII" = "AAGCTT",
  "NotI" = "GCGGCCGC",
  "XbaI" = "TCTAGA",
  "SpeI" = "ACTAGT",
  "PstI" = "CTGCAG",
  "SacI" = "GAGCTC",
  "SalI" = "GTCGAC",
  "XhoI" = "CTCGAG",
  "AgeI" = "ACCGGT",
  "ApaI" = "GGGCCC",
  "AvaI" = "CCCGGG",
  "BglII" = "AGATCT",
  "BstBI" = "TTCGAA",
  "ClaI" = "ATCGAT",
  "DraI" = "TTTAAA",
  "EcoRV" = "GATATC",
  "HaeIII" = "GGCC",
  "KpnI" = "GGTACC",
  "MluI" = "ACGCGT",
  "NcoI" = "CCATGG",
  "NdeI" = "CATATG",
  "NheI" = "GCTAGC",
  "PvuII" = "CAGCTG",
  "ScaI" = "AGTACT",
  "SmaI" = "CCCGGG",
  "SphI" = "GCATGC",
  "SspI" = "AATATT",
  "StuI" = "AGGCCT",
  "TaqI" = "TCGA"
)

ui <- fluidPage(
  useShinyjs(),
  titlePanel("GC3 Recoder Shiny App"),
  sidebarLayout(
    sidebarPanel(
      textAreaInput("cds", "Enter CDS (DNA sequence ATCG only, nt length multiple of 3, no internal stop codon):", height = "150px"),
      actionButton("clear_cds", HTML("<b>Clear CDS</b>")),
      tags$p(HTML("<b><span style='font-size: 16px;'>Use one of the following methods:</span></b>")),
      fluidRow(
        column(12,
               h4("Method 1: Target GC3"),
               numericInput("x", "Target GC3 % (5-100):", value = NA, min = 5, max = 100, step = 1)
        )
      ),
      fluidRow(
        column(12,
               h4("Method 2: Codon Frequency"),
               
               # --- CUSTOM LAYOUT START ---
               # 1. The Label
               tags$strong("Upload Codon Frequency CSV or TSV (columns: codon, aa, per1000):"),
               tags$br(),
               
               # 2. The Link (Small margin bottom to separate from Browse button)
               tags$div(style="margin-bottom: 5px;",
                        a(href = "https://github.com/kaufm202/GC3_codon_use/tree/main/GC3%20Recoder", 
                          "Maize codon frequency example", 
                          target = "_blank")
               ),
               
               # 3. The Input (label=NULL avoids duplication)
               fileInput("codon_file", label = NULL)
               # --- CUSTOM LAYOUT END ---
        )
      ),
      selectizeInput("enzymes", "Protect Restriction Enzyme sites for:", choices = common_enzymes, multiple = TRUE),
      textInput("custom_sites", label = HTML("Custom Restriction Enzyme Sites to protect <br>(comma-separated):")),
      actionButton("go", HTML("<b>Recode</b>")),
      actionButton("clear", HTML("<b>Clear Method/RE</b>")),
      downloadButton("download", "Download New CDS")
    ),
    mainPanel(
      htmlOutput("result")
    )
  )
)

server <- function(input, output, session) {
  new_cds_value <- reactiveVal("")
  
  revcomp <- function(seq) {
    seq <- toupper(seq)
    comp <- chartr("ACGT", "TGCA", seq)
    paste(rev(strsplit(comp, "")[[1]]), collapse = "")
  }
  
  observeEvent(input$codon_file, {
    if (!is.null(input$codon_file)) {
      updateNumericInput(session, "x", value = NA)
    }
  })
  
  observeEvent(input$go, {
    # Clean Input
    cds <- gsub("\\s+", "", toupper(input$cds))
    
    # --- VALIDATION STEP 1: Check for Empty Input ---
    if (nchar(cds) == 0) {
      output$result <- renderUI({HTML("<span style='color: red; font-weight: bold;'>Error: Input sequence is empty.</span>")})
      new_cds_value("")
      return()
    }
    
    # --- VALIDATION STEP 2: Check Characters (ACGT Only) ---
    if (!all(strsplit(cds, "")[[1]] %in% c("A", "C", "G", "T"))) {
      output$result <- renderUI({HTML("<span style='color: red; font-weight: bold;'>Error: Sequence contains invalid characters. Please use only A, C, G, and T.</span>")})
      new_cds_value("")
      return()
    }
    
    # --- VALIDATION STEP 3: Check Length (Multiple of 3) ---
    if (nchar(cds) %% 3 != 0) {
      output$result <- renderUI({HTML("<span style='color: red; font-weight: bold;'>Error: Sequence length is not a multiple of 3.</span>")})
      new_cds_value("")
      return()
    }
    
    # Prepare codons for Step 4 and Processing
    codons <- substring(cds, seq(1, nchar(cds), 3), seq(3, nchar(cds), 3))
    
    # --- VALIDATION STEP 4: Check Internal Stop Codons ---
    stop_codons <- c("TAA", "TAG", "TGA")
    stop_indices <- which(codons %in% stop_codons)
    
    if (length(stop_indices) > 0) {
      # If any stop codon is found at an index LESS than the total number of codons, it is internal.
      if (any(stop_indices < length(codons))) {
        output$result <- renderUI({HTML("<span style='color: red; font-weight: bold;'>Error: Premature stop codon detected. Stop codons are only allowed at the very end of the sequence.</span>")})
        new_cds_value("")
        return()
      }
    }
    
    # --- PROCEED WITH PROCESSING ---
    N <- length(codons)
    
    # Protected sites
    all_sites <- c(input$enzymes, if(nchar(input$custom_sites) > 0) strsplit(input$custom_sites, ",")[[1]] else character(0))
    all_sites <- trimws(all_sites[all_sites != ""])
    protected_seqs <- if(length(all_sites) > 0) unique(c(all_sites, sapply(all_sites, revcomp))) else character(0)
    
    protected_bases <- rep(FALSE, nchar(cds))
    sites_count <- 0
    if(length(protected_seqs) > 0){
      for(pseq in protected_seqs){
        matches <- gregexpr(pseq, cds, fixed = TRUE)[[1]]
        if(matches[1] != -1){
          len <- nchar(pseq)
          sites_count <- sites_count + length(matches)
          for(m in matches){
            protected_bases[m:(m + len - 1)] <- TRUE
          }
        }
      }
    }
    
    codon_starts <- seq(1, nchar(cds), 3)
    protected_codons <- sapply(codon_starts, function(s) any(protected_bases[s:(s + 2)]))
    
    if (!is.null(input$codon_file)) {
      mode <- "freq"
      file_ext <- tools::file_ext(input$codon_file$datapath)
      sep <- ifelse(tolower(file_ext) == "csv", ",", "\t")
      if (!tolower(file_ext) %in% c("csv", "tsv")) {
        output$result <- renderUI({HTML("Invalid file format: Please upload a CSV or TSV file.")})
        new_cds_value("")
        return()
      }
      df <- read.table(input$codon_file$datapath, header = TRUE, sep = sep, stringsAsFactors = FALSE)
      if (!all(c("codon", "aa", "per1000") %in% colnames(df))) {
        output$result <- renderUI({HTML("Invalid file: Must contain columns 'codon', 'aa', 'per1000'.")})
        new_cds_value("")
        return()
      }
      df <- dplyr::select(df, codon, aa, per1000)
      df$codon <- toupper(df$codon)
      aa_codons <- split(df$codon, df$aa)
      codon_weights <- split(df$per1000, df$aa)
      codon_to_aa <- setNames(as.character(df$aa), df$codon)
      use_weights <- TRUE
      target_x <- NA
    } else {
      mode <- "gc3"
      aa_codons <- aa_codons_std
      codon_to_aa <- codon_to_aa_std
      gc3_codons <- gc3_codons_std
      non_gc3_codons <- non_gc3_codons_std
      use_weights <- FALSE
      target_x <- input$x
      if (is.null(target_x) || is.na(target_x) || target_x < 5 || target_x > 100) {
        output$result <- renderUI({HTML("Please provide a valid Target GC3 % for Method 1.")})
        new_cds_value("")
        return()
      }
    }
    
    aa_seq <- c()
    for (cod in codons) {
      aa <- codon_to_aa[[cod]]
      if (is.null(aa)) {
        output$result <- renderUI({HTML("Invalid codon in CDS.")})
        new_cds_value("")
        return()
      }
      aa_seq <- c(aa_seq, aa)
    }
    
    orig_gc3_count <- sum(substr(codons, 3, 3) %in% c("G", "C"))
    orig_gc3 <- round(orig_gc3_count / N * 100, 2)
    
    if (mode == "gc3") {
      unavoidable_gc3 <- sum(substr(codons[protected_codons], 3, 3) %in% c("G", "C")) + sum((!protected_codons) & (aa_seq %in% c("M", "W")))
      flex_pos <- which((!protected_codons) & (!(aa_seq %in% c("M", "W"))))
      min_gc3 <- unavoidable_gc3
      max_gc3 <- unavoidable_gc3 + length(flex_pos)
      target_fraction <- target_x / 100
      target_count <- round(target_fraction * N)
      y <- max(min(target_count, max_gc3), min_gc3)
      additional <- y - unavoidable_gc3
      gc3_flex_pos <- sample(flex_pos, additional)
      
      new_codons <- character(N)
      for (i in 1:N) {
        aa <- aa_seq[i]
        if (protected_codons[i]) {
          new_codons[i] <- codons[i]
        } else if (aa == "M") {
          new_codons[i] <- "ATG"
        } else if (aa == "W") {
          new_codons[i] <- "TGG"
        } else {
          if (i %in% gc3_flex_pos) {
            poss <- gc3_codons[[aa]]
          } else {
            poss <- non_gc3_codons[[aa]]
          }
          new_codons[i] <- sample(poss, 1)
        }
      }
      adjusted_y_text <- if (y != target_count) {
        paste("Input target: ", target_x, "% (count: ", target_count, "), Adjusted to: ", round(y / N * 100, 2), "% (count: ", y, ")<br>", sep = "")
      } else {
        ""
      }
      method_text <- "<b>Method used:</b> Method 1: Target GC3<br>"
      explanation_text <- if (y != target_count) {
        if (y > target_count) {
          "<br><br>Note: The target GC3 was adjusted upward to the minimum achievable due to fixed codons for M/W and protected restriction sites."
        } else {
          "<br><br>Note: The target GC3 was adjusted downward to the maximum achievable due to protected restriction sites."
        }
      } else {
        ""
      }
    } else {  # freq mode
      new_codons <- character(N)
      for (i in 1:N) {
        aa <- aa_seq[i]
        if (protected_codons[i]) {
          new_codons[i] <- codons[i]
        } else {
          poss <- aa_codons[[aa]]
          weights <- codon_weights[[aa]]
          if (length(poss) == 1) {
            new_codons[i] <- poss
          } else {
            if (any(weights <= 0)) {
              weights[weights <= 0] <- 0.001  # Avoid zero/negative weights
            }
            weights <- weights / sum(weights)  # Normalize to probabilities
            new_codons[i] <- sample(poss, 1, prob = weights)
          }
        }
      }
      adjusted_y_text <- ""
      method_text <- "<b>Method used:</b> Method 2: Codon Frequency<br>"
      explanation_text <- ""
    }
    
    new_cds <- paste(new_codons, collapse = "")
    new_gc3_count <- sum(substr(new_codons, 3, 3) %in% c("G", "C"))
    new_gc3 <- round(new_gc3_count / N * 100, 2)
    
    result_html <- paste(
      "<b>Original CDS:</b> <span style='word-wrap: break-word; display: block; max-width: 100%;'>", cds, "</span><br>",
      "<b>Original GC3%:</b> ", orig_gc3, "<br>",
      "<b>Restriction Enzyme Sites:</b> ", sites_count, "<br>",
      "<b>Peptide sequence:</b> <span style='word-wrap: break-word; display: block; max-width: 100%;'>", paste(aa_seq, collapse = ""), "</span><br>",
      method_text,
      adjusted_y_text,
      "<b>New CDS:</b> <span style='color: red; word-wrap: break-word; display: block; max-width: 100%;'>", new_cds, "</span><br>",
      "<b>New GC3%:</b> ", new_gc3,
      explanation_text,
      sep = ""
    )
    
    output$result <- renderUI({HTML(result_html)})
    new_cds_value(new_cds)
  })
  
  observeEvent(input$clear, {
    updateNumericInput(session, "x", value = NA)
    shinyjs::reset("codon_file")
    updateSelectizeInput(session, "enzymes", selected = character(0))
    updateTextInput(session, "custom_sites", value = "")
    new_cds_value("")
    output$result <- renderUI({HTML("")})
  })
  
  observeEvent(input$clear_cds, {
    updateTextAreaInput(session, "cds", value = "")
    new_cds_value("")
    output$result <- renderUI({HTML("")})
  })
  
  output$download <- downloadHandler(
    filename = function() {
      paste0("recoded_CDS_", Sys.Date(), ".txt")
    },
    content = function(file) {
      writeLines(new_cds_value(), file)
    }
  )
}

shinyApp(ui = ui, server = server)
