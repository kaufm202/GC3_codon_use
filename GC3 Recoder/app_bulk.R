library(shiny)
library(dplyr)
library(shinyjs)

# --- CONSTANTS & DATA ---

# Define standard genetic code: AA to codons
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

# Codon to AA
codon_to_aa_std <- list()
for (aa in names(aa_codons_std)) {
  for (cod in aa_codons_std[[aa]]) {
    codon_to_aa_std[[cod]] <- aa
  }
}

# GC3 and non-GC3 codons per AA
gc3_codons_std <- list()
non_gc3_codons_std <- list()
for (aa in names(aa_codons_std)) {
  cods <- aa_codons_std[[aa]]
  third <- substr(cods, 3, 3)
  gc3_codons_std[[aa]] <- cods[third %in% c("G", "C")]
  non_gc3_codons_std[[aa]] <- cods[!third %in% c("G", "C")]
}

common_enzymes <- c(
  "EcoRI" = "GAATTC", "BamHI" = "GGATCC", "HindIII" = "AAGCTT", "NotI" = "GCGGCCGC",
  "XbaI" = "TCTAGA", "SpeI" = "ACTAGT", "PstI" = "CTGCAG", "SacI" = "GAGCTC",
  "SalI" = "GTCGAC", "XhoI" = "CTCGAG", "AgeI" = "ACCGGT", "ApaI" = "GGGCCC",
  "AvaI" = "CCCGGG", "BglII" = "AGATCT", "BstBI" = "TTCGAA", "ClaI" = "ATCGAT",
  "DraI" = "TTTAAA", "EcoRV" = "GATATC", "HaeIII" = "GGCC", "KpnI" = "GGTACC",
  "MluI" = "ACGCGT", "NcoI" = "CCATGG", "NdeI" = "CATATG", "NheI" = "GCTAGC",
  "PvuII" = "CAGCTG", "ScaI" = "AGTACT", "SmaI" = "CCCGGG", "SphI" = "GCATGC",
  "SspI" = "AATATT", "StuI" = "AGGCCT", "TaqI" = "TCGA"
)

# --- HELPER FUNCTIONS ---

# Reverse Complement
revcomp <- function(seq) {
  seq <- toupper(seq)
  comp <- chartr("ACGT", "TGCA", seq)
  paste(rev(strsplit(comp, "")[[1]]), collapse = "")
}

# Simple FASTA parser to avoid heavy dependencies
read_fasta_file <- function(path) {
  lines <- readLines(path)
  # Remove comments or empty lines
  lines <- lines[!grepl("^;", lines) & lines != ""]
  
  # Find headers
  header_ind <- grep("^>", lines)
  if (length(header_ind) == 0) return(NULL)
  
  ids <- sub("^>", "", lines[header_ind])
  ids <- sub("\\s.*", "", ids) # Keep just the first word as ID
  
  seqs <- character(length(ids))
  for (i in seq_along(header_ind)) {
    start_line <- header_ind[i] + 1
    end_line <- if (i == length(header_ind)) length(lines) else header_ind[i+1] - 1
    if (start_line <= end_line) {
      seqs[i] <- paste(lines[start_line:end_line], collapse = "")
    } else {
      seqs[i] <- ""
    }
  }
  
  # Clean sequences
  seqs <- gsub("\\s+", "", toupper(seqs))
  data.frame(id = ids, seq = seqs, stringsAsFactors = FALSE)
}

# Core Recoding Function (Isolated from reactive context for looping)
recode_one_sequence <- function(cds, id, method_params, enzyme_params) {
  
  # Basic Validation
  if (nchar(cds) %% 3 != 0 || !grepl("^[ACGT]+$", cds)) {
    return(list(status = "error", msg = "Invalid CDS (Length/Chars)", id = id))
  }
  
  codons <- substring(cds, seq(1, nchar(cds), 3), seq(3, nchar(cds), 3))
  N <- length(codons)
  
  # Protected sites logic
  protected_bases <- rep(FALSE, nchar(cds))
  sites_count <- 0
  
  if(length(enzyme_params$protected_seqs) > 0){
    for(pseq in enzyme_params$protected_seqs){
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
  
  # Get AA sequence
  aa_seq <- c()
  for (cod in codons) {
    aa <- method_params$codon_to_aa[[cod]]
    if (is.null(aa)) return(list(status = "error", msg = "Invalid codon found", id = id))
    aa_seq <- c(aa_seq, aa)
  }
  
  orig_gc3_count <- sum(substr(codons, 3, 3) %in% c("G", "C"))
  orig_gc3 <- round(orig_gc3_count / N * 100, 2)
  
  new_codons <- character(N)
  note_text <- ""
  
  if (method_params$mode == "gc3") {
    unavoidable_gc3 <- sum(substr(codons[protected_codons], 3, 3) %in% c("G", "C")) + 
      sum((!protected_codons) & (aa_seq %in% c("M", "W")))
    flex_pos <- which((!protected_codons) & (!(aa_seq %in% c("M", "W"))))
    min_gc3 <- unavoidable_gc3
    max_gc3 <- unavoidable_gc3 + length(flex_pos)
    
    target_fraction <- method_params$target_x / 100
    target_count <- round(target_fraction * N)
    y <- max(min(target_count, max_gc3), min_gc3)
    additional <- y - unavoidable_gc3
    
    # Safety check if flex_pos is empty but math demands changes (rare edge case)
    if(length(flex_pos) > 0) {
      gc3_flex_pos <- sample(flex_pos, max(0, min(additional, length(flex_pos))))
    } else {
      gc3_flex_pos <- integer(0)
    }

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
          poss <- method_params$gc3_codons[[aa]]
        } else {
          poss <- method_params$non_gc3_codons[[aa]]
        }
        # Fallback if a specific category is empty (shouldn't happen with std code but good for safety)
        if(length(poss) == 0) poss <- method_params$aa_codons[[aa]] 
        new_codons[i] <- sample(poss, 1)
      }
    }
    
    if (y != target_count) {
      note_text <- paste0("Target adjusted to ", round(y/N*100, 1), "% due to constraints.")
    }
    
  } else { # freq mode
    for (i in 1:N) {
      aa <- aa_seq[i]
      if (protected_codons[i]) {
        new_codons[i] <- codons[i]
      } else {
        poss <- method_params$aa_codons[[aa]]
        weights <- method_params$codon_weights[[aa]]
        if (length(poss) == 1) {
          new_codons[i] <- poss
        } else {
          if (any(weights <= 0)) weights[weights <= 0] <- 0.001
          weights <- weights / sum(weights)
          new_codons[i] <- sample(poss, 1, prob = weights)
        }
      }
    }
  }
  
  new_cds <- paste(new_codons, collapse = "")
  new_gc3_count <- sum(substr(new_codons, 3, 3) %in% c("G", "C"))
  new_gc3 <- round(new_gc3_count / N * 100, 2)
  
  return(list(
    status = "success",
    id = id,
    orig_cds = cds,
    orig_gc3 = orig_gc3,
    sites_count = sites_count,
    aa_seq = paste(aa_seq, collapse = ""),
    new_cds = new_cds,
    new_gc3 = new_gc3,
    note = note_text
  ))
}

# --- UI ---

ui <- fluidPage(
  useShinyjs(),
  titlePanel("GC3 Recoder Shiny App (Bulk Mode)"),
  sidebarLayout(
    sidebarPanel(
      # CHANGED: File Input for FASTA instead of TextArea
      fileInput("fasta_file", "Upload FASTA File (Bulk Input)", accept = c(".fasta", ".fa", ".txt")),
      actionButton("clear_file", HTML("<b>Clear File</b>")),
      
      tags$hr(),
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
               tags$strong("Upload Codon Frequency CSV/TSV:"),
               tags$br(),
               tags$div(style="margin-bottom: 5px;",
                        a(href = "https://github.com/kaufm202/GC3_codon_use/tree/main/GC3%20Recoder", 
                          "Maize codon frequency example", 
                          target = "_blank")
               ),
               fileInput("codon_file", label = NULL)
        )
      ),
      selectizeInput("enzymes", "Protect Restriction Enzyme sites for:", choices = common_enzymes, multiple = TRUE),
      textInput("custom_sites", label = HTML("Custom Restriction Enzyme Sites to protect <br>(comma-separated):")),
      actionButton("go", HTML("<b>Recode All</b>"), class = "btn-primary"),
      actionButton("clear", HTML("<b>Clear Method/RE</b>")),
      tags$hr(),
      # CHANGED: Download label
      downloadButton("download", "Download Bulk TSV Results")
    ),
    mainPanel(
      htmlOutput("result_summary"),
      tags$hr(),
      htmlOutput("result_preview")
    )
  )
)

# --- SERVER ---

server <- function(input, output, session) {
  
  # Store full results dataframe here
  results_reactive <- reactiveVal(NULL)
  
  observeEvent(input$codon_file, {
    if (!is.null(input$codon_file)) {
      updateNumericInput(session, "x", value = NA)
    }
  })
  
  observeEvent(input$go, {
    # 1. Validate Input File
    if (is.null(input$fasta_file)) {
      output$result_preview <- renderUI({HTML("<span style='color:red'>Please upload a FASTA file first.</span>")})
      return()
    }
    
    fasta_df <- read_fasta_file(input$fasta_file$datapath)
    if(is.null(fasta_df) || nrow(fasta_df) == 0) {
      output$result_preview <- renderUI({HTML("<span style='color:red'>Invalid or empty FASTA file.</span>")})
      return()
    }
    
    # 2. Setup Method Parameters
    method_params <- list()
    
    if (!is.null(input$codon_file)) {
      method_params$mode <- "freq"
      file_ext <- tools::file_ext(input$codon_file$datapath)
      sep <- ifelse(tolower(file_ext) == "csv", ",", "\t")
      
      if (!tolower(file_ext) %in% c("csv", "tsv")) {
        output$result_preview <- renderUI({HTML("Invalid frequency file format.")})
        return()
      }
      
      df <- read.table(input$codon_file$datapath, header = TRUE, sep = sep, stringsAsFactors = FALSE)
      if (!all(c("codon", "aa", "per1000") %in% colnames(df))) {
        output$result_preview <- renderUI({HTML("Invalid frequency file columns.")})
        return()
      }
      
      df <- dplyr::select(df, codon, aa, per1000)
      df$codon <- toupper(df$codon)
      method_params$aa_codons <- split(df$codon, df$aa)
      method_params$codon_weights <- split(df$per1000, df$aa)
      method_params$codon_to_aa <- setNames(as.character(df$aa), df$codon)
      
    } else {
      method_params$mode <- "gc3"
      method_params$aa_codons <- aa_codons_std
      method_params$codon_to_aa <- codon_to_aa_std
      method_params$gc3_codons <- gc3_codons_std
      method_params$non_gc3_codons <- non_gc3_codons_std
      method_params$target_x <- input$x
      
      if (is.null(input$x) || is.na(input$x) || input$x < 5 || input$x > 100) {
        output$result_preview <- renderUI({HTML("<span style='color:red'>Please provide a valid Target GC3 % for Method 1.</span>")})
        return()
      }
    }
    
    # 3. Setup Enzyme Parameters
    all_sites <- c(input$enzymes, if(nchar(input$custom_sites) > 0) strsplit(input$custom_sites, ",")[[1]] else character(0))
    all_sites <- trimws(all_sites[all_sites != ""])
    protected_seqs <- if(length(all_sites) > 0) unique(c(all_sites, sapply(all_sites, revcomp))) else character(0)
    enzyme_params <- list(protected_seqs = protected_seqs)
    
    # 4. Processing Loop
    progress <- shiny::Progress$new()
    progress$set(message = "Recoding...", value = 0)
    on.exit(progress$close())
    
    out_list <- list()
    
    for(i in 1:nrow(fasta_df)) {
      res <- recode_one_sequence(fasta_df$seq[i], fasta_df$id[i], method_params, enzyme_params)
      out_list[[i]] <- res
      progress$inc(1/nrow(fasta_df), detail = paste("Gene", i))
    }
    
    # Convert list to DF for download/display logic
    # We separate successes from errors for the TSV
    final_rows <- lapply(out_list, function(x) {
      if(x$status == "success") {
        return(data.frame(
          ID = x$id,
          Original_GC3 = x$orig_gc3,
          New_GC3 = x$new_gc3,
          RE_Sites_Found = x$sites_count,
          Note = x$note,
          New_CDS = x$new_cds,
          Original_CDS = x$orig_cds,
          Peptide = x$aa_seq,
          Status = "Success",
          stringsAsFactors = FALSE
        ))
      } else {
        return(data.frame(
          ID = x$id,
          Original_GC3 = NA, New_GC3 = NA, RE_Sites_Found = NA, Note = x$msg,
          New_CDS = NA, Original_CDS = NA, Peptide = NA, Status = "Error",
          stringsAsFactors = FALSE
        ))
      }
    })
    
    full_df <- do.call(rbind, final_rows)
    results_reactive(full_df)
    
    # 5. Generate Display HTML (First 2 genes only)
    display_html <- ""
    
    # Filter for successes to show in preview
    success_indices <- which(full_df$Status == "Success")
    
    if(length(success_indices) == 0) {
      display_html <- "<b>No valid sequences were successfully recoded. Check your input file.</b>"
    } else {
      # Take up to first 2 successful
      show_n <- min(2, length(success_indices))
      idx_to_show <- success_indices[1:show_n]
      
      for(idx in idx_to_show) {
        row <- full_df[idx, ]
        display_html <- paste0(
          display_html,
          "<div style='border: 1px solid #ccc; padding: 10px; margin-bottom: 10px; border-radius: 5px;'>",
          "<b>Gene ID:</b> ", row$ID, "<br>",
          "<b>Original GC3%:</b> ", row$Original_GC3, " | ",
          "<b>New GC3%:</b> ", row$New_GC3, "<br>",
          "<b>Note:</b> ", ifelse(row$Note == "", "None", row$Note), "<br>",
          "<b>New CDS (Preview):</b> <span style='color: red; word-wrap: break-word; display: block; max-width: 100%; font-family: monospace;'>", 
          substr(row$New_CDS, 1, 100), ifelse(nchar(row$New_CDS) > 100, "...", ""), "</span>",
          "</div>"
        )
      }
      
      count_msg <- paste0("<b>Processed ", nrow(full_df), " sequences.</b><br>")
      download_msg <- "<h4 style='color: blue;'>Displaying first 2 successful genes only.<br>Please download the TSV file to see the full results.</h4>"
      
      output$result_summary <- renderUI({HTML(count_msg)})
      output$result_preview <- renderUI({HTML(paste(download_msg, display_html))})
    }
  })
  
  # CLEAR HANDLERS
  observeEvent(input$clear, {
    updateNumericInput(session, "x", value = NA)
    shinyjs::reset("codon_file")
    updateSelectizeInput(session, "enzymes", selected = character(0))
    updateTextInput(session, "custom_sites", value = "")
    results_reactive(NULL)
    output$result_preview <- renderUI({HTML("")})
    output$result_summary <- renderUI({HTML("")})
  })
  
  observeEvent(input$clear_file, {
    shinyjs::reset("fasta_file")
    results_reactive(NULL)
    output$result_preview <- renderUI({HTML("")})
    output$result_summary <- renderUI({HTML("")})
  })
  
  # DOWNLOAD HANDLER
  output$download <- downloadHandler(
    filename = function() {
      paste0("recoded_CDS_bulk_", Sys.Date(), ".tsv")
    },
    content = function(file) {
      req(results_reactive())
      write.table(results_reactive(), file, sep = "\t", row.names = FALSE, quote = FALSE)
    }
  )
}

shinyApp(ui = ui, server = server)
