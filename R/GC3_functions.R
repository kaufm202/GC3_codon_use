# Libraries --------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(reshape2)
  library(tidyquant)
  library(stringr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
  library(ggseqlogo)
  library(ggpubr)
  library(ggbreak)
  library(colorspace)
  library(patchwork)
  library(magrittr)
  library(ggtree)
  library(tidytree)
  library(scales)
  library(Biostrings)
  library(GenomicFeatures)
  library(Rsamtools)
  library(txdbmaker)
  library(matrixStats)
  library(GOfuncR)
})
# Shared variables -------------------------
species_df <- read.csv("species.csv", header = TRUE)[, -1]  # df with species information
ribo_df <- read.csv("ribo_df.csv", header = TRUE)[1:26,]  # df with sequencing datasets

cod_order <- c("CTG", "CTC", "CTA", "CTT", "TTA", "TTG",
               "TCG", "TCC", "TCA", "TCT", "AGT", "AGC",
               "CGG", "CGC", "CGA", "CGT", "AGA", "AGG",
               "GCG", "GCC", "GCA", "GCT",
               "GGG", "GGC", "GGA", "GGT",
               "CCG", "CCC", "CCA", "CCT",
               "ACG", "ACC", "ACA", "ACT",
               "GTG", "GTC", "GTA", "GTT",
               "ATC", "ATA", "ATT",
               "GAG", "GAA",
               "GAC", "GAT",
               "CAG", "CAA",
               "CAC", "CAT",
               "AAG", "AAA",
               "AAC", "AAT",
               "TTC", "TTT",
               "TGC", "TGT",
               "TAC", "TAT",
               "TGG",
               "ATG",
               "TAG", "TGA", "TAA")

aa_order <- c("Leu", "Ser", "Arg", "Ala", "Gly", "Pro", "Thr",
              "Val", "Ile", "Glu", "Asp", "Gln", "His", "Lys",
              "Asn", "Phe", "Cys", "Tyr", "Trp", "Met", "End")

cod_list <- c("TTT", "TTC", "TTA", "TTG", "TTG", "TCT", "TCC", "TCA", "TCT", "TCC", "TCA", "TCG", "TCG", "TAT", "TAC", "TGT", "TGC", "TGG", "CTT", "CTC", "CTA", "CTT", "CTC", "CTA", "CTG", "CTG", "CCT", "CCC", "CCA", "CCT", "CCC", "CCA", "CCG", "CCG", "CAT", "CAC", "CAA", "CAG", "CAG", "CGT", "CGC", "CGA", "CGT", "CGC", "CGA", "CGG", "CGG", "ATT", "ATC", "ATA", "ATT", "ATC", "ATA", "ATG", "ACT", "ACC", "ACA", "ACT", "ACC", "ACA", "ACG", "ACG", "AAT", "AAC", "AAA", "AAG", "AAG", "AGT", "AGC", "AGA", "AGG", "AGG", "GTT", "GTC", "GTA", "GTT", "GTC", "GTA", "GTG", "GTG", "GCT", "GCC", "GCA", "GCT", "GCC", "GCA", "GCG", "GCG", "GAT", "GAC", "GAA", "GAG", "GAG", "GGT", "GGC", "GGA", "GGT", "GGC", "GGA", "GGG", "GGG")
ant_list <- c("GAA", "GAA", "TAA", "TAA", "CAA", "AGA", "AGA", "AGA", "GGA", "GGA", "TGA", "TGA", "CGA", "GTA", "GTA", "GCA", "GCA", "CCA", "AAG", "AAG", "AAG", "GAG", "GAG", "TAG", "TAG", "CAG", "AGG", "AGG", "AGG", "GGG", "GGG", "TGG", "TGG", "CGG", "GTG", "GTG", "TTG", "TTG", "CTG", "ACG", "ACG", "ACG", "GCG", "GCG", "TCG", "TCG", "CCG", "AAT", "AAT", "AAT", "GAT", "GAT", "TAT", "CAT", "AGT", "AGT", "AGT", "GGT", "GGT", "TGT", "TGT", "CGT", "GTT", "GTT", "TTT", "TTT", "CTT", "GCT", "GCT", "TCT", "TCT", "CCT", "AAC", "AAC", "AAC", "GAC", "GAC", "TAC", "TAC", "CAC", "AGC", "AGC", "AGC", "GGC", "GGC", "TGC", "TGC", "CGC", "GTC", "GTC", "TTC", "TTC", "CTC", "ACC", "ACC", "ACC", "GCC", "GCC", "TCC", "TCC", "CCC")

aa_list <- unlist(lapply(cod_list,
                          function(x) {return(GENETIC_CODE[[x]])}))
aaa_list <- unlist(lapply(aa_list, function(x) {
                if(x != "*") {return(AMINO_ACID_CODE[[x]])}
                else {return("End")}}))

CodAnt <- data.frame(codon = cod_list, anticodon = ant_list,
                     aa = aa_list, aaa = aaa_list)
CodAA <- rbind(CodAnt[!duplicated(CodAnt$codon), c(1,3,4)],
               data.frame(codon = c("TAG", "TGA", "TAA"),
                          aa = c("*", "*", "*"),
                          aaa = c("End", "End", "End")))
# rubisco small subunit
rb_txs <- c("AT1G67090.1", "AT5G38430.1", "AT5G38420.1", "AT5G38410.1")

# highly expressed light-harvesting complex components
ps_txs <- c("AT1G15820.1", "AT3G08940.2", "AT5G01530.1", "AT4G10340.1", 
            "AT3G54890.1", "AT1G61520.1", "AT3G61470.1", "AT2G05100.1", "AT2G34420.1", 
            "AT2G05070.1", "AT1G29920.1", "AT1G29930.1")

# highly expressed ribosomal proteins
rp_txs <- c("AT5G02870.1", "AT5G15200.1", "AT3G04840.1", "AT4G18100.1", 
            "AT4G34670.1", "AT1G33120.1", "AT3G09500.1", "AT4G15000.1", "AT5G59850.1", 
            "AT5G27770.1", "AT1G18540.1", "AT2G43460.1", "AT2G31610.1", "AT3G11510.1", 
            "AT3G53430.1", "AT3G53870.1", "AT3G22230.1", "AT3G59540.1", "AT3G60770.1", 
            "AT4G31985.1", "AT5G20290.1", "AT5G56710.1", "AT5G16130.1", "AT5G02450.1", 
            "AT1G34030.1", "AT3G55750.1", "AT2G04390.1", "AT5G02960.1", "AT2G44120.1", 
            "AT4G16720.1", "AT5G18380.1", "AT5G58420.1", "AT1G08360.1", "AT1G70600.1", 
            "AT3G02080.1", "AT1G67430.1", "AT4G33865.1", "AT5G56670.1", "AT2G41840.1", 
            "AT3G07110.1", "AT5G28060.1", "AT2G18020.1", "AT5G27850.1", "AT1G02780.1", 
            "AT2G47610.1", "AT3G62870.1", "AT3G09630.1", "AT1G77940.1", "AT3G09200.1", 
            "AT4G09800.1", "AT1G23290.1", "AT4G18730.1", "AT3G61110.1", "AT3G56340.1", 
            "AT3G05590.1", "AT5G64140.1", "AT1G69620.1", "AT5G23740.1", "AT4G00100.1", 
            "AT2G01250.1", "AT5G47930.1", "AT1G52300.1", "AT3G60245.1", "AT5G41520.1", 
            "AT3G23390.1", "AT4G31700.1", "AT4G14320.1", "AT4G27090.1", "AT1G14320.1", 
            "AT3G11940.1", "AT2G34480.1", "AT5G27700.1", "AT1G33140.1", "AT3G53020.1", 
            "AT5G10360.1", "AT5G03850.1", "AT1G09690.1", "AT3G49910.1", "AT3G24830.1", 
            "AT3G18740.1", "AT3G62250.1", "AT3G48930.1", "AT3G04400.1", "AT3G52590.1", 
            "AT1G22780.1", "AT1G72370.1", "AT1G04270.1", "AT2G39460.1")

# Write genome annotation data ------------------
write_sequences <- function(species, genome_file, annot_file, annot_type = "gff3") {
  
  ### This script attempts to write all sequence files required for later analysis
  ### The TryCatch allows for one species to fail without halting 
  
  message("\n", species, " running ===================================================")
  lc_species <- tolower(gsub(" ", "_", species))
  
  tryCatch({
    write_txdb(species, annot_file, annot_type=annot_type)
    write_tx_df(species)
    
    write_cds_seqs(species, genome_file)
    write_all5utr_seqs(species, genome_file)
    write_all3utr_seqs(species, genome_file)
    write_protein_seqs(species)
    
    write_genome_nt_frqs(species, genome_file)
    write_cds_split_nt_frqs(species)
  })
}

write_txdb <- function(species, annot_file, annot_type = "gff3",
                       in_dir = "data/genomes/", out_dir = "data/sequences/txdb/") {
  
  message("\nWriting TxDb object for ", species)
  
  # define directory
  lc_species <- tolower(gsub(" ", "_", species))
  in_subdir <- paste0(in_dir, lc_species, "/")
  
  # Load trascript database
  txdb <- txdbmaker::makeTxDbFromGFF(paste0(in_subdir, annot_file), format=annot_type)
  
  message("Saving TxDb object ... ", appendLF = F)
  out_file <- paste0(out_dir, lc_species, ".txdb")
  saveDb(txdb, out_file)
  message("OK")
  
}

write_tx_df <- function(species, out_dir = "data/sequences/tx_df/") {
  
  message("\nWriting transcript dataframe for ", species)
  
  # define directories
  lc_species <- tolower(gsub(" ", "_", species))
  out_file <- paste0(out_dir, lc_species, "_tx_df.tsv")
  
  # Load txdb
  txdb <- load_txdb(species)
  
  message("Filtering dataframe ... ", appendLF = F)
  tx_df <- transcriptLengths(txdb)
  cds_l <- sum(width(cdsBy(txdb, by = "tx", use.names = T)))
  tx_df$cds_len <- cds_l[match(tx_df$tx_name, names(cds_l))]
  tx_df$cds_len[is.na(tx_df$cds_len)] <- 0
  tx_df <- tx_df[!is.na(tx_df$tx_name),]  # remove transcripts with name NA
  tx_df <- tx_df[!duplicated(tx_df$tx_name),]  # remove transcripts with duplicated name
  tx_df <- tx_df[order(tx_df$gene_id, -tx_df$cds_len),]  # Sort by gene_id and length
  
  write.table(tx_df, file = out_file, sep = "\t", quote = FALSE, row.names = FALSE)
  message("OK")

}

write_cds_seqs <- function(species, genome_file, in_dir = "data/genomes/",
                           out_dir = "data/sequences/cds/") {
  
  message("\nGetting CDS sequences for ", species)
  
  # define directory
  lc_species <- tolower(gsub(" ", "_", species))
  in_subdir <- paste0(in_dir, lc_species, "/")
  out_seqs <- paste0(out_dir, sprintf("%s_cds.fa", lc_species))

  # Get genome sequence and load transcriptome structure (GRanges)
  FA <- FaFile(paste0(in_subdir, genome_file)) #read in FA file as a RsamtoolsFile object
  
  # Load trascript database
  txdb <- load_txdb(species)
  
  ### Get coding sequences
  message("Extracting coding sequences ... ", appendLF = FALSE)
  cdsByTx <- cdsBy(txdb, by = 'tx', use.names = T) #get location of coding sequences
  cdsByTx <- cdsByTx[!is.na(names(cdsByTx))]  # Remove tx with name NA
  cdsByTx <- cdsByTx[!duplicated(names(cdsByTx))]  # Remove tx with duplicated name
  
  # # Step 1: Flatten the GRangesList to get all exons
  # flat_gr <- unlist(cdsByTx[45000:45100], use.names = FALSE)
  # 
  # # Step 2: Add transcript names back as metadata
  # flat_gr$tx_id <- rep(names(cdsByTx), elementNROWS(cdsByTx))
  # 
  # # Step 3: Split by chromosome
  # grl_by_chr <- split(flat_gr, seqnames(flat_gr))
  # 
  # # Step 4: Within each chromosome, regroup by transcript
  # grl_chr_transcripts <- lapply(grl_by_chr, function(gr) {
  #   split(gr, gr$tx_id)
  # })
  # 
  # seqs_by_chr <- lapply(names(grl_chr_transcripts), function(chr) {
  #   message("Processing ", chr)
  #   extractTranscriptSeqs(fa, GRangesList(grl_chr_transcripts[[chr]]))
  # })
  
  #tx_by_chr <- split(cdsByTx, seqnames(cdsByTx))
  #seqs <- lapply(names(tx_by_chr), function(chr) {
  #  extractTranscriptSeqs(fa, tx_by_chr[[chr]])
  #})
  
  
  # cdsByTx_df <- as.data.frame(cdsByTx)
  # cdsByTx_df$start <- as.integer64(cdsByTx_df$start)
  # cdsByTx_df$end <- as.integer64(cdsByTx_df$end)
  # 
  # cdsByTx2 <- makeGRangesListFromDataFrame(cdsByTx_df, split.field = "group_name")

  # cdsByTx2 <- endoapply(cdsByTx[1:10], function(gr) {
  #   ranges(gr) <- IRanges(
  #     start = as.numeric(start(gr)),
  #     end   = as.numeric(end(gr))
  #   )
  # })
  
  ### Get coding sequences and nucleotide frequencies
  cds_seqs <- extractTranscriptSeqs(FA, cdsByTx)
  seqs <- RNAStringSet(gsub("T", "U", as.character(cds_seqs)))
  message("OK")

  writeXStringSet(seqs, out_seqs)

}

write_protein_seqs <- function(species, in_dir = "data/sequences/cds/",
                               out_dir = "data/sequences/proteins/") {
  
  message("\nGetting protein sequences for ", species)
  
  # define directory
  lc_species <- tolower(gsub(" ", "_", species))
  in_subdir <- paste0(in_dir, lc_species, "/")
  out_seqs <- paste0(out_dir, sprintf("%s.fa", lc_species))
  
  message("Processing coding sequences ...", appendLF = F)
  
  cds_seqs <- load_fasta(species = species, seq_type = "cds")
  non_atg <- cds_seqs[substr(as.character(cds_seqs), 1, 3) != "AUG"]  # find CDS that don't start with AUG
  non_stop <- cds_seqs[!substr(as.character(cds_seqs), width(cds_seqs) - 2, width(cds_seqs)) %in% c("UAA", "UAG", "UGA")]  # find CDS without stop codon
  non_mod3 <- cds_seqs[width(cds_seqs) %% 3 != 0]  # find CDS where their length is not divisible by 3

  final_cds <- cds_seqs[!names(cds_seqs) %in% c(names(non_atg), names(non_stop), names(non_mod3))]  # remove CDS that fail a filter

  AA <- translate(final_cds, if.fuzzy.codon = "solve")
  message("OK")
  
  writeXStringSet(AA, out_seqs)
}

write_all5utr_seqs <- function(species, genome_file, in_dir = "data/genomes/",
                               out_dir = "data/sequences/all5utr/", infer_length = 100) {
  
  message("\nGetting all 5'UTR sequences for ", species)
  
  ### define directory
  lc_species <- tolower(gsub(" ", "_", species))
  in_subdir <- paste0(in_dir, lc_species, "/")
  out_file <- paste0(out_dir, sprintf("%s_all5utr.fa", lc_species))
  
  ### Get genome sequence and load transcriptome structure (GRanges)
  FA <- FaFile(paste0(in_subdir, genome_file)) #read in FA file as a RsamtoolsFile object
  
  # Load in index to reference later when filtering
  fai <- read.table(paste0(in_subdir, genome_file, ".fai"), header = FALSE, sep = "\t",
                    col.names = c("name", "length", "offset", "linebases", "linewidth"),
                    colClasses = "character")
  
  ### Load transcript database
  txdb <- load_txdb(species)
  all_tx <- transcripts(txdb)$tx_name

  ### Get annotated 5'UTR sequences
  message("Extracting annotated 5'UTR sequences ... ", appendLF = FALSE)
  fiveUTRByTx <- fiveUTRsByTranscript(txdb, use.names = T) #gets location of 5' UTRs
  fiveUTRByTx <- fiveUTRByTx[!is.na(names(fiveUTRByTx))]  # Remove tx with name NA
  fiveUTRByTx <- fiveUTRByTx[!duplicated(names(fiveUTRByTx))]  # Remove tx with duplicated name

  annot5UTR_seqs <- extractTranscriptSeqs(FA, fiveUTRByTx) #gets sequence of 5' UTRs
  annot_seqs <- RNAStringSet(gsub("T", "U", as.character(annot5UTR_seqs)))
  message("OK")
  
  ### Next we need to infer the 5'UTR for any transcript without an annotated 5'UTR
  inf_tx <- all_tx[!all_tx %in% names(annot_seqs)]  # get list of unannotated 5'UTRs

  ### Get coding sequences coordinates
  message("Extracting coding sequences ... ", appendLF = FALSE)
  cdsByTx <- cdsBy(txdb, by = 'tx', use.names = T) # get location of coding sequences
  cdsByTx <- cdsByTx[!is.na(names(cdsByTx))]  # Remove tx with name NA
  cdsByTx <- cdsByTx[!duplicated(names(cdsByTx))]  # Remove tx with duplicated name
  cdsByTx <- cdsByTx[names(cdsByTx) %in% inf_tx]
  message("OK")
  
  ### This loop moves the start position 100bp upstream of the first CDS for each transcript
  message("Extending and filtering CDS positions ... ", appendLF = FALSE)
  remove <- c()  # initialize list of transcripts that need to be removed for extending past scaffold limit
  cdsByTx_df <- as.data.frame(cdsByTx)  # convert to dataframe for easier iteration and manipulation

  past_tx <- ""  # Used for identifying the first CDS of a transcript
  for (i in 1:nrow(cdsByTx_df)) {
    now_tx <- cdsByTx_df$group_name[i]
    
    ### For flagging CDS that would extend beyond scaffold limit
    if (now_tx != past_tx) {  # if CDS is first of the transcript
      
      # positive strand extension
      if (cdsByTx_df$strand[i] == "+") {
        cdsByTx_df$start[i] <- cdsByTx_df$start[i] - infer_length
        
        # remove tx if extension goes beyond scaffold limit
        if (cdsByTx_df$start[i] < 1) {
          remove <- append(remove, cdsByTx_df$group_name[i])
        }
        
        # negative strand extension 
      } else if (cdsByTx_df$strand[i] == "-") {
        cdsByTx_df$end[i] <- cdsByTx_df$end[i] + infer_length
        
        # remove tx if extension goes beyond scaffold limit
        if (cdsByTx_df$end[i] > as.integer(fai[fai$name == cdsByTx_df$seqnames[i],]$length)) {
          remove <- append(remove, cdsByTx_df$group_name[i])
        }
      }
    }
    
    past_tx <- now_tx
    
  }
  
  ### Remove any transcripts that were beyond sequence limits
  cdsByTx_df <- cdsByTx_df[!(cdsByTx_df$group_name %in% remove),]
  message("OK")
  
  ### Convert df back to GRangesList and extract seqs
  message("Extracting inferred 5'UTRs from extended CDS ... ", appendLF = FALSE)
  cdsPlusByTx <- makeGRangesListFromDataFrame(cdsByTx_df, split.field = "group_name")
  cds_seqs <- extractTranscriptSeqs(FA, cdsPlusByTx) #get coding sequences
  infer5UTR_seqs <- substr(as.character(cds_seqs), 1, infer_length)  # gets sequence of 5' UTRs
  infer_seqs <- RNAStringSet(gsub("T", "U", infer5UTR_seqs))
  message("OK")
  
  final_seqs <- c(annot_seqs, infer_seqs)  # combine annotated and inferred 5'UTRs
  writeXStringSet(final_seqs, out_file)

}

write_all3utr_seqs <- function(species, genome_file, in_dir = "data/genomes/",
                               out_dir = "data/sequences/all3utr/", infer_length = 100) {
  
  message("\nGetting all 3'UTR sequences for ", species)
  
  ### define directory
  lc_species <- tolower(gsub(" ", "_", species))
  in_subdir <- paste0(in_dir, lc_species, "/")
  out_file <- paste0(out_dir, sprintf("%s_all3utr.fa", lc_species))
  
  ### Get genome sequence and load transcriptome structure (GRanges)
  FA <- FaFile(paste0(in_subdir, genome_file)) #read in FA file as a RsamtoolsFile object
  
  # Load in index to reference later when filtering
  fai <- read.table(paste0(in_subdir, genome_file,".fai"), header = FALSE, sep = "\t",
                    col.names = c("name", "length", "offset", "linebases", "linewidth"),
                    colClasses = "character")
  
  ### Load transcript database
  txdb <- load_txdb(species)
  all_tx <- transcripts(txdb)$tx_name

  ### Get annotated 5'UTR sequences
  message("Extracting annotated 3'UTR sequences ... ", appendLF = FALSE)
  threeUTRByTx <- threeUTRsByTranscript(txdb, use.names=T) #gets location of 5' UTRs
  threeUTRByTx <- threeUTRByTx[!is.na(names(threeUTRByTx))]  # Remove tx with name NA
  threeUTRByTx <- threeUTRByTx[!duplicated(names(threeUTRByTx))]  # Remove tx with duplicated name

  annot3UTR_seqs <- extractTranscriptSeqs(FA, threeUTRByTx) #gets sequence of 5' UTRs
  annot_seqs <- RNAStringSet(gsub("T", "U", as.character(annot3UTR_seqs)))
  message("OK")
  
  ### Next we need to infer the 5'UTR for any transcript without an annotated 3'UTR
  message("Extracting inferred 3'UTR sequences for tx without annotated 3'UTR")
  inf_tx <- all_tx[!all_tx %in% names(annot_seqs)] # get list of unannotated 3'UTRs

  ### Get coding sequences
  message("Extracting coding regions ... ", appendLF = FALSE)
  cdsByTx <- cdsBy(txdb, by='tx', use.names = T) #get location of coding sequences
  cdsByTx <- cdsByTx[!is.na(names(cdsByTx))]  # Remove tx with name NA
  cdsByTx <- cdsByTx[!duplicated(names(cdsByTx))]  # Remove tx with duplicated name
  cdsByTx <- cdsByTx[names(cdsByTx) %in% inf_tx]
  message("OK")
  
  pre_cdsByTx_seqs <- extractTranscriptSeqs(FA, cdsByTx) # get coding sequences
  pre_cds_df <- data.frame(cds_seq = as.character(pre_cdsByTx_seqs))
  pre_cds_df$start <- substr(pre_cds_df$cds_seq, 1, 3)
  pre_cds_df$end <- substr(pre_cds_df$cds_seq, nchar(pre_cds_df$cds_seq) - 3 + 1,
                           nchar(pre_cds_df$cds_seq))

  ### This loop moves the start position 10bp upstream of the first CDS for each transcript
  message("Extending and filtering CDS positions ... ", appendLF = FALSE)
  remove <- c()  # initialize list of transcripts that need to be removed for extending past sacffold limit
  cdsByTx_df <- as.data.frame(cdsByTx)  # convert to dataframe for easier interation and manipulation
  cdsByTx_df[nrow(cdsByTx_df)+1,]$group_name <- "buffer"  # buffer row to allow loop to work on last actual row
  
  for (i in 1:(nrow(cdsByTx_df)-1)) {
    now_tx <- cdsByTx_df$group_name[i]
    next_tx <- cdsByTx_df$group_name[i + 1]
    
    ### For flagging CDS that would extend beyond scaffold limit
    if (now_tx != next_tx) {  # if CDS is first of the transcript
      
      # positive strand extension
      if (cdsByTx_df$strand[i] == "+") {
        cdsByTx_df$end[i] <- cdsByTx_df$end[i] + infer_length
        
        # remove tx if extension goes beyond scaffold limit
        if (cdsByTx_df$end[i] > as.integer(fai[fai$name == cdsByTx_df$seqnames[i],]$length)) {
          remove <- append(remove, cdsByTx_df$group_name[i])
        }
        
        # negative strand extension 
      } else if (cdsByTx_df$strand[i] == "-") {
        cdsByTx_df$start[i] <- cdsByTx_df$start[i] - infer_length
        
        # remove tx if extension goes beyond scaffold limit
        if (cdsByTx_df$start[i] < 1) {
          remove <- append(remove, cdsByTx_df$group_name[i])
        }
      }
    }
  }
  
  cdsByTx_df <- cdsByTx_df[-nrow(cdsByTx_df),]  # remove the buffer line
  
  ### Remove any transcripts that were beyond sequence limits
  cdsByTx_df <- cdsByTx_df[!(cdsByTx_df$group_name %in% remove),]
  message("OK")
  
  ### Convert df back to GRangesList and extract seqs
  message("Extracting inferred 3'UTRs from extended CDS ... ", appendLF = FALSE)
  cdsPlusByTx <- makeGRangesListFromDataFrame(cdsByTx_df, split.field = "group_name")
  cds_seqs <- extractTranscriptSeqs(FA, cdsPlusByTx) #get coding sequences
  infer3UTR_seqs <- substr(as.character(cds_seqs),
                           nchar(cds_seqs)-infer_length + 1, nchar(cds_seqs))  # gets sequence of 5' UTRs
  infer_seqs <- RNAStringSet(gsub("T", "U", infer3UTR_seqs))
  message("OK")
  
  ### Final outputs
  final_seqs <- c(annot_seqs, infer_seqs)
  writeXStringSet(final_seqs, out_file)

}

write_genome_nt_frqs <- function(species, genome_file, in_dir = "data/genomes/",
                                 out_dir = "data/sequences/genome_ntf/") {
  
  ### Genome nucleotide frequencies are explicitly written to
  ### a file due to the large size of some genomes. All other nucleotide
  ### frequencies can easily be calculated from the appropriate fasta
  
  message("\nGetting genomic nucleotide frequencies for ", species)
  
  ### define directory
  lc_species <- tolower(gsub(" ", "_", species))
  in_subdir <- paste0(in_dir, lc_species, "/")
  out_file <- paste0(out_dir, sprintf("%s_genome_nt_frqs.csv", lc_species))
  
  ### Open genome fasta
  message("Loading genome scaffolds from fasta as DNAStringSet ... ", appendLF = FALSE)
  genome <- readDNAStringSet(paste0(in_subdir, genome_file))
  fai <- read.table(paste0(in_subdir, genome_file,".fai"), header = FALSE, sep = "\t",
                    col.names = c("name", "length", "offset", "linebases", "linewidth"),
                    colClasses = "character")
  names(genome) <- fai$name
  message("OK")
  
  ### Calculate neucleotide frequencies
  message("Calculating nucleotide frequencies ... ", appendLF = FALSE)
  chr_nt_counts <- as.data.frame(alphabetFrequency(genome, as.prob = FALSE, collapse = F)[,1:4], )
  chr_nt_counts$total <- chr_nt_counts$A + chr_nt_counts$T + chr_nt_counts$G + chr_nt_counts$C
  chr_nt_counts$chr <- names(genome)
  
  chr_nt_counts[nrow(chr_nt_counts)+1,] <- c(sum(chr_nt_counts[,1]), sum(chr_nt_counts[,2]),
                                             sum(chr_nt_counts[,3]), sum(chr_nt_counts[,4]),
                                             sum(chr_nt_counts[,5]), "all")
  
  chr_nt_frqs <- chr_nt_counts
  chr_nt_frqs[,1:5] <- lapply(chr_nt_frqs[,1:5], as.numeric)
  chr_nt_frqs[,1] <- chr_nt_frqs[,1] / chr_nt_frqs[,5]
  chr_nt_frqs[,2] <- chr_nt_frqs[,2] / chr_nt_frqs[,5]
  chr_nt_frqs[,3] <- chr_nt_frqs[,3] / chr_nt_frqs[,5]
  chr_nt_frqs[,4] <- chr_nt_frqs[,4] / chr_nt_frqs[,5]
  chr_nt_frqs <- chr_nt_frqs[,-5]
  
  write.csv(chr_nt_frqs, file=out_file)
  message("OK")
  message("Total scaffolds:\t", nrow(chr_nt_frqs) - 1,
          sprintf("\nOverall GC content:\t%.0f",
                  (chr_nt_frqs$G[nrow(chr_nt_frqs)] + chr_nt_frqs$C[nrow(chr_nt_frqs)]) * 100), " %")
  
  
}

write_cds_split_nt_frqs <- function(species,
                                    out_dir = "data/sequences/cds_split_ntf/") {
  
  message("Writing CDS nucleotide frequencies for ", species)
  
  lc_species <- tolower(gsub(" ", "_", species))
  
  ### Overall nucleotide frequencies
  cds <- load_fasta(species, "cds")
  cds <- filter_to_longest_tx(species, cds)
  
  cds_1 <- RNAStringSet(unlist(lapply(as.character(cds),
                                      function(x) paste(strsplit(x, "")[[1]][seq(1, by = 3, length(strsplit(x, "")[[1]]))], collapse = ""))))
  cds_1_frqs <- alphabetFrequency(cds_1, as.prob = TRUE, collapse = T)[1:4]
  
  cds_2 <- RNAStringSet(unlist(lapply(as.character(cds),
                                      function(x) paste(strsplit(x, "")[[1]][seq(2, by = 3, length(strsplit(x, "")[[1]]))], collapse = ""))))
  cds_2_frqs <- alphabetFrequency(cds_2, as.prob = TRUE, collapse = T)[1:4]
  
  cds_3 <- RNAStringSet(unlist(lapply(as.character(cds),
                                      function(x) paste(strsplit(x, "")[[1]][seq(3, by = 3, length(strsplit(x, "")[[1]]))], collapse = ""))))
  cds_3_frqs <- alphabetFrequency(cds_3, as.prob = TRUE, collapse = T)[1:4]
  
  cds_df <- data.frame(first = cds_1_frqs, second = cds_2_frqs, third = cds_3_frqs)
  out_file <- paste0(out_dir, lc_species, "_cds_split_ntf.csv")
  write.csv(cds_df, file = out_file, row.names = T)
  
  ### Nucleotide frequency of each individual CDS
  cds <- load_fasta(species, "cds")
  cds_1 <- RNAStringSet(unlist(lapply(as.character(cds),
                                      function(x) paste(strsplit(x, "")[[1]][seq(1, by = 3, length(strsplit(x, "")[[1]]))], collapse=""))))
  cds_1_frqs <- alphabetFrequency(cds_1, as.prob = TRUE, collapse = F)[,1:4]
  cds_1_frqs <- cbind.data.frame(tx_id = names(cds), cds_1_frqs)
  
  cds_2 <- RNAStringSet(unlist(lapply(as.character(cds),
                                      function(x) paste(strsplit(x, "")[[1]][seq(2, by = 3, length(strsplit(x, "")[[1]]))], collapse=""))))
  cds_2_frqs <- alphabetFrequency(cds_2, as.prob = TRUE, collapse = F)[,1:4]
  cds_2_frqs <- cbind.data.frame(tx_id = names(cds), cds_2_frqs)
  
  cds_3 <- RNAStringSet(unlist(lapply(as.character(cds),
                                      function(x) paste(strsplit(x, "")[[1]][seq(3, by = 3, length(strsplit(x, "")[[1]]))], collapse=""))))
  cds_3_frqs <- alphabetFrequency(cds_3, as.prob = TRUE, collapse = F)[,1:4]
  cds_3_frqs <- cbind.data.frame(tx_id = names(cds), cds_3_frqs)
  
  out_file1 <- paste0(out_dir, lc_species, "_cds_split_ntf_tx_p1.csv")
  out_file2 <- paste0(out_dir, lc_species, "_cds_split_ntf_tx_p2.csv")
  out_file3 <- paste0(out_dir, lc_species, "_cds_split_ntf_tx_p3.csv")
  write.csv(cds_1_frqs, file = out_file1, row.names = F)
  write.csv(cds_2_frqs, file = out_file2, row.names = F)
  write.csv(cds_3_frqs, file = out_file3, row.names = F)
}

write_codon_frqs <- function(species, trim_start_stop = TRUE,
                             out_dir = "data/sequences/codon_frq/") {
  
  message("Writing codon frequencies for ", species)
  
  lc_species <- tolower(gsub(" ", "_", species))
  
  cds <- load_fasta(species, "cds")
  cds2 <- filter_to_longest_tx(species, cds)
  cds2 <- suppressMessages(filter_cds(cds2))
  
  # codon frqs for all transcripts
  frq <- codon_table(cds, trim_start_stop = trim_start_stop)
  out_file2 <- paste0(out_dir, lc_species, "_codons_bytx.csv")
  write.csv(frq, file = out_file2, row.names = T)
  
  # sum for totals
  tot_df <- data.frame(codon = colnames(frq),
                       count = colSums(frq[rownames(frq) %in% names(cds2),]))
  tot_df$per1000 <- tot_df$count / sum(tot_df$count) * 1000
  out_file1 <- paste0(out_dir, lc_species, "_codons_total.csv")
  write.csv(tot_df, file = out_file1, row.names = F)
}

# Load genome annotation data ---------------------
load_txdb <- function(species, in_dir="data/sequences/txdb/") {
  
  lc_species <- tolower(gsub(" ", "_", species))
  in_file <- paste0(in_dir, lc_species, ".txdb")
  txdb <- loadDb(in_file, packageName = "GenomicFeatures")
  return(txdb)
}

load_tx_df <- function(species, in_dir="data/sequences/tx_df/") {
  
  lc_species <- tolower(gsub(" ", "_", species))
  in_file <- paste0(in_dir, lc_species, "_tx_df.tsv")
  tx_df <- read.table(file=in_file, sep="\t", header=TRUE, quote="")
  return(tx_df)
}

load_fasta <- function(species, seq_type=c("cds", "5utr", "3utr", "protein"),
                       in_dir="data/sequences/") {
  
  lc_species <- tolower(gsub(" ", "_", species))
  
  if (seq_type == "cds") {
    fa <- sprintf("%scds/%s_cds.fa", in_dir, lc_species)
    seqs <- readRNAStringSet(fa, format="fasta")
    return(seqs)

  } else if (seq_type == "protein") {
    fa <- sprintf("%sproteins/%s.fa", in_dir, lc_species)
    seqs <- readAAStringSet(fa, format="fasta")
    return(seqs)
    
  } else if (seq_type == "5utr") {
    fa <- sprintf("%sall5utr/%s_all5utr.fa", in_dir, lc_species)
    seqs <- readRNAStringSet(fa, format="fasta")
    return(seqs)
    
  } else if (seq_type == "3utr") {
    fa <- sprintf("%sall3utr/%s_all3utr.fa", in_dir, lc_species)
    seqs <- readRNAStringSet(fa, format="fasta")
    return(seqs)
  }
}

get_cds_nt_frqs <- function(species, longest_only = FALSE, prob = TRUE) {
  cds <- load_fasta(species, "cds")
  
  if (longest_only == TRUE) {
    cds <- filter_to_longest_tx(species, cds)
  }
  
  all_cds_frqs <- alphabetFrequency(cds, as.prob=prob,collapse=F)[,1:4]
  all_cds_frqs <- as.data.frame(all_cds_frqs, row.names = names(cds))
  tot_cds_frqs <- alphabetFrequency(cds, as.prob=prob,collapse=T)[1:4]
  
  return(list(all=all_cds_frqs, total=tot_cds_frqs))
  
}

get_split_cds_nt_frqs <- function(species, trim_MW = FALSE) {
  cods <- get_codon_frqs(species)
  tot_cod <- cods$total
  if (trim_MW) tot_cod <- tot_cod[!tot_cod$codon %in% c("ATG", "TGG"),]
  
  tot_cod$p1 <- substr(tot_cod$codon, 1, 1)
  tot_cod$p2 <- substr(tot_cod$codon, 2, 2)
  tot_cod$p3 <- substr(tot_cod$codon, 3, 3)
  
  tot1 <- aggregate(tot_cod$count, by = list(p1 = tot_cod$p1), FUN = sum)
  tot2 <- aggregate(tot_cod$count, by = list(p2 = tot_cod$p2), FUN = sum)
  tot3 <- aggregate(tot_cod$count, by = list(p3 = tot_cod$p3), FUN = sum)
  tot1$frq <- tot1$x / sum(tot1$x)
  tot2$frq <- tot2$x / sum(tot2$x)
  tot3$frq <- tot3$x / sum(tot3$x)
  total <- list(p1 = c(A = tot1$frq[1], C = tot1$frq[2], G = tot1$frq[3], U = tot1$frq[4]),
                p2 = c(A = tot2$frq[1], C = tot2$frq[2], G = tot2$frq[3], U = tot2$frq[4]),
                p3 = c(A = tot3$frq[1], C = tot3$frq[2], G = tot3$frq[3], U = tot3$frq[4]))
  
  all_cod <- cods$all
  if (trim_MW) all_cod <- all_cod[,!colnames(all_cod) %in% c("ATG", "TGG")]
  
  all1 <- data.frame(A = rowSums(all_cod[,substr(colnames(all_cod), 1, 1) == "A"]),
                     C = rowSums(all_cod[,substr(colnames(all_cod), 1, 1) == "C"]),
                     G = rowSums(all_cod[,substr(colnames(all_cod), 1, 1) == "G"]),
                     U = rowSums(all_cod[,substr(colnames(all_cod), 1, 1) == "T"]))
  all2 <- data.frame(A = rowSums(all_cod[,substr(colnames(all_cod), 2, 2) == "A"]),
                     C = rowSums(all_cod[,substr(colnames(all_cod), 2, 2) == "C"]),
                     G = rowSums(all_cod[,substr(colnames(all_cod), 2, 2) == "G"]),
                     U = rowSums(all_cod[,substr(colnames(all_cod), 2, 2) == "T"]))
  all3 <- data.frame(A = rowSums(all_cod[,substr(colnames(all_cod), 3, 3) == "A"]),
                     C = rowSums(all_cod[,substr(colnames(all_cod), 3, 3) == "C"]),
                     G = rowSums(all_cod[,substr(colnames(all_cod), 3, 3) == "G"]),
                     U = rowSums(all_cod[,substr(colnames(all_cod), 3, 3) == "T"]))
  
  all <- list(p1 = all1 / rowSums(all1),
              p2 = all2 / rowSums(all2),
              p3 = all3 / rowSums(all3))
  
  return(list(total = total, all = all))
}

get_all5utr_nt_frqs <- function(species, longest_only = FALSE, prob = TRUE) {
  utr5 <- load_fasta(species, "5utr")
  
  if (longest_only == TRUE) {
    utr5 <- filter_to_longest_tx(species, utr5)
  }
  
  all_utr5_frqs <- alphabetFrequency(utr5, as.prob=prob,collapse=F)[,1:4]
  all_utr5_frqs <- as.data.frame(all_utr5_frqs, row.names = names(utr5))
  tot_utr5_frqs <- alphabetFrequency(utr5, as.prob=prob,collapse=T)[1:4]
  return(list(all=all_utr5_frqs, total=tot_utr5_frqs))
}

get_all3utr_nt_frqs <- function(species, longest_only = FALSE, prob = TRUE) {
  utr3 <- load_fasta(species, "3utr")
  
  if (longest_only == TRUE) {
    utr3 <- filter_to_longest_tx(species, utr3)
  }
  
  all_utr3_frqs <- alphabetFrequency(utr3, as.prob=prob,collapse=F)[,1:4]
  all_utr3_frqs <- as.data.frame(all_utr3_frqs, row.names = names(utr3))
  tot_utr3_frqs <- alphabetFrequency(utr3, as.prob=prob,collapse=T)[1:4]
  return(list(all=all_utr3_frqs, total=tot_utr3_frqs))
}

get_genome_nt_frqs <- function(species, in_dir = "data/sequences/genome_ntf/") {
  lc_species <- tolower(gsub(" ", "_", species))
  in_file <- paste0(in_dir, lc_species, "_genome_nt_frqs.csv")
  
  g_frqs <- read.csv(in_file, header = T, row.names = 1)
  return(list(all=g_frqs[1:nrow(g_frqs)-1,], total=g_frqs[nrow(g_frqs),]))
  
}

get_codon_frqs <- function(species, in_dir = "data/sequences/codon_frq/") {
  
  lc_species <- tolower(gsub(" ", "_", species))
  
  in_file1 <- paste0(in_dir, lc_species, "_codons_total.csv")
  tot_df <- read.csv(in_file1, row.names = NULL)
  
  in_file2 <- paste0(in_dir, lc_species, "_codons_bytx.csv")
  all_df <- read.csv(in_file2, row.names = 1)
  
  return(list(total = tot_df,
              all = all_df))
}

get_amino_acid_frqs <- function(species, trim_start = T,
                                out_dir = "data/sequences/aa_frq/") {
  
  lc_species <- tolower(gsub(" ", "_", species))
  
  pep <- load_fasta(species, "protein")
  pep2 <- filter_to_longest_tx(species, pep)
  
  frq <- as.data.frame(alphabetFrequency(pep))[,1:20]
  rownames(frq) <- names(pep)
  
  if (trim_start) {
    frq$M <- frq$M - 1
    if (any(frq$M < 0)) {
      error("Methionine content < 0 detected")
    }
  }
  
  tot <- data.frame(aa = colnames(frq),
                    count = colSums(frq))
  tot$per1000 <- tot$count / sum(tot$count) * 1000
  
  return(list(total = tot, all = frq))
}

filter_to_longest_tx <- function(species, seqs) {
  
  # Load transcript dataframe
  tx_df <- load_tx_df(species)
  sub_tx_df <- tx_df[tx_df$tx_name %in% names(seqs),]  # Use only transcript in the sequences list
  long_sub_tx_df <- sub_tx_df[!duplicated(sub_tx_df$gene_id),]  # Filter to longest tx
  
  long_seqs <- seqs[names(seqs) %in% long_sub_tx_df$tx_name]  # Keep only seqs from longest tx
  
  return(long_seqs)
  
}

get_codon_frq_from_cds <- function(cds_seqs, trim_start_stop = F) {
  
  # optionally remove start and stop codons
  if (trim_start_stop) {
    cds_seqs <- DNAStringSet(gsub("U", "T",(substr(as.character(cds_seqs),
                                                   4, nchar(cds_seqs)-3))))
  }
  
  codons <- colSums(codon_table(cds_seqs))  # counts codons
  codon_prob <- codons / sum(codons) * 1000  # get counts per 1000 codons
  
  aas <- CodAA$aa[match(names(codons), CodAA$codon)]
  aaas <- CodAA$aaa[match(names(codons), CodAA$codon)]
  
  codon_df <- data.frame(codon = names(codons), aa = aas, aaa = aaas,
                         count = codons, per1000 = codon_prob)  # put data into dataframe
  row.names(codon_df) <- NULL
  codon_df <- codon_df[match(cod_order, codon_df$codon),]
  
  sums <- aggregate(codon_df$count, by = list(aa = codon_df$aa), FUN = sum)  # get sum of each amino acid
  codon_df$syn_prob <- codon_df$count / sums$x[match(codon_df$aa, sums$aa)]  # probability within synonymous codons
  codon_df$syn_prob[is.na(codon_df$syn_prob)] <- 0
  
  return(codon_df)
}

codon_table <- function(seqs, trim_start_stop = FALSE) {
  
  if (class(seqs) == "RNAStringSet") {
    seqs2 <- DNAStringSet(gsub("U", "T", seqs))
    input_type <- "RNA"
  } else if (class(seqs) == "DNAStringSet") {
    seqs2 <- seqs
    input_type <- "DNA"
  }
  
  if (trim_start_stop) {
    seqs2 <- DNAStringSet(substr(as.character(seqs2), 4, nchar(seqs2)-3))
  }
  
  if (!all(nchar(seqs2) %% 3 == 0)) {
    ind <- which(!nchar(seqs2) %% 3 == 0)
    names <- names(seqs2)[ind]
    name_list <- paste(ind, names)
    warning("CDS not divisible by 3, sequences will be truncated:\n",
            paste(name_list, collapse = "\n"))
  }
  
  sub_str <- str_extract_all(as.character(seqs2), paste0('.{1,',3,'}'))
  names(sub_str) <- names(seqs2)
  
  codon_count <- function(x) {
    c <- table(factor(unlist(x), levels = cod_order))
    return(c)
  }

  cod_df <- t(sapply(sub_str, codon_count))
  
  return(cod_df)
}

plot_codon_sums <- function(codon_sums, transpose = T, hline = NA) {
  
  if (transpose) {
    df <- as.data.frame(t(as.matrix(codon_sums)))
  } else {
    df <- as.data.frame(codon_sums)
  }
  
  colnames(df) <- "frq"
  df$codon <- rownames(df)
  df$aa <- unlist(lapply(df$codon, function(x) {return(GENETIC_CODE[[x]])}))
  df$aaa <- unlist(lapply(df$aa, function(x) {
    if(x != "*") {return(AMINO_ACID_CODE[[x]])}
    else {return("End")}}))
  
  df$codon <- factor(df$codon, levels=cod_order)
  df$aaa <- factor(df$aaa, levels = aa_order)
  
  p <- ggplot(df, aes(x=codon, y=frq, label=codon)) + 
    geom_bar(stat="identity", aes(fill = aaa), position = "dodge") +
    geom_hline(yintercept = 0, linewidth=0.2) +
    scale_fill_manual(breaks = aa_order,
                      values = sample(rainbow_hcl(21))) +
    facet_grid(~aaa, space = "free_x", scales = "free_x", switch = "x") +
    {if (!is.na(hline) & is.numeric(hline)) geom_hline(yintercept = hline, linetype = "dashed")} +
    theme_bw() + 
    theme(panel.grid.major.y = element_blank(),
          panel.grid.minor.y = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.minor.x = element_blank(),
          text = element_text(size=11),
          axis.title.x = element_blank(),
          axis.text.x = element_text(size=8, color="black",
                                     angle = 90, vjust = 0.5, hjust=1),
          axis.text.y=element_text(size=8, color="black"),
          legend.position = "none",
          strip.placement = "outside",
          strip.background = element_blank(),
          panel.spacing=unit(0,"cm"),
          panel.border = element_rect(colour = "grey70", fill=NA,
                                      linewidth=0.2),
          strip.text.x.bottom = element_text(angle = 90))
  
  return(p)
}

load_CAI_weights <- function(species, key, value = "ribo", W = "standard") {
  # Calculated based on formulas from Sharp & Li 1987
  hi_genes <- get_high_low_transcripts(key, species,
                                       set = "high", value = value)  # get highly expressed transcripts
  
  cds <- load_fasta(species, seq_type = "cds")
  cds <- cds[names(cds) %in% hi_genes]  # use CDS of highly expressed transcripts
  cds <- suppressMessages(filter_cds(cds))
  cod_frq <- get_codon_frq_from_cds(cds, trim_start_stop = T)  # get codon frequencies
  cod_frq <- cod_frq[!cod_frq$codon %in% c("TGA", "TAG", "TAA"),]  # remove stop codons
  
  max_frq <- cod_frq[order(-cod_frq$syn_prob),][!duplicated(cod_frq[order(-cod_frq$syn_prob),]$aa),]  # get most common codon for each amino acid
  
  if (W %in% c("standard", "grouped", "synonymous")) {
    cod_frq$W <- cod_frq$count / max_frq$count[match(cod_frq$aa, max_frq$aa)]  # codon weights relative to most abundant codon for each amino acid
  } else if (W %in% c("max", "alt", "all", "nonsynonymous")) {
    cod_frq$W <- cod_frq$count / max(cod_frq$count)  # codon weights relative to most abundant codon overall
  } else if (W %in% c("raw", "counts", "count")) {
    cod_frq$W <- cod_frq$count  # just codon counts
  }
  
  return(cod_frq)
  
}

calculate_CAI <- function(seqs, species, key, value = "ribo", trim_start_stop = T,
                          W = "standard") {
    
  cod_frq <- load_CAI_weights(species, key, value = value, W = W)
  
  # optionally remove start and stop codons
  if (trim_start_stop) {
    seqs <- DNAStringSet(gsub("U", "T",(substr(as.character(seqs),
                                                   4, nchar(seqs)-3))))
  }
  
  seqs2 <- t(codon_table(seqs))
  #colnames(seqs2) <- names(seqs)
  seqs2 <- seqs2[!rownames(seqs2) %in% c("TGA", "TAG", "TAA"),]  # remove stop codons
  
  cai_calc <- function(x) {
      exp(sum(log(rep(cod_frq$W[match(rownames(seqs2), cod_frq$codon)], times=x))) / sum(x))  # geometric mean of the codon weights
    }
  cais <- sapply(as.data.frame(seqs2), cai_calc)  # apply cai_calc function to all seqs
  
  return(cais)
}

filter_cds <- function(seqs, min_length = 12,
                       remove_indiv3 = TRUE, remove_int_stops = TRUE,
                       remove_nonstart = TRUE, remove_nonstop = TRUE,
                       start_codons = c("ATG"), stop_codons = c("TGA", "TAG", "TAA")) {
  
  start_type <- class(seqs)
  seqs <- DNAStringSet(gsub("U", "T", seqs))
  
  n <- length(seqs)
  seqs <- seqs[nchar(seqs) >= min_length]
  message("Removed for length under ", min_length, " bp: ", n - length(seqs))
  
  if (remove_indiv3) {
    n <- length(seqs)
    seqs <- seqs[nchar(seqs) %% 3 == 0]
    message("Removed for indivisible by 3: ", n - length(seqs))
  }
  
  if (remove_nonstart) {
    n <- length(seqs)
    seqs <- seqs[substr(seqs, 1, 3) %in% start_codons]
    message("Removed for non-start codon: ", n - length(seqs))
  }
  
  if (remove_nonstop) {
    n <- length(seqs)
    seqs <- seqs[substr(seqs, nchar(seqs) - 2, nchar(seqs)) %in% stop_codons]
    message("Removed for non-stop codon: ", n - length(seqs))
  }
  
  if (remove_int_stops) {
    n <- length(seqs)
    seqs2 <- DNAStringSet(substr(as.character(seqs), 4, nchar(seqs)-3))
    seqs <- seqs[rowSums(codon_table(seqs2)[,stop_codons]) == 0]
    message("Removed for internal stop: ", n - length(seqs))
  }
  
  return(seqs)
}

trim_cds <- function(cds_seqs, codon_n=50, hard_min=FALSE, direction="both",
                     trim_ends=TRUE, trim_int_stops=TRUE) {
  ### This function takes an input RNA sequences, removes start and stop codon,
  ### then trims to desired length from start, end, or both
  
  suppressPackageStartupMessages({
    library(Biostrings)
    library(coRdon)
    library(stringr)}) 
  
  n <- codon_n * 3
  
  cds_seqs <- cds_seqs[nchar(cds_seqs) %% 3 == 0]  # CDS length must be multiple of 3
  
  if (hard_min != FALSE) {
    cds_seqs <- cds_seqs[nchar(cds_seqs) >= (hard_min*3)]
  }
  
  if (direction == "start"){
    cds_seqs <- cds_seqs[nchar(cds_seqs) >= n]
    cds_seqs2 <- RNAStringSet(substr(as.character(cds_seqs), 1, n))
  } else if (direction == "end") {
    cds_seqs <- cds_seqs[nchar(cds_seqs) >= n]
    cds_seqs2 <- RNAStringSet(substr(as.character(cds_seqs), nchar(cds_seqs) - n + 1, nchar(cds_seqs)))
  } else if (direction == "both") {
    cds_seqs <- cds_seqs[nchar(cds_seqs) >= (n*2)]  # remove cds that are too short
    cds_seqs2 <- RNAStringSet(paste0(substr(as.character(cds_seqs), 1, n),
                                     substr(as.character(cds_seqs), nchar(cds_seqs) - n + 1, nchar(cds_seqs))))
  } else if (direction == "mid") {
    cds_seqs <- cds_seqs <- cds_seqs[nchar(cds_seqs) >= (n+3)]
    sub_mat <- as.matrix(data.frame(start = (floor(nchar(cds_seqs)/6)*3)-2, length = n))
    cds_seqs2 <- RNAStringSet(str_sub(as.character(cds_seqs), start=sub_mat))   
  }
  names(cds_seqs2) <- names(cds_seqs)
  cds_seqs <- cds_seqs2
  
  if (trim_ends == TRUE) {
    if (direction == "start") {
      cds_seqs3 <- RNAStringSet(paste0(substr(as.character(cds_seqs), 4, nchar(cds_seqs))))
    } else if (direction == "end") {
      cds_seqs3 <- RNAStringSet(paste0(substr(as.character(cds_seqs), 1, nchar(cds_seqs)-3)))
    } else if (direction == "both") {
      cds_seqs3 <- RNAStringSet(paste0(substr(as.character(cds_seqs), 4, nchar(cds_seqs)-3)))
    } else if (direction == "mid") {
      cds_seqs3 <- cds_seqs2
    }
    names(cds_seqs3) <- names(cds_seqs)
    cds_seqs <- cds_seqs3  
  }
  
  
  if (trim_int_stops == TRUE) {
    stops <- c("TAA", "TAG", "TGA")
    cds_seqs4 <- DNAStringSet(gsub("U", "T", as.character(cds_seqs)))
    cds_seqs4 <- cds_seqs4[rowSums(codonCounts(codonTable(cds_seqs4))[,stops]) == 0]
    cds_seqs <- RNAStringSet(gsub("T", "U", as.character(cds_seqs4)))
  }
  
  return(cds_seqs)
}

# Process RSEM outputs -----------------
write_ribo_results <- function(key, species, file_prefix = NA,
                               ribo_ids, rna_ids,
                               ribo_min = 0, rna_min = 1,
                               te_max = 30, perc = 0.1, circs = NA,
                               in_dir = "ribo_seq/",
                               out_dir = "data/ribo-seq/ribo-seq-data/") {
  
  ### Writes two files: one for the raw sequencing counts, and another with filtered results 
  if (is.na(file_prefix)) {file_prefix <- key}
  
  in_dir2 <- paste0(in_dir, key, "/rsem/")
  out_raw <- paste0(out_dir, "raw/", file_prefix, "_raw_genes.tsv")
  out_all <- paste0(out_dir, "all/", file_prefix, "_all_genes.tsv")
  
  if (exists("sum_ribo")) {rm(sum_ribo, envir = globalenv())} # remove running total if exists
  for (i in 1:length(ribo_ids)) {
    sample <- ribo_ids[i]  # get sample name
    in_file <- paste0(in_dir2, "ribo/", sample,"_ribo.isoforms.results")  # sample file path
    message("Getting data for Ribo-seq sample ", sample, " from ", in_file)
    ribo <- read.delim(in_file, header=T, sep="\t", stringsAsFactors = F, quote="")  # read RSEM results
    
    if (!exists("sum_ribo")) {sum_ribo <- ribo$TPM} else {sum_ribo <- sum_ribo + ribo$TPM}  # running total of TPM counts
    
    assign(paste0("ribo", i), ribo)  # assign sample to unique variable
  }
  
  if (exists("sum_rna")) {rm(sum_rna, envir = globalenv())}
  for (i in 1:length(rna_ids)) {
    sample <- rna_ids[i]  # get sample name
    in_file <- paste0(in_dir2, "rna/", sample,"_rna.isoforms.results")
    message("Getting data for RNA-seq sample ", sample, " from ", in_file)
    rna <- read.delim(in_file, header=T, sep="\t", stringsAsFactors = F, quote="")  # read RSEM results
    
    if (!exists("sum_rna")) {sum_rna <- rna$TPM} else {sum_rna <- sum_rna + rna$TPM}  # running total of TPM counts
    
    assign(paste0("rna", i), rna)  # assign sample to unique variable
  }
  
  allRibo <- data.frame(tx_id=ribo1$transcript_id,
                        gene_id = ribo$gene_id,
                        length = ribo1$length,
                        tpm_rna = sum_rna / length(rna_ids),
                        tpm_ribo = sum_ribo / length(ribo_ids))
  
  rawRibo <- allRibo  # variable to store data before filtering
  rawRibo$TE <- rawRibo$tpm_ribo / rawRibo$tpm_rna
  #rawRibo$pTE <- (rawRibo$tpm_ribo + 1) / (rawRibo$tpm_rna + 1)
  
  allRibo <- allRibo[order(allRibo$gene_id, -allRibo$tpm_rna),]  # sort by rna expression
  message("\nTotal transcripts in dataframe: ", nrow(allRibo))
  
  if (!is.na(circs[1])) {  # remove transcripts from plastids/mitochondria
    txdb <- load_txdb(species)
    circ_txs <- mcols(transcripts(txdb, filter=list(tx_chrom = circs)))$tx_name
    allRibo <- allRibo[!allRibo$tx_id %in% circ_txs,]
    message("Nuclear-encoded transcripts: ", nrow(allRibo))
  }
  
  allRibo <- allRibo[!duplicated(allRibo$gene_id),] # keep only strongest expressed isoform
  message("Isoforms with strongest expression: ", nrow(allRibo))
  
  allRibo <- allRibo[allRibo$tpm_rna > rna_min & allRibo$tpm_ribo > ribo_min,]  # filter by TPM
  message("Transcripts with RNA > ", rna_min, " and Ribo > ", ribo_min, ": ", nrow(allRibo))
  
  allRibo$TE <- allRibo$tpm_ribo / allRibo$tpm_rna  # calculate translation efficiency  
  #allRibo$pTE <- (allRibo$tpm_ribo + 1) / (allRibo$tpm_rna + 1)  # calculate translation efficiency  
  allRibo <- allRibo[allRibo$TE < te_max,]  # filter by TE
  message("Transcripts with TE < ", te_max, ": ", nrow(allRibo), "\n")
  rownames(allRibo) <- NULL
  
  x <- floor((nrow(allRibo)*perc))  # number of transcripts to classify as high and low
  
  # Set high/low TE genes
  allRibo <- allRibo[order(-allRibo$TE),]  # sort by TE
  allRibo$te_group <- "mid"
  allRibo$te_group[1:x] <- "high"
  allRibo$te_group[(nrow(allRibo) - x + 1):nrow(allRibo)] <- "low"

  # Set high/low Ribo genes
  allRibo <- allRibo[order(-allRibo$tpm_ribo),]  # sort by Ribo-seq TPM
  allRibo$ribo_group <- "mid"
  allRibo$ribo_group[1:x] <- "high"
  allRibo$ribo_group[(nrow(allRibo) - x + 1):nrow(allRibo)] <- "low"

  # Set high/low RNA genes
  allRibo <- allRibo[order(-allRibo$tpm_rna),]  # sort by RNA-seq TPM
  allRibo$rna_group <- "mid"
  allRibo$rna_group[1:x] <- "high"
  allRibo$rna_group[(nrow(allRibo) - x + 1):nrow(allRibo)] <- "low"

  write.table(rawRibo, file=out_raw, sep="\t", quote=FALSE, row.names=FALSE)
  write.table(allRibo, file=out_all, sep="\t", quote=FALSE, row.names=FALSE)
  
}

write_deeper_ribo_results <- function(key, species, file_prefix = NA,
                                      out_dir="data/ribo-seq/ribo-seq-data-deep/") {
  #library(coRdon)
  
  if (is.na(file_prefix)) {file_prefix <- key}
  
  ribo <- load_ribo(key, file_prefix, mode = "raw")
  ribo$log2rna <- log2(ribo$tpm_rna)
  ribo$log2ribo <- log2(ribo$tpm_ribo)
  ribo$log2TE <- log2(ribo$TE)
  
  # CDS features
  message("Getting CDS features ... ", appendLF = F)
  cds_frq <- get_cds_nt_frqs(species, longest_only = F)$all   # CDS nucleotide frequencies
  colnames(cds_frq) <- paste0("cds_", colnames(cds_frq))
  ribo <- cbind.data.frame(ribo, cds_frq[match(ribo$tx_id, rownames(cds_frq)),])
  ribo$cds_GC <- ribo$cds_G + ribo$cds_C
  
  split_frq <- get_split_cds_nt_frqs(species)$all  # CDS nucleotide frequency of each position
  colnames(split_frq$p1) <- c(paste0("cds1_", colnames(split_frq$p1)))
  colnames(split_frq$p2) <- c(paste0("cds2_", colnames(split_frq$p2)))
  colnames(split_frq$p3) <- c(paste0("cds3_", colnames(split_frq$p3)))
  ribo <- cbind.data.frame(ribo, split_frq$p1[match(ribo$tx_id, rownames(split_frq$p1)),])
  ribo <- cbind.data.frame(ribo, split_frq$p2[match(ribo$tx_id, rownames(split_frq$p1)),])
  ribo <- cbind.data.frame(ribo, split_frq$p3[match(ribo$tx_id, rownames(split_frq$p1)),])
  ribo$cds3_GC <- ribo$cds3_G + ribo$cds3_C
  
  cds_seq <- load_fasta(species, seq_type = "cds")
  cds_seq <- cds_seq[order(names(cds_seq))]
  ribo$cds_length <- nchar(cds_seq[match(ribo$tx_id, names(cds_seq))])  # CDS length
  message("OK")
  
  # 5'UTR features
  message("Getting 5'UTR features ... ", appendLF = F)
  utr5_frq <- get_all5utr_nt_frqs(species, longest_only = F)$all   # 5'UTR nucleotide frequencies
  colnames(utr5_frq) <- paste0("utr5_", colnames(utr5_frq))
  ribo <- cbind.data.frame(ribo, utr5_frq[match(ribo$tx_id, rownames(utr5_frq)),])
  
  utr5_seq <- load_fasta(species, seq_type = "5utr")
  utr5_seq <- utr5_seq[order(names(utr5_seq))]
  utr5_df <- data.frame(tx_id=names(utr5_seq), utr5_length=nchar(utr5_seq))
  ribo$utr5_length <- utr5_df$utr5_length[match(ribo$tx_id, utr5_df$tx_id)]  # 5'UTR length

  txdb <- load_txdb(species)
  utr5ByTx <- fiveUTRsByTranscript(txdb, use.names=T)
  ribo$annot5utr <- FALSE
  ribo$annot5utr[ribo$tx_id %in% names(utr5ByTx)] <- TRUE  # Is 5'UTR annotated or inferred?
  message("OK")

  # 3'UTR features
  message("Getting 3'UTR features ... ", appendLF = F)
  utr3_frq <- get_all3utr_nt_frqs(species, longest_only = F)$all   # 3'UTR nucleotide frequencies
  colnames(utr3_frq) <- paste0("utr3_", colnames(utr3_frq))
  ribo <- cbind.data.frame(ribo, utr3_frq[match(ribo$tx_id, rownames(utr3_frq)),])
  
  utr3_seq <- load_fasta(species, seq_type = "3utr")
  utr3_df <- data.frame(tx_id=names(utr3_seq), utr3_length=nchar(utr3_seq))
  ribo$utr3_length <- utr3_df$utr3_length[match(ribo$tx_id, utr3_df$tx_id)]  # 3'UTR length
  
  utr3ByTx <- threeUTRsByTranscript(txdb, use.names=T)
  ribo$annot3utr <- FALSE
  ribo$annot3utr[ribo$tx_id %in% names(utr3ByTx)] <- TRUE  # Is 3'UTR annotated or inferred?
  
  ribo$tx_length <- ribo$cds_length + ribo$utr5_length + ribo$utr3_length
  
  # Set unannotated UTRs to NA length
  ribo$utr5_length[!ribo$annot5utr] <- NA
  ribo$utr3_length[!ribo$annot3utr] <- NA
  message("OK")
  
  # Kozak score
  message("Getting Kozak scores ... ", appendLF = F)
  
  up <- 6
  down <- 9
  
  shared_names <- intersect(names(cds_seq), names(utr5_seq))
  sub_cds <- cds_seq[names(cds_seq) %in% shared_names]
  sub_utr5 <- utr5_seq[names(utr5_seq) %in% shared_names]
  
  if(!identical(names(sub_cds), names(sub_utr5))) {
    stop("Names not identical between 5'UTR and CDS")
  }
  
  temp_seqs <- RNAStringSet(paste0(sub_utr5, sub_cds))
  names(temp_seqs) <- names(sub_cds)
  
  kozaks <- RNAStringSet(substr(temp_seqs, nchar(sub_utr5) - up + 1, nchar(sub_utr5) + down))
  kozaks <- kozaks[nchar(kozaks) == (up+down) & !grepl("N", kozaks)]
  
  long_kozaks <- filter_to_longest_tx(species, kozaks)
  utr_frqs <- get_all5utr_nt_frqs(species, longest_only = TRUE)$total  # nucleotide frequency for 5'UTR
  cds_frqs <- get_split_cds_nt_frqs(species)$total  # nucleotide frequency for CDS
  kz_matrix <- consensusMatrix(long_kozaks, as.prob=TRUE)[1:4,]  # frequency matrix of Kozaks
  
  # Calculate position probability matrix
  nm_mat <- matrix(nrow=4, ncol=(up+down))
  rownames(nm_mat) <- names(utr_frqs)
  nm_mat[,1:up] <- utr_frqs
  nm_mat[,(up+1):(up+3)] <- 1
  nm_mat[,((up+4):(down+up))[(up+4):(down+up) %% 3 == 1]] <- cds_frqs$p1
  nm_mat[,((up+4):(down+up))[(up+4):(down+up) %% 3 == 2]] <- cds_frqs$p2
  nm_mat[,((up+4):(down+up))[(up+4):(down+up) %% 3 == 0]] <- cds_frqs$p3
  
  ppm <- log(kz_matrix / nm_mat)
  ppm[,(up+1):(up+3)] <- 0

  # calculates Kozak score as the sum of the values from the position probability matrix
  kz_scores <- sapply(strsplit(as.character(kozaks), ""),
                      function(x) {sum(diag(ppm[x, seq_along(x)]))})
  
  ribo$kz_score <- kz_scores[match(ribo$tx_id, names(kz_scores))]
  message("OK")
  
  # Exon number
  message("Getting exon counts ... ", appendLF = F)
  tx_df <- load_tx_df(species)
  ribo$nexon <- tx_df$nexon[match(ribo$tx_id, tx_df$tx_name)]
  message("OK")
  
  # Isoform count
  message("Getting isoform counts ... ", appendLF = F)
  iso_df <- data.frame(gene_id = names(table(ribo$gene_id)),
                       iso_count = as.integer(table(ribo$gene_id)))
  ribo$iso_counts <- iso_df$iso_count[match(ribo$gene_id, iso_df$gene_id)]
  message("OK")
  
  # CAI/tAI
  message("Getting CAI and tAI ... ", appendLF = F)
  suppressMessages({
    te_cai <- calculate_CAI(cds_seq[nchar(cds_seq) > 10], species = species,
                            key = key, value = "TE", trim_start_stop = T)
    rb_cai <- calculate_CAI(cds_seq[nchar(cds_seq) > 10], species = species,
                            key = key, value = "ribo", trim_start_stop = T)
    rn_cai <- calculate_CAI(cds_seq[nchar(cds_seq) > 10], species = species,
                            key = key, value = "rna", trim_start_stop = T)
    te_Mcai <- calculate_CAI(cds_seq[nchar(cds_seq) > 10], species = species,
                            key = key, value = "TE", trim_start_stop = T, W = "max")
    rb_Mcai <- calculate_CAI(cds_seq[nchar(cds_seq) > 10], species = species,
                            key = key, value = "ribo", trim_start_stop = T, W = "max")
    rn_Mcai <- calculate_CAI(cds_seq[nchar(cds_seq) > 10], species = species,
                            key = key, value = "rna", trim_start_stop = T, W = "max")
    tai <- calculate_tAI(cds_seq[nchar(cds_seq) > 10], species = species, trim_start_stop = T)
  })
  
  ribo$cai_te <- te_cai[match(ribo$tx_id, names(te_cai))]
  ribo$cai_ribo <- rb_cai[match(ribo$tx_id, names(rb_cai))]
  ribo$cai_rna <- rn_cai[match(ribo$tx_id, names(rn_cai))]
  ribo$cai_te2 <- te_Mcai[match(ribo$tx_id, names(te_Mcai))]
  ribo$cai_ribo2 <- rb_Mcai[match(ribo$tx_id, names(rb_Mcai))]
  ribo$cai_rna2 <- rn_Mcai[match(ribo$tx_id, names(rn_Mcai))]
  ribo$tai <- tai[match(ribo$tx_id, names(tai))]
  message("OK")
  
  # Codon use
  message("Getting codon frequencies ... ", appendLF = F)
  sub_cds <- cds_seq[nchar(cds_seq) %% 3 == 0 & nchar(cds_seq) > 6]
  sub_cds <- suppressMessages(filter_cds(cds_seq, min_length = 6))
  cods <- codon_table(sub_cds, trim_start_stop = TRUE)
  cods <- cods / rowSums(cods) * 1000
  
  ribo <- cbind.data.frame(ribo, cods[match(ribo$tx_id, rownames(cods)),])
  message("OK")
  
  # Amino acid use
  message("Getting amino acid frequencies ... ", appendLF = F)
  aaas <- CodAA$aaa[match(colnames(cods), CodAA$codon)]
  aas <- t(cods)
  rownames(aas) <- as.character(aaas)
  aas <- t(rowsum(aas, rownames(aas)))
  
  ribo <- cbind.data.frame(ribo, aas[match(ribo$tx_id, rownames(aas)),])
  message("OK")
  
  # Destabilizing motifs
  message("Getting destabilizing motifs ... ", appendLF = F)
  cds_seq2 <- gsub("U", "T", cds_seq)
  
  CrypSpl <- generate_all_seqs(c("MAGGTRAGT",
                                "YYYYNTAGG"))  
  nCrypSpl <- sapply(cds_seq2, function(x) {sum(str_count(as.character(x), CrypSpl))})
  
  nATTTA <- sapply(cds_seq2, function(x) {sum(str_count(as.character(x), "ATTTA"))})
  nATAGAT <- sapply(cds_seq2, function(x) {sum(str_count(as.character(x), "ATAGAT"))})
  
  ribo$CrypSpl <- nCrypSpl[match(ribo$tx_id, names(nCrypSpl))]
  ribo$ATTTA <- nATTTA[match(ribo$tx_id, names(nATTTA))]
  ribo$ATAGAT <- nATAGAT[match(ribo$tx_id, names(nATAGAT))]
  ribo$destab_sum <- ribo$CrypSpl + ribo$ATTTA + ribo$ATAGAT
  message("OK")
  
  #ATrich <- generate_all_seqs("WWWWWW") 
  #nATrich <- sapply(cds_seq2, function(x) {sum(str_count(as.character(x), ATrich))})
  
  # miRNA targets
  # miR_file <- "data/random/miRNAs/arabidopsis_miRNAs.fa"
  # miR_seqs <- readRNAStringSet(miR_file, format="fasta")
  # miR_tars <- reverseComplement(miR_seqs[!duplicated(as.character(miR_seqs))])
  # miR_dna <- DNAStringSet(gsub("U", "T", miR_tars))
  # 
  # mismatch <- 1
  # miR_counts <- function(x) {
  #   return(sum(sapply(miR_dna, function(p) countPattern(p, x, max.mismatch = mismatch))))
  # }
  # 
  # cds_seq <- load_fasta(species, seq_type = "cds")
  # sapply(cds_seq[1:100], miR_counts)
  
  # Final outputs
  message("Writing final outputs ... ", appendLF = F)
  ribo2 <- load_ribo(key, file_prefix, mode = "all")
  allRibo <- ribo[ribo$tx_id %in% ribo2$tx_id,]
  
  out_raw <- paste0(out_dir, "raw/", file_prefix, "_raw_deep.tsv")
  out_all <- paste0(out_dir, "all/", file_prefix, "_all_deep.tsv")
  
  write.table(ribo, file=out_raw, sep="\t", quote=FALSE, row.names=FALSE)
  write.table(allRibo, file=out_all, sep="\t", quote=FALSE, row.names=FALSE)
  message("OK")
}
# Load Ribo data -----------
load_ribo <- function(key, file_prefix = NA, mode = "all",
                      in_dir="data/ribo-seq/ribo-seq-data/") {
  
  ### Function to return the Ribo-seq data from a species that has already been processed
  if (is.na(file_prefix)) {file_prefix <- key}
  
  in_raw <- paste0(in_dir, "raw/", file_prefix, "_raw_genes.tsv")
  in_all <- paste0(in_dir, "all/", file_prefix, "_all_genes.tsv")
  
  if (mode == "all") {
    Ribo <- read.table(file=in_all, sep="\t", header=TRUE, quote="")
  } else if (mode == "raw") {
    Ribo <- read.table(file=in_raw, sep="\t", header=TRUE, quote="")
  }
  
  return(Ribo)
  
}

load_deep_ribo <- function(key, file_prefix = NA, mode="raw",
                           in_dir="data/ribo-seq/ribo-seq-data-deep/") {
  
  ### Function to return the Ribo-seq data from a species that has already been processed
  if (is.na(file_prefix)) {file_prefix <- key}
  
  in_raw <- paste0(in_dir, "raw/", file_prefix, "_raw_deep.tsv")
  in_all <- paste0(in_dir, "all/", file_prefix, "_all_deep.tsv")
  
  if (mode == "all") {
    Ribo <- read.table(file=in_all, sep="\t", header=TRUE, quote="")
  } else if (mode == "raw") {
    Ribo <- read.table(file=in_raw, sep="\t", header=TRUE, quote="")
  }
  
  return(Ribo)
  
}

get_high_low_transcripts <- function(key, species, set, file_prefix = NA,
                                     value = "ribo", return_orthologs = FALSE) {
  # set options: high, low, mid, all
  # value options: TE, ribo, rna
  if (is.na(file_prefix)) {file_prefix <- key}
  
  ribo <- load_ribo(key, mode="all")
  
  if (set == "all") {
    txs <- ribo$tx_id
  } else if (value %in% c("TE", "te")) {
    txs <- ribo$tx_id[ribo$te_group == set]
  } else if (value %in% c("Ribo", "ribo")) {
    txs <- ribo$tx_id[ribo$ribo_group == set]
  } else if (value %in% c("RNA", "rna")) {
    txs <- ribo$tx_id[ribo$rna_group == set]
  }
  
  check_species <- ribo_df$Species[which(ribo_df$prefix == file_prefix)]
  
  if (check_species == species) {
    return(txs)
  } else {
    orthos <- load_ortholog_pairings(species, check_species)
    orthos <- orthos[orthos$ref_id %in% txs,]
    orthos <- orthos[!duplicated(orthos$q_gene),]
    orthos <- orthos[!duplicated(orthos$ref_gene),]
    pred_tx <- unique(orthos$q_id[orthos$ref_id %in% txs])
    
    if (return_orthologs) {
      return(orthos)
    } else {
      return(pred_tx)
    }
  }
}

# Orthofinder -------------
convert_orthofinder_to_pairings <- function(query_species, reference_species, 
                                            in_dir = "data/orthofinder_v2/",
                                            out_dir = "data/orthofinder_v2/orthopairs/",
                                            char_swap = FALSE) {
  
  ### The default Orthofinder output is difficult to parse, so this reorganizes it to ortholog pairs
  
  ### Default OrthoFinder output
  #    orthogroup                                            ref_id                         q_id
  # 1  OG0000000 AT3G09040.1, AT3G09040.4, AT3G09040.3, AT3G09040.2                     KRH23742
  # 2  OG0000000                                        AT3G15130.1           KRH52647, KRH61989
  # 3  OG0000000                                        AT3G47840.1 KRG99523, KRH66091, KRH66090
  # 4  OG0000000                                        AT5G50390.1 KRH01185, KRH40085, KRH43610
  # 5  OG0000000                                        AT2G37310.1                     KRH19772
  
  ### Converts to this format
  #         ref_id     q_id         Note that a gene can appear multiple times
  # 1  AT3G09040.1 KRH23742           for both the reference and query genes
  # 2  AT3G09040.4 KRH23742
  # 3  AT3G09040.3 KRH23742
  # 4  AT3G09040.2 KRH23742
  # 5  AT3G15130.1 KRH52647
  # 6  AT3G15130.1 KRH61989
  # 7  AT3G47840.1 KRG99523
  # 8  AT3G47840.1 KRH66091
  # 9  AT3G47840.1 KRH66090
  # 10 AT5G50390.1 KRH01185
  # 11 AT5G50390.1 KRH40085
  # 12 AT5G50390.1 KRH43610
  # 13 AT2G37310.1 KRH19772
  
  lc_species <- tolower(gsub(" ", "_", query_species))
  lc_ref_species <- tolower(gsub(" ", "_", reference_species))
  
  ### Dataframe with nicknames of accepted species (those with Ribo-seq data)
  accepted <- data.frame(lc_species=c("arabidopsis_thaliana", "zea_mays",
                                      "solanum_lycopersicum", "oryza_sativa"),
                         name=c("arabidopsis", "maize", "tomato", "rice"))
  
  ### Define output file so we can check if it exists
  ref_name <- accepted[accepted$lc_species == lc_ref_species,]$name
  out_file <- paste0(out_dir, sprintf("vs_%s/%s_ortho_pairs_with_%s.tsv",
                                      ref_name, lc_species, ref_name))
  
  message("Generating ortholog pairs for ", query_species, " vs. ", reference_species)
  ### Load OrthoFinder data for orthologs between two species
  in_file <- paste0(in_dir, sprintf("%s/%s__v__%s.tsv", ref_name, lc_ref_species, lc_species))
  ortho <- read.table(file=in_file, sep="\t", header=TRUE)
  colnames(ortho) <- c("orthogroup", "ref_id", "q_id")
  
  ### Splits the comma-separated values into separate rows (so much faster than previous method)
  ortho_pairs <- separate_rows(separate_rows(ortho, ref_id, sep=","), q_id, sep=",")
  ortho_pairs <- as.data.frame(ortho_pairs[,2:3])
  ortho_pairs$ref_id <- trimws(ortho_pairs$ref_id)
  ortho_pairs$q_id <- trimws(ortho_pairs$q_id)
  
  ### Orthofinder doesn't allow ":" in gene names, so it changes them to "_"
  ### This is used to swap back to match annotations
  if (char_swap[1] != FALSE & length(char_swap) != 2) {
    stop("Invalid character swap entry. Please provide FALSE or list with length=2\n")
  } else if (char_swap[1] != FALSE & length(char_swap) == 2) {
    message('Swapping "', char_swap[1], '" with "', char_swap[2], '" in query IDs')
    ortho_pairs$q_id <- sub(char_swap[1], char_swap[2], ortho_pairs$q_id)
  }
  
  ### Save file if overwrite is TRUE or file doesn't exist
  message("Writing output file to ", out_file, "\n")
  write.table(ortho_pairs, file=out_file, sep="\t", quote=FALSE, row.names=FALSE)
  
}

load_ortholog_pairings <- function(query_species, reference_species,
                                   single_gene = FALSE, remove_na = FALSE,
                                   in_dir = "data/orthofinder_v2/orthopairs/") {
  
  ### This functions loads results generated by convert_orthofinder_to_pairings()
  
  lc_species <- tolower(gsub(" ", "_", query_species))
  lc_ref_species <- tolower(gsub(" ", "_", reference_species))
  
  ### Dataframe with nicknames of accepted species (those with Ribo-seq data)
  accepted <- data.frame(lc_species=c("arabidopsis_thaliana", "zea_mays",
                                      "solanum_lycopersicum", "oryza_sativa"),
                         name=c("arabidopsis", "maize", "tomato", "rice"))
  
  ### Set input file path
  ref_name <- accepted[accepted$lc_species == lc_ref_species,]$name
  in_file <- paste0(in_dir, sprintf("vs_%s/%s_ortho_pairs_with_%s.tsv", ref_name, lc_species, ref_name))
  
  ### Check that file exists and return ortholog pair dataframe
  message("Loading data from ", in_file)
  ortho_pairs <- read.table(file = in_file, sep = "\t", header = TRUE)
  if (query_species == "Ambrosia artemisiifolia") {  # OrthoFinder converts : to _, so change back
    ortho_pairs$q_id <- gsub("_", ":", ortho_pairs$q_id)
  } else if (reference_species == "Ambrosia artemisiifolia") {
    ortho_pairs$ref_id <- gsub("_", ":", ortho_pairs$ref_id)
  } 
  
  qtx_df <- load_tx_df(query_species)
  rtx_df <- load_tx_df(reference_species)
  
  ortho_pairs$ref_gene <- rtx_df$gene_id[match(ortho_pairs$ref_id, rtx_df$tx_name)]
  ortho_pairs$q_gene <- qtx_df$gene_id[match(ortho_pairs$q_id, qtx_df$tx_name)]
  
  ortho_pairs$merge <- paste0(ortho_pairs$q_id, "_", ortho_pairs$ref_id)
  dmnd <- load_diamond_results(query_species, reference_species)
  dmnd$merge <- paste0(dmnd$q_id, "_", dmnd$r_id)
  ortho_pairs$pident <- dmnd$pident[match(ortho_pairs$merge, dmnd$merge)]
  
  ortho_pairs <- ortho_pairs[order(ortho_pairs$q_id, -ortho_pairs$pident),]
  
  if (single_gene) {
    ortho_pairs <- ortho_pairs[!duplicated(ortho_pairs$q_id),]
  }
  
  return(ortho_pairs)
  
}

load_diamond_results <- function(query_species, reference_species,
                                 in_dir = "data/diamond/") {
  
  lc_species <- tolower(gsub(" ", "_", query_species))
  lc_ref_species <- tolower(gsub(" ", "_", reference_species))
  
  in_file <- paste0(in_dir, lc_ref_species, "/", lc_ref_species, "_v_", lc_species, ".tsv")
  dmnd <- read.table(in_file)
  colnames(dmnd) <- c("q_id", "r_id", "pident", "length", "mismatch", "gapopen",
                      "qstart", "qend", "rstart", "rend", "evalue", "bitscore")
  
  qtx_df <- load_tx_df(query_species)
  rtx_df <- load_tx_df(reference_species)
  dmnd$ref_gene <- rtx_df$gene_id[match(dmnd$r_id, rtx_df$tx_name)]
  dmnd$q_gene <- qtx_df$gene_id[match(dmnd$q_id, qtx_df$tx_name)]
  
  return(dmnd)
}
# tRNA ------------------
tRNAscan_cleanup <- function(species,
                             rare_anticod_filter = TRUE, outlier_filter = TRUE,
                             sijs = c(0, 0.41, 0.28, 0.9999, 0.68)) {
  circ_seqs <- c("chrM","MT","MtDNA","mit","Mito","mitochondrion",
                 "dmel_mitochondrion_genome","Pltd","ChrC","Pt","chloroplast",
                 "Chloro","2micron","2-micron","2uM",
                 "Mt", "NC_001879.2", "NC_006581.1","ChrM","mitochondrion_genome")
  # rare_cods <- c("GGC", "ACC", "GGG", "GGT", "GAC", "AAA", "ATT", "ATC", "ATG",
  #                "GGA", "GCG", "GAG", "GAT", "ATA", "ACA")
  rare_cods <- c("AAA", "ATA", "ACA", "ATG", "ATT", "ACT", "ATC")
  
  lc_species <- tolower(gsub(" ", "_", species))
  in_file <- sprintf("data/sequences/tRNA/%s_tRNAscan_out.tsv", lc_species)
  
  message("Processing tRNAscan-SE output from ", lc_species)
  tr <- load_trna_counts(lc_species, counts = "raw")
  # tr <- read.table(in_file, sep = "\t", quote = "", fill = NA, row.names = NULL, skip = 3)
  # colnames(tr) <- c("Chr", "Number", "Begin", "End", "aa", "anticod", "Int_Begin", "Int_End", "Score", "Note")
  # tr$Chr <- trimws(tr$Chr)
  message("Initial count: ", nrow(tr))
  
  tr2 <- tr[!tr$Chr %in% circ_seqs,]
  message("Mito/Chloro filtered: ", nrow(tr) - nrow(tr2))
  
  max <- tr2[order(-tr2$Score),][!duplicated(tr2[order(-tr2$Score),]$anticod),]  # get most common codon for each amino acid
  max$limit <- max$Score * 0.7
  max$limit[max$limit < 50] <- 50
  tr2$limit <- max$limit[match(tr2$anticod, max$anticod)]
  
  tr3 <- tr2[tr2$Note != "pseudo" &
               tr2$Score >= tr2$limit,]
  message("Score/pseudo filtered: ", nrow(tr2) - nrow(tr3))
  
  tr4 <- tr3[!tr3$aa %in% c("iMet", "Undet", "Sup") &
               !tr3$anticod %in% c("NNN", "TCA", "CTA", "TTA"),]
  message("iMet/Stop/NNN filtered: ", nrow(tr3) - nrow(tr4))
  
  if (rare_anticod_filter) {
    tr5 <- tr4[!tr4$anticod %in% rare_cods,]
    message("Bad anticodon filtered: ", nrow(tr4) - nrow(tr5))
  } else {
    tr5 <- tr4
  }
  
  tr5$repeats <- find_repeated_tRNAs(tr5$anticod, tr5$Begin)

  tr6 <- tr5[tr5$repeats < 5,]
  message("Repeat filter removed: ", nrow(tr5) - nrow(tr6))
  
  # modifications for inidividual species with outliers
  # if (species == "Torreya grandis") {
  #   # Targets : Ala-AGC : filter down extraordinarily high number
  #   n <- nrow(tr6)
  #   tr6 <- tr6[!(tr6$anticod == "AGC" & tr6$Score < 60),]
  #   tr6 <- tr6[!(tr6$anticod == "CAT" & tr6$Score < get_dip_values(tr6$Score[tr6$anticod == "CAT"])),]
  #   message(species, " manual filter removed: ", n - nrow(tr6))
  # } else if (species == "Zea mays") {
  #   # filter down outliers with bimodal Score distribution
  #   n <- nrow(tr6)
  #   tr6 <- tr6[!(tr6$aa == "Lys" & tr6$Score < get_dip_values(tr6$Score[tr6$aa == "Lys"])),]
  #   tr6 <- tr6[!(tr6$aa == "Asp" & tr6$Score < get_dip_values(tr6$Score[tr6$aa == "Asp"])[2]),]
  #   tr6 <- tr6[!(tr6$aa == "Met" & tr6$Score < get_dip_values(tr6$Score[tr6$aa == "Met"])),]
  #   message(species, " manual filter removed: ", n - nrow(tr6))
  # } else if (species == "Adiantum capillus-veneris") {
  #   # Targets : CAT-Met, TGC-Ala, GTC-Asp, GTT-Asn
  #   n <- nrow(tr6)
  #   tr6 <- tr6[tr6$repeats == 1,]
  #   tr6 <- tr6[!(tr6$anticod == "CAT" & tr6$Score < get_dip_values(tr6$Score[tr6$anticod == "CAT"])),]
  #   tr6 <- tr6[!(tr6$anticod == "TGC" & tr6$Score < get_dip_values(tr6$Score[tr6$anticod == "TGC"])),]
  #   message(species, " manual filter removed: ", n - nrow(tr6))
  # } else if (species == "Wolffia australiana") {
  #   # Targets : CAT-Met
  #   n <- nrow(tr6)
  #   tr6 <- tr6[!(tr6$anticod == "CAT" & tr6$Score < get_dip_values(tr6$Score[tr6$anticod == "CAT"])),]
  #   message(species, " manual filter removed: ", n - nrow(tr6))
  # } else if (species == "Thuja plicata") {
  #   # Targets : Val, Asp-GTC
  #   n <- nrow(tr6)
  #   tr6 <- tr6[!(tr6$aa == "Val" & tr6$Score < get_dip_values(tr6$Score[tr6$aa == "Val"])[1]),]
  #   tr6 <- tr6[!(tr6$anticod == "GTC" & tr6$Score < 70 & tr6$repeats > 1),]
  #   message(species, " manual filter removed: ", n - nrow(tr6))
  # }

  tr6$count <- 1
  tr7 <- aggregate(tr6$count, by = list(anticod = tr6$anticod), FUN = sum)
  tr7$aa <- tr6$aa[match(tr7$anticod, tr6$anticod)]
  
  if (outlier_filter) {
    # Remove Reduce outliers
    outs <- c()
    tr12 <- tr7
    grubbs <- grubbs.test(tr12$x)
    if_outs <- FALSE
    sd <- sd(tr12$x)
    max_lim <- mean(tr12$x[tr12$x != max(tr12$x)]) + 2*sd
    
    while (any(tr12$x > max_lim)) {
      if_outs <- TRUE
      bad_ant <- tr12$anticod[tr12$x > max_lim & !tr12$anticod %in% outs]
      outs <- c(outs, bad_ant)
      tr12$x[tr12$anticod %in% outs] <- max(tr12$x[!tr12$anticod %in% outs])
      sd <- sd(tr12$x)
      max_lim <- mean(tr12$x[tr12$x != max(tr12$x)]) + 2*sd
      #grubbs <- grubbs.test(tr12$x[!tr12$anticod %in% outs])
    }
    # while (grubbs$p.value <= 0.05 & grepl("highest", grubbs$alternative)) {
    #   if_outs <- TRUE
    #   bad_ant <- tr12$anticod[tr12$x == max(tr12$x) & !tr12$anticod %in% outs]
    #   outs <- c(outs, bad_ant)
    #   tr12$x[tr12$x == max(tr12$x)] <- max(tr12$x[tr12$x != max(tr12$x)])
    #   grubbs <- grubbs.test(tr12$x[!tr12$anticod %in% outs])
    # }
    # 
    if (if_outs) message("Anticodon outliers reduced to ",
                         max(tr12$x), ": ", paste0(outs, sep = " "))
  } else {
    tr12 <- tr7
  }
  
  message("Final count: ", nrow(tr6), "\n")

  anticods <- unique(ant_list)
  tr11 <- data.frame(anticod = anticods, count = NA)
  tr11$count <- tr7$x[match(tr11$anticod, tr7$anticod)]
  tr11$count[is.na(tr11$count)] <- 0
  tr11$aa <- CodAnt$aa[match(tr11$anticod, CodAnt$anticodon)]
  tr11$aaa <- CodAnt$aaa[match(tr11$anticod, CodAnt$anticodon)]
  tr11$per1000 <- tr11$count / sum(tr11$count) * 1000
  tr11 <- tr11[order(tr11$aaa),]
  tr11 <- tr11[,c(1,3,4,2,5)]
  
  spenalty <- sijs
  wobs <- c("WC", "Sgu", "Sic", "Sia", "Sug")
  names(spenalty) <- wobs
  
  tr8 <- data.frame(amino_acid = aaa_list, anticod = ant_list, codon = cod_list)
  tr8$wobble <- paste0(substr(tr8$anticod, 1, 1), substr(tr8$codon, 3, 3))
  tr8$penalty[tr8$wobble %in% c("GC", "CG", "AT", "TA")] <- 1 - spenalty["WC"]
  tr8$penalty[tr8$wobble %in% c("GT")] <- 1 - spenalty["Sgu"]
  tr8$penalty[tr8$wobble %in% c("AC")] <- 1 - spenalty["Sic"]
  tr8$penalty[tr8$wobble %in% c("AA")] <- 1 - spenalty["Sia"]
  tr8$penalty[tr8$wobble %in% c("TG")] <- 1 - spenalty["Sug"]
  
  tr8$abund <- tr7$x[match(tr8$anticod, tr7$anticod)]
  tr8$abund2 <- tr12$x[match(tr8$anticod, tr12$anticod)]  # outliers reweighted
  tr8$abund[is.na(tr8$abund)] <- 0
  tr8$abund2[is.na(tr8$abund2)] <- 0
  tr8$Wabund <- tr8$abund2 * tr8$penalty
  
  tr9 <- aggregate(tr8$abund, by=list(codon=tr8$codon), FUN=sum)
  colnames(tr9) <- c("codon", "count")
  tr9$aa <- CodAA$aa[match(tr9$codon, CodAA$codon)]
  tr9$aaa <- CodAA$aaa[match(tr9$codon, CodAA$codon)]
  tr9 <- tr9[,c(1, 3, 4, 2)]
  tr9 <- tr9[match(cod_order[!cod_order %in% c("TAG", "TGA", "TAA")], tr9$codon),]
  
  tr10 <- aggregate(tr8$Wabund, by=list(codon=tr8$codon), FUN=sum)
  colnames(tr10) <- c("codon", "W")
  tr10$relW <- tr10$W / max(tr10$W)
  tr10$aa <- CodAA$aa[match(tr10$codon, CodAA$codon)]
  tr10$aaa <- CodAA$aaa[match(tr10$codon, CodAA$codon)]
  tr10 <- tr10[,c(1, 4, 5, 2, 3)]
  tr10 <- tr10[match(cod_order[!cod_order %in% c("TAG", "TGA", "TAA")], tr10$codon),]
  
  # # Remove Reduce outliers
  # outs <- c()
  # grubbs <- grubbs.test(tr10$W)
  # while (grubbs$p.value <= 0.05 & grepl("highest", grubbs$alternative)) {
  #   outs <- unique(c(outs, tr10$codon[tr10$W == max(tr10$W)]))
  #   tr10$W[tr10$W == max(tr10$W)] <- max(tr10$W[tr10$W != max(tr10$W)])
  #   grubbs <- grubbs.test(tr10$W[!tr10$codon %in% outs])
  #   
  #   message("Yes")
  # }
  
  #while (grubbs.test(tr10$relW)$p.value <= 0.05) {
  outs_temp <- tr10[!tr10$codon %in% outs,]
  
  max(tr7$x[tr7$x != max(tr7$x)])
  #}
  
  out_file1 <- sprintf("data/sequences/tRNA/%s_tRNAscan_clean.tsv", lc_species)
  out_file2 <- sprintf("data/sequences/tRNA/%s_anticodon_counts.tsv", lc_species)
  out_file3 <- sprintf("data/sequences/tRNA/%s_unweighted_codon_counts.tsv", lc_species)
  out_file4 <- sprintf("data/sequences/tRNA/%s_weighted_codon_counts.tsv", lc_species)
  
  write.table(tr6, file = out_file1, sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(tr11, file = out_file2, sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(tr9, file = out_file3, sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(tr10, file = out_file4, sep = "\t", quote = FALSE, row.names = FALSE)
  
}

find_repeated_tRNAs <- function(anticods, begins) {
  n <- 10000
  df <- data.frame(anticod = anticods, begin = begins)
  
  repeats <- sapply(1:nrow(df),
                    function (x) sum(between(df$begin, df$begin[x] - 10000,
                                             df$begin[x] + 10000) & 
                                       df$anticod == df$anticod[x]))
  
  return(repeats)
}

load_trna_counts <- function(species, counts = "anticodon",
                             in_dir = "data/sequences/tRNA/") {
  lc_species <- tolower(gsub(" ", "_", species))
  
  if (counts %in% c("anticodon", "anticod")) {
    in_file <- sprintf("%s%s_anticodon_counts.tsv", in_dir, lc_species)
    return(read.table(in_file, sep = "\t", quote = "", row.names = NULL, header = T))
    
  } else if (counts %in% c("tRNA")) {
    in_file <- sprintf("%s%s_tRNAscan_clean.tsv", in_dir, lc_species)
    return(read.table(in_file, sep = "\t", quote = "", row.names = NULL, header = T))
    
  } else if (counts %in% c("raw", "tRNAscan")) {
    in_file <- sprintf("%s%s_tRNAscan_out.tsv", in_dir, lc_species)
    df <- read.table(in_file, sep = "\t", quote = "", fill = NA, row.names = NULL, skip = 3)
    colnames(df) <- c("Chr", "Number", "Begin", "End", "aa", "anticod",
                      "Int_Begin", "Int_End", "Score", "Note")
    df$Chr <- trimws(df$Chr)
    return(df)
    
  } else if (counts %in% c("unweighted", "codon", "cod")) {
    in_file <- sprintf("%s%s_unweighted_codon_counts.tsv", in_dir, lc_species)
    return(read.table(in_file, sep = "\t", quote = "", row.names = NULL, header = T))
    
  } else if (counts %in% c("weighted", "W", "Wcodon", "Wcod")) {
    in_file <- sprintf("%s%s_weighted_codon_counts.tsv", in_dir, lc_species)
    return(read.table(in_file, sep = "\t", quote = "", row.names = NULL, header = T))
    
  } else if (counts %in% c("tAI", "tx")) {
    in_file <- sprintf("%s%s_tAI_bytx.csv", in_dir, lc_species)
    return(read.csv(in_file, row.names = NULL, header = T))
    
  }
}

calculate_tAI <- function(seqs, species,
                          trim_start_stop = TRUE, trim_MW = FALSE) {
  
  taiW <- load_trna_counts(species, counts = "weighted")
  
  seqs <- DNAStringSet(gsub("U", "T", seqs))
  if (trim_start_stop) {
    seqs <- DNAStringSet(substr(as.character(seqs), 4, nchar(seqs)-3))
  }

  seqs2 <- t(codon_table(seqs))
  colnames(seqs2) <- names(seqs)
  seqs2 <- seqs2[!rownames(seqs2) %in% c("TGA", "TAG", "TAA"),]  # remove stop codons
  
  if (trim_MW) seqs2 <- seqs2[!rownames(seqs2) %in% c("ATG", "TGG"),]  # remove stop codons
  
  tai_calc <- function(x) {
    exp(mean(log(rep(taiW$relW[match(rownames(seqs2), taiW$codon)], times=x))))  # geometric mean
  }
  
  tais <- sapply(as.data.frame(seqs2), tai_calc)
  
  return(tais)
}

write_tAIs <- function(species, trim_start_stop = TRUE,
                       out_dir = "data/sequences/tRNA/") {
  
  message("Writing tAI values for ", species)
  message("Loading CDS and calculating tAI ... ", appendLF = F)
  lc_species <- tolower(gsub(" ", "_", species))
  
  taiW <- load_trna_counts(species, counts = "weighted")
  
  seqs <- load_fasta(species, seq_type = "cds")
  seqs <- DNAStringSet(gsub("U", "T", seqs))
  
  # codon frqs for all transcripts
  tais <- calculate_tAI(seqs, species, trim_start_stop = trim_start_stop)
  tai_df <- data.frame(tx_id = names(tais), tAI = tais, row.names = NULL)
  out_file <- paste0(out_dir, lc_species, "_tAI_bytx.csv")
  write.csv(tai_df, file = out_file, row.names = F)
  message("Done")
}

load_tAI <- function(species)

# simple functions --------------------
calculate_GC3 <- function(seq) {
  "Returns GC3 for an input CDS"
  return(sum(alphabetFrequency(DNAString(unlist(lapply(as.character(seq),
        function(x) paste(strsplit(x, "")[[1]][seq(3, by = 3,
          length(strsplit(x, "")[[1]]))], collapse="")))), as.prob=T)[c("G", "C")]))
}

simplify_seq <- function(seq) {
  "Trim white space and line numbers from a sequence"
  return(toupper(gsub("[0-9]+", "", gsub("\n", "", gsub(" ", "", seq)))))
}

get_dip_values <- function(x) {
  
  "
  Outputs the value of the minima between modes of a 
  multimodal distribution
  "
  
  density_obj <- density(x)
  dy <- diff(density_obj$y)
  sign_dy <- sign(dy)
  sign_change <- diff(sign_dy)
  maxima <- which(sign_change == -2) + 1
  minima <- which(sign_change == 2) + 1
  
  if(length(maxima) != 2) {
    warning("Data may not be bimodal")
  }
  
  return(density_obj$x[minima])
}


generate_all_seqs <- function(seq_list) {
  
  "
  Takes a degenerate sequence (using IUPAC code) and creates a list of all
  possible nondegenerate sequences
  R = A/G, Y = C/T, S = G/C, W = A/T, K = G/T, M = A/C
  B = C/G/T, D = A/G/T, H = A/C/T, V = A/C/G,
  N = A/T/G/C
  "
  
  iupac <- data.frame(code = names(IUPAC_CODE_MAP), base= IUPAC_CODE_MAP)
  
  all_seqs <- c()
  for (seq in seq_list) {
    seq_df <- tibble(seq) %>%
      separate_rows(seq, sep = '(?<=.)(?=.)') %>%
      left_join(iupac, by = c("seq" = "code")) %>%
      pull(base) %>%
      str_split("") %>%
      expand.grid(stringsAsFactors = FALSE)
    seqs <- apply(seq_df, 1, paste, collapse = "")
    all_seqs <- append(all_seqs, seqs)
  }
  
  return(all_seqs)
}

print_NovoPro_table <- function(key, species) {
  
  "
  Prints a codon table in the format used by the NovoPro codon optimization tool
  using High TE codon frequencies
  https://www.novoprolabs.com/tools/codon-optimization
  "
  
  ribo <- load_ribo(key)
  
  set <- "high"
  value <- "TE"
  
  cdss <- load_fasta(species, seq_type = "cds")
  hi_te <- get_high_low_transcripts(key, species, set = set, value = value)
  hi_cod <- get_codon_frq_from_cds(cdss[names(cdss) %in% hi_te])
  hi_cod$codon2 <- gsub("T", "U", hi_cod$codon)
  hi_cod$per1000R <- round(hi_cod$per1000, 2)
  message(paste0(hi_cod$codon2, " ", hi_cod$per1000R, "( ", hi_cod$count, ")", collapse = "  "))
}


# Figures ----------------------------------
plot_hilo_kz <- function(key, species) {
  
  "
  Generate sequence logos around the CDS start codon of High TE and Low TE genes
  "
  
  up <- 6
  down <- 30
  
  utr5 <- load_fasta(species, seq_type = "5utr")
  cds <- load_fasta(species, seq_type = "cds")
  cds <- cds[nchar(cds) > down]  # only use CDS that are long enough
  cds <- cds[substr(cds, 1, 3) == "AUG"]  # only use CDS that start with AUG
  utr5 <- utr5[names(utr5) %in% names(cds)]
  utr5 <- utr5[nchar(utr5) > up]  # only use 5'UTR that are long enough
  
  cds <- cds[names(cds) %in% names(utr5)][names(utr5)]
  seqs <- RNAStringSet(paste0(substr(utr5, nchar(utr5)-up+1, nchar(utr5)),
                              substr(cds, 1, down)))
  names(seqs) <- names(utr5)
  seqs <- seqs[nchar(seqs) == (up+down)]
  
  hi_genes <- get_high_low_transcripts(key, species, set = "high", value = "TE")
  lo_genes <- get_high_low_transcripts(key, species, set = "low", value = "TE")
  hi_seqs <- seqs[names(seqs) %in% hi_genes]
  lo_seqs <- seqs[names(seqs) %in% lo_genes]
  
  p1 <- ggseqlogo(as.character(hi_seqs), method = "b", seq_type = "rna") +
    scale_y_continuous(limits = c(0, 0.65), breaks = seq(0, 0.6, by = 0.2),
                       expand = expansion(mult = c(0, 0.1)))+
    scale_x_continuous(breaks = seq(1,up+down, by = 3),
                       labels = c(seq(-up, -1, by = 3), seq(1, down, by = 3)),
                       expand = expansion(mult = c(0, 0))) +
    theme(axis.title.y = element_text(size = 11),
          axis.title.x = element_blank(),
          axis.text = element_text(color = "black", size = 10),
          axis.ticks = element_line(color = "black", linewidth = 0.5),
          axis.line = element_line(color = "black", linewidth = 0.3))
  
  p2 <- ggseqlogo(as.character(lo_seqs), method = "b", seq_type = "rna") +
    scale_y_continuous(limits = c(0, 0.65), breaks = seq(0, 0.6, by = 0.2),
                       expand = expansion(mult = c(0, 0.1)))+
    scale_x_continuous(breaks = seq(1,up+down, by = 3),
                       labels = c(seq(-up, -1, by = 3), seq(1, down, by = 3)),
                       expand = expansion(mult = c(0, 0))) +
    theme(axis.title.y = element_text(size = 11),
          axis.title.x = element_blank(),
          axis.text = element_text(color = "black", size = 10),
          axis.ticks = element_line(color = "black", linewidth = 0.5),
          axis.line = element_line(color = "black", linewidth = 0.3))
  
  return(p2 | p1)
}

plot_codon_preference <- function(key, species, value = "TE") {
  
  "
  Plot difference in codon frequencies between High TE and Low TE genes
  "
  
  cdss <- load_fasta(species, seq_type = "cds")
  cdss <- DNAStringSet(gsub("U", "T", cdss))
  
  suppressMessages({
    hi_te <- get_high_low_transcripts(key, species, set = "high", value = value)
    lo_te <- get_high_low_transcripts(key, species, set = "low", value = value)
    all_te <- get_high_low_transcripts(key, species, set = "all", value = value)
  })
  
  hi_cod <- get_codon_frq_from_cds(cdss[names(cdss) %in% hi_te], trim_start_stop = T)
  lo_cod <- get_codon_frq_from_cds(cdss[names(cdss) %in% lo_te], trim_start_stop = T)
  all_cod <- get_codon_frq_from_cds(cdss[names(cdss) %in% all_te], trim_start_stop = T)
  
  comp_cod <- hi_cod
  colnames(comp_cod) <- c("codon", "aa", "aaa", "hi_count", "hi_1000", "hi_syn")
  comp_cod$lo_1000 <- lo_cod$per1000
  comp_cod$hilo_1000 <- comp_cod$hi_1000 - comp_cod$lo_1000
  comp_cod$hilo_rat <- comp_cod$hi_1000 / comp_cod$lo_1000
  
  comp_cod$codon <- gsub("T", "U", comp_cod$codon)
  cod_order2 <- gsub("T", "U", cod_order)
  comp_cod$codon <- factor(comp_cod$codon, levels=cod_order2)
  comp_cod$aaa <- factor(comp_cod$aaa, levels=aa_order)
  comp_cod <- comp_cod[comp_cod$aaa != "End",]
  
  p_cod <- ggplot(comp_cod, aes(x = codon, y = hilo_rat, label=codon)) + 
    geom_hline(yintercept = 1, linewidth = 0.2, linetype = "dashed") +
    geom_bar(stat="identity", aes(fill = aaa), position = "dodge") +
    scale_fill_manual(breaks = aa_order,
                      values = sample(rainbow_hcl(20))) +
    facet_grid(~aaa, space = "free_x", scales = "free_x", switch = "x") +
    scale_y_continuous(limits = c(0, 4.9), expand = c(0,0)) +
    theme_bw() + 
    theme(panel.grid.major.y = element_blank(),
          panel.grid.minor.y = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.minor.x = element_blank(),
          text = element_text(size = 11),
          axis.title.x = element_blank(),
          axis.text.x = element_text(size = 8, color = "black",
                                     angle = 90, vjust = 0.5, hjust = 1),
          axis.text.y=element_text(size = 8, color = "black"),
          legend.position = "none",
          strip.placement = "outside",
          strip.background = element_blank(),
          panel.spacing = unit(0,"cm"),
          panel.border = element_rect(colour = "grey70", fill = NA,
                                      linewidth = 0.2),
          strip.text.x.bottom = element_text(angle = 90))
  
  return(p_cod)
}

plot_GC3_v_TE_violin <- function(key, species,
                                 value = "TE", nucs = c("G", "C")) {
  
  "
  Analyze and plot GC3 of High TE and Low TE genes, either directly from
  Ribo-seq/RNA-seq, or predicted from orthologs 
  "
  
  suppressMessages({  # get low and high TE transcripts lists
    all_tx <- get_high_low_transcripts(key, species, set = "all", value = value)
    lo_tx <- get_high_low_transcripts(key, species, set = "low", value = value)
    hi_tx <- get_high_low_transcripts(key, species, set = "high", value = value)
  })
  
  ribo <- load_deep_ribo(key)
  
  cds3 <- get_split_cds_nt_frqs(species)$all$p3  # load GC3 content of transcripts
  cds3$sum <- rowSums(cds3[,nucs, drop = F])
  
  df <- data.frame(tx_id = c(all_tx, all_tx, lo_tx, hi_tx),  # create dataframe for plotting
                   te_group = c(rep("all", times = length(all_tx)),
                                rep("all2", times = length(all_tx)),
                                rep("low", times = length(lo_tx)),
                                rep("high", times = length(hi_tx))))
  
  df$cds3 <- cds3$sum[match(df$tx_id, rownames(cds3))]
  df$tpm_rna <- ribo$tpm_rna[match(df$tx_id, ribo$tx_id)]
  df$log2rna <- log2(df$tpm_rna / min(df$tpm_rna))
  df$tpm_rna[df$te_group == "all"] <- 1
  df$log2rna[df$te_group == "all"] <- 1

  # Plot violin plot with internal boxplot
  p_c3_vi <- ggplot(df[df$te_group %in% c("all", "low", "high"),], aes(x = te_group, y = cds3, fill = te_group)) +
    geom_hline(yintercept = 0.25*length(nucs), linetype = "dashed", color = "black") +
    geom_violin(trim = T, scale = "width", width = 0.8) +
    geom_boxplot(width = 0.15, fill = "white") +
    ggtitle(species) +
    scale_x_discrete(limits = c("all", "low", "high"),
                     labels = c("All", paste0("Low ", value), paste0("High ", value))) +
    scale_fill_manual(values = c("#a8a8a8", "#eb9834", "#5fb3e3")) +
    ylab("CDS GC3 content") +
    theme_bw() +
    theme(legend.position="none",
          panel.grid = element_blank(),
          axis.title.x = element_blank(),
          text = element_text(size = 11),
          axis.text.y = element_text(size = 10, color = "black"),
          axis.text.x = element_text(size = 10,face = "bold", color = "black",
                                     angle = 90, hjust = 1))
  p_c3_vi
  
  # statistics
  data <- list(all_med = median(df$cds3[df$te_group == "all"]),
               hi_med = median(df$cds3[df$te_group == "high"]),
               lo_med = median(df$cds3[df$te_group == "low"]),
               diff = median(df$cds3[df$te_group == "high"]) -
                 median(df$cds3[df$te_group == "low"]),
               ttest_p = t.test(df$cds3[df$te_group == "high"],
                                df$cds3[df$te_group == "low"])$p.value,
               wilcox_p = wilcox.test(df$cds3[df$te_group == "high"],
                                      df$cds3[df$te_group == "low"])$p.value)
  
  mes_string <- paste0("%s %s results:\n",
                       "Medians:\nAll: %.2f\tLow TE: %.2f\tHigh TE: %.2f\n",
                       "t-test results:\nHigh vs. Low: \t%.4g\n",
                       "Wilcoxon results:\nHigh vs. Low: \t%.4g\n")
  message(sprintf(mes_string, species, key, data$all_med*100,
                  data$lo_med*100, data$hi_med*100, data$ttest_p, data$wilcox_p))
  return(list(plot = p_c3_vi, data = data))
}

plot_DLA_results <- function(file, assay, label = "", DLA_only = FALSE) {
  
  "
  Used to generate box plots of DLA/qPCR figures
  "
  
  df <- read.table(file, quote = "", row.names = NULL,
                   sep = "\t", header = TRUE)
  df$gc3_group <- factor(df$gc3_group, levels = c("Low", "Mid", "High"))
  
  if (assay %in% c("Nluc", "NLUC")) {
    pal <- c("#d69b1c", "#d45f11", "#cc3123")
  } else if (assay %in% c("Fluc", "FLUC")) {
    pal <- c("#39a7bd", "#4377ba", "#665ad6")
  }
  
  p1 <- ggplot(df, aes(x = gc3_group, y = rel2,
                       group = gc3_group, fill = gc3_group, color = gc3_group)) +
    geom_boxplot(alpha = 0.5, width = 0.7, lwd = 0.3) +
    geom_hline(yintercept = 1, linetype = "dashed") +
    scale_color_manual(values = pal) +
    scale_fill_manual(values = pal) +
    geom_jitter(position = position_jitter(width = 0.3, height = 0, seed = 746),
                color = "black", shape = 16, size = 1) +
    ylab("Relative activity") +
    xlab("") +
    ggtitle(label) +
    scale_y_continuous(limits = c(0, max(df$rel2)*1.2)) +
    theme_bw() + 
    theme(text = element_text(size = 10),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text.x = element_text(color = "black",
                                     angle = 90, vjust = 0.5, hjust = 1),
          axis.text.y=element_text(color = "black"),
          legend.position = "none")
  
  message(file)
  message("DLA statistics:")
  message(sprintf("Low: %0.2f\tMid: %0.2f\tHigh: %0.2f",
                  median(df$rel2[df$gc3_group == "Low"]),
                  median(df$rel2[df$gc3_group == "Mid"]),
                  median(df$rel2[df$gc3_group == "High"])))
  message(sprintf("Welch t-tests:\nLow vs. Mid:\t%.2e\nMid vs. High:\t%.2e\nLow vs. High:\t%.2e",
                  t.test(df$rel2[df$gc3_group == "Low"], df$rel2[df$gc3_group == "Mid"])$p.value,
                  t.test(df$rel2[df$gc3_group == "Mid"], df$rel2[df$gc3_group == "High"])$p.value,
                  t.test(df$rel2[df$gc3_group == "Low"], df$rel2[df$gc3_group == "High"])$p.value))
  message(sprintf("Wilcoxon rank sum tests:\nLow vs. Mid:\t%.2e\nMid vs. High:\t%.2e\nLow vs. High:\t%.2e",
                  wilcox.test(df$rel2[df$gc3_group == "Low"], df$rel2[df$gc3_group == "Mid"])$p.value,
                  wilcox.test(df$rel2[df$gc3_group == "Mid"], df$rel2[df$gc3_group == "High"])$p.value,
                  wilcox.test(df$rel2[df$gc3_group == "Low"], df$rel2[df$gc3_group == "High"])$p.value))
  
  if (!DLA_only) {
    p2 <- ggplot(df, aes(x = gc3_group, y = ddCtExp,
                         group = gc3_group, fill = gc3_group, color = gc3_group)) +
      geom_boxplot(alpha = 0.5, width = 0.7, lwd = 0.3) +
      geom_hline(yintercept = 1, linetype = "dashed") + 
      scale_color_manual(values = pal) +
      scale_fill_manual(values = pal) +
      geom_jitter(position = position_jitter(width = 0.3, height = 0, seed = 746),
                  color = "black", shape = 16, size = 1) +
      ylab("Relative expression") +
      xlab("") +
      ggtitle(label) +
      scale_y_continuous(limits = c(0, max(df$ddCtExp)*1.2)) +
      theme_bw() + 
      theme(text = element_text(size = 10),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            axis.text.x = element_text(color = "black",
                                       angle = 90, vjust = 0.5, hjust = 1),
            axis.text.y=element_text(color = "black"),
            legend.position = "none")
    
    message("\nqPCR statistics:")
    message(sprintf("Low: %0.2f\tMid: %0.2f\tHigh: %0.2f",
                    median(df$ddCtExp[df$gc3_group == "Low"]),
                    median(df$ddCtExp[df$gc3_group == "Mid"]),
                    median(df$ddCtExp[df$gc3_group == "High"])))
    message(sprintf("Welch t-tests:\nLow vs. Mid:\t%.2e\nMid vs. High:\t%.2e\nLow vs. High:\t%.2e",
                    t.test(df$ddCtExp[df$gc3_group == "Low"], df$ddCtExp[df$gc3_group == "Mid"])$p.value,
                    t.test(df$ddCtExp[df$gc3_group == "Mid"], df$ddCtExp[df$gc3_group == "High"])$p.value,
                    t.test(df$ddCtExp[df$gc3_group == "Low"], df$ddCtExp[df$gc3_group == "High"])$p.value))
    message(sprintf("Wilcoxon rank sum tests:\nLow vs. Mid:\t%.2e\nMid vs. High:\t%.2e\nLow vs. High:\t%.2e\n",
                    wilcox.test(df$ddCtExp[df$gc3_group == "Low"], df$ddCtExp[df$gc3_group == "Mid"])$p.value,
                    wilcox.test(df$ddCtExp[df$gc3_group == "Mid"], df$ddCtExp[df$gc3_group == "High"])$p.value,
                    wilcox.test(df$ddCtExp[df$gc3_group == "Low"], df$ddCtExp[df$gc3_group == "High"])$p.value))
    
    return(p1 | p2)
  }
  
  return(p1)
  
}

compare_ribo_seq <- function(key_1, key_2, species_1, species_2,
                             prefix_1 = NA, prefix_2 = NA) {
  
  "
  Compares Ribo-seq data from two species to determine correlation
  as well as how well data from one species can predict high/low TE genes 
  in another species
  "
  
  if (is.na(prefix_1)) prefix_1 <- key_1
  if (is.na(prefix_2)) prefix_2 <- key_2
  
  message("Comparing Ribo-seq data between ", key_1, " and ", key_2)
  
  Ribo_1 <- load_ribo(key_1)  # Load ribo-seq data for each species
  Ribo_2 <- load_ribo(key_2)
  
  if (species_1 == species_2) {
    lc_species_1 <- tolower(gsub(" ", "_", species_1))  # formatting the names
    lc_species_2 <- tolower(gsub(" ", "_", species_2))
    
    Ribo_1 <- Ribo_1[Ribo_1$tx_id %in% Ribo_2$tx_id,]
    Ribo_1 <- Ribo_1[order(Ribo_1$tx_id),]
    Ribo_2 <- Ribo_2[Ribo_2$tx_id %in% Ribo_1$tx_id,]
    Ribo_2 <- Ribo_2[order(Ribo_2$tx_id),]
    
    comp <- data.frame(s1_id = Ribo_1$tx_id, s2_id = Ribo_2$tx_id,
                       s1_gene = Ribo_1$gene_id, s2_gene = Ribo_2$gene_id,
                       s1_TE = Ribo_1$TE, s2_TE = Ribo_2$TE,
                       s1_ribo = Ribo_1$tpm_ribo, s2_ribo = Ribo_2$tpm_ribo,
                       s1_rna = Ribo_1$tpm_rna, s2_rna = Ribo_2$tpm_rna)
    comp$s1_logTE <- log2(comp$s1_TE)
    comp$s2_logTE <- log2(comp$s2_TE)
    comp$s1_logribo <- log2(comp$s1_ribo)
    comp$s2_logribo <- log2(comp$s2_ribo)
    comp$s1_logrna <- log2(comp$s1_rna)
    comp$s2_logrna <- log2(comp$s2_rna)
    
  } else {
    
    lc_species_1 <- tolower(gsub(" ", "_", species_1))  # formatting the names
    lc_species_2 <- tolower(gsub(" ", "_", species_2))
    
    comp <- load_ortholog_pairings(lc_species_1, lc_species_2)  # load orthologs 
    colnames(comp) <- c("s2_id", "s1_id", "s2_gene", "s1_gene")
    
    
    ### Only use genes with TE data from both species
    comp <- comp[comp$s1_id %in% Ribo_1$tx_id & comp$s2_id %in% Ribo_2$tx_id,]
    comp <- comp[!(duplicated(comp$s1_id)), ]  # only one ortholog per transcript
    comp <- comp[!(duplicated(comp$s2_id)), ]
    
    # Get data values for each values
    comp$s1_TE <- Ribo_1$TE[match(comp$s1_id, Ribo_1$tx_id)]
    comp$s2_TE <- Ribo_2$TE[match(comp$s2_id, Ribo_2$tx_id)]
    comp$s1_logTE <- log2(comp$s1_TE)
    comp$s2_logTE <- log2(comp$s2_TE)
    comp$s1_ribo <- Ribo_1$tpm_ribo[match(comp$s1_id, Ribo_1$tx_id)]
    comp$s2_ribo <- Ribo_2$tpm_ribo[match(comp$s2_id, Ribo_2$tx_id)]
    comp$s1_logribo <- log2(comp$s1_ribo)
    comp$s2_logribo <- log2(comp$s2_ribo)
    comp$s1_rna <- Ribo_1$tpm_rna[match(comp$s1_id, Ribo_1$tx_id)]
    comp$s2_rna <- Ribo_2$tpm_rna[match(comp$s2_id, Ribo_2$tx_id)]
    comp$s1_logrna <- log2(comp$s1_rna)
    comp$s2_logrna <- log2(comp$s2_rna)
    
    comp$s1_te_group <- Ribo_1$te_group[match(comp$s1_id, Ribo_1$tx_id)]
    comp$s2_te_group <- Ribo_2$te_group[match(comp$s2_id, Ribo_2$tx_id)]
    comp$s1_ribo_group <- Ribo_1$ribo_group[match(comp$s1_id, Ribo_1$tx_id)]
    comp$s2_ribo_group <- Ribo_2$ribo_group[match(comp$s2_id, Ribo_2$tx_id)]
    comp$s1_rna_group <- Ribo_1$rna_group[match(comp$s1_id, Ribo_1$tx_id)]
    comp$s2_rna_group <- Ribo_2$rna_group[match(comp$s2_id, Ribo_2$tx_id)]
  }
  
  ### Plotting the correlation between the two species TE
  p1 <- ggscatter(comp, x = "s1_TE", y = "s2_TE", add = "reg.line",
                  add.params = list(color = "red"), shape = 1) +
          stat_cor(method = "spearman") +
          xlab(paste0(key_1, " (TE)")) + ylab(paste0(key_2, " (TE)"))
  p2 <- ggscatter(comp, x = "s1_logTE", y = "s2_logTE", add = "reg.line",
                  add.params = list(color = "red"), shape = 1) +
          stat_cor(method = "spearman") +
          xlab(paste0(key_1, " (log2TE)")) + ylab(paste0(key_2, " (log2TE)"))
  p3 <- ggscatter(comp, x = "s1_ribo", y = "s2_ribo", add = "reg.line",
                  add.params = list(color = "red"), shape = 1) +
          stat_cor(method = "spearman") +
          xlab(paste0(key_1, " (RiboTPM)")) + ylab(paste0(key_2, " (RiboTPM)"))
  p4 <- ggscatter(comp, x = "s1_logribo", y = "s2_logribo", add = "reg.line",
                  add.params = list(color = "red"), shape = 1) +
          stat_cor(method = "spearman") +
          xlab(paste0(key_1, " (log2RiboTPM)")) + ylab(paste0(key_2, " (log2RiboTPM)"))
  p5 <- ggscatter(comp, x = "s1_rna", y = "s2_rna", add = "reg.line",
                  add.params = list(color = "red"), shape = 1) +
          stat_cor(method = "spearman") +
          xlab(paste0(key_1, " (RnaTPM)")) + ylab(paste0(key_2, " (RnaTPM)"))
  p6 <- ggscatter(comp, x = "s1_logrna", y = "s2_logrna", add = "reg.line",
                  add.params = list(color = "red"), shape = 1) +
          stat_cor(method = "spearman") +
          xlab(paste0(key_1, " (log2RnaTPM)")) + ylab(paste0(key_2, " (log2RnaTPM)"))
  
  return_data <- comp
  
  return(list(data = return_data,
              plots = list(TE = list(p = p1, plog = p2),
                           rna = list(p = p5, plog = p6),
                           ribo = list(p = p3, plog = p4))))
  
}

nuc3_content_v_TE <- function(key, species, nucs = c("G", "C")) {

  "
  For getting GC3 of predicted High TE and Low TE genes
  "
  
  suppressMessages({
    all_tx <- get_high_low_transcripts(key, species, value = "TE", set="all")
    lo_tx <- get_high_low_transcripts(key, species, value = "TE", set="low")
    hi_tx <- get_high_low_transcripts(key, species, value = "TE", set="high")
  })
  
  cds3 <- get_split_cds_nt_frqs(species)$all$p3

  if (length(nucs) == 1) {
    cds3$sum <- cds3[,nucs]
  } else {
    cds3$sum <- rowSums(cds3[,nucs])
  }
  
  ribo <- data.frame(tx_id = all_tx, group="mid")
  ribo$group[ribo$tx_id %in% hi_tx] <- "high"
  ribo$group[ribo$tx_id %in% lo_tx] <- "low"
  
  ribo$cds3 <- cds3$sum[match(ribo$tx_id, rownames(cds3))]

  ribo2 <- ribo
  ribo2$group <- "all"
  ribo2 <- rbind(ribo2, ribo)
  ribo2 <- ribo2[ribo2$group != "mid",]
  
  ribo3 <- load_ribo(key)
  ribo3$cds3 <- cds3$sum[match(ribo3$tx_id, rownames(cds3))]
  
  message(sprintf("Medians:\nAll: %.2f\tLow TE: %.2f\tHigh TE: %.2f",
                  median(ribo2$cds3[ribo2$group == "all"])*100,
                  median(ribo2$cds3[ribo2$group == "low"])*100,
                  median(ribo2$cds3[ribo2$group == "high"])*100))
  message("t-test results:",
          sprintf("\nHigh vs. Low: \t%.4g",
                  t.test(ribo2$cds3[ribo2$group == "high"],
                         ribo2$cds3[ribo2$group == "low"])$p.value),
          sprintf("\nHigh vs. All: \t%.4g",
                  t.test(ribo2$cds3[ribo2$group == "high"],
                         ribo2$cds3[ribo2$group == "all"])$p.value),
          sprintf("\nLow vs. All: \t%.4g",
                  t.test(ribo2$cds3[ribo2$group == "low"],
                         ribo2$cds3[ribo2$group == "all"])$p.value))
  message("Wilcoxon results:",
          sprintf("\nHigh vs. Low: \t%.4g",
                  wilcox.test(ribo2$cds3[ribo2$group == "high"],
                              ribo2$cds3[ribo2$group == "low"])$p.value),
          sprintf("\nHigh vs. All: \t%.4g",
                  wilcox.test(ribo2$cds3[ribo2$group == "high"],
                              ribo2$cds3[ribo2$group == "all"])$p.value),
          sprintf("\nLow vs. All: \t%.4g",
                  wilcox.test(ribo2$cds3[ribo2$group == "low"],
                              ribo2$cds3[ribo2$group == "all"])$p.value))
  
  return(list(ribo = ribo,
              gc3_data = list(hi_med = median(ribo2$cds3[ribo2$group == "high"]),
                              lo_med = median(ribo2$cds3[ribo2$group == "low"]),
                              hi_n = length(ribo2$cds3[ribo2$group == "high"]),
                              lo_n = length(ribo2$cds3[ribo2$group == "low"]),
                              diff = median(ribo2$cds3[ribo2$group == "high"]) -
                                        median(ribo2$cds3[ribo2$group == "low"]),
                              ttest_p = t.test(ribo2$cds3[ribo2$group == "high"],
                                               ribo2$cds3[ribo2$group == "low"])$p.value,
                              wilcox_p = wilcox.test(ribo2$cds3[ribo2$group == "high"],
                                                     ribo2$cds3[ribo2$group == "low"])$p.value)))
}

nuc3_content_homologs <- function(species, reference_species, ref_tx_list,
                                 nucs = c("G", "C")) {
  
  "
  For getting GC3 of predicted High TE and Low TE genes
  "
  
  dmnd <- load_diamond_results(query_species = species, reference_species = reference_species)
  dmnd <- dmnd[order(-dmnd$pident),]
  dmnd <- dmnd[dmnd$pident >= 40,]
  
  dmnd2 <- dmnd[dmnd$r_id %in% ref_tx_list,]
  dmnd2 <- dmnd2[!duplicated(dmnd2$q_gene),]
  
  if (nrow(dmnd2) == 0) {
    warning("No homologs found for ", species)
    #return(dmnd2)
  }
  
  cds3 <- get_split_cds_nt_frqs(species)$all$p3
  if (length(nucs) == 1) {
    cds3$sum <- cds3[,nucs]
  } else {
    cds3$sum <- rowSums(cds3[,nucs])
  }
  
  dmnd2$sum <- cds3$sum[match(dmnd2$q_id, rownames(cds3))]  
  return(dmnd2)
}

plot_tAI_v_TE_violin <- function(key, species, value = "TE") {
  
  suppressMessages({  # get low and high TE transcripts lists
    all_tx <- get_high_low_transcripts(key, species, set="all", value = value)
    lo_tx <- get_high_low_transcripts(key, species, set="low", value = value)
    hi_tx <- get_high_low_transcripts(key, species, set="high", value = value)
  })
  
  cds <- load_fasta(species, seq_type = "cds")
  cds <- suppressMessages(filter_cds(cds))
  tais <- calculate_tAI(cds, species)
  
  df <- data.frame(tx_id = c(all_tx, lo_tx, hi_tx),  # create dataframe for plotting
                   te_group = c(rep("all", times = length(all_tx)),
                                rep("low", times = length(lo_tx)),
                                rep("high", times = length(hi_tx))))
  df$tai <- tais[match(df$tx_id, names(tais))]
  df <- df[!is.na(df$tai),]
  
  ylims <- list(arabidopsis5 = c(0.44, 0.70), tomato_root = c(0.44, 0.70),
                maize_seedling = c(0.30, 0.65), rice = c(0.43, 0.80))
  ybreaks <- list(arabidopsis5 = seq(0.45, 0.70, by = 0.05), tomato_root = seq(0.45, 0.70, by = 0.05),
                  maize_seedling = seq(0.30, 0.65, by = 0.05), rice = seq(0.45, 0.80, by = 0.05))
  
  # Plot violin plot with internal boxplot
  p_tai_vi <- ggplot(df, aes(x = te_group, y = tai, fill = te_group)) +
    #geom_hline(yintercept = 0.25*length(nucs), linetype = "dashed", color = "black") +
    geom_violin(trim = T, scale = "width", width = 0.8) +
    geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.5, linewidth = 0.5) +
    ggtitle(species) +
    scale_x_discrete(limits = c("all", "low", "high"),
                     labels = c("All", paste0("Low ", value), paste0("High ", value))) +
    scale_y_continuous(limits = ylims[names(ylims) == key][[1]],
                       breaks = ybreaks[names(ybreaks) == key][[1]]) +
    scale_fill_manual(values = c("#a8a8a8", "#eb9834", "#5fb3e3")) +
    ylab("tAI") +
    theme_bw() +
    theme(legend.position = "none",
          panel.grid = element_blank(),
          axis.title.x = element_blank(),
          text = element_text(size = 11),
          axis.text.y = element_text(size = 10, color = "black"),
          axis.text.x = element_text(size = 10,face = "bold", color = "black",
                                     angle = 90, hjust = 1))
  
  # statistics
  data <- list(all_med = median(df$tai[df$te_group == "all"]),
               hi_med = median(df$tai[df$te_group == "high"]),
               lo_med = median(df$tai[df$te_group == "low"]),
               diff = median(df$tai[df$te_group == "high"]) -
                 median(df$tai[df$te_group == "low"]),
               ttest_p = t.test(df$tai[df$te_group == "high"],
                                df$tai[df$te_group == "low"])$p.value,
               wilcox_p = wilcox.test(df$tai[df$te_group == "high"],
                                      df$tai[df$te_group == "low"])$p.value)
  
  mes_string <- paste0("%s %s results:\n",
                       "Medians:\nAll: %.4f\tLow TE: %.4f\tHigh TE: %.4f\n",
                       "t-test results:\nHigh vs. Low: \t%.4g\n",
                       "Wilcoxon results:\nHigh vs. Low: \t%.4g\n")
  message(sprintf(mes_string, species, key, data$all_med,
                  data$lo_med, data$hi_med, data$ttest_p, data$wilcox_p))
  return(list(plot = p_tai_vi, data = data))
}
