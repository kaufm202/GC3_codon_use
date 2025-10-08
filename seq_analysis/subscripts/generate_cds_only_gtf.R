#!/usr/bin/env Rscript

args = commandArgs(trailingOnly=TRUE)

if (length(args) != 3) {

  stop("Please input and output gtf paths and species name", call.=FALSE)

} else if (length(args) == 3) {

  in_file <- args[1] 
  out_file <- args[2]
  species_full <- args[3]
  
  message("Reading GTF from ", in_file)
  
  suppressPackageStartupMessages({
      library(rtracklayer)
      library(GenomicFeatures)})
  
  if (species_full == "oryza_sativa_ruan") {
    in_gtf <- rtracklayer::import(in_file, format="gtf")

    keep_types <- c("gene", "mRNA", "transcript", "CDS")
    new_gtf <- in_gtf[in_gtf$type %in% keep_types,] 
    
    message("Original GFF3 contains ", length(in_gtf), " lines\nKeeping only features: ",
            paste(keep_types, collapse=", "), "\nGFF3 reduced to ", length(new_gtf), " lines")

    keep_cols <- c("source", "type", "score", "phase", "gene_id", "transcript_id", "gbkey")
    new_gtf <- new_gtf[,keep_cols]

    message("Removed ", ncol(mcols(in_gtf)) - ncol(mcols(new_gtf)), " metadata columns\n")

    new_gtf$type <- gsub("CDS", "exon", new_gtf$type)
    new_gtf[new_gtf$type == "gene"]$transcript_id <- new_gtf[new_gtf$type == "gene"]$gene_id
    
  } else {
    in_gtf <- rtracklayer::import(in_file, format="gff3")

    # ### Initialize new GTF with only certain types
    keep_types <- c("gene", "mRNA", "transcript", "CDS")
    new_gtf <- in_gtf[in_gtf$type %in% keep_types,]  

    message("Original GFF3 contains ", length(in_gtf), " lines\nKeeping only features: ",
            paste(keep_types, collapse=", "), "\nGFF3 reduced to ", length(new_gtf), " lines")

    keep_cols <- c("source", "type", "score", "phase", "ID", "Parent", "Name")
    new_gtf <- new_gtf[,keep_cols]

    message("Removed ", ncol(mcols(in_gtf)) - ncol(mcols(new_gtf)), " metadata columns\n")

    message("\nConverting mRNA to transcript and adding transcript_id ...")
    # ensures that gene_id and transcript_id are at front of attributes since RSEM really cares about that for some reason
    mcols(new_gtf) <- cbind(mcols(new_gtf)[,1:4], gene_id = "", transcript_id = "", 
                            mcols(new_gtf)[5:ncol(mcols(new_gtf))])  

    new_gtf$Parent <- as.character(new_gtf$Parent)
    new_gtf$Name <- as.character(new_gtf$Name)

    new_gtf$type <- gsub("mRNA", "transcript", new_gtf$type)
    new_gtf$type <- gsub("CDS", "exon", new_gtf$type)

    if (species_full %in% c("homo_sapiens")) {
      new_gtf$ID <- gsub("gene:", "", gsub("transcript:", "", gsub("CDS:", "", new_gtf$ID)))
      new_gtf$Parent <- gsub("gene:", "", gsub("transcript:", "", gsub("CDS:", "", new_gtf$Parent)))
      new_gtf$Name <- new_gtf$ID
    }

    if (species_full %in% c("sorghum_bicolor")) {
      new_gtf$ID <- gsub("gene:", "", gsub("transcript:", "", gsub("CDS:", "", new_gtf$ID)))
      new_gtf$Parent <- gsub("gene:", "", gsub("transcript:", "", gsub("CDS:", "", new_gtf$Parent)))
      new_gtf$Name <- new_gtf$ID
    }

    if (species_full == "zea_mays") {
      new_gtf$Name <- new_gtf$ID
    }

    message("Adding transcript_id and gene_id ...")
    new_gtf[new_gtf$type == "gene"]$transcript_id <- new_gtf[new_gtf$type == "gene"]$Name
    new_gtf[new_gtf$type == "gene"]$gene_id <- new_gtf[new_gtf$type == "gene"]$Name

    new_gtf[new_gtf$type == "transcript"]$transcript_id <- new_gtf[new_gtf$type == "transcript"]$Name
    new_gtf[new_gtf$type == "transcript"]$gene_id <- new_gtf$Name[match(new_gtf[new_gtf$type == "transcript"]$Parent, new_gtf$ID)]

    new_gtf[new_gtf$type == "exon"]$transcript_id <- new_gtf$Name[match(new_gtf[new_gtf$type == "exon"]$Parent, new_gtf$ID)]
    new_gtf[new_gtf$type == "exon"]$gene_id <- new_gtf$gene_id[match(new_gtf[new_gtf$type == "exon"]$Parent, new_gtf$ID)]
  }

  message("Removing transcripts and genes that are not in TxDb ...")
  n1 <- length(new_gtf)
  txdb_path <- paste0("sequences/txdb/", species_full, ".txdb")
  txdb <- loadDb(txdb_path, packageName = "GenomicFeatures")
  gn_in_txdb <- unique(na.omit(transcriptLengths(txdb)$gene_id))
  tx_in_txdb <- unique(na.omit(transcriptLengths(txdb)$tx_name))
  tx_in_txdb <- append(tx_in_txdb, gn_in_txdb)  # need to include the genes so that they don't get removed in the transcript filtering

  new_gtf <- new_gtf[new_gtf$gene_id %in% gn_in_txdb]
  n2 <- length(new_gtf)
  new_gtf <- new_gtf[new_gtf$transcript_id %in% tx_in_txdb]
  n3 <- length(new_gtf)
  message("Removed ", n1 - n2, " genes and ", n2 - n3, " transcripts not found in TxDb")

  message("Removing duplicated transcripts ...")
  tx_gtf <- new_gtf[new_gtf$type == "transcript"]
  tx_dups <- unique(tx_gtf$transcript_id[duplicated(tx_gtf$transcript_id)])
  new_gtf <- new_gtf[!new_gtf$transcript_id %in% tx_dups]
  message("Removed ", length(tx_dups), " transcripts with duplicated IDs")
  
  ### Keep only genes that have a CDS
  n4 <- length(new_gtf)
  message("\nFiltering out genes and transcripts that lack CDS ...")
  cds_genes <- unique(new_gtf[new_gtf$type == "exon"]$gene_id)
  new_gtf <- new_gtf[new_gtf$gene_id %in% cds_genes,]
  message("Removed ", n4 - length(new_gtf), " lines of non-coding genes/transcripts")

  message("\nGTF filtered to ", length(new_gtf), " lines that are a CDS-containing gene/transcript/CDS\n",
          "Final counts:\tgene: ", sum(new_gtf$type == "gene"),
          "\ttranscript: ", sum(new_gtf$type == "transcript"),
          "\tCDS: ", sum(new_gtf$type == "exon"))
  
  ### Export hopefully functional GTF
  message("\nExporting output GTF to ", out_file)
  rtracklayer::export(new_gtf, out_file, format="gtf")

}