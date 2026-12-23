# Select transcripts using gene expression and genomic UTR span.
# We extract 300 bases next to each CDS and write the sequences and transcript coordinates to CSV.
library(optparse)

options <- OptionParser(description = "Extract 300-base training windows from the Poaceae references.", option_list = list(
    make_option("--model", help = "5PCSGen or 3PCSGen"),
    make_option("--manifest", default = "genomes.tsv"),
    make_option("--reference-dir", help = "Root directory for the manifest's annotation and FASTA paths"),
    make_option("--tpm-dir", help = "Directory with one expression CSV per species code"),
    make_option("--output", help = "Output training-window CSV"),
    make_option("--reference-mode", default = "fasta", help = "fasta or bsgenome [default %default]"),
    make_option("--species", help = "Optional comma-separated subset of manifest species"),
    make_option("--min-expressed-genes", type = "integer", default = 10000L),
    make_option("--top-fraction", type = "double", default = 0.1),
    make_option("--expression-tpm", type = "double", default = 5),
    make_option("--expression-fraction", type = "double", default = 0.8),
    make_option("--threads", type = "integer", default = 20L)
))
args <- parse_args(options, convert_hyphens_to_underscores = TRUE)

needed <- c("model", "reference_dir", "tpm_dir", "output")
if (!all(needed %in% names(args))) {
    stop("Supply --model, --reference-dir, --tpm-dir, and --output. See --help.", call. = FALSE)
}
if (!(args$model %in% c("5PCSGen", "3PCSGen")) ||
    !(args$reference_mode %in% c("fasta", "bsgenome"))) {
    stop("Unknown model or reference mode. See --help.", call. = FALSE)
}
if (args$min_expressed_genes < 0 || args$top_fraction <= 0 || args$top_fraction > 1 ||
    args$expression_fraction < 0 || args$expression_fraction > 1 || args$threads < 1) {
    stop("Invalid expression-filter parameters or thread count.", call. = FALSE)
}
if (file.exists(args$output)) stop("Output already exists: ", args$output, call. = FALSE)

suppressPackageStartupMessages({
    library(GenomicRanges)
    library(Biostrings)
    library(GenomicFeatures)
})

manifest <- read.delim(args$manifest, comment.char = "#", colClasses = "character")
required_columns <- c("species", "annotation", "fasta", "bsgenome")
if (!all(required_columns %in% names(manifest)) || anyDuplicated(manifest$species)) {
    stop("Expected unique species and columns species, annotation, fasta, bsgenome.", call. = FALSE)
}
if (!is.null(args$species)) {
    requested <- trimws(strsplit(args$species, ",", fixed = TRUE)[[1]])
    if (!all(requested %in% manifest$species)) stop("Unknown species in --species.", call. = FALSE)
    manifest <- manifest[manifest$species %in% requested, , drop = FALSE]
}

annotations <- file.path(args$reference_dir, manifest$annotation)
expression_names <- if ("tpm" %in% names(manifest)) manifest$tpm else paste0(manifest$species, ".csv")
tpm_files <- file.path(args$tpm_dir, expression_names)
fastas <- file.path(args$reference_dir, manifest$fasta)
expected_files <- c(annotations, tpm_files)
if (args$reference_mode == "fasta") expected_files <- c(expected_files, fastas, paste0(fastas, ".fai"))
missing <- expected_files[!file.exists(expected_files)]
if (length(missing)) stop("Missing reference or expression inputs:\n", paste(missing, collapse = "\n"), call. = FALSE)

is_five_prime <- args$model == "5PCSGen"
window <- 300L
min_utr <- if (is_five_prime) 2L else 50L
max_utr <- if (is_five_prime) 100L else 250L

select_expression <- function(expression, gene_ids, species) {
    if (species == "Bst") {
        ids <- as.character(expression$Geneid)
        expression$Geneid <- substr(ids, 1L, nchar(ids) - 12L)
    }
    expression <- expression[expression$Geneid %in% gene_ids, , drop = FALSE]
    if (!nrow(expression)) return(NULL)
    samples <- expression[, -1L, drop = FALSE]
    samples <- samples[, colSums(samples > 1) > args$min_expressed_genes, drop = FALSE]
    if (!ncol(samples)) return(NULL)

    high_rows <- integer()
    for (values in samples) {
        highest <- head(order(values, decreasing = TRUE), floor(args$top_fraction * nrow(samples)))
        high_rows <- union(high_rows, highest[values[highest] > 0])
    }
    samples_high <- samples[high_rows, , drop = FALSE]
    keep <- rowSums(samples_high >= args$expression_tpm) > args$expression_fraction * ncol(samples)
    if (!any(keep)) return(NULL)
    samples_high <- samples_high[keep, , drop = FALSE]
    data.frame(
        Geneid = expression$Geneid[high_rows][keep],
        exp_max = apply(samples_high, 1L, max),
        exp_mean = apply(samples_high, 1L, mean),
        exp_median = apply(samples_high, 1L, median)
    )
}

extract_species <- function(index) {
    species <- manifest$species[index]
    message("Reading ", species)
    expression <- data.table::fread(tpm_files[index], data.table = FALSE, nThread = args$threads)
    expression <- expression[, unique(names(expression)), drop = FALSE]
    expression <- expression[, !vapply(expression, anyNA, logical(1)), drop = FALSE]
    if (names(expression)[1L] != "Geneid") stop("Expected Geneid as the first column in ", tpm_files[index])
    if (ncol(expression) <= 2L) return(NULL)

    db <- txdbmaker::makeTxDbFromGFF(annotations[index])
    coding <- GenomicFeatures::cdsBy(db, by = "tx", use.names = TRUE)
    # The representative transcript has the widest genomic interval spanning its CDS.
    cds <- unlist(range(coding))
    tx <- GenomicFeatures::transcriptLengths(db)
    ids <- match(names(cds), tx$tx_name)
    features <- data.frame(len = width(cds), tx_id = names(cds), gene_id = tx$gene_id[ids])
    representatives <- features |>
        dplyr::group_by(gene_id) |>
        dplyr::arrange(dplyr::desc(len)) |>
        dplyr::slice(1L) |>
        as.data.frame()

    retained <- select_expression(expression, representatives$gene_id, species)
    if (is.null(retained)) return(NULL)
    representatives <- merge(representatives, retained, by.x = "gene_id", by.y = "Geneid")
    utr <- if (is_five_prime) {
        GenomicFeatures::fiveUTRsByTranscript(db, use.names = TRUE)
    } else {
        GenomicFeatures::threeUTRsByTranscript(db, use.names = TRUE)
    }
    # For a UTR split across exons, the genomic span includes intervening introns.
    utr <- unlist(range(utr))
    utr_coordinates <- data.frame(tx_id = names(utr), start = start(utr), end = end(utr))
    rows <- merge(representatives, utr_coordinates, by = "tx_id", all.x = TRUE)
    rows$dist <- ifelse(is.na(rows$start), 0L, rows$end - rows$start + 1L)
    rows <- rows[rows$dist >= min_utr & rows$dist <= max_utr, , drop = FALSE]
    ranges <- cds[rows$tx_id]
    contigs <- as.character(seqnames(ranges))
    nuclear <- !(contigs %in% c("Mt", "Pt"))
    rows <- rows[nuclear, , drop = FALSE]
    ranges <- ranges[nuclear]
    contigs <- contigs[nuclear]
    if (!length(ranges)) return(NULL)

    reference <- if (args$reference_mode == "fasta") {
        Rsamtools::FaFile(fastas[index])
    } else {
        BSgenome::getBSgenome(manifest$bsgenome[index])
    }
    limits <- seqlengths(reference)[contigs]
    if (anyNA(limits)) stop("Annotation and genome contig names disagree for ", species)
    keep <- start(ranges) > window & start(ranges) < limits - window & end(ranges) < limits - window
    rows <- rows[keep, , drop = FALSE]
    ranges <- ranges[keep]
    if (!length(ranges)) return(NULL)
    # For the 3' end, we take the downstream flank and return it in transcript orientation.
    if (!is_five_prime) strand(ranges) <- ifelse(strand(ranges) == "+", "-", "+")
    nearby <- promoters(ranges, upstream = window, downstream = 0L)
    bases <- getSeq(reference, nearby)
    if (!is_five_prime) bases <- reverseComplement(bases)
    rows$seq <- as.character(bases)
    rows$species <- species
    message("Retained ", nrow(rows), " windows for ", species)
    rows
}

results <- do.call(rbind, lapply(seq_len(nrow(manifest)), extract_species))
if (is.null(results)) stop("No windows met the expression and sequence filters.", call. = FALSE)
dir.create(dirname(args$output), showWarnings = FALSE, recursive = TRUE)
write.csv(results, args$output)
message("Wrote ", nrow(results), " windows to ", args$output)
