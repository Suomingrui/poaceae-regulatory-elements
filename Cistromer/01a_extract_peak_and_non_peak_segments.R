# Extract maize windows centered on peaks and sample genomic background windows.
# We write a pair of FASTA files for each factor, with fold numbers in the record IDs.
library(optparse)
options <- OptionParser(option_list = list(
    make_option("--peaks-dir", help = "Directory of maize <factor>.peak files"),
    make_option("--reference-fasta", help = "Indexed maize B73 RefGen_v4 FASTA"),
    make_option("--bsgenome-package", default = "BSgenome.Zmays.ENSEMBLPLANT.4.41.1"),
    make_option("--out-dir", help = "New output directory for positive and negative FASTAs"),
    make_option("--negative-target", type = "integer", default = 100000),
    make_option("--chromosomes", help = "Comma-separated order for background sampling [default first 10 in reference]"),
    make_option("--seed", type = "integer")
))
args <- parse_args(options, convert_hyphens_to_underscores = TRUE)
if (is.null(args$peaks_dir) || is.null(args$out_dir) || args$negative_target < 1L) {
    stop("Supply --peaks-dir, --out-dir, and a positive --negative-target.", call. = FALSE)
}
if (file.exists(args$out_dir)) stop("Output already exists: ", args$out_dir, call. = FALSE)
if (!is.null(args$seed)) set.seed(args$seed)

suppressPackageStartupMessages({
    library(GenomicRanges)
    library(Biostrings)
})
peak_files <- list.files(args$peaks_dir, pattern = "\\.peak$", full.names = TRUE)
if (!length(peak_files)) stop("No .peak files found in ", args$peaks_dir, call. = FALSE)
reference <- if (is.null(args$reference_fasta)) {
    BSgenome::getBSgenome(args$bsgenome_package)
} else {
    Rsamtools::FaFile(args$reference_fasta)
}
lengths <- seqlengths(reference)
chromosomes <- if (is.null(args$chromosomes)) {
    head(names(lengths), 10L)
} else {
    trimws(strsplit(args$chromosomes, ",", fixed = TRUE)[[1]])
}
if (anyDuplicated(chromosomes) || anyNA(lengths[chromosomes]) || any(lengths[chromosomes] <= 2000L)) {
    stop("Expected unique reference chromosomes longer than 2,000 bases.", call. = FALSE)
}
genome_length <- sum(lengths)
# The product of the target count and a chromosome length can exceed the integer range.
negative_target <- as.double(args$negative_target)
dir.create(args$out_dir, recursive = TRUE)

write_folded <- function(sequences, tf, kind) {
    sequences <- sequences[letterFrequency(sequences, letters = "N") == 0]
    if (!length(sequences)) stop("No ", kind, " windows survived for ", tf, call. = FALSE)
    ids <- seq_along(sequences)
    names(sequences) <- paste(kind, ids, rep_len(1:5, length(ids)), sep = "%")
    writeXStringSet(sequences, file.path(args$out_dir, paste0(tf, "%", kind, ".fa")))
}

for (peak_path in peak_files) {
    tf <- sub("\\.peak$", "", basename(peak_path))
    peaks <- data.table::fread(peak_path, header = FALSE, sep = "\t", data.table = FALSE)
    if (ncol(peaks) < 3L) stop("Expected chromosome and two coordinates in ", peak_path, call. = FALSE)
    midpoint <- (peaks[[2L]] + peaks[[3L]]) / 2
    contig <- as.character(peaks[[1L]])
    if (anyNA(lengths[contig])) stop("Unmatched reference contig in ", peak_path, call. = FALSE)
    starts <- midpoint - 999.5
    ends <- midpoint + 999.5
    keep <- starts > 0 & ends <= lengths[contig]
    positive <- GRanges(contig[keep], IRanges(start = starts[keep], end = ends[keep]))
    positive_sequences <- sample(getSeq(reference, positive))

    negative <- GRanges()
    for (chromosome in chromosomes) {
        limit <- unname(lengths[chromosome])
        size <- floor(negative_target * limit / genome_length)
        starts <- sample.int(limit - 2000L, size, replace = FALSE)
        candidates <- GRanges(chromosome, IRanges(start = starts, width = 2000L))
        negative <- c(candidates, negative)
    }
    # Exclude background windows that overlap a retained 2,000-base positive window.
    occupied <- unique(queryHits(findOverlaps(negative, positive)))
    negative <- negative[setdiff(seq_along(negative), occupied)]
    negative_sequences <- sample(getSeq(reference, negative))
    write_folded(positive_sequences, tf, "pos")
    write_folded(negative_sequences, tf, "neg")
    message("Wrote peak and non-peak sets for ", tf)
}
