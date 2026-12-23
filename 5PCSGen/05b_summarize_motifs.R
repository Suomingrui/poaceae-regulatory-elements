# Summarize positive-strand FIMO hits in natural and generated maize promoter sequences.
# We count each covered base once per sequence, even where motifs overlap.
library(optparse)
options <- OptionParser(option_list = list(
    make_option("--natural", help = "FIMO table for natural sequences (fimo.tsv or fimo.txt)"),
    make_option("--generated", help = "FIMO table for generated sequences (fimo.tsv or fimo.txt)"),
    make_option("--out-dir", help = "New output directory for the two tables and SVG plots")
))
args <- parse_args(options, convert_hyphens_to_underscores = TRUE)
if (!all(c("natural", "generated", "out_dir") %in% names(args))) {
    stop("Supply --natural, --generated, and --out-dir. See --help.", call. = FALSE)
}
if (file.exists(args$out_dir)) stop("Output already exists: ", args$out_dir, call. = FALSE)
library(ggplot2)

read_hits <- function(path) {
    first_line <- readLines(path, n = 1L, warn = FALSE)
    if (length(first_line) != 1L) stop("Missing FIMO header in ", path, call. = FALSE)
    header <- strsplit(sub("^#\\s*", "", first_line), "\t", fixed = TRUE)[[1L]]
    hits <- read.delim(path, skip = 1L, col.names = header, header = FALSE, quote = "",
                       comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE)
    simplified <- tolower(gsub("[. _-]", "", names(hits)))
    column <- match(c("sequencename", "start", "stop", "strand"), simplified)
    if (anyNA(column)) stop("Unrecognized sequence or coordinate columns in ", path, call. = FALSE)
    selected <- hits[column]
    names(selected) <- c("gene_id", "start", "stop", "strand")
    if (nrow(selected) && (anyNA(selected) || any(selected$start < 1L) || any(selected$stop < selected$start))) {
        stop("Invalid start or stop positions in ", path, call. = FALSE)
    }
    selected[selected$strand == "+", , drop = FALSE]
}

natural <- read_hits(args$natural)
generated <- read_hits(args$generated)

natural$type <- rep("natural", nrow(natural))
generated$type <- rep("generate", nrow(generated))
positions <- rbind(natural, generated)

summarize_hits <- function(rows, group) {
    by_sequence <- split(rows, rows$gene_id)
    widths <- vapply(by_sequence, function(hits) {
        ranges <- IRanges::IRanges(start = hits$start, end = hits$stop)
        sum(IRanges::width(IRanges::reduce(ranges)))
    }, numeric(1))
    data.frame(gene_id = as.character(names(widths)), motif_width = unname(widths),
               type = rep(group, length(widths)))
}
coverage <- rbind(summarize_hits(generated, "generate"), summarize_hits(natural, "natural"))
dir.create(args$out_dir, recursive = TRUE)
write.csv(coverage, file.path(args$out_dir, "motif_width.csv"), row.names = FALSE)
write.csv(positions, file.path(args$out_dir, "motif_positions.csv"), row.names = FALSE)

save_plot <- function(data, variable, filename) {
    figure <- ggplot(data, aes(x = .data[[variable]], y = after_stat(density), fill = type)) +
        geom_histogram(alpha = 0.3, binwidth = 10, position = "identity") +
        scale_x_continuous(expand = c(0, 0)) +
        scale_y_continuous(expand = c(0, 0)) +
        theme(panel.border = element_rect(fill = NA, color = "black", linewidth = 1.8),
              panel.background = element_blank())
    ggsave(file.path(args$out_dir, filename), plot = figure, device = grDevices::svg, width = 7, height = 5)
}
save_plot(coverage, "motif_width", "zma_wild_generate_motifwidth.svg")
save_plot(positions, "start", "zma_wild_generate_motif_distribution.svg")
message("Summarized ", nrow(positions), " positive-strand hits.")
