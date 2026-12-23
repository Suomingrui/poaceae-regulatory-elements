# Compare the GC fractions of natural and generated sequences.
# For 5PCSGen, we also test the group differences and report TATA motif positions.
library(optparse)
options <- OptionParser(option_list = list(
    make_option("--model", help = "5PCSGen or 3PCSGen"),
    make_option("--natural", help = "Natural sequences"),
    make_option("--generated", help = "Generated sequences"),
    make_option("--natural-format", default = "txt", help = "txt, csv, or percent [default %default]"),
    make_option("--generated-format", default = "txt", help = "txt, csv, or percent [default %default]"),
    make_option("--out-dir", help = "New output directory for tables and SVG plots")
))
args <- parse_args(options, convert_hyphens_to_underscores = TRUE)
needed <- c("model", "natural", "generated", "out_dir")
if (!all(needed %in% names(args)) || !(args$model %in% c("5PCSGen", "3PCSGen"))) {
    stop("Supply --model, --natural, --generated, and --out-dir. See --help.", call. = FALSE)
}
if (file.exists(args$out_dir)) stop("Output already exists: ", args$out_dir, call. = FALSE)
library(ggplot2)

read_sequences <- function(path, format) {
    if (format == "txt") {
        sequences <- trimws(readLines(path, warn = FALSE))
    } else {
        separator <- switch(format, csv = ",", percent = "%", stop("Unknown sequence format: ", format))
        table <- read.table(path, sep = separator, header = TRUE, stringsAsFactors = FALSE)
        if (!"seq" %in% names(table)) stop("Missing seq column in ", path)
        sequences <- table$seq
    }
    sequences[!is.na(sequences) & nzchar(sequences)]
}

density_histogram <- function(data, variable, binwidth, filename, x_label = variable) {
    figure <- ggplot(data, aes(x = .data[[variable]], y = after_stat(density), fill = type)) +
        geom_histogram(alpha = 0.3, binwidth = binwidth, position = "identity") +
        scale_x_continuous(expand = c(0, 0)) +
        scale_y_continuous(expand = c(0, 0)) +
        labs(x = x_label) +
        theme(panel.border = element_rect(fill = NA, color = "black", linewidth = 1.8),
              panel.background = element_blank())
    ggsave(file.path(args$out_dir, filename), plot = figure, device = grDevices::svg, width = 7, height = 5)
}

natural <- read_sequences(args$natural, args$natural_format)
generated <- read_sequences(args$generated, args$generated_format)
promoter <- args$model == "5PCSGen"
if (!promoter) natural <- natural[!grepl("N", natural, fixed = TRUE)]
if (!length(natural) || !length(generated)) stop("Both sequence groups must contain records.", call. = FALSE)
dir.create(args$out_dir, recursive = TRUE)

# We give each sequence equal weight, including those shorter than 300 bases.
gc_fraction <- function(sequences) {
    nchar(gsub("[^GCgc]", "", sequences)) / nchar(sequences)
}
gc_natural <- gc_fraction(natural)
gc_generated <- gc_fraction(generated)
gc <- data.frame(
    gc_out = c(gc_natural, gc_generated),
    type = rep(c("nature", "generate"), c(length(natural), length(generated)))
)
summary <- data.frame(
    type = c("nature", "generate"),
    n = c(length(natural), length(generated)),
    mean = c(mean(gc_natural), mean(gc_generated)),
    sd = c(sd(gc_natural), sd(gc_generated)),
    unit = "fraction_of_sequence_length"
)
write.csv(summary, file.path(args$out_dir, "gc_summary.csv"), row.names = FALSE)

if (promoter) {
    report_test <- function(name, test) {
        tryCatch({
            result <- test(gc_natural, gc_generated)
            data.frame(test = name, statistic = unname(result$statistic), p_value = result$p.value, detail = "")
        }, error = function(error) {
            data.frame(test = name, statistic = NA_real_, p_value = NA_real_, detail = conditionMessage(error))
        })
    }
    tests <- rbind(report_test("Welch t", t.test), report_test("Kolmogorov-Smirnov", ks.test))
    write.csv(tests, file.path(args$out_dir, "gc_tests.csv"), row.names = FALSE)
    density_histogram(gc, "gc_out", 0.02, "poa_wild_generate_gc.svg", x_label = "GC fraction")
    first_hits <- function(sequences) {
        motifs <- c("TATAAAA", "TATAAAT", "TATATAT", "TATATAA")
        positions <- unlist(lapply(motifs, function(motif) regexpr(motif, sequences, fixed = TRUE)))
        positions[positions != -1L]
    }
    positions_natural <- first_hits(natural)
    positions_generated <- first_hits(generated)
    positions <- data.frame(loc = c(positions_natural, positions_generated),
                            type = rep(c("normal", "generate"), c(length(positions_natural), length(positions_generated))))
    write.csv(positions, file.path(args$out_dir, "tata_positions.csv"), row.names = FALSE)
    density_histogram(positions, "loc", 10, "poa_wild_generate_tatabox.svg", x_label = "TATA motif start (bp)")
} else {
    # The limits apply to the histogram only.
    plot_data <- gc[gc$gc_out > 0.2 & gc$gc_out < 0.7, , drop = FALSE]
    density_histogram(plot_data, "gc_out", 0.02, "poa_wild_generate_gc_termi.svg", x_label = "GC fraction")
    message("Plotted windows: ", nrow(plot_data))
}
