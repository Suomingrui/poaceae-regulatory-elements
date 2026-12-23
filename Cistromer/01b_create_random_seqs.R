# Write random 2,000-base sequences for the negative class of CistromerB.
# We draw each base with equal probability and cycle through fold labels 1 to 5.
# Hai Wang
library(optparse)
options <- OptionParser(option_list = list(
    make_option("--output", help = "Output FASTA"),
    make_option("--count", type = "integer", default = 100000L),
    make_option("--seed", type = "integer")
))
args <- parse_args(options)
if (is.null(args$output) || args$count < 1L) stop("Supply --output and a positive --count.", call. = FALSE)
if (file.exists(args$output)) stop("Output already exists: ", args$output, call. = FALSE)
if (!is.null(args$seed)) set.seed(args$seed)

sequences <- vapply(seq_len(args$count), function(i) {
    paste0(sample(c("A", "C", "G", "T"), size = 2000L, replace = TRUE), collapse = "")
}, character(1))
records <- Biostrings::DNAStringSet(sequences)
names(records) <- paste("neg", seq_len(args$count), rep_len(1:5, args$count), sep = "%")
dir.create(dirname(args$output), showWarnings = FALSE, recursive = TRUE)
Biostrings::writeXStringSet(records, filepath = args$output)
message("Wrote ", args$count, " sequences to ", args$output)
