#!/bin/bash

# usage:
#   06b_run_upstream-enhancer-MPRA.sh <dict reads> <pool fasta> <DNA1 R1> <DNA1 R2> <DNA2 R1> <DNA2 R2> \
#               <cDNA1 R1> <cDNA1 R2> <cDNA2 R1> <cDNA2 R2> [out dir]
#
# description:
#   enhancer activity from barcode-based upstream-enhancer MPRA
#   1. dict: link barcode to enhancer
#   2. count: barcode counts in DNA and cDNA libraries
#   3. activity: cDNA / DNA per barcode, averaged per enhancer,
#      normalised to the 35S enhancer

[ $# -lt 10 ] && { echo "usage: 06b_run_upstream-enhancer-MPRA.sh <dict reads> <pool fasta> <DNA1 R1> <DNA1 R2> <DNA2 R1> <DNA2 R2> <cDNA1 R1> <cDNA1 R2> <cDNA2 R1> <cDNA2 R2> [out dir]" >&2; exit 1; }


### define variables ###
DICT_READS=${1}    # read files are gzip-compressed fastq
POOL=${2}

DNA1_1=${3}
DNA1_2=${4}
DNA2_1=${5}
DNA2_2=${6}

CDNA1_1=${7}
CDNA1_2=${8}
CDNA2_1=${9}
CDNA2_2=${10}

OUT=${11:-enh_code_out}
INDEX=${OUT}/pool

BCLENGTH=15        # barcode length
BARCODE_R1=89      # barcode start in read 1 (1-based)
BARCODE_R2=38      # barcode start in read 2 (1-based)

DICT_ENH_START=112   # enhancer start in dictionary reads (1-based)
DICT_ENH_LEN=25        # enhancer length

REF_ID=35s_enh      # normalisation control: the 35S enhancer (NatEnh#12 here)

NSLOTS=8
THREADS=8

export OUT DICT_READS BARCODE_R2 BCLENGTH DICT_ENH_START DICT_ENH_LEN REF_ID

if [ -e "${OUT}" ]; then
  echo "output directory already exists: ${OUT}" >&2
  exit 1
fi
mkdir -p "${OUT}"


### build bowtie2 index of the enhancer pool ###
if [ ! -f "${INDEX}.1.bt2" ]; then
  bowtie2-build ${POOL} ${INDEX}
fi


### functions ###
trim_bc () {   # $1 fastq, $2 barcode start, $3 output fastq
  zcat ${1} | awk -v start=${2} -v blen=${BCLENGTH} \
    'NR % 2 == 0 {print substr($1, start, blen); next} {print}' > ${3}
}

count_bc () {  # $1 assembled barcodes (fa.bz2), $2 output count table
  bzcat ${1} | awk -v blen=${BCLENGTH} \
    'NR % 2 == 0 && length($0) == blen && $0 !~ /N/ {print}' | sort | uniq -c > ${2}
}

count_library () {   # $1 library, $2 read 1, $3 read 2
  trim_bc ${2} ${BARCODE_R1} ${OUT}/${1}_R1.fq & local p1=$!
  trim_bc ${3} ${BARCODE_R2} ${OUT}/${1}_R2.fq & local p2=$!
  wait ${p1} ${p2}
  pandaseq -f ${OUT}/${1}_R1.fq -r ${OUT}/${1}_R2.fq -d bfsrkm \
    -G ${OUT}/${1}_panda.txt.bz2 -W ${OUT}/${1}_barcode.fa.bz2
  count_bc ${OUT}/${1}_barcode.fa.bz2 ${OUT}/${1}_count.txt
}


### extract barcode and enhancer from the dictionary reads ###
python3 - <<'PY'
import gzip, os

out, fq = os.environ["OUT"], os.environ["DICT_READS"]
bar_start = int(os.environ["BARCODE_R2"])
bar_len = int(os.environ["BCLENGTH"])
enh_start = int(os.environ["DICT_ENH_START"])
enh_len = int(os.environ["DICT_ENH_LEN"])

COMP = str.maketrans("ATCGatcg", "TAGCtagc")

with gzip.open(fq, "rt") as fh, \
        open(os.path.join(out, "barcode_enhancer_table.txt"), "w") as tab, \
        open(os.path.join(out, "enhancer.fa"), "w") as fa:
    tab.write("read_id\tbarcode_RC\tenhancer_RC\n")
    while True:
        header = fh.readline()
        if not header:
            break
        seq = fh.readline().strip()
        fh.readline()
        fh.readline()
        if len(seq) < enh_start - 1 + enh_len:
            continue
        read_id = header[1:].split()[0]
        barcode = seq[bar_start - 1:bar_start - 1 + bar_len][::-1].translate(COMP)
        enhancer = seq[enh_start - 1:enh_start - 1 + enh_len][::-1].translate(COMP)
        tab.write(f"{read_id}\t{barcode}\t{enhancer}\n")
        fa.write(f">{read_id}\n{enhancer}\n")
PY


### align enhancers to the enhancer pool ###
bowtie2 --no-unal --norc -f -x ${INDEX} -U ${OUT}/enhancer.fa -p ${NSLOTS} \
  2> ${OUT}/alignment_stats.txt | samtools view -b -@ ${THREADS} -o ${OUT}/dic_enh.bam -


### merge barcode and enhancer ###
Rscript - <<'R_DICT'
suppressMessages(library(GenomicAlignments))
suppressMessages(library(dplyr))

out <- Sys.getenv("OUT")

aln <- readGAlignments(file.path(out, "dic_enh.bam"), use.names = TRUE)
enh <- data.frame(reads_ID = names(aln), seq_ID = seqnames(aln))

bar <- read.delim(file.path(out, "barcode_enhancer_table.txt"),
                  sep = "", header = TRUE, stringsAsFactors = FALSE)

dic <- merge(enh, bar, by.x = "reads_ID", by.y = "read_id")[, -4]
colnames(dic)[3] <- "barcode"

# keep barcodes that are linked to a single enhancer
dic_filtered <- dic %>%
  group_by(barcode) %>%
  filter(n_distinct(seq_ID) == 1) %>%
  ungroup() %>%
  distinct(barcode, .keep_all = TRUE)

save(dic_filtered, file = file.path(out, "dict.RData"))
R_DICT


### count barcodes in the DNA and cDNA libraries ###
count_library D1 ${DNA1_1} ${DNA1_2} &
count_library D2 ${DNA2_1} ${DNA2_2} &
count_library cDNA1 ${CDNA1_1} ${CDNA1_2} &
count_library cDNA2 ${CDNA2_1} ${CDNA2_2} &
wait


### calculate enhancer activity ###
Rscript - <<'R_ACTIVITY'
suppressMessages(library(dplyr))

out <- Sys.getenv("OUT")
load(file.path(out, "dict.RData"))

read_count <- function(name, column) {
  x <- read.delim(file.path(out, paste0(name, "_count.txt")),
                  sep = "", header = FALSE, stringsAsFactors = FALSE)
  colnames(x) <- c(column, "barcode")
  x
}

all_count <- read_count("D1", "DNA1")
all_count <- merge(all_count, read_count("D2", "DNA2"), by = "barcode")
all_count <- merge(all_count, read_count("cDNA1", "cDNA1"), by = "barcode")
all_count <- merge(all_count, read_count("cDNA2", "cDNA2"), by = "barcode")

all_count$mean_DNA <- (all_count$DNA1 + all_count$DNA2) / 2
all_count$exp1 <- all_count$cDNA1 / all_count$mean_DNA
all_count$exp2 <- all_count$cDNA2 / all_count$mean_DNA

# activity of each barcode, at least 10 DNA reads in both replicates
df_exp <- merge(dic_filtered, all_count, by = "barcode")
df_exp <- filter(df_exp, DNA1 >= 10 & DNA2 >= 10)

# activity of each enhancer
df_result <- df_exp %>%
  group_by(seq_ID) %>%
  summarise(
    barcode_list = paste(barcode, collapse = ","),
    n_barcode = n(),
    avg_exp1 = mean(exp1, na.rm = TRUE),
    avg_exp2 = mean(exp2, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(avg_exp1))

# normalise to the 35S enhancer (REF_ID); fall back to the most active enhancer if absent
ref_id <- Sys.getenv("REF_ID")
ref1 <- df_result$avg_exp1[df_result$seq_ID == ref_id]
ref2 <- df_result$avg_exp2[df_result$seq_ID == ref_id]
if (length(ref1) == 0) {
  warning(sprintf("%s is not in the reference: normalising to the most active enhancer", ref_id))
  ref1 <- df_result$avg_exp1[1]
  ref2 <- df_result$avg_exp2[1]
}
df_result$Exp1 <- df_result$avg_exp1 / ref1
df_result$Exp2 <- df_result$avg_exp2 / ref2
df_result$mean <- (df_result$Exp1 + df_result$Exp2) / 2

save(df_result, file = file.path(out, "df_result.RData"))
R_ACTIVITY
