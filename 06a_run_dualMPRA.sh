#!/bin/bash

# usage:
#   06a_run_dualMPRA.sh <PCS5 R1> <PCS5 R2> <PCS3 R1> <cDNA1 R1> <cDNA1 R2> <cDNA2 R1> <cDNA2 R2> \
#              <DNA R1> <DNA R2> <element fasta> [out dir]
#
# description:
#   activity of 5'PCS x 3'PCS combinations from dualMPRA
#   1. window: barcode and element window from each library
#   2. align: bowtie2 to the element pool
#   3. count: barcode counts in the DNA and cDNA libraries
#   4. dict: link each barcode to one 5'PCS x 3'PCS combination
#   5. activity: cDNA / DNA per combination, normalised to 35S_mini_NOS

[ $# -lt 10 ] && { echo "usage: 06a_run_dualMPRA.sh <PCS5 R1> <PCS5 R2> <PCS3 R1> <cDNA1 R1> <cDNA1 R2> <cDNA2 R1> <cDNA2 R2> <DNA R1> <DNA R2> <element fasta> [out dir]" >&2; exit 1; }


### define variables ###
PCS5_1=${1}
PCS5_2=${2}
PCS3_1=${3}

CDNA1_1=${4}
CDNA1_2=${5}
CDNA2_1=${6}
CDNA2_2=${7}

DNA_1=${8}
DNA_2=${9}

REF=${10}                       # element pool
OUT=${11:-pcs_out}
INDEX=${OUT}/pool

BCLENGTH=12                     # barcode length
BC_R1=89                        # barcode start in cDNA / DNA read 1 (1-based)
BC_R2=21                        # barcode start in read 2 (1-based)
BC_PCS3=31                      # barcode start in PCS3 read 1 (1-based)
PCS5_WIN=49                     # 5'PCS window start in PCS5 read 1 (1-based)
PCS3_WIN=63                     # 3'PCS window start in PCS3 read 1 (1-based)

REF_ID=35S_mini_NOS             # normalisation control

THREADS=8

export OUT REF_ID

if [ -e "${OUT}" ]; then
  echo "output directory already exists: ${OUT}" >&2
  exit 1
fi
mkdir -p "${OUT}"


### build bowtie2 index of the element pool ###
if [ ! -f "${INDEX}.1.bt2" ]; then
  bowtie2-build -f ${REF} ${INDEX}
fi


### functions ###
trim_bc () {   # $1 fastq.gz, $2 barcode start, $3 output fastq
  zcat ${1} | awk -v start=${2} -v blen=${BCLENGTH} \
    'NR % 2 == 0 {print substr($1, start, blen); next} {print}' > ${3}
}

count_bc () {  # $1 assembled barcodes (fa.bz2), $2 output count table
  bzcat ${1} | awk -v blen=${BCLENGTH} \
    'NR % 2 == 0 && length($0) == blen && $0 !~ /N/ {print}' | sort | uniq -c > ${2}
}

count_library () {   # $1 prefix, $2 read 1, $3 read 2
  trim_bc ${2} ${BC_R1} ${OUT}/${1}_R1.fq & local p1=$!
  trim_bc ${3} ${BC_R2} ${OUT}/${1}_R2.fq & local p2=$!
  wait ${p1} ${p2}
  pandaseq -f ${OUT}/${1}_R1.fq -r ${OUT}/${1}_R2.fq -d bfsrkm \
    -G ${OUT}/${1}_panda.txt.bz2 -W ${OUT}/${1}_barcode.fa.bz2
  count_bc ${OUT}/${1}_barcode.fa.bz2 ${OUT}/${1}_count.txt
}


### 1. barcode and element window ###
# 5'PCS library: 102 bp window from read 1, barcode from read 2 (reverse complement)
python3 - "${PCS5_1}" "${PCS5_2}" "${OUT}/5pcs.fa" "${OUT}/barcode_5pcs_table.txt" \
          "${PCS5_WIN}" "${BC_R2}" "${BCLENGTH}" <<'PY'
import gzip, sys

def rc(s):
    return s[::-1].translate(str.maketrans("ATCGatcg", "TAGCtagc"))

def op(fn):
    return gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn)

r1, r2, fa, tab, win_start, bc_start, bclen = sys.argv[1:8]
win_start, bc_start, bclen = int(win_start), int(bc_start), int(bclen)

with op(r1) as fq, open(fa, "w") as out:
    for head in fq:
        seq = fq.readline().strip()
        fq.readline()
        fq.readline()
        if len(seq) < 150:
            continue
        out.write(">%s\n%s\n" % (head[1:].split()[0], seq[win_start - 1:150]))

with op(r2) as fq, open(tab, "w") as out:
    out.write("read_id\tbarcode\n")
    for head in fq:
        seq = fq.readline().strip()
        fq.readline()
        fq.readline()
        if len(seq) < 150:
            continue
        out.write("%s\t%s\n" % (head[1:].split()[0],
                                rc(seq[bc_start - 1:bc_start - 1 + bclen])))
PY

# 3'PCS library: 88 bp window and barcode both from read 1
python3 - "${PCS3_1}" "${OUT}/3pcs.fa" "${OUT}/barcode_3pcs_table.txt" \
          "${PCS3_WIN}" "${BC_PCS3}" "${BCLENGTH}" <<'PY'
import gzip, sys

def op(fn):
    return gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn)

r1, fa, tab, win_start, bc_start, bclen = sys.argv[1:7]
win_start, bc_start, bclen = int(win_start), int(bc_start), int(bclen)

with op(r1) as fq, open(fa, "w") as fa_out, open(tab, "w") as tab_out:
    tab_out.write("read_id\tbarcode\n")
    for head in fq:
        seq = fq.readline().strip()
        fq.readline()
        fq.readline()
        if len(seq) < 150:
            continue
        rid = head[1:].split()[0]
        tab_out.write("%s\t%s\n" % (rid, seq[bc_start - 1:bc_start - 1 + bclen]))
        fa_out.write(">%s\n%s\n" % (rid, seq[win_start - 1:150]))
PY


### 2. align element windows to the element pool ###
bowtie2 --no-unal --norc -f -x ${INDEX} -U ${OUT}/5pcs.fa -p ${THREADS} \
  2> ${OUT}/align_5pcs.log | samtools view -b -@ ${THREADS} -o ${OUT}/dic_5pcs.bam - &
bowtie2 --no-unal --norc -f -x ${INDEX} -U ${OUT}/3pcs.fa -p ${THREADS} \
  2> ${OUT}/align_3pcs.log | samtools view -b -@ ${THREADS} -o ${OUT}/dic_3pcs.bam - &
wait


### 3. barcode counts in the DNA and cDNA libraries ###
count_library c1_35s ${CDNA1_1} ${CDNA1_2} &
count_library c2_35s ${CDNA2_1} ${CDNA2_2} &
count_library D_35s  ${DNA_1}   ${DNA_2} &
wait


### 4. barcode -> 5'PCS x 3'PCS combination ###
Rscript - <<'R_DICT'
suppressMessages(library(GenomicAlignments))
suppressMessages(library(dplyr))

out <- Sys.getenv("OUT")

bam5 <- readGAlignments(file.path(out, "dic_5pcs.bam"), use.names = TRUE)
bam3 <- readGAlignments(file.path(out, "dic_3pcs.bam"), use.names = TRUE)
p5 <- data.frame(reads_ID = names(bam5), seq_ID = seqnames(bam5))
p3 <- data.frame(reads_ID = names(bam3), seq_ID = seqnames(bam3))

bar5 <- read.delim(file.path(out, "barcode_5pcs_table.txt"),
                   sep = "", header = TRUE, stringsAsFactors = FALSE)
bar3 <- read.delim(file.path(out, "barcode_3pcs_table.txt"),
                   sep = "", header = TRUE, stringsAsFactors = FALSE)

# each library only carries its own end
p5 <- p5[!grepl("3'PCS|NOS", p5$seq_ID), ]
p3 <- p3[!grepl("5'PCS|35S", p3$seq_ID), ]

dic5 <- merge(p5, bar5, by.x = "reads_ID", by.y = "read_id")
colnames(dic5)[3] <- "barcode"
dic3 <- merge(p3, bar3, by.x = "reads_ID", by.y = "read_id")
colnames(dic3)[3] <- "barcode"

# one barcode -> one element at each end
dic5 <- dic5 %>% group_by(barcode) %>% filter(n_distinct(seq_ID) == 1) %>% ungroup()
dic3 <- dic3 %>% group_by(barcode) %>% filter(n_distinct(seq_ID) == 1) %>% ungroup()

# one barcode -> one combination
final <- merge(dic5[, c("barcode", "seq_ID")], dic3[, c("barcode", "seq_ID")], by = "barcode")
final$ID <- paste(final$seq_ID.x, final$seq_ID.y, sep = "_")
final_dic3 <- final %>%
  group_by(barcode) %>%
  filter(n_distinct(ID) == 1) %>%
  ungroup() %>%
  distinct()
colnames(final_dic3) <- c("barcode", "ID_5pcs", "ID_3pcs", "ID")

save(final_dic3, file = file.path(out, "dict.RData"))
cat("dict:", nrow(final_dic3), "barcodes ->", length(unique(final_dic3$ID)), "combinations\n")
R_DICT


### 5. activity of each combination ###
Rscript - <<'R_ACTIVITY'
suppressMessages(library(dplyr))

out <- Sys.getenv("OUT")
ref_id <- Sys.getenv("REF_ID")

read_count <- function(file, column) {
  x <- read.delim(file.path(out, file), sep = "", header = FALSE, stringsAsFactors = FALSE)
  colnames(x) <- c(column, "barcode")
  x
}

cnt <- read_count("D_35s_count.txt", "DNA")
cnt <- merge(cnt, read_count("c1_35s_count.txt", "cDNA1"), by = "barcode")
cnt <- merge(cnt, read_count("c2_35s_count.txt", "cDNA2"), by = "barcode")
cnt$exp1 <- cnt$cDNA1 / cnt$DNA
cnt$exp2 <- cnt$cDNA2 / cnt$DNA

load(file.path(out, "dict.RData"))
df_exp <- merge(final_dic3, cnt, by = "barcode")
df_exp <- filter(df_exp, DNA >= 10)

df_result <- df_exp %>%
  group_by(ID) %>%
  summarise(barcode_list = paste(barcode, collapse = ","),
            n_barcode = n(),
            avg_exp1 = mean(exp1, na.rm = TRUE),
            avg_exp2 = mean(exp2, na.rm = TRUE),
            ID_5pcs = first(ID_5pcs),
            ID_3pcs = first(ID_3pcs),
            .groups = "drop")

# normalise to the spike-in combination
ref <- which(df_result$ID == ref_id)
if (length(ref) == 0) {
  stop(sprintf("control combination %s is absent (too few reads?)", ref_id))
}
df_result$Exp1 <- df_result$avg_exp1 / df_result$avg_exp1[ref]
df_result$Exp2 <- df_result$avg_exp2 / df_result$avg_exp2[ref]
df_result$mean <- (df_result$Exp1 + df_result$Exp2) / 2

save(df_result, file = file.path(out, "df_result.RData"))
write.table(df_result, file.path(out, "df_result.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("df_result:", nrow(df_result), "combinations; control", ref_id, "avg_exp1 =",
    round(df_result$avg_exp1[ref], 6), "\n")
R_ACTIVITY
