# Training and sequence analysis

We use two sets of inputs. For 5PCSGen and 3PCSGen, we use separate sets of 300-base sequences from Poaceae. For Cistromer, we use maize peak coordinates and a reference genome. To run a pretrained model directly, see the [quick start](README.md#quick-start).

For short training runs, see the [model examples](README.md#examples).

## Model files

The four model files are available from [our Figshare dataset](https://figshare.com/s/1b1f6fcdfb8926c0a1b2).

| File | SHA-256 |
| --- | --- |
| `Data/MODEL_5PCSGen.zip` | `998ec1efcb865f99a4b5b663d643302be0bd4fcc24178946ac9b654bf64c3027` |
| `Data/MODEL_3PCSGen.zip` | `2493dc4adb538103725b02c8a2f4f78a256023a1c571b8038be77d4b7289aff6` |
| `Data/MODEL_CistromerA.rar` | `f421111e5bb8c3fd8f718afbb027891427a69b35079048aa51a64f168682cc2f` |
| `Data/MODEL_CistromerB.rar` | `4e93f00004b8fcad31a5752434c789844db5f603375de6900ac4127bc99a540c` |

## Software

Run the commands from the repository root in the Python 3.11 environment described in the README. Install the training and evaluation dependencies with the following command.

```sh
python -m pip install -r requirements.txt
```

We use R 4.5 and Bioconductor 3.22 for sequence extraction and statistical analysis. Run the installation commands in R.

```r
install.packages(c("optparse", "data.table", "dplyr", "ggplot2", "BiocManager"))
BiocManager::install(c("Biostrings", "GenomicRanges", "GenomicFeatures", "GenomicAlignments",
                      "IRanges", "Rsamtools", "txdbmaker", "BSgenome"), version = "3.22")
```

For motif scanning, install FIMO from MEME Suite and make `fimo` available on your path. You can also pass the executable path with `--fimo`. [FIMO manual](https://meme-suite.org/meme/doc/fimo.html)

For the barcode-based assays, install `bowtie2`, `samtools` and PANDAseq and make them available on your path. See [Barcode-based activity assays](#barcode-based-activity-assays).

## PCS training sequences

The training sequences are listed in Supplementary Table S2 of our paper: the `5′ PCS` sheet for 5PCSGen and the `3′ PCS` sheet for 3PCSGen. After downloading, rename the `Species` and `PCS Sequence` columns to `species` and `seq` and export the sheet as CSV.

We use a plain text file with one 300-base DNA sequence per line for each model. To convert a window CSV with `species` and `seq` columns, run the following commands. We preserve row order and skip empty sequences, rows labelled `Aly` and sequences containing uppercase `N`.

```sh
python 5PCSGen/01b_prepare_training_text.py --input data/5pcs-training.csv --output runs/5pcs-training.txt
python 3PCSGen/01b_prepare_training_text.py --input data/3pcs-training.csv --output runs/3pcs-training.txt
```

## Generator training and evaluation

### Train the generators

```sh
python 5PCSGen/02a_train_gan.py --model 5PCSGen --train-txt runs/5pcs-training.txt --out-dir runs/5pcs-gan
python 3PCSGen/02a_train_gan.py --model 3PCSGen --train-txt runs/3pcs-training.txt --out-dir runs/3pcs-gan
```

We use a Wasserstein GAN with a gradient penalty of 10 and five critic updates per generator update. The defaults are 1,000 epochs and 512 sequences per batch. We save the generator and critic for every epoch and decode 20,000 samples per epoch.

| Path within a run | Contents |
| --- | --- |
| `model_save/<epoch>/gene_model/` | Generator checkpoint for `02b_generate.py` |
| `model_save/<epoch>/disc_model/` | Critic checkpoint |
| `gene_seqs/<epoch>.txt` | Decoded records for that epoch |
| `disc_loss` and `gen_loss` | Batch losses, with a corresponding SVG plot for each |

### Evaluate generated sequences

```sh
python 5PCSGen/03_evaluate_discriminator.py --model 5PCSGen --natural runs/5pcs-training.txt --generated-dir runs/5pcs-gan/gene_seqs --out-dir runs/5pcs-evaluation
python 3PCSGen/03_evaluate_discriminator.py --model 3PCSGen --natural runs/3pcs-training.txt --generated-dir runs/3pcs-gan/gene_seqs --out-dir runs/3pcs-evaluation
```

For each selected epoch, we fit a separate CNN to distinguish natural from generated sequences. We sample up to 20,000 natural records and an equal number of generated records. We keep the same natural 80/20 split across epochs and split the generated records for each epoch. We use the validation portion for both early stopping and the reported metrics.

Set `--first-epoch`, `--last-epoch` and `--step` to select the files to evaluate. Each selected file must contain at least as many eligible records as the natural sample. Set `--max-sequences` to limit the sample size per group.

We report accuracy by epoch in `pro_acc.csv` or `ter_acc.csv`. The `diagnostics.csv` table includes ROC AUC and the minimum, median and maximum decoded lengths. Empty records enter the CNN as all-zero inputs, so check the length distribution when interpreting the scores.

## GC content and TATA motifs

```sh
Rscript 5PCSGen/04_compare_sequences.R --model 5PCSGen --natural runs/5pcs-training.txt --generated runs/5pcs-gan/gene_seqs/1000.txt --out-dir runs/5pcs-composition
Rscript 3PCSGen/04_compare_sequences.R --model 3PCSGen --natural data/3pcs-training.csv --natural-format csv --generated runs/3pcs-gan/gene_seqs/1000.txt --out-dir runs/3pcs-composition
```

The examples compare the natural sequences with samples from epoch 1000. Select the input file for the epoch of interest. The two format arguments accept `txt` for one sequence per line, `csv` for comma-separated tables and `percent` for tables separated by `%`. Both table formats require a `seq` column.

We calculate the GC fraction of each nonempty sequence as `(number of G bases + number of C bases) / sequence length`. Each sequence contributes equally to the group mean and sample standard deviation in `gc_summary.csv`.

- **5PCSGen.** We compare the fractions using Welch’s t-test and the two-sample Kolmogorov–Smirnov test. We report the statistics and p-values in `gc_tests.csv`. For each sequence, we record the first occurrence of each of `TATAAAA`, `TATAAAT`, `TATATAT` and `TATATAA` in `tata_positions.csv`. Positions start at 1.
- **3PCSGen.** We exclude natural sequences containing uppercase `N`. We summarize all retained sequences and restrict the histogram to GC fractions strictly between 0.2 and 0.7.

## Maize motif analysis

Download the maize motif library from [PlantTFDB](https://planttfdb.gao-lab.org/download/motif/Zma_TF_binding_motifs.meme.gz) and decompress it to `data/Zma_TF_binding_motifs.meme`. Use a maize motif library in MEME format and separate FASTA files for natural and generated sequences. Give each sequence a unique identifier within its group.

```sh
python 5PCSGen/05a_scan_motifs.py --motifs data/Zma_TF_binding_motifs.meme --natural data/zma_proseq.fa --generated data/generate_proseq.fa --out-dir runs/fimo
Rscript 5PCSGen/05b_summarize_motifs.R --natural runs/fimo/natural/fimo.tsv --generated runs/fimo/generated/fimo.tsv --out-dir runs/motif-summary
```

We run FIMO with a p-value threshold of `1e-4` and a maximum of 100,000,000 stored scores. If you already have `fimo.tsv` or `fimo.txt` tables, run the summary command directly with those paths.

We retain positive-strand hits independently in each group. Each row in `motif_positions.csv` records one hit. For `motif_width.csv`, we merge overlapping hit intervals within each sequence and count the covered bases. A sequence contributes one width if it has at least one retained hit. The two SVG plots show the distributions of hit starts and covered bases.

## Maize Cistromer classifiers

### Prepare FASTA records

Use a maize B73 RefGen_v4 FASTA with its index and one tab-delimited `<factor>.peak` file per transcription factor. The first three columns give the chromosome, start and end. Match chromosome identifiers to the FASTA.

The 104 peak files are provided in [data/maize-peaks.zip](data/maize-peaks.zip); extract them to `data/maize-peaks/` before running the commands. The genome FASTA and its index are not included; download the assembly from the link in [REFERENCES.md](REFERENCES.md#cistromera-and-cistromerb).

```sh
Rscript Cistromer/01a_extract_peak_and_non_peak_segments.R --peaks-dir data/maize-peaks --reference-fasta data/maize-v4/genome.fa --out-dir runs/cistromer-sets
Rscript Cistromer/01b_create_random_seqs.R --output runs/cistromer-sets/rand_seqs.fa --seed 42
```

We center a 2,000-base window on each peak and keep windows within the reference boundaries. For CistromerA, we exclude genomic background windows that overlap a retained positive window. The sampler uses the first ten reference contigs by default. Use `--chromosomes` to specify their order explicitly. For CistromerB, we draw each base of the random background sequences with equal probability.

### Fit classifiers

Replace `TF` with the basename of a peak file. For each factor, use the same positive FASTA for both models and choose the corresponding negative FASTA.

```sh
python Cistromer/02_train_cistromer_classifier.py --positive runs/cistromer-sets/TF%pos.fa --negative runs/cistromer-sets/TF%neg.fa --sampling down --out-dir runs/cistromer-a-classifiers
python Cistromer/02_train_cistromer_classifier.py --positive runs/cistromer-sets/TF%pos.fa --negative runs/cistromer-sets/rand_seqs.fa --sampling down --out-dir runs/cistromer-b-classifiers
```

The final character of each FASTA identifier gives the fold number, 1 through 5. We take the central 500 bases of each record. The default `--sampling down` keeps the first records in each class up to the size of the smaller class. The optional `--sampling up` repeats records in file order up to the size of the larger class.

We balance the input classes before splitting by fold. Within each split, we pair positive and negative records in order and use complete pairs. Each fold serves once as the validation set. The output directory names include the factor, window length, fold, sampling mode, validation accuracy and ROC AUC.

### Assemble the ensembles

Place the 104 selected classifier directories for each ensemble under its own input directory. Each classifier directory must contain `MODEL` in its name and a `saved_model.pb` file.

```sh
python Cistromer/03_make_cistromer.py --models-dir data/cistromer-a-chosen --out-dir runs/cistromer-a-ensemble
python Cistromer/03_make_cistromer.py --models-dir data/cistromer-b-chosen --out-dir runs/cistromer-b-ensemble
```

We order classifiers by directory name and write the branch assignments to `branches.csv`. The `model/` directory holds the ensemble. Use the matching branch table to associate each score column with a transcription factor. [Score maize windows](README.md#score-maize-windows)

### In silico evolution

```sh
python Cistromer/05_in_silico_evolution.py --cistromer-a models/MODEL_CistromerA --cistromer-b models/MODEL_CistromerB --fitness both --length 270 --seed 42 --out-dir runs/cistromer-evolution
```

We score a population of 100 sequences over 30 generations by default. Each 500-base input contains a 270-base central segment with N padding. The fitness options are `nonTF` for CistromerA, `random` for CistromerB and `both` for the mean of their scores.

Use `scored_seq.csv` to match sequences to `excitation1.csv` and `excitation2.csv` by row and column. The rows represent the initial population, each generation before selection and the final selected population. Columns represent population members. In `seq.csv`, the first row reflects the first crossover when at least one generation runs. The `excitation_detailed*` tables give the 104 branch scores for each member of the first and final populations, with one classifier per row.

## Barcode-based activity assays

We analyse the dualMPRA and upstream-enhancer MPRA barcode libraries with two Bash scripts. They require `bowtie2`, `samtools`, PANDAseq, the R packages `GenomicAlignments` and `dplyr`, and Bash with `gzip`, `bzip2`, `awk`, `sort` and `uniq`. Run them from the repository root and pass an output directory that does not exist yet.

### dualMPRA

```sh
bash 06a_run_dualMPRA.sh <5′ PCS R1> <5′ PCS R2> <3′ PCS R1> \
    <cDNA1 R1> <cDNA1 R2> <cDNA2 R1> <cDNA2 R2> <DNA R1> <DNA R2> <element fasta> [out dir]
```

- `5′ PCS R1`, `5′ PCS R2` are the R1 and R2 files for building the barcode–5′ PCS correspondence.
- `3′ PCS R1` refers to the R1 file for building the barcode–3′ PCS correspondence.
- `cDNA1 R1`, `cDNA1 R2` are the R1 and R2 files of cDNA library 1 for measuring the activity.
- `cDNA2 R1`, `cDNA2 R2` are the R1 and R2 files of cDNA library 2 for measuring the activity.
- `DNA R1`, `DNA R2` are the R1 and R2 files of the DNA library for measuring the activity.
- `element fasta` refers to the element pool FASTA for building the barcode–PCS correspondence.
- `out dir` refers to the output directory (optional, default `pcs_out`).

1. **Dictionary.** We use the 5′ PCS library (read 1 and read 2), the 3′ PCS library (read 1) and the element pool FASTA. We extract barcodes and the 5′ PCS and 3′ PCS sequences from the reads, align the sequences to the element pool with bowtie2 and link each barcode to one 5′ PCS × 3′ PCS combination.
2. **Activity.** We count each barcode in both cDNA libraries and the DNA library. For each combination, we average the cDNA/DNA ratios across its barcodes and normalise the result to `35S_mini_NOS`.

### upstream-enhancer MPRA

```sh
bash 06b_run_upstream-enhancer-MPRA.sh <dict reads> <pool fasta> \
    <DNA1 R1> <DNA1 R2> <DNA2 R1> <DNA2 R2> <cDNA1 R1> <cDNA1 R2> <cDNA2 R1> <cDNA2 R2> [out dir]
```

- `dict reads` refers to the dictionary reads for building the barcode–enhancer correspondence.
- `pool fasta` refers to the enhancer pool FASTA for building the barcode–enhancer correspondence.
- `DNA1 R1`, `DNA1 R2` are the R1 and R2 files of DNA library 1 for measuring the activity.
- `DNA2 R1`, `DNA2 R2` are the R1 and R2 files of DNA library 2 for measuring the activity.
- `cDNA1 R1`, `cDNA1 R2` are the R1 and R2 files of cDNA library 1 for measuring the activity.
- `cDNA2 R1`, `cDNA2 R2` are the R1 and R2 files of cDNA library 2 for measuring the activity.
- `out dir` refers to the output directory (optional, default `enh_code_out`).

1. **Dictionary.** We extract barcodes and enhancer sequences from the dictionary reads, align the sequences to the enhancer pool with bowtie2 and link each barcode to one enhancer.
2. **Activity.** We use the DNA library 1, DNA library 2, cDNA library 1 and cDNA library 2 reads (read 1 and read 2 each). We count the barcodes in the DNA and cDNA libraries, divide each cDNA count by the mean DNA count for that barcode, average the ratios for each enhancer and normalise the result to the 35S enhancer.
