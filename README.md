# Poaceae regulatory sequence models

We developed 5PCSGen and 3PCSGen to generate regulatory sequences from the 5′ and 3′ ends of grass genes. We use CistromerA and CistromerB to score maize DNA sequences with ensembles of transcription factor binding classifiers.

| Model | Task | Input | Output |
| --- | --- | --- | --- |
| 5PCSGen | Generate sequences spanning promoter and 5′ UTR regions | Number of sequences | FASTA or plain text |
| 3PCSGen | Generate sequences spanning 3′ UTR and terminator regions | Number of sequences | FASTA or plain text |
| CistromerA | Score maize sequences using genomic background windows as the negative class | FASTA, 500 bases per record | Ensemble and individual classifier scores |
| CistromerB | Score maize sequences using random DNA as the negative class | FASTA, 500 bases per record | Ensemble and individual classifier scores |

[Examples](#examples) · [Quick start](#quick-start) · [Train the models](#train-the-models) · [Workflow guide](WORKFLOWS.md) · [Reference genomes](REFERENCES.md)

## Repository guide

We number the analysis steps within each model directory. Letters mark parts of the same step. Python modules without a number provide functions used by the scripts.

| Directory | Steps |
| --- | --- |
| [5PCSGen](5PCSGen/) | 01 Prepare training sequences · 02 Train and generate · 03 Evaluate · 04 Compare composition · 05 Scan and summarise motifs |
| [3PCSGen](3PCSGen/) | 01 Prepare training sequences · 02 Train and generate · 03 Evaluate · 04 Compare composition |
| [Cistromer](Cistromer/) | 01 Prepare FASTA inputs · 02 Fit classifiers · 03 Assemble ensembles · 04 Score sequences · 05 Run in silico evolution |

We use [dualMPRA](06a_run_dualMPRA.sh) and [upstream-enhancer MPRA](06b_run_upstream-enhancer-MPRA.sh) to measure element activity in step 06. Both scripts are in the repository root.

## Quick start

Run all commands from the repository root. To test training with the included data, set up Python and follow one of the [examples](#examples). For inference, we use TensorFlow SavedModel checkpoints distributed separately on Figshare.

### Set up Python

We use Python 3.11, TensorFlow 2.15.1 and Keras 2.15.0 for inference.

**Linux and macOS**

```sh
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-inference.txt
```

**Windows PowerShell**

```powershell
py -3.11 -m venv .venv
./.venv/Scripts/python.exe -m pip install -r requirements-inference.txt
```

In PowerShell, use `./.venv/Scripts/python.exe` in place of `python` in the examples below if the environment is inactive.

## Examples

We sampled the PCS examples from the training files used for each generator. We use synthetic records for the Cistromer software tests. Each example includes a one-epoch training command that runs without pretrained weights. Install the training dependencies in the environment above.

```sh
python -m pip install -r requirements.txt
```

| Example | Training data | Reference output from pretrained models |
| --- | --- | --- |
| [5PCSGen](example/5PCSGen/README.md) | [16 training records](example/5PCSGen/source_rows.tsv), 300 bases each | [10 FASTA records](example/5PCSGen/example_output.fa) |
| [3PCSGen](example/3PCSGen/README.md) | [16 training records](example/3PCSGen/source_rows.tsv), 300 bases each | [10 FASTA records](example/3PCSGen/example_output.fa) |
| [Cistromer](example/Cistromer/README.md) | Two classes per run with five fold labels | Scores for three windows from [CistromerA](example/Cistromer/output_A.csv) and [CistromerB](example/Cistromer/output_B.csv) |

We use these data to check that the software runs. The small training runs cannot establish model accuracy. For the reference outputs, we used the pretrained models described below.

## Pretrained inference

### Locate the model files

Download the model files from [our Figshare dataset](https://figshare.com/s/1b1f6fcdfb8926c0a1b2). In the complete download, the four files are in `Data/`. Extract the model folders under `models/` using a ZIP or RAR extractor.

| Model file | Directory for `--checkpoint` |
| --- | --- |
| `MODEL_5PCSGen.zip` | `models/MODEL_5PCSGen` |
| `MODEL_3PCSGen.zip` | `models/MODEL_3PCSGen` |
| `MODEL_CistromerA.rar` | `models/MODEL_CistromerA` |
| `MODEL_CistromerB.rar` | `models/MODEL_CistromerB` |

The checkpoint directory should contain `saved_model.pb`, `keras_metadata.pb` and a `variables/` directory. [File checksums](WORKFLOWS.md#model-files)

### Generate sequences

Choose the command for the region of interest. Each example writes ten FASTA records. Use `--count` to set the number of draws, `--seed` to set the random seed and `--format txt` to write one sequence per line. Match `--model` to the checkpoint so that the FASTA identifiers carry the correct model name.

```sh
python 5PCSGen/02b_generate.py --model 5PCSGen --checkpoint models/MODEL_5PCSGen --count 10 --seed 42 --output runs/5PCSGen.fa
python 3PCSGen/02b_generate.py --model 3PCSGen --checkpoint models/MODEL_3PCSGen --count 10 --seed 42 --output runs/3PCSGen.fa
```

We decode 300 positions per draw. At each position, we round the four base probabilities and retain the position if the rounded values sum to one. We then call the base with the highest probability. A record can therefore contain fewer than 300 bases, including zero if all positions are excluded.

### Score maize windows

Use the example FASTA below or replace it with a file containing one or more 500-base records. We include three synthetic records in [input.fa](example/Cistromer/input.fa). We encode A, C, G and T in that order and represent N by four zeros.

```sh
python Cistromer/04_score_cistromer.py --checkpoint models/MODEL_CistromerA --input example/Cistromer/input.fa --output runs/cistromer_a.csv
python Cistromer/04_score_cistromer.py --checkpoint models/MODEL_CistromerB --input example/Cistromer/input.fa --output runs/cistromer_b.csv
```

The output CSV has one row per input record. `id` is the first word in the FASTA header. `ensemble` is the mean probability assigned to the peak class across 104 classifiers. Columns `softmax_0` through `softmax_103` give the individual probabilities in model order.

## Train the models

Run these commands from the repository root in the Python 3.11 environment above. We train from sequence files and write the fitted models to new directories under `runs/`. Supply the training files for the model of interest. The pretrained checkpoints are optional for training.

```sh
python -m pip install -r requirements.txt
```

### 5PCSGen and 3PCSGen

We use one 300-base DNA sequence per line, without FASTA headers. Place the prepared text files at the paths below or pass their locations with `--train-txt`. The training sequences are listed in Supplementary Table S2 of our paper (sheets `5′ PCS` and `3′ PCS`); rename the `Species` and `PCS Sequence` columns to `species` and `seq` before conversion. For CSV input, see [PCS training sequences](WORKFLOWS.md#pcs-training-sequences).

```sh
python 5PCSGen/02a_train_gan.py --model 5PCSGen --train-txt runs/5pcs-training.txt --out-dir runs/5pcs-gan
python 3PCSGen/02a_train_gan.py --model 3PCSGen --train-txt runs/3pcs-training.txt --out-dir runs/3pcs-gan
```

Each command trains one model. The defaults are `--epochs 1000`, `--batch-size 512` and `--sample-count 20000`. We save the generator, critic and decoded sequences after each epoch. For example, to use the first 3PCSGen checkpoint, run the following command.

```sh
python 3PCSGen/02b_generate.py --model 3PCSGen --checkpoint runs/3pcs-gan/model_save/1/gene_model --count 10 --seed 42 --output runs/3pcs-epoch-1.fa
```

Use the corresponding `model_save/<epoch>/gene_model` directory for any saved epoch. See [training outputs and evaluation](WORKFLOWS.md#generator-training-and-evaluation).

### CistromerA and CistromerB

We fit a classifier for each maize transcription factor. Each training FASTA contains 2,000-base records with identifiers ending in the fold number (1–5). We use the central 500 bases. In the commands below, replace `TF` with the factor name from the [FASTA preparation step](WORKFLOWS.md#prepare-fasta-records).

```sh
python Cistromer/02_train_cistromer_classifier.py --positive runs/cistromer-sets/TF%pos.fa --negative runs/cistromer-sets/TF%neg.fa --sampling down --out-dir runs/cistromer-a-classifiers
python Cistromer/02_train_cistromer_classifier.py --positive runs/cistromer-sets/TF%pos.fa --negative runs/cistromer-sets/rand_seqs.fa --sampling down --out-dir runs/cistromer-b-classifiers
```

For A we use genomic background sequences. For B we use random sequences. Each command fits five folds for one factor. Repeat for each factor and put the 104 selected classifier directories for each ensemble in its own folder. See [ensemble inputs](WORKFLOWS.md#assemble-the-ensembles).

```sh
python Cistromer/03_make_cistromer.py --models-dir data/cistromer-a-chosen --out-dir runs/cistromer-a-ensemble
python Cistromer/03_make_cistromer.py --models-dir data/cistromer-b-chosen --out-dir runs/cistromer-b-ensemble
```

We save the ensemble in `model/` and its branch order in `branches.csv` under each output directory. Use that `model/` directory as the checkpoint for [scoring](#score-maize-windows).

## Measure element activity

We analyse the barcode-based dualMPRA and upstream-enhancer MPRA libraries with two Bash pipelines. We use `bowtie2`, `samtools`, PANDAseq and the R packages `GenomicAlignments` and `dplyr`. See [Barcode-based activity assays](WORKFLOWS.md#barcode-based-activity-assays) for the commands and the two processing steps.
