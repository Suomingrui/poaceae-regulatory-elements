# 3PCSGen example

Run these commands from the repository root after [setting up Python](../../README.md#set-up-python). Choose a fresh output path for each run.

## Test training

We selected [16 training sequences](training_example.txt) from 11 grass species in `poaceae_300bp_0.8+5_termi_constru.txt`. Each line contains one 300-base sequence. We list the corresponding training file line number, species and transcript ID in [source_rows.tsv](source_rows.tsv). Both files use one-based line numbers.

We run one epoch in two batches starting from randomly initialised weights.

```sh
python -m pip install -r requirements.txt
python 3PCSGen/02a_train_gan.py --model 3PCSGen --train-txt example/3PCSGen/training_example.txt --out-dir runs/example/3PCSGen --epochs 1 --batch-size 8 --sample-count 4 --seed 42
```

Check the following outputs under `runs/example/3PCSGen/`.

| File or directory | Expected result |
| --- | --- |
| `gen_loss` and `disc_loss` | Two values in each file, one per batch |
| `model_save/1/gene_model/` and `model_save/1/disc_model/` | Each contains `saved_model.pb` and a `variables/` folder |
| `gene_seqs/1.txt` | Four lines, one per draw. A line can be empty after decoding. |

## Check pretrained inference

We generated [example_output.fa](example_output.fa) with the [pretrained 3PCSGen checkpoint](../../README.md#locate-the-model-files). This check runs independently of the training example.

```sh
python 3PCSGen/02b_generate.py --model 3PCSGen --checkpoint models/MODEL_3PCSGen --count 10 --seed 42 --output runs/3PCSGen.fa
```

Expect ten FASTA records in `runs/3PCSGen.fa` with the prefix `3PCSGen_`. Each record contains up to 300 bases. We use a fixed seed for comparison. TensorFlow and hardware differences can affect the decoded sequences.
