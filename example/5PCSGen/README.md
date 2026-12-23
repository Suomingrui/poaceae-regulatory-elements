# 5PCSGen example

Run these commands from the repository root after [setting up Python](../../README.md#set-up-python). Choose a fresh output path for each run.

## Test training

We sampled [16 sequences](training_example.txt) from the 27,753 records in `poaceae_300bpconstru.txt`. Each sequence is 300 bases long. We used `random.Random(42).sample(range(1, N + 1), 16)` in Python, where `N` is the number of training records. We sorted the sampled row numbers to keep the training file order. [Source rows](source_rows.tsv) lists the one-based line numbers in both files, species names and transcript IDs.

We run one epoch in two batches starting from randomly initialised weights.

```sh
python -m pip install -r requirements.txt
python 5PCSGen/02a_train_gan.py --model 5PCSGen --train-txt example/5PCSGen/training_example.txt --out-dir runs/example/5PCSGen --epochs 1 --batch-size 8 --sample-count 4 --seed 42
```

Check the following outputs under `runs/example/5PCSGen/`.

| File or directory | Expected result |
| --- | --- |
| `gen_loss` and `disc_loss` | Two values in each file, one per batch |
| `model_save/1/gene_model/` and `model_save/1/disc_model/` | Each contains `saved_model.pb` and a `variables/` folder |
| `gene_seqs/1.txt` | Four lines, one per draw. A line can be empty after decoding. |

## Check pretrained inference

We generated [example_output.fa](example_output.fa) with the [pretrained 5PCSGen checkpoint](../../README.md#locate-the-model-files). This check runs independently of the training example.

```sh
python 5PCSGen/02b_generate.py --model 5PCSGen --checkpoint models/MODEL_5PCSGen --count 10 --seed 42 --output runs/5PCSGen.fa
```

Expect ten FASTA records in `runs/5PCSGen.fa` with the prefix `5PCSGen_`. Each record contains up to 300 bases. We use a fixed seed for comparison. TensorFlow and hardware differences can affect the decoded sequences.
