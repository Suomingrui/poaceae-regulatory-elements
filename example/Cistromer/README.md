# Cistromer example

Run these commands from the repository root after [setting up Python](../../README.md#set-up-python). Choose fresh output directories for each run.

## Test classifier training

We use artificial class labels to test the two training commands. The three FASTA files each contain ten synthetic 2,000-base records. The final character of each identifier assigns a fold from 1 to 5, with two records per fold in each file. Both runs use `toy%pos.fa` for the positive class. We use `toy%neg.fa` for the first negative set and `toy%random.fa` for the second.

```sh
python -m pip install -r requirements.txt
python Cistromer/02_train_cistromer_classifier.py --positive example/Cistromer/toy%pos.fa --negative example/Cistromer/toy%neg.fa --sampling down --epochs 1 --seed 42 --out-dir runs/example/CistromerA
python Cistromer/02_train_cistromer_classifier.py --positive example/Cistromer/toy%pos.fa --negative example/Cistromer/toy%random.fa --sampling down --epochs 1 --seed 42 --out-dir runs/example/CistromerB
```

Each command fits one classifier per fold. Check for five directories beginning with `MODEL%` in each output folder, each with a `saved_model.pb` file. We use the fold counts to check the training workflow. The labels have no biological interpretation.

## Check pretrained ensemble scores

We scored the three synthetic 500-base records in [input.fa](input.fa) using the [pretrained ensembles](../../README.md#locate-the-model-files). Each ensemble contains 104 classifiers. This step runs independently of the five-fold training example.

```sh
python Cistromer/04_score_cistromer.py --checkpoint models/MODEL_CistromerA --input example/Cistromer/input.fa --output runs/cistromer_a.csv
python Cistromer/04_score_cistromer.py --checkpoint models/MODEL_CistromerB --input example/Cistromer/input.fa --output runs/cistromer_b.csv
```

Compare the CSV files with [output_A.csv](output_A.csv) and [output_B.csv](output_B.csv). Each has one header and three data rows in FASTA order. The 106 columns contain `id`, `ensemble` and 104 individual probabilities. The ensemble score is the mean of the individual probabilities. Small numerical differences can arise across hardware and TensorFlow builds.
