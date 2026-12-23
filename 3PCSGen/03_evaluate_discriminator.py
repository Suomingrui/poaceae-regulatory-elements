"""Measure how well a CNN distinguishes generated sequences from natural sequences.

We fit a separate classifier for each selected GAN epoch and report accuracy
and ROC AUC on the validation split used for early stopping.
"""

import argparse
import csv
import random
from pathlib import Path

from arguments import GAN_NAMES, nonnegative_int, positive_int


def evaluate(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from sklearn.metrics import roc_auc_score
    from tensorflow import keras
    from tensorflow.keras import layers

    from gan_models import SEQUENCE_LENGTH
    from sequence_io import one_hot, read_lines

    def split(values):
        train_index = random.sample(range(len(values)), int(0.8 * len(values)))
        test_index = list(set(range(len(values))).difference(train_index))
        return values[train_index], values[test_index]

    def join_and_shuffle(natural, generated):
        dataset = np.concatenate((natural, generated))
        labels = np.concatenate((np.ones(len(natural)), np.zeros(len(generated))))
        order = np.random.permutation(len(labels))
        return dataset[order], keras.utils.to_categorical(labels[order], 2)

    def classifier():
        return keras.Sequential([
            keras.Input(shape=(SEQUENCE_LENGTH, 4)),
            layers.Conv1D(256, 6, padding="same"),
            layers.Conv1D(256, 6, padding="same"),
            layers.Dropout(0.2),
            layers.MaxPooling1D(6),
            layers.Conv1D(32, 6, padding="same"),
            layers.Conv1D(32, 6, padding="same"),
            layers.Dropout(0.2),
            layers.MaxPooling1D(6),
            layers.Flatten(),
            layers.Dense(128, activation="relu"),
            layers.Dense(2, activation="softmax"),
        ])

    if args.seed is not None:
        keras.utils.set_random_seed(args.seed)
    natural = [seq for seq in read_lines(args.natural) if "N" not in seq]
    size = min(len(natural), args.max_sequences)
    if size < 2:
        raise ValueError("evaluation requires at least two natural sequences")
    files = [(epoch, args.generated_dir / f"{epoch}.txt")
             for epoch in range(args.first_epoch, args.last_epoch + 1, args.step)]
    missing = [str(path) for _, path in files if not path.is_file()]
    if missing:
        raise ValueError(f"{len(missing)} generated files are missing; first missing file is {missing[0]}")

    natural = one_hot(random.sample(natural, size), SEQUENCE_LENGTH)
    # Advance the random stream by one draw before fixing the natural split across epochs.
    random.sample(range(size), int(0.8 * size))
    natural_train, natural_test = split(natural)
    args.out_dir.mkdir(parents=True, exist_ok=False)
    records = []

    for epoch, path in files:
        generated = read_lines(path)
        lengths = [len(seq) for seq in generated]
        eligible = [seq for seq in generated if "N" not in seq]
        if len(eligible) < size:
            raise ValueError(f"{path} has {len(eligible)} eligible sequences; expected at least {size}")
        gen_train, gen_test = split(one_hot(random.sample(eligible, size), SEQUENCE_LENGTH))
        train_x, train_y = join_and_shuffle(natural_train, gen_train)
        test_x, test_y = join_and_shuffle(natural_test, gen_test)
        keras.backend.clear_session()
        model = classifier()
        model.compile(
            optimizer=keras.optimizers.Adam(0.001, beta_1=0.9, beta_2=0.999),
            loss="binary_crossentropy", metrics=["accuracy"],
        )
        stop = keras.callbacks.EarlyStopping(monitor="val_loss", patience=4, restore_best_weights=True)
        model.fit(train_x, train_y, validation_data=(test_x, test_y), callbacks=[stop],
                  batch_size=256, epochs=args.cnn_epochs, verbose=0)
        probability = model.predict(test_x, verbose=0)[:, 1]
        accuracy = np.mean(np.around(probability) == test_y[:, 1])
        auc = roc_auc_score(test_y[:, 1], probability)
        records.append((accuracy, epoch, auc, min(lengths), np.median(lengths), max(lengths)))
        print(f"Epoch {epoch}: accuracy {accuracy:.4f}, AUC {auc:.4f}")

    csv_name, figure_name = {
        "5PCSGen": ("pro_acc.csv", "pred_1000acc.svg"),
        "3PCSGen": ("ter_acc.csv", "pred_1000_bacc.svg"),
    }[args.model]
    with (args.out_dir / csv_name).open("x", newline="", encoding="ascii") as output:
        writer = csv.writer(output)
        writer.writerow(["acc", "iter"])
        writer.writerows(record[:2] for record in records)
    with (args.out_dir / "diagnostics.csv").open("x", newline="", encoding="ascii") as output:
        writer = csv.writer(output)
        writer.writerow(["acc", "iter", "auc", "min_length", "median_length", "max_length"])
        writer.writerows(records)

    figure, axes = plt.subplots()
    axes.plot([row[1] for row in records], [row[0] for row in records])
    axes.set(xlabel="Iteration", ylabel="acc")
    figure.savefig(args.out_dir / figure_name, dpi=600)
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=GAN_NAMES, required=True)
    parser.add_argument("--natural", type=Path, required=True)
    parser.add_argument("--generated-dir", type=Path, required=True, help="Directory with numbered epoch TXT files")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--max-sequences", type=positive_int, default=20000)
    parser.add_argument("--first-epoch", type=positive_int, default=1)
    parser.add_argument("--last-epoch", type=positive_int, default=1000)
    parser.add_argument("--step", type=positive_int, default=1)
    parser.add_argument("--cnn-epochs", type=positive_int, default=30)
    parser.add_argument("--seed", type=nonnegative_int)
    args = parser.parse_args()
    if args.first_epoch > args.last_epoch:
        parser.error("--first-epoch must be at most --last-epoch")
    if args.out_dir.exists():
        parser.error(f"{args.out_dir} already exists")
    try:
        evaluate(args)
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
