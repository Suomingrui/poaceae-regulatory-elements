"""Fit a maize peak classifier for each of five validation folds.

FASTA identifiers carry the fold number. We use the central segment of each
window and save each fitted model with its validation accuracy and ROC AUC.
"""

import argparse
from pathlib import Path

from arguments import nonnegative_int, positive_int


def train(args):
    import numpy as np
    from sklearn.metrics import roc_auc_score
    from tensorflow import keras

    from cistromer import classifier_output
    from sequence_io import one_hot, read_fasta

    def collect(path, label):
        records = [(sequence, identifier, label) for identifier, sequence in read_fasta(path)]
        if not records or any(len(sequence) != 2000 for sequence, _, _ in records):
            raise ValueError(f"{path} must contain one or more 2,000-base records")
        return records

    def repeat_to(records, size):
        repetitions, remainder = divmod(size, len(records))
        return records * repetitions + records[:remainder]

    def split_fold(pos, neg, fold, *, validation):
        # Each complete pair contributes one example of each class.
        pos_fold = (row for row in pos if row[1].endswith(fold) == validation)
        neg_fold = (row for row in neg if row[1].endswith(fold) == validation)
        paired = [row for pair in zip(pos_fold, neg_fold) for row in pair]
        if not paired:
            raise ValueError(f"fold {fold} requires both classes in the training and validation sets")
        offset = 1000 - args.length // 2
        sequences = [seq[offset:offset + args.length] for seq, _, _ in paired]
        labels = [label for _, _, label in paired]
        return one_hot(sequences, args.length, exact=True), keras.utils.to_categorical(labels, 2)

    if args.seed is not None:
        keras.utils.set_random_seed(args.seed)
    positive = collect(args.positive, 1)
    negative = collect(args.negative, 0)
    if args.sampling == "down":
        size = min(len(positive), len(negative))
        positive, negative = positive[:size], negative[:size]
    else:
        size = max(len(positive), len(negative))
        positive, negative = repeat_to(positive, size), repeat_to(negative, size)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    for fold in "12345":
        train_x, train_y = split_fold(positive, negative, fold, validation=False)
        test_x, test_y = split_fold(positive, negative, fold, validation=True)
        keras.backend.clear_session()
        inputs = keras.Input(shape=(args.length, 4))
        model = keras.Model(inputs, classifier_output(inputs))
        stop = keras.callbacks.EarlyStopping(monitor="val_loss", patience=2, restore_best_weights=True)
        model.compile(loss="binary_crossentropy", optimizer="Adam", metrics=["accuracy"])
        model.fit(train_x, train_y, batch_size=256, epochs=args.epochs,
                  validation_data=(test_x, test_y), callbacks=[stop], verbose=2)
        _, accuracy = model.evaluate(test_x, test_y, verbose=0)
        auc = roc_auc_score(np.argmax(test_y, axis=1), model.predict(test_x, verbose=0)[:, 1])
        # Ensemble assembly uses the filenames to order the classifiers.
        name = args.positive.name.removesuffix("%pos.fa").removesuffix(".fa")
        filename = f"MODEL%{args.index}%{name}%{args.length}%{fold}%{args.sampling}%{accuracy}%{auc}"
        destination = args.out_dir / filename
        if destination.exists():
            raise ValueError(f"{destination} already exists")
        model.save(str(destination), include_optimizer=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--positive", type=Path, required=True, help="Peak FASTA for a single maize factor")
    parser.add_argument("--negative", type=Path, required=True,
                        help="Matched non-peak FASTA for A or the random FASTA for B")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--index", type=nonnegative_int, default=0, help="Factor index written in the output names")
    parser.add_argument("--length", type=positive_int, default=500, help="Even central crop length")
    parser.add_argument("--sampling", choices=["down", "up"], default="down",
                        help="Class sampling mode (default: %(default)s)")
    parser.add_argument("--epochs", type=positive_int, default=40)
    parser.add_argument("--seed", type=nonnegative_int)
    args = parser.parse_args()
    if args.length > 2000 or args.length % 2:
        parser.error("--length must be even and at most 2000")
    try:
        train(args)
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
