"""Combine 104 maize classifiers and export their mean and individual scores.

We use directory names to order the branches and record the mapping in branches.csv.
"""

import argparse
import csv
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--models-dir", type=Path, required=True, help="Directory with the 104 selected model folders")
    parser.add_argument("--out-dir", type=Path, required=True, help="New directory for the assembled model")
    args = parser.parse_args()

    from cistromer import BRANCHES, WINDOW, classifier_output
    from tensorflow import keras

    try:
        chosen = sorted(path for path in args.models_dir.iterdir()
                        if "MODEL" in path.name and (path / "saved_model.pb").is_file())
        if len(chosen) != BRANCHES:
            raise ValueError(f"expected {BRANCHES} selected SavedModels; found {len(chosen)}")
        if args.out_dir.exists():
            raise ValueError(f"{args.out_dir} already exists")
        weights = []
        for path in chosen:
            branch = keras.models.load_model(str(path), compile=False)
            if branch.input_shape != (None, WINDOW, 4) or branch.output_shape != (None, 2):
                raise ValueError(f"{path} must accept a 500-base window and return two probabilities")
            weights.append(branch.get_weights())
            del branch
            keras.backend.clear_session()

        inputs = keras.Input(shape=(WINDOW, 4))
        outputs = []
        for index, branch_weights in enumerate(weights):
            output = classifier_output(inputs, f"softmax_{index}")
            branch = keras.Model(inputs, output)
            branch.set_weights(branch_weights)
            branch.trainable = False
            outputs.append(output)
        mean = keras.layers.Average()(outputs)
        ensemble = keras.Model(inputs, [mean, [outputs]])
        args.out_dir.mkdir(parents=True, exist_ok=False)
        ensemble.save(str(args.out_dir / "model"), include_optimizer=False)
        with (args.out_dir / "branches.csv").open("x", newline="", encoding="utf-8") as target:
            writer = csv.writer(target)
            writer.writerow(["branch", "source_model"])
            writer.writerows((f"softmax_{index}", path.name) for index, path in enumerate(chosen))
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
