"""Score 500-base FASTA records with CistromerA or CistromerB.

Each CSV row contains the record ID, the ensemble mean and 104 branch scores.
"""

import argparse
import csv
from pathlib import Path

from arguments import positive_int


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--input", type=Path, required=True, help="FASTA with 500-base windows")
    parser.add_argument("--output", type=Path, required=True, help="Output CSV")
    parser.add_argument("--batch-size", type=positive_int, default=16)
    args = parser.parse_args()
    if args.output.exists():
        parser.error(f"{args.output} already exists")

    from cistromer import BRANCHES, class_one_scores, load_ensemble
    from sequence_io import read_fasta

    try:
        records = list(read_fasta(args.input))
        if not records:
            raise ValueError("the input FASTA is empty")
        identifiers, windows = zip(*records)
        model = load_ensemble(args.checkpoint)
        average, heads = class_one_scores(model, windows, args.batch_size)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("x", newline="", encoding="utf-8") as target:
            writer = csv.writer(target)
            writer.writerow(["id", "ensemble", *[f"softmax_{i}" for i in range(BRANCHES)]])
            writer.writerows((identifier, float(score), *head.tolist())
                             for identifier, score, head in zip(identifiers, average, heads))
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"Wrote scores for {len(records)} windows to {args.output}")


if __name__ == "__main__":
    main()
