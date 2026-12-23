"""Write one training sequence per line from a Poaceae window CSV.

We retain the CSV row order and skip empty sequences, rows labeled Aly
and sequences containing an uppercase N.
"""

import argparse
import csv
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Extraction CSV with species and seq columns")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    with args.input.open(encoding="utf-8-sig", newline="") as source:
        rows = csv.DictReader(source)
        if not {"species", "seq"}.issubset(rows.fieldnames or []):
            parser.error("the input CSV must contain species and seq columns")
        args.output.parent.mkdir(parents=True, exist_ok=True)
        count = 0
        with args.output.open("x", encoding="ascii", newline="\n") as target:
            for row in rows:
                if row["species"] != "Aly" and row["seq"] and "N" not in row["seq"]:
                    target.write(row["seq"] + "\n")
                    count += 1
    print(f"Wrote {count} training sequences to {args.output}")


if __name__ == "__main__":
    main()
