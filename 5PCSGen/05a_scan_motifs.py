"""Scan natural and generated promoter sequences with the same maize motif library.

FIMO writes the two sets of hits to separate directories for 05b_summarize_motifs.R.
"""

import argparse
import shutil
import subprocess
from pathlib import Path

from arguments import positive_int


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--motifs", type=Path, required=True, help="Maize TF motifs in MEME format")
    parser.add_argument("--natural", type=Path, required=True, help="Natural maize FASTA")
    parser.add_argument("--generated", type=Path, required=True, help="Generated 5PCSGen FASTA")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--fimo", default="fimo", help="FIMO executable name or path")
    parser.add_argument("--threshold", type=float, default=1e-4)
    parser.add_argument("--max-stored-scores", type=positive_int, default=100000000)
    args = parser.parse_args()
    if not 0 < args.threshold <= 1:
        parser.error("--threshold must be greater than zero and at most one")
    fimo = shutil.which(args.fimo)
    if fimo is None:
        parser.error(f"FIMO executable not found: {args.fimo}")
    for path in (args.motifs, args.natural, args.generated):
        if not path.is_file():
            parser.error(f"Missing FIMO input: {path}")
    try:
        args.out_dir.mkdir(parents=True, exist_ok=False)
        for group, fasta in (("natural", args.natural), ("generated", args.generated)):
            subprocess.run([
                fimo, "--o", str(args.out_dir / group), "--thresh", str(args.threshold),
                "--max-stored-scores", str(args.max_stored_scores), str(args.motifs), str(fasta),
            ], check=True)
    except (OSError, subprocess.CalledProcessError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
