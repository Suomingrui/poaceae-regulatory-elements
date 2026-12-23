"""Generate Poaceae 5' or 3' regulatory sequences with a pretrained generator.

Write the decoded sequences as FASTA records or one sequence per line.
"""

import argparse
from pathlib import Path

from arguments import GAN_NAMES, nonnegative_int, positive_int


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=GAN_NAMES, required=True,
                        help="Model name for the FASTA record identifiers")
    parser.add_argument("--checkpoint", type=Path, required=True,
                        help="Extracted SavedModel directory containing saved_model.pb")
    parser.add_argument("--count", type=positive_int, default=10, help="Number of sequences")
    parser.add_argument("--seed", type=nonnegative_int, help="Optional TensorFlow random seed")
    parser.add_argument("--batch-size", type=positive_int, default=500)
    parser.add_argument("--format", choices=["fasta", "txt"], default="fasta")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    if not (args.checkpoint / "saved_model.pb").is_file():
        parser.error(f"{args.checkpoint} must contain saved_model.pb")
    if args.output.exists():
        parser.error(f"{args.output} already exists")

    import tensorflow as tf
    from gan_models import LATENT_DIMENSION, SEQUENCE_LENGTH
    from sequence_io import decode_gan, write_sequences

    if args.seed is not None:
        tf.random.set_seed(args.seed)
    model = tf.keras.models.load_model(str(args.checkpoint), compile=False)
    if model.input_shape != (None, LATENT_DIMENSION) or model.output_shape != (None, SEQUENCE_LENGTH, 4):
        parser.error("expected a 100-dimensional GAN generator with output shape (batch, 300, 4)")
    latent = tf.random.normal((args.count, LATENT_DIMENSION))
    sequences = decode_gan(model.predict(latent, batch_size=args.batch_size, verbose=0))
    prefix = args.model if args.format == "fasta" else None
    write_sequences(args.output, sequences, prefix=prefix)
    print(f"Wrote {len(sequences)} sequences to {args.output}")


if __name__ == "__main__":
    main()
