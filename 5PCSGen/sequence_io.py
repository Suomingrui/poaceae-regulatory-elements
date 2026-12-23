"""Read and write sequence records for 5PCSGen, 3PCSGen and Cistromer.

We use the same A, C, G, T channel order for encoding and decoding.
"""

import numpy as np


BASES = "ACGT"
BASE_INDEX = {base: index for index, base in enumerate(BASES)}


def read_lines(path):
    """Read one record per line, including empty records produced by GAN decoding."""
    with path.open(encoding="utf-8") as source:
        return [line.strip() for line in source]


def read_fasta(path):
    """Use the first word in each FASTA header as the record identifier."""
    identifier = None
    chunks = []
    with path.open(encoding="utf-8") as source:
        for line_no, line in enumerate(source, start=1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if identifier is not None:
                    yield identifier, "".join(chunks)
                header = line[1:].split()
                if not header:
                    raise ValueError(f"{path}, line {line_no}: missing FASTA identifier")
                identifier = header[0]
                chunks = []
            elif identifier is None:
                raise ValueError(f"{path}, line {line_no}: expected a FASTA header")
            else:
                chunks.append(line)
    if identifier is not None:
        yield identifier, "".join(chunks)


def one_hot(sequences, length, *, exact=False, allow_n=False):
    """Encode A, C, G and T, leaving allowed N positions and trailing padding as zeros."""
    encoded = np.zeros((len(sequences), length, len(BASES)), dtype=np.float32)
    alphabet = "ACGTN" if allow_n else "ACGT"

    for row, sequence in enumerate(sequences):
        if len(sequence) > length or (exact and len(sequence) != length):
            expected = str(length) if exact else f"at most {length}"
            raise ValueError(f"record {row + 1} has {len(sequence)} bases; expected {expected}")
        sequence = sequence.upper()
        invalid = set(sequence).difference(alphabet)
        if invalid:
            raise ValueError(f"record {row + 1} contains unsupported bases: {''.join(sorted(invalid))}")
        for column, base in enumerate(sequence):
            if base != "N":
                encoded[row, column, BASE_INDEX[base]] = 1
    return encoded


def decode_gan(probabilities):
    """Call the most probable base where the four rounded probabilities sum to one."""
    calls = np.argmax(probabilities, axis=2)
    kept_positions = np.sum(np.round(probabilities), axis=2) == 1
    return [
        "".join(BASES[base] for base in seq_calls[keep])
        for seq_calls, keep in zip(calls, kept_positions)
    ]


def write_sequences(path, sequences, *, prefix=None):
    """Write sequences to a new text file or add FASTA headers with the requested prefix."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="ascii", newline="\n") as output:
        for index, sequence in enumerate(sequences, start=1):
            if prefix is not None:
                output.write(f">{prefix}_{index:06d}\n")
            output.write(sequence + "\n")
