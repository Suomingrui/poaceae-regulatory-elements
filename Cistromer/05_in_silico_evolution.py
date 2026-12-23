"""Track maize sequences and Cistromer scores across generations.

We record each population at scoring time in scored_seq.csv and report
individual classifier scores for the first and last populations.
"""

# Hai Wang
import argparse
import csv
from pathlib import Path

from arguments import nonnegative_int, positive_int


def evolve(args):
    import numpy as np

    from cistromer import WINDOW, class_one_scores, load_ensemble
    from sequence_io import BASES

    if args.length > WINDOW or args.length < 4:
        raise ValueError("the evolved length must be between 4 and 500 bases")
    if args.population < 2:
        raise ValueError("the population must contain at least two sequences")
    if args.out_dir.exists():
        raise ValueError(f"{args.out_dir} already exists")

    random = np.random.RandomState(args.seed)
    first = load_ensemble(args.cistromer_a)
    second = load_ensemble(args.cistromer_b)
    bases = list(BASES)
    pad_left = (WINDOW - args.length) // 2
    pad_right = WINDOW - args.length - pad_left
    start = pad_left + 1
    end = start + args.length - 1
    population = np.asarray([
        "N" * pad_left + "".join(random.choice(bases, args.length)) + "N" * pad_right
        for _ in range(args.population)
    ])
    # The first crossover acts in place. The scoring history below stores a copy.
    study_initial_population = population
    history = []

    def measure(windows):
        a, a_branches = class_one_scores(first, windows, args.batch_size)
        b, b_branches = class_one_scores(second, windows, args.batch_size)
        history.append((windows.copy(), a, b, a_branches, b_branches))
        return a, b

    def mutate(sequence):
        if random.uniform() >= 0.9:
            return sequence
        length = random.choice(range(1, 3))
        offset = random.choice(range(start, end - length + 1))
        segment = "".join(random.choice(bases, size=length, replace=True))
        return sequence[:offset] + segment + sequence[offset + length:]

    measure(population)
    for generation in range(1, args.generations + 1):
        for _ in range(len(population)):
            left, right = random.choice(range(len(population)), size=2, replace=False)
            offset = random.choice(range(start + 1, end))
            left_sequence, right_sequence = population[left], population[right]
            population[left] = left_sequence[:offset] + right_sequence[offset:]
            population[right] = right_sequence[:offset] + left_sequence[offset:]
        mutated = np.asarray([mutate(sequence) for sequence in population])
        a, b = measure(mutated)
        scores = {"nonTF": a, "random": b, "both": (a + b) / 2}[args.fitness]
        weights = np.argsort(np.argsort(scores)) ** 1.05
        population = random.choice(mutated, size=len(mutated), replace=True, p=weights / weights.sum())
        print(f"Completed generation {generation}", flush=True)
    measure(population)

    args.out_dir.mkdir(parents=True, exist_ok=False)

    def write_table(name, rows):
        with (args.out_dir / f"{name}.csv").open("x", newline="", encoding="ascii") as target:
            writer = csv.writer(target)
            writer.writerow(["", *range(len(rows[0]))])
            writer.writerows((index, *row.tolist()) for index, row in enumerate(rows))

    write_table("excitation1", [row[1] for row in history])
    write_table("excitation2", [row[2] for row in history])
    for index, row in [(0, "first"), (-1, "final")]:
        write_table(f"excitation_detailed1_{row}", history[index][3].T)
        write_table(f"excitation_detailed2_{row}", history[index][4].T)
    write_table("seq", [study_initial_population, *[row[0] for row in history[1:]]])
    write_table("scored_seq", [row[0] for row in history])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cistromer-a", type=Path, required=True)
    parser.add_argument("--cistromer-b", type=Path, required=True)
    parser.add_argument("--fitness", choices=["nonTF", "random", "both"], required=True)
    parser.add_argument("--length", type=positive_int, default=270)
    parser.add_argument("--population", type=positive_int, default=100)
    parser.add_argument("--generations", type=nonnegative_int, default=30)
    parser.add_argument("--batch-size", type=positive_int, default=16)
    parser.add_argument("--seed", type=nonnegative_int)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    try:
        evolve(args)
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
