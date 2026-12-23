"""Train 5PCSGen or 3PCSGen with a Wasserstein loss and gradient penalty.

We record losses by batch and save the generator, critic and decoded samples
at the end of each epoch.
"""

import argparse
import random
from pathlib import Path

from arguments import GAN_NAMES, nonnegative_int, positive_int


def train(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import tensorflow as tf
    from tensorflow import keras

    from gan_models import LATENT_DIMENSION, SEQUENCE_LENGTH, build_critic, build_generator
    from sequence_io import decode_gan, one_hot, read_lines, write_sequences

    class Wgan(keras.Model):
        """Apply five critic updates and one generator update for each batch."""

        def __init__(self):
            super().__init__()
            self.generator = build_generator()
            self.critic = build_critic()
            self.generator_optimizer = keras.optimizers.Adam(1e-4, beta_1=0.5, beta_2=0.9)
            self.critic_optimizer = keras.optimizers.Adam(1e-4, beta_1=0.5, beta_2=0.9)

        def gradient_penalty(self, batch_size, real, fake):
            alpha = tf.random.normal((batch_size, 1, 1), 0.0, 1.0)
            interpolated = real + alpha * (fake - real)
            with tf.GradientTape() as tape:
                tape.watch(interpolated)
                prediction = self.critic(interpolated, training=True)
            gradient = tape.gradient(prediction, interpolated)
            norm = tf.sqrt(tf.reduce_sum(tf.square(gradient), axis=(1, 2)))
            return tf.reduce_mean((norm - 1.0) ** 2)

        def train_step(self, real):
            batch = tf.shape(real)[0]
            for _ in range(5):
                latent = tf.random.normal((batch, LATENT_DIMENSION))
                with tf.GradientTape() as tape:
                    fake = self.generator(latent, training=True)
                    fake_score = self.critic(fake, training=True)
                    real_score = self.critic(real, training=True)
                    d_cost = tf.reduce_mean(fake_score) - tf.reduce_mean(real_score)
                    d_loss = d_cost + 10.0 * self.gradient_penalty(batch, real, fake)
                variables = self.critic.trainable_variables
                self.critic_optimizer.apply_gradients(zip(tape.gradient(d_loss, variables), variables))

            latent = tf.random.normal((batch, LATENT_DIMENSION))
            with tf.GradientTape() as tape:
                fake = self.generator(latent, training=True)
                g_loss = -tf.reduce_mean(self.critic(fake, training=True))
            variables = self.generator.trainable_variables
            self.generator_optimizer.apply_gradients(zip(tape.gradient(g_loss, variables), variables))
            return {"d_loss": d_loss, "g_loss": g_loss}

    class SaveEpoch(keras.callbacks.Callback):
        """Collect batch losses and export paired models and sequences after each epoch."""

        def __init__(self):
            super().__init__()
            self.critic_loss = []
            self.generator_loss = []

        def on_train_batch_end(self, batch, logs=None):
            self.critic_loss.append(logs["d_loss"])
            self.generator_loss.append(logs["g_loss"])

        def on_epoch_end(self, epoch, logs=None):
            number = epoch + 1
            latent = tf.random.normal((args.sample_count, LATENT_DIMENSION))
            scores = self.model.generator.predict(latent, batch_size=500, verbose=0)
            directory = args.out_dir / "model_save" / str(number)
            self.model.generator.save(str(directory / "gene_model"), include_optimizer=False)
            self.model.critic.save(str(directory / "disc_model"), include_optimizer=False)
            write_sequences(args.out_dir / "gene_seqs" / f"{number}.txt", decode_gan(scores))

    if args.seed is not None:
        keras.utils.set_random_seed(args.seed)
    input_sequences = [seq for seq in read_lines(args.train_txt) if "N" not in seq]
    if not input_sequences:
        raise ValueError("the training file has no sequences after filtering uppercase N")
    shuffled = random.sample(input_sequences, len(input_sequences))
    sequence_matrix = one_hot(shuffled, SEQUENCE_LENGTH)

    args.out_dir.mkdir(parents=True, exist_ok=False)
    model = Wgan()
    model.compile()
    record = SaveEpoch()
    print(f"Training {args.model} on {len(shuffled)} sequences")
    model.fit(sequence_matrix, batch_size=args.batch_size, epochs=args.epochs, callbacks=[record])
    for filename, losses, label in [
        ("disc_loss", record.critic_loss, "Discriminator loss"),
        ("gen_loss", record.generator_loss, "Generator loss"),
    ]:
        (args.out_dir / filename).write_text("".join(f"{loss}\n" for loss in losses), encoding="ascii")
        figure, axes = plt.subplots()
        axes.plot(losses)
        axes.set(xlabel="Iteration", ylabel=label)
        figure.savefig(args.out_dir / f"{filename}.svg", dpi=300)
        plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=GAN_NAMES, required=True)
    parser.add_argument("--train-txt", type=Path, required=True, help="One training sequence per line")
    parser.add_argument("--out-dir", type=Path, required=True, help="New directory for this training run")
    parser.add_argument("--epochs", type=positive_int, default=1000)
    parser.add_argument("--batch-size", type=positive_int, default=512)
    parser.add_argument("--sample-count", type=positive_int, default=20000, help="Number of sequences written per epoch")
    parser.add_argument("--seed", type=nonnegative_int)
    args = parser.parse_args()
    if args.out_dir.exists():
        parser.error(f"{args.out_dir} already exists")
    try:
        train(args)
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
