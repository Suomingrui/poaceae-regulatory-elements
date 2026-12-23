"""Define the generator and critic shared by 5PCSGen and 3PCSGen.

The generator returns four base probabilities at each of 300 positions.
The critic returns one score per window.
"""

from tensorflow import keras
from tensorflow.keras import layers


SEQUENCE_LENGTH = 300
LATENT_DIMENSION = 100
CHANNELS = 100


def residual_block(inputs):
    hidden = layers.Conv1D(CHANNELS, 5, padding="same", activation="relu")(inputs)
    hidden = layers.Conv1D(CHANNELS, 5, padding="same")(hidden)
    return layers.Add()([inputs, hidden * 0.3])


def build_generator():
    inputs = keras.Input(shape=(LATENT_DIMENSION,))
    hidden = layers.Dense(CHANNELS * SEQUENCE_LENGTH, activation="relu")(inputs)
    hidden = layers.Reshape((SEQUENCE_LENGTH, CHANNELS))(hidden)
    for _ in range(5):
        hidden = residual_block(hidden)
    output = layers.Conv1D(4, 1, padding="same", activation="softmax")(hidden)
    return keras.Model(inputs, output)


def build_critic():
    inputs = keras.Input(shape=(SEQUENCE_LENGTH, 4))
    hidden = layers.Conv1D(CHANNELS, 1, padding="same", activation="relu")(inputs)
    for _ in range(5):
        hidden = residual_block(hidden)
    output = layers.Dense(1)(layers.Flatten()(hidden))
    return keras.Model(inputs, output)
