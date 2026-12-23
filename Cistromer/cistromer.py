"""Build individual maize peak classifiers and read Cistromer ensemble scores.

We report the probability of the peak class for each of the 104 classifiers
and the mean probability across classifiers.
"""

import numpy as np
from tensorflow import keras
from tensorflow.keras import layers

from sequence_io import one_hot


WINDOW = 500
BRANCHES = 104


def classifier_output(inputs, name=None):
    """Return the two class probabilities for one transcription factor."""
    hidden = inputs
    for channels in (128, 64):
        hidden = layers.Conv1D(channels, 8, padding="same", activation="relu")(hidden)
        hidden = layers.Conv1D(channels, 8, padding="same", activation="relu")(hidden)
        hidden = layers.MaxPooling1D(4, padding="same")(hidden)
        hidden = layers.Dropout(0.25)(hidden)
    hidden = layers.Flatten()(hidden)
    hidden = layers.Dense(128, activation="relu")(hidden)
    hidden = layers.Dropout(0.25)(hidden)
    hidden = layers.Dense(32, activation="relu")(hidden)
    hidden = layers.Dropout(0.25)(hidden)
    logits = layers.Dense(2)(hidden)
    return layers.Activation("softmax", name=name)(logits)


def load_ensemble(path):
    """Check the window size and number of outputs when loading a SavedModel."""
    if not (path / "saved_model.pb").is_file():
        raise ValueError(f"{path} must contain saved_model.pb")
    model = keras.models.load_model(str(path), compile=False)
    if model.input_shape != (None, WINDOW, 4) or len(model.outputs) != BRANCHES + 1:
        raise ValueError(f"{path} must be a Cistromer ensemble with 500-base input and 104 branches")
    return model


def class_one_scores(model, windows, batch_size):
    """Return one mean per window and a matrix with windows in rows and factors in columns."""
    inputs = one_hot(windows, WINDOW, exact=True, allow_n=True)
    # The model returns the mean first and wraps the list of branch outputs in a second list.
    average, [branches] = model.predict(inputs, batch_size=batch_size, verbose=0)
    detailed = np.stack(branches, axis=1)[:, :, 1]
    return average[:, 1], detailed
