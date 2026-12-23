"""Validate model names and numeric options shared by the command-line scripts."""

import argparse


GAN_NAMES = ("5PCSGen", "3PCSGen")


def nonnegative_int(value):
    number = int(value)
    if number < 0:
        raise argparse.ArgumentTypeError("expected a nonnegative integer")
    return number


def positive_int(value):
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return number
