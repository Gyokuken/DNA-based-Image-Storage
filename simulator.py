"""Seeded simulation of substitution, insertion, deletion, and strand loss."""

from __future__ import annotations

import random

from fragment import Fragment
from utils import DNA_BASES


def substitute(sequence: str, rate: float, rng: random.Random) -> tuple[str, int]:
    output: list[str] = []
    count = 0
    for base in sequence:
        if rng.random() < rate:
            output.append(rng.choice(DNA_BASES.replace(base, "")))
            count += 1
        else:
            output.append(base)
    return "".join(output), count


def delete(sequence: str, rate: float, rng: random.Random) -> tuple[str, int]:
    output: list[str] = []
    count = 0
    for base in sequence:
        if rng.random() < rate:
            count += 1
        else:
            output.append(base)
    return "".join(output), count


def insert(sequence: str, rate: float, rng: random.Random) -> tuple[str, int]:
    output: list[str] = []
    count = 0
    for base in sequence:
        output.append(base)
        if rng.random() < rate:
            output.append(rng.choice(DNA_BASES))
            count += 1
    return "".join(output), count


def lose_fragment(fragments: list[Fragment], rate: float, rng: random.Random) -> tuple[list[Fragment], int]:
    kept = [item for item in fragments if rng.random() >= rate]
    return kept, len(fragments) - len(kept)


def simulate(
    fragments: list[Fragment],
    substitution_rate: float = 0.001,
    insertion_rate: float = 0.0,
    deletion_rate: float = 0.0,
    loss_rate: float = 0.0,
    seed: int | None = None,
) -> tuple[list[Fragment], dict[str, int]]:
    rates = (substitution_rate, insertion_rate, deletion_rate, loss_rate)
    if any(rate < 0 or rate > 1 for rate in rates):
        raise ValueError("All simulation rates must be between 0 and 1")

    rng = random.Random(seed)
    surviving, lost = lose_fragment(fragments, loss_rate, rng)
    output: list[Fragment] = []
    totals = {"substitutions": 0, "insertions": 0, "deletions": 0, "fragments_lost": lost}

    for item in surviving:
        payload, substitutions = substitute(item.payload, substitution_rate, rng)
        payload, deletions = delete(payload, deletion_rate, rng)
        payload, insertions = insert(payload, insertion_rate, rng)
        mutation_count = substitutions + deletions + insertions
        output.append(Fragment(item.index, item.total, payload, item.checksum, mutation_count))
        totals["substitutions"] += substitutions
        totals["deletions"] += deletions
        totals["insertions"] += insertions

    totals["mutation_count"] = totals["substitutions"] + totals["deletions"] + totals["insertions"]
    return output, totals

